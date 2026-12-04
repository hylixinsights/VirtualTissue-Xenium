"""Offline typed decisions over a single, kernel-licensed opportunity per cell."""
from __future__ import annotations

from collections import defaultdict
from hashlib import file_digest
from importlib.metadata import version
import math
import os
from pathlib import Path

from ..v2.inputs import digest
from ..v5.evidence import V4_RULES

PROMPT_VERSION = "luad-opportunity-1"


def decision_input(row, context):
    """Use only the evidence assigned to this action and lineage in the rulebook."""
    options = row["actions"]
    events = set(options) - {"REST"}
    if len(events) != 1 or "REST" not in options:
        raise ValueError("A Laya decision requires one licensed opportunity and REST.")
    event = next(iter(events))
    obs = row["observation"]
    policy = context.get("evidence_policy")
    if policy is None:
        names = {evidence for action, evidence in V4_RULES if action == event}
    else:
        names = {rule["evidence"] for rule in policy["rules"] if rule["action"] == event and
                 (rule["lineages"] == "*" or obs["lineage"] in rule["lineages"])}
        if policy.get("provider_evidence", "all") != "all":
            names.intersection_update(policy["provider_evidence"])
    names.difference_update({"hypoxia", "glycolysis", "autophagy"})
    evidence = {}
    for name in sorted(names):
        spec = obs.get("t0_evidence", {}).get(name, {})
        evidence[name] = {k: spec[k] for k in ("z", "status", "reference", "reference_size") if k in spec}
    state = dict(tissue=context["tissue"], disease=context["disease"], intervention="none",
                 cell_type=obs["cell_type"], lineage=obs["lineage"], state=obs["state"],
                 neighborhood=obs["local"], time_hours=obs["time_hours"], baseline_RNA=evidence)
    state.update({k: obs[k] for k in ("cycle_due_hours", "refractory_until_hours") if k in obs})
    description = ("Enter a timed cell cycle. Mitosis is completed later by the simulator."
                   if event == "PROLIFERATE" else options[event])
    question = {"behavior": dict(type="choice", instructions="Should this cell take the offered opportunity "
                                  "given its local state? RNA provides baseline evidence. The simulator controls timing.",
                                  criteria={"REST": "Defer this opportunity.", event: description})}
    return state, question


def validated_answer(result, options):
    usage = result.get("usage", {})
    if any(usage.get(k) for k in ("truncated", "state_tokens_dropped", "truncated_questions", "options")):
        raise ValueError("Laya truncated an observation or its options.")
    answer = result.get("answers", {}).get("behavior", {})
    p = answer.get("probabilities")
    confidence = answer.get("confidence")
    if (answer.get("type") != "choice" or not isinstance(p, dict) or set(p) != set(options)
            or answer.get("choice") not in options or type(confidence) not in (float, int)
            or not 0 <= confidence <= 1
            or any(type(v) not in (float, int) or not 0 <= v <= 1 for v in p.values())):
        raise ValueError("Laya returned an invalid typed choice.")
    total = math.fsum(p.values())
    if abs(total - 1) > len(p) * .00005 + 1e-9:
        raise ValueError("Laya probabilities exceed the four-decimal rounding tolerance.")
    return dict(choice=answer["choice"], confidence=confidence, probabilities={k: v / total for k, v in p.items()})


PRECISIONS = ("fp32", "native")


class LocalLaya:
    name = "laya_local"
    prompt_version = PROMPT_VERSION

    def __init__(self, checkpoint, *, device="cuda", batch_size=16, precision="fp32"):
        if precision not in PRECISIONS:
            raise ValueError(f"precision must be one of {PRECISIONS}.")
        path = Path(checkpoint).expanduser().resolve(strict=True)
        files = [path / "rl_agent_config.json", path / "model.safetensors", path / "encoder/config.json",
                 path / "tokenizer/tokenizer.json", path / "tokenizer/tokenizer_config.json"]
        if not all(f.is_file() for f in files):
            raise ValueError("Specify a local Laya checkpoint with weights, encoder and tokenizer.")
        if type(batch_size) is not int or batch_size < 1:
            raise ValueError("batch_size must be a positive integer.")
        # Load only staged files, including tokenizer and encoder resources.
        os.environ.update(HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1", USE_TF="0")
        try:
            import laya
            import torch
        except ImportError as exc:
            raise RuntimeError("Install the laya extra in the local PyTorch environment.") from exc
        if device == "cuda" and not torch.cuda.is_available():
            raise RuntimeError("CUDA is unavailable in this process. Check DGX GPU access or choose --device cpu.")
        self.agent = laya.load(str(path), device=device)
        if self.agent.device.type != device:
            raise RuntimeError(f"Requested {device} but Laya loaded on {self.agent.device}.")
        if precision == "fp32":
            # The package autocasts to bf16 on CUDA and to fp16 on MPS. On MPS it does so only for
            # batches of five rows or more, so the same seed sampled different actions per device
            # and per batch size. Full precision removes that. "native" keeps the package policy.
            self.agent.amp_enabled = False
            self.agent.dtype = torch.float32
        self.model, self.device, self.batch_size, self.precision = path.name, device, batch_size, precision
        files = sorted({*files, *(p for sub in ["tokenizer", "encoder"] for p in (path / sub).rglob("*") if p.is_file())})
        fingerprints = {}
        for file in files:
            with file.open("rb") as handle:
                fingerprints[str(file.relative_to(path))] = file_digest(handle, "sha256").hexdigest()
        self.revision = digest(fingerprints)
        self.package_version = version("laya")
        self.runtime = dict(torch=str(torch.__version__), backend=self.agent.backend,
                            autocast_enabled=self.agent.amp_enabled, autocast_dtype=str(self.agent.dtype),
                            mps_amp_min_rows=self.agent.mps_amp_min_rows, cuda=torch.version.cuda)
        if device == "cuda":
            self.runtime["gpu"] = torch.cuda.get_device_name(self.agent.device)
        self.inference_calls = 0

    def _predict(self, states, question):
        before = self.agent.cpu_fallback_count
        results = self.agent.predict_batch(states, question, max_len=2048, head_max_len=256)
        if self.agent.cpu_fallback_count != before or self.agent.device.type != self.device:
            raise RuntimeError(f"Laya left the requested device {self.device} during inference.")
        self.inference_calls += 1
        return results

    def choose(self, rows, context):
        groups = defaultdict(list)
        for row in rows:
            state, question = decision_input(row, context)
            groups[digest(question)].append((row["cell_id"], state, question))
        answers = {}
        for group in groups.values():
            for start in range(0, len(group), self.batch_size):
                batch = group[start:start + self.batch_size]
                question = batch[0][2]
                results = self._predict([item[1] for item in batch], question)
                for (cid, state, _), result in zip(batch, results, strict=True):
                    answers[cid] = validated_answer(result, question["behavior"]["criteria"])
                    answers[cid]["model_input"] = {"state": state, "questions": question}
        return answers

    def accept_probabilities(self, states, question, channel):
        """Probability of taking ``channel`` for each state under one question; used by probes."""
        criteria, values = question["behavior"]["criteria"], []
        for start in range(0, len(states), self.batch_size):
            results = self._predict(states[start:start + self.batch_size], question)
            values += [validated_answer(result, criteria)["probabilities"][channel] for result in results]
        return values
