"""Evidence-blind control arm, arm comparison and an evidence dose-response probe.

The control accepts each nominated channel with one fixed probability. It reuses the
seeds, opportunity draws and acceptance draws of a Laya run, so the two arms differ
only in the acceptance policy under matched settings. The selected aggregate
readouts describe sensitivity to replacing per-opportunity acceptance by channel means.
"""
from collections import defaultdict
from copy import deepcopy
import json
import math
from pathlib import Path

from ..v2.inputs import digest, read_json

CHANNELS = ("ACTIVATE", "APOPTOSIS", "CLEAR_CORPSE", "EXHAUST", "KILL", "MOVE", "PROLIFERATE", "RECOVER", "SECRETE")
FALLBACK = "unobserved_channels"


def _decision_files(directory):
    directory = Path(directory)
    if (directory / "decisions.jsonl").is_file():
        return [directory / "decisions.jsonl"]
    files = sorted(directory.glob("seed_*/decisions.jsonl"))
    if not files:
        raise ValueError("Give a run directory, or an ensemble directory with seed_* runs.")
    return files


def acceptance_from_run(directory):
    """Mean probability the recorded arm gave to accepting each channel, pooled over its decisions."""
    totals, counts = defaultdict(float), defaultdict(int)
    runs = _seed_reports(directory)
    for report, _config, path in runs.values():
        if report["mode"] != "laya":
            raise ValueError("Acceptance estimates require completed Laya runs.")
        observed = defaultdict(int)
        with (path / "decisions.jsonl").open(encoding="utf8") as handle:
            for line in handle:
                decision = json.loads(line)
                answer = decision.get("laya")
                if answer is not None:
                    observed[decision["channel"]] += 1
                    totals[decision["channel"]] += answer["probabilities"][decision["channel"]]
                    counts[decision["channel"]] += 1
        if observed != report["opportunities_by_channel"]:
            raise ValueError(f"Incomplete acceptance log in {path}.")
    if not counts:
        raise ValueError("The run records no acceptance decision.")
    table = {channel: totals[channel] / counts[channel] for channel in sorted(counts)}
    # A rare channel may appear only in the control. It takes the pooled mean, declared here.
    table[FALLBACK] = sum(totals.values()) / sum(counts.values())
    return table, dict(kind="mean_recorded_acceptance", run=str(directory), decisions=dict(sorted(counts.items())))


def validate_acceptance(table):
    if not isinstance(table, dict) or not table or set(table) - {*CHANNELS, FALLBACK}:
        raise ValueError(f"Acceptance must map channels among {CHANNELS} to probabilities.")
    for channel, value in table.items():
        if type(value) not in (int, float) or not math.isfinite(value) or not 0 <= value <= 1:
            raise ValueError(f"Acceptance for {channel} must be a probability in [0, 1].")
    return {channel: float(table[channel]) for channel in sorted(table)}


class ConstantAcceptance:
    """Accept or defer a nominated channel with a fixed probability; no model, no evidence."""
    name = "constant_acceptance"
    model = "constant_acceptance"
    device = precision = package_version = prompt_version = batch_size = None

    def __init__(self, acceptance, *, source):
        self.acceptance = validate_acceptance(acceptance)
        self.acceptance_source = deepcopy(source)
        self.revision = digest(self.acceptance)
        self.inference_calls = 0

    def choose(self, rows, context):
        answers = {}
        for row in rows:
            channel = row["channel"]
            p = self.acceptance.get(channel, self.acceptance.get(FALLBACK))
            if p is None:
                raise ValueError(f"The control declares no acceptance for {channel}.")
            answers[row["cell_id"]] = dict(probabilities={"REST": 1. - p, channel: p}, provider=self.name)
        return answers


def _seed_reports(directory):
    directory = Path(directory)
    single = (directory / "decisions.jsonl").is_file()
    paths = [directory] if single else sorted(p for p in directory.glob("seed_*") if p.is_dir())
    reports = {}
    for path in paths:
        config = read_json(path / "config.json")
        report = read_json(path / "report.json")
        if not report.get("completed") or report.get("config_hash") != digest(config):
            raise ValueError(f"Incomplete run or unmatched configuration in {path}.")
        seed = report["seed"]
        if seed in reports or config["seed"] != seed:
            raise ValueError(f"Duplicate or mismatched seed in {path}.")
        reports[seed] = report, config, path
    if not single and (directory / "config.json").is_file():
        declared = read_json(directory / "config.json")
        manifest = read_json(directory / "report.json")
        if (not manifest.get("completed") or declared["fingerprint"] != manifest.get("fingerprint")
                or set(declared["seeds"]) != set(reports)):
            raise ValueError(f"Incomplete ensemble in {directory}.")
    if not reports:
        raise ValueError(f"No completed run in {directory}.")
    return reports


READOUTS = (("living", lambda r: r["living"]),
            ("cycle_entries", lambda r: r["events"].get("cycle_entry", 0)),
            ("divisions", lambda r: r["events"].get("division", 0)),
            ("apoptoses", lambda r: r["events"].get("apoptosis", 0)),
            ("proliferation_offered", lambda r: r["opportunities_by_channel"].get("PROLIFERATE", 0)),
            ("proliferation_accepted", lambda r: r["laya_accepted_by_channel"].get("PROLIFERATE", 0)),
            ("apoptosis_offered", lambda r: r["opportunities_by_channel"].get("APOPTOSIS", 0)),
            ("apoptosis_accepted", lambda r: r["laya_accepted_by_channel"].get("APOPTOSIS", 0)))


def compare_arms(laya_directory, control_directory):
    """Per-seed readouts of both arms, side by side. Offered and accepted counts stay separate."""
    laya, control = _seed_reports(laya_directory), _seed_reports(control_directory)
    if laya.keys() != control.keys():
        raise ValueError("Both arms must contain exactly the same seeds.")
    seeds = sorted(laya)
    matched_settings = ("kernel", "cycle_config", "max_population", "bundle_fingerprint",
                        "decision_interval_hours", "horizon_hours")
    first, config, _path = laya[seeds[0]]
    table = control[seeds[0]][0]["model"].get("acceptance")

    rows = []
    for seed in seeds:
        a, left, _path = laya[seed]
        b, right, _path = control[seed]
        if a["mode"] != "laya" or b["mode"] != "constant-acceptance control":
            raise ValueError("Give the Laya run first and the control run second.")
        same = all(a[k] == b[k] for k in ("bundle_fingerprint", "horizon_hours", "decision_interval_hours"))
        if not same:
            raise ValueError(f"Seed {seed}: the arms differ in region, horizon or decision interval.")
        if any(left[k] != right[k] or left[k] != config[k] for k in matched_settings):
            raise ValueError(f"Seed {seed}: simulation settings differ between arms or seeds.")
        if b["model"]["acceptance"] != table or a["model"] != first["model"]:
            raise ValueError("The acceptance policy must remain fixed across seeds within each arm.")
        for name, read in READOUTS:
            rows.append(dict(seed=seed, readout=name, laya=read(a), control=read(b), difference=read(a) - read(b)))
    return dict(seeds=seeds, bundle_fingerprint=config["bundle_fingerprint"],
                horizon_hours=config["horizon_hours"], control_acceptance=table, rows=rows,
                interpretation="Paired aggregate readouts at fixed kernel settings. Agreement measures sensitivity "
                               "to replacing per-opportunity acceptance by a channel mean.")


def evidence_cases(directory, channel, maximum):
    """Logged model inputs of one channel that carry a z score, first come first kept."""
    cases = {}
    for path in _decision_files(directory):
        with path.open(encoding="utf8") as handle:
            for line in handle:
                decision = json.loads(line)
                answer = decision.get("laya")
                if answer is None or decision["channel"] != channel or "model_input" not in answer:
                    continue
                item = answer["model_input"]
                if any(record.get("z") is not None for record in item["state"].get("baseline_RNA", {}).values()):
                    cases.setdefault(digest(item), item)
                if len(cases) == maximum:
                    return list(cases.values())
    return list(cases.values())


def probe_evidence(provider, directory, *, channel="PROLIFERATE", z_values=(-3., -1., 0., 1., 3.), maximum=200,
                   minimum_paired_fraction=.9):
    """Change only the z score of recorded inputs and report how the acceptance moves.

    The rule under test must support the action. ``passes`` needs a positive mean change from
    the lowest to the highest z and the stated fraction of inputs moving in that direction.
    """
    z_values = sorted(float(z) for z in z_values)
    if len(z_values) < 2 or type(maximum) is not int or maximum < 1:
        raise ValueError("Give at least two z values and a positive number of cases.")
    cases = evidence_cases(directory, channel, maximum)
    if not cases:
        raise ValueError(f"No recorded {channel} input carries a z score.")
    question = cases[0]["questions"]
    if any(case["questions"] != question for case in cases):
        raise ValueError("Recorded inputs of one channel must share one question.")
    curves = {}
    for z in z_values:
        states = []
        for case in cases:
            state = deepcopy(case["state"])
            for record in state["baseline_RNA"].values():
                if record.get("z") is not None:
                    record["z"] = z
            states.append(state)
        curves[z] = provider.accept_probabilities(states, question, channel)
    low, high = curves[z_values[0]], curves[z_values[-1]]
    changes = [b - a for a, b in zip(low, high)]
    mean_change = sum(changes) / len(changes)
    paired = sum(c > 0 for c in changes) / len(changes)
    means = [sum(curves[z]) / len(cases) for z in z_values]
    return dict(channel=channel, cases=len(cases), z_values=z_values, mean_acceptance=means,
                mean_change_lowest_to_highest=mean_change, fraction_of_cases_increasing=paired,
                monotonic_mean=all(b >= a for a, b in zip(means, means[1:])),
                minimum_paired_fraction=minimum_paired_fraction,
                passes=mean_change > 0 and paired >= minimum_paired_fraction,
                model=dict(revision=getattr(provider, "revision", None), device=getattr(provider, "device", None),
                           precision=getattr(provider, "precision", None)),
                semantics="Counterfactual on recorded inputs: every field is kept and only z changes. "
                          "A model that passes responds to the evidence it is given; it is not thereby calibrated.")
