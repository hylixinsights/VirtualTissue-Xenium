"""Build Laya training data from independently reviewed local opportunities."""
import json
from pathlib import Path

from ..v2.inputs import digest, read_json


def _write_jsonl(path, rows):
    if not rows:
        raise ValueError("No eligible cases to export.")
    with Path(path).open("x", encoding="utf8") as handle:
        for row in rows:
            handle.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n")


def export_cases(directory, output):
    directory = Path(directory)
    config = read_json(directory / "config.json")
    cases = {}
    with (directory / "decisions.jsonl").open(encoding="utf8") as handle:
        for line in handle:
            decision = json.loads(line)
            answer = decision.get("laya")
            if answer is None:
                continue
            item = answer["model_input"]
            case_id = digest(item)
            cases.setdefault(case_id, {**item, "case_id": case_id, "gold": {"behavior": None},
                                        "reviewer": None, "source": "expert_review",
                                        "bundle_fingerprint": config["bundle_fingerprint"],
                                        "cell_id": decision["cell_id"]})
    _write_jsonl(output, cases.values())
    return dict(cases=len(cases), output=str(output))


def prepare_labels(reviewed, output):
    examples, skipped = {}, 0
    with Path(reviewed).open(encoding="utf8") as handle:
        for number, line in enumerate(handle, 1):
            row = json.loads(line)
            label = row["gold"]["behavior"]
            if label is None:
                skipped += 1
                continue
            item = {"state": row["state"], "questions": row["questions"]}
            key = digest(item)
            if (row["case_id"] != key or row.get("source") != "expert_review"
                    or not isinstance(row.get("reviewer"), str) or not row["reviewer"].strip()
                    or label not in item["questions"]["behavior"]["criteria"]):
                raise ValueError(f"Invalid reviewer, label, source or changed input at line {number}.")
            if key in examples and examples[key]["expected"]["behavior"] != label:
                raise ValueError(f"Conflicting reviews at line {number}. Reconcile before training.")
            examples[key] = {**item, "expected": {"behavior": label}}
    _write_jsonl(output, examples.values())
    return dict(examples=len(examples), unreviewed=skipped, output=str(output))
