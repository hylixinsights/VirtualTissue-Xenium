import json
from pathlib import Path

import pytest

from virtualtissue_xenium.v6.cli import main, parser
from virtualtissue_xenium.v6.laya_local import decision_input, validated_answer
from virtualtissue_xenium.v6.training import export_cases, prepare_labels


def opportunity():
    obs = dict(cell_id="private", cell_type="Tumor", lineage="malignant", local={}, state={}, time_hours=1.,
               t0_evidence={k: dict(z=.5, status="available") for k in ("cell_cycle", "glycolysis")})
    return dict(cell_id="private", actions={"REST": "rest", "PROLIFERATE": "divide"}, observation=obs)


def test_laya_offline_licensed_input():
    state, q = decision_input(opportunity(), {"disease": "LUAD", "tissue": "lung"})
    assert set(state["baseline_RNA"]) == {"cell_cycle"}
    assert "cell_id" not in state and "private" not in str(state)
    assert set(q["behavior"]["criteria"]) == {"REST", "PROLIFERATE"}
    assert "cycle" in q["behavior"]["criteria"]["PROLIFERATE"]
    with pytest.raises(SystemExit):
        parser().parse_args(["run", "in", "out", "--mode", "jev"])
    assert main(["run", "missing.json", "out"]) == 1


def test_choice_rounding_and_truncation():
    p = {"REST": .3333, "PROLIFERATE": .6666}
    raw = {"answers": {"behavior": dict(choice="REST", type="choice", confidence=.7, probabilities=p)}}
    assert sum(validated_answer(raw, p)["probabilities"].values()) == pytest.approx(1.)
    with pytest.raises(ValueError, match="truncated"):
        validated_answer(dict(raw, usage={"state_tokens_dropped": 20}), p)
    with pytest.raises(ValueError, match="invalid"):
        validated_answer(raw, {"REST", "MOVE"})


def test_native_laya_review_rows_are_blind_and_reviewed(tmp_path):
    state, questions = decision_input(opportunity(), {"tissue": "lung", "disease": "LUAD"})
    template = dict(choice="REST", confidence=.99, model_input=dict(state=state, questions=questions))
    records = [dict(cell_id="x", laya=template), dict(cell_id="y", laya=template), dict(cell_id="z", laya=None)]
    (tmp_path / "config.json").write_text(json.dumps(dict(bundle_fingerprint="abc")))
    (tmp_path / "decisions.jsonl").write_text("".join(json.dumps(r) + "\n" for r in records))
    review = tmp_path / "review.jsonl"
    assert export_cases(tmp_path, review)["cases"] == 1
    row = json.loads(review.read_text())
    assert row["gold"]["behavior"] is None and "confidence" not in row and "choice" not in row
    with pytest.raises(ValueError, match="No eligible"):
        prepare_labels(review, tmp_path / "train.jsonl")
    row["gold"]["behavior"] = "REST"
    row["reviewer"] = "reviewer1"
    review.write_text(json.dumps(row))
    prepare_labels(review, tmp_path / "train.jsonl")
    assert json.loads((tmp_path / "train.jsonl").read_text()) == dict(state=state, questions=questions, expected={"behavior":"REST"})
    row["state"]["lineage"] = "other"
    review.write_text(json.dumps(row))
    with pytest.raises(ValueError, match="changed input"):
        prepare_labels(review, tmp_path / "changed.jsonl")
