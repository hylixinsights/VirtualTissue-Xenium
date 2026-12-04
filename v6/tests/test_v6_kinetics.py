"""Timing, evidence and locality constraints for the guarded Laya entry point."""
import math

import pytest

from virtualtissue_xenium.v2.frame_store import iter_frames
from virtualtissue_xenium.v2.simulation import read_decisions
from virtualtissue_xenium.v6.kinetics import run_laya
from functools import partial
from v5_helpers import bundle as make_bundle


bundle = partial(make_bundle, tissue_profile="lung_adenocarcinoma")


class AcceptanceFixture:
    name = "laya_local"
    model = "test-fixture"
    inference_calls = 0

    def choose(self, rows, context):
        assert rows  # never issue an empty batch
        self.inference_calls += 1
        answers = {}
        for row in rows:
            channel = row["channel"]
            assert set(row["actions"]) == {"REST", channel}
            assert row["opportunity_prior"].get(channel, 0) > 0
            answers[row["cell_id"]] = {"probabilities": {"REST": 0., channel: 1.}}
        return answers


@pytest.mark.parametrize("duration", [2., math.nextafter(1., math.inf)])
def test_licensed_events_delayed_divisions_and_partial_last_step(tmp_path, duration):
    b = bundle(n=9)
    # Short clocks make both generations observable in this engineering fixture.
    profile = dict(duration_hours=[duration, duration], refractory_hours=[1., 1.],
                   initial_cells={"tumour01": {"remaining_hours": .4, "source": "fixture"}})
    report = run_laya(b, tmp_path/"run", provider=AcceptanceFixture(), seed=21,
                      horizon_hours=24.1, decision_interval_hours=.5, cycle_config=profile)
    assert report["completed"] and report["completed_steps"] == 49
    frames = list(iter_frames(tmp_path/"run"/"frames.jsonl"))
    assert frames[-1]["time_hours"] == 24.1
    logs = list(read_decisions(tmp_path/"run"))
    calls = [d for d in logs if d["laya"] is not None]
    assert all(d["action"] == d["channel"] for d in calls)
    assert 0 < len(calls) == report["usage"]["laya_cell_decisions"] < report["usage"]["living_cell_steps"]
    assert all("t0_evidence" in d["observation"] for d in calls)
    assert any(d["channel"] == "PROLIFERATE" for d in calls)
    entries = {}
    n_divisions = 0
    for frame in frames:
        for event in frame["events"]:
            cid, now = event.get("cell_id"), frame["time_hours"]
            if event["kind"] == "cycle_entry":
                entries[cid] = now
            if event["kind"] != "division":
                continue
            n_divisions += 1
            assert now >= event["scheduled_hours"]
            if event["cycle_origin"] == "fixture":
                assert cid == "tumour01" and now == .5
            else:
                assert now > entries[cid] + 1.
                assert now >= entries[cid] + duration
            for who in (cid, event["daughter"]):
                cell = frame["cells"][who]
                assert cell["last_mitosis_hours"] == now
                assert cell["refractory_until_hours"] == now + 1.
                assert cell["cycle_due_hours"] is None
            interval = event["intermitotic_interval_hours"]
            assert interval is None or interval >= duration + 1.
    assert n_divisions > 1
    assert report["events"]["division"] == n_divisions
    assert (tmp_path/"run"/"replay.html").is_file()
    readouts = (tmp_path/"run"/"readouts.csv").read_text()
    assert "cumulative_divisions" in readouts and "jev_" not in readouts


@pytest.mark.parametrize("profile", [
    {"duration_hours": [1., 18.]},
    {"by_lineage": {"malignant": {"duration_hours": [.25, .5]}}},
])
def test_implausibly_short_full_cycle_is_refused_before_output(tmp_path, profile):
    output = tmp_path / "run"
    with pytest.raises(ValueError, match="longer than one hour"):
        run_laya(bundle(n=2), output, provider=AcceptanceFixture(), cycle_config=profile)
    assert not output.exists()


def test_reproducible_initialization_and_forced_mitoses(tmp_path):
    b = bundle(n=4)
    profile = {"initial_cycling_cell_types": {"tumour": 1.0}}
    outputs = [tmp_path/"first", tmp_path/"repeat"]
    for directory in outputs:
        run_laya(b, directory, provider=AcceptanceFixture(), horizon_hours=1.1, cycle_config=profile)
    for name in ("frames.jsonl", "decisions.jsonl", "readouts.csv", "report.json"):
        assert (outputs[0]/name).read_bytes() == (outputs[1]/name).read_bytes()
    t0 = next(iter_frames(outputs[0]/"frames.jsonl"))
    residuals = []
    for cell in t0["cells"].values():
        if cell["cell_type"] == "tumour":
            residuals.append(cell["cycle_due_hours"])
            assert "assumed" in cell["cycle_origin"]
        else:
            assert cell["cycle_due_hours"] is None
    assert len(set(residuals)) == 4 and all(0 < t <= 36. for t in residuals)


def test_all_forced_or_idle_never_calls_model(tmp_path):
    b = bundle(n=1)
    model = AcceptanceFixture()
    profile = {"initial_cells": {"tumour00": {"remaining_hours": 0., "source": "test"}}}
    report = run_laya(b, tmp_path/"forced", provider=model, horizon_hours=1e-6, cycle_config=profile)
    assert report["completed"] and report["events"]["division"] == 1
    assert report["usage"]["local_inference_calls"] == model.inference_calls == 0
    [row] = list(read_decisions(tmp_path/"forced"))
    assert row["provenance"] == "scheduled_mitosis" and row["laya"] is None


def test_committed_cycle_can_finish_after_entry_signal_has_expired(tmp_path):
    b = bundle(n=1)
    # This T cell has no current activation and cannot initiate another cycle.
    profile = {"initial_cells": {"tcell00": {"remaining_hours": .1, "source": "declared committed cycle"}}}
    report = run_laya(b, tmp_path/"committed", provider=AcceptanceFixture(), horizon_hours=.1, cycle_config=profile)
    assert report["by_lineage"]["T_CD8"]["division"] == 1
    [initial, final] = list(iter_frames(tmp_path/"committed"/"frames.jsonl"))
    assert initial["cells"]["tcell00"]["activated"] is False
    assert final["cells"]["tcell00"]["cycle_due_hours"] is None


def test_off_menu_answer_cannot_reassign_a_channel(tmp_path):
    class Invalid(AcceptanceFixture):
        def choose(self, rows, context):
            return {r["cell_id"]: {"probabilities":{"ALWAYS_DIVIDE":1., "REST":0.}} for r in rows}

    path = tmp_path/"invalid"
    report = run_laya(bundle(n=6), path, provider=Invalid(), horizon_hours=24)
    assert not report["completed"] and "only accept or defer" in report["error"]
    assert len(list(iter_frames(path/"frames.jsonl"))) == report["completed_steps"] + 1
    assert not (path/".running.lock").exists()
    with pytest.raises(ValueError, match="empty output"):
        run_laya(bundle(n=6), path, provider=AcceptanceFixture())


def test_reject_other_engines_and_undeclared_remnants(tmp_path):
    b = bundle(n=2)
    wrong = AcceptanceFixture()
    wrong.name = "jev"
    with pytest.raises(ValueError, match="local Laya"):
        run_laya(b, tmp_path, provider=wrong)
    with pytest.raises(ValueError, match="remaining_hours and source"):
        run_laya(b, tmp_path, provider=AcceptanceFixture(), cycle_config={"initial_cells": {"tumour00": {"remaining_hours": .5}}})
