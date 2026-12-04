"""6.1.1 corrections: declared initial cycles, step guard, low-count cells, control arm, evidence probe."""
from copy import deepcopy
from functools import partial
import json
import math

import pytest

from virtualtissue_xenium.v2.frame_store import iter_frames
from virtualtissue_xenium.v2.guidebook import KineticsStepError, competing_risk_probabilities
from virtualtissue_xenium.v2.inputs import prepare, write_json
from virtualtissue_xenium.v2.simulation import read_decisions
from virtualtissue_xenium.v6.cli import main, parser
from virtualtissue_xenium.v6.control import (ConstantAcceptance, acceptance_from_run, compare_arms,
                                             probe_evidence)
from virtualtissue_xenium.v6.inspect_bundle import inspect_bundle
from virtualtissue_xenium.v6.kinetics import _cycle_profile, plan_run, run_laya, step_guard_preflight
from virtualtissue_xenium.v6.laya_local import decision_input
from test_v6_kinetics import AcceptanceFixture
from v5_helpers import PANEL, bundle as make_bundle, cells, context, manifest, policy, rule

bundle = partial(make_bundle, tissue_profile="lung_adenocarcinoma")
TUMOUR = {"initial_cycling_cell_types": {"tumour": 1.0}}


class RecordingFixture(AcceptanceFixture):
    """Accepts every opportunity and records the model input, as the local provider does."""

    def choose(self, rows, context):
        answers = super().choose(rows, context)
        for row in rows:
            state, question = decision_input(row, context)
            answers[row["cell_id"]]["model_input"] = {"state": state, "questions": question}
        return answers


# --- initial cycles -------------------------------------------------------------------------

def test_initial_cycle_label_absent_from_the_input_is_refused_before_any_output(tmp_path):
    with pytest.raises(ValueError, match="absent from this input.*Tumor_proliferating.*tcell.*tumour"):
        run_laya(bundle(n=2), tmp_path/"run", provider=AcceptanceFixture(),
                 cycle_config={"initial_cycling_cell_types": {"Tumor_proliferating": 1.0}})
    assert not (tmp_path/"run").exists()
    # No initial cycle remains a valid declaration.
    report = run_laya(bundle(n=2), tmp_path/"none", provider=AcceptanceFixture(), horizon_hours=.5,
                      cycle_config={"initial_cycling_cell_types": {}})
    assert report["completed"] and report["initial_cycles"]["cycles_started_total"] == 0


def test_label_of_the_sample_map_may_be_absent_from_one_region():
    b = deepcopy(bundle(n=2))
    b["annotation_provenance"]["lineage_assignment"] = {
        "mapping": {"tumour": "malignant", "tumour_cycling": "malignant", "Tumor_proliferating": "malignant"},
        "observed_cell_types": ["tumour", "tumour_cycling"],
    }
    profile = _cycle_profile({"initial_cycling_cell_types": {"tumour_cycling": 1.0}}, b)
    assert profile["initial_cycling_cell_types"] == {"tumour_cycling": 1.0}
    with pytest.raises(ValueError, match="absent from this input"):
        _cycle_profile({"initial_cycling_cell_types": {"Tumor_proliferating": 1.0}}, b)


def test_report_sets_marker_transcripts_beside_the_cycles_started_by_label(tmp_path):
    population = cells(4)
    for cell in population:
        if cell["cell_id"] in ("tumour00", "tumour01"):  # labelled cycling, no cycle transcript
            cell["expression"] = {g: v for g, v in cell["expression"].items()
                                  if g not in ("MKI67", "TOP2A", "PCNA", "MCM2", "MCM5", "CDK1")}
    rules = policy(rule("PROLIFERATE", "S_CYCLE"), rule("ACTIVATE", "S_ACT", lineages=["T_CD8"]))
    b = prepare(population, context(evidence_policy=rules, tissue_profile="lung_adenocarcinoma"),
                assayed_genes=PANEL, measured_evidence=deepcopy(manifest()))
    report = run_laya(b, tmp_path/"run", provider=AcceptanceFixture(), horizon_hours=.5, cycle_config=TUMOUR)
    support = report["initial_cycles"]
    assert support["cycles_started_total"] == 4 and "MKI67" in support["marker_genes_in_panel"]
    assert support["by_cell_type"] == {"tumour": dict(
        declared_fraction=1.0, cells=4, cells_with_licensed_proliferation=4, cycles_started=4,
        cells_with_marker_transcript=2)}
    assert json.loads((tmp_path/"run"/"report.json").read_text())["initial_cycles"] == support


# --- step guard -----------------------------------------------------------------------------

def test_step_guard_reports_the_burden_and_the_room_left_for_signal():
    b = bundle(n=9)
    hazards = {a: s["hazard_per_hour"] for a, s in b["guidebook"]["cells"]["tcell00"]["actions"].items() if a != "REST"}
    total = sum(hazards.values()) - min(hazards["EXHAUST"], hazards["RECOVER"])  # never both in one state
    guard = step_guard_preflight(b, .5)
    assert guard["worst_case_cell"] == guard["signal_headroom_cell"] == "tcell00"
    assert guard["worst_case_burden_without_signal"] == pytest.approx(total * .5)
    assert guard["max_interval_without_signal_hours"] == pytest.approx(.25 / total)
    assert guard["signal_headroom"] == pytest.approx((.25 / .5 - total) / hazards["ACTIVATE"])
    assert guard["max_interval_for_unit_signal_hours"] == pytest.approx(.25 / (total + hazards["ACTIVATE"]))
    # The incoming signal named as headroom is the one at which the kernel guard trips.
    at_headroom = total + guard["signal_headroom"] * hazards["ACTIVATE"]
    competing_risk_probabilities({"all": at_headroom * (1 - 1e-9)}, .5, .25, where="below")
    with pytest.raises(KineticsStepError):
        competing_risk_probabilities({"all": at_headroom * (1 + 1e-9)}, .5, .25, where="above")
    assert inspect_bundle(b)["step_guard"] == guard
    assert inspect_bundle(b, .25)["step_guard"]["decision_interval_hours"] == .25


def test_interval_that_no_state_can_run_is_refused_before_any_output(tmp_path):
    b = bundle(n=9)
    limit = step_guard_preflight(b, .5)["max_interval_without_signal_hours"]
    safe = math.floor(limit * 1000) / 1000
    with pytest.raises(ValueError, match=f"before any signal; use at most {safe:.3f} h"):
        run_laya(b, tmp_path/"run", provider=AcceptanceFixture(), horizon_hours=4, decision_interval_hours=safe + .002)
    assert not (tmp_path/"run").exists()
    config = plan_run(b, provider=AcceptanceFixture(), horizon_hours=4, decision_interval_hours=safe)
    assert config["step_guard"]["worst_case_burden_without_signal"] <= .25


def test_required_signal_headroom_is_enforced_and_recorded(tmp_path):
    b = bundle(n=9)
    headroom = step_guard_preflight(b, .5)["signal_headroom"]
    with pytest.raises(ValueError, match="Signal headroom .* is below the required"):
        run_laya(b, tmp_path/"run", provider=AcceptanceFixture(), decision_interval_hours=.5,
                 min_signal_headroom=headroom + .01)
    with pytest.raises(ValueError, match="must not be negative"):
        run_laya(b, tmp_path/"run", provider=AcceptanceFixture(), decision_interval_hours=.5, min_signal_headroom=-1)
    assert not (tmp_path/"run").exists()
    report = run_laya(b, tmp_path/"run", provider=AcceptanceFixture(), horizon_hours=1, decision_interval_hours=.5,
                      min_signal_headroom=headroom - .01)
    assert report["completed"] and report["preflight"]["step_guard"]["signal_headroom"] == headroom
    assert json.loads((tmp_path/"run"/"config.json").read_text())["step_guard"] == report["preflight"]["step_guard"]


def test_step_error_suggests_an_interval_that_runs_in_that_state():
    hazards = {"A": .2999}
    with pytest.raises(KineticsStepError, match=r"needs time_step_hours <= 0\.833\. Signal-scaled activation"):
        competing_risk_probabilities(hazards, 1., .25, where="cell")
    competing_risk_probabilities(hazards, .833, .25, where="cell")      # the suggestion runs
    with pytest.raises(KineticsStepError):
        competing_risk_probabilities(hazards, .834, .25, where="cell")  # the rounded-up value did not


# --- cells below the transcript threshold ---------------------------------------------------

def low_count_bundle(**scoring):
    # Totals are 75 - i transcripts, so index 5 of each label falls below 71.
    settings = dict(method="depth_conditioned_auc", depth_bins=1, min_reference_cells=5, min_transcripts=71,
                    auc_top_fraction=1.0, **scoring)
    return bundle(n=6, scoring=settings)


def test_low_count_cells_follow_the_declared_policy_in_a_run(tmp_path):
    frozen, baseline = low_count_bundle(), low_count_bundle(qc_fail_policy="lineage_baseline")
    low = {"tumour05", "tcell05"}
    assert inspect_bundle(frozen)["cells_below_min_transcripts"] == dict(
        cells=2, by_lineage={"malignant": 1, "T_CD8": 1}, policy="rest_only")
    assert inspect_bundle(baseline)["cells_below_min_transcripts"]["policy"] == "lineage_baseline"
    statuses = inspect_bundle(baseline)["action_evidence"]["by_action"]["PROLIFERATE"]["status_counts"]
    assert statuses["qc_fail_below_min_transcripts"] == 2

    for cid in low:
        assert set(frozen["guidebook"]["cells"][cid]["actions"]) == {"REST"}
        entry = baseline["guidebook"]["cells"][cid]
        assert entry["qc"] == "below_min_transcripts"
        table = baseline["guidebook"]["provenance"]["default_hazards_per_hour"][entry["lineage"]]
        events = {a: s for a, s in entry["actions"].items() if a != "REST"}
        assert events and all(s["hazard_per_hour"] == s["prior_hazard_per_hour"] == table[a] for a, s in events.items())
        assert [a["source"] for a in entry["weight_adjustments"]] == ["qc_gate"]
    # The policy changes only the cells it names.
    for cid in set(frozen["guidebook"]["cells"]) - low:
        assert frozen["guidebook"]["cells"][cid] == baseline["guidebook"]["cells"][cid]
    seen = {}
    for name, b in (("frozen", frozen), ("baseline", baseline)):
        run_laya(b, tmp_path/name, provider=AcceptanceFixture(), horizon_hours=24, decision_interval_hours=.5,
                 cycle_config={"initial_cycling_cell_types": {}})
        seen[name] = {d["cell_id"] for d in read_decisions(tmp_path/name)} & low
    assert seen == {"frozen": set(), "baseline": low}


# --- constant-acceptance control ------------------------------------------------------------

def test_control_arm_shares_the_draws_and_differs_only_in_acceptance(tmp_path):
    b = bundle(n=6)
    settings = dict(seed=5, horizon_hours=24, decision_interval_hours=.5, cycle_config=TUMOUR)
    laya = run_laya(b, tmp_path/"laya", provider=AcceptanceFixture(), **settings)
    table, source = acceptance_from_run(tmp_path/"laya")
    assert source["decisions"] == laya["opportunities_by_channel"]
    assert set(table) == set(laya["opportunities_by_channel"]) | {"unobserved_channels"} and set(table.values()) == {1.0}
    same = run_laya(b, tmp_path/"same", provider=ConstantAcceptance(table, source=source), **settings)
    assert same["mode"] == "constant-acceptance control" and same["model"]["acceptance"] == table
    assert same["model"]["acceptance_source"]["kind"] == "mean_recorded_acceptance"
    assert same["usage"]["local_inference_calls"] == 0
    assert same["usage"]["laya_cell_decisions"] == 0
    assert same["usage"]["provider_cell_decisions"] > 0
    with pytest.raises(ValueError, match="completed Laya runs"):
        acceptance_from_run(tmp_path/"same")

    # Equal acceptance probabilities give the same trajectory, event for event.
    relabelled = (tmp_path/"same"/"frames.jsonl").read_text().replace("constant_accepted_entry", "laya_accepted_entry")
    assert relabelled == (tmp_path/"laya"/"frames.jsonl").read_text()
    assert {d["provenance"] for d in read_decisions(tmp_path/"same")} <= {"constant_channel_acceptance", "scheduled_mitosis"}
    assert "laya_accepted_entry" not in (tmp_path/"same"/"frames.jsonl").read_text()
    comparison = compare_arms(tmp_path/"laya", tmp_path/"same")
    assert comparison["seeds"] == [5] and comparison["control_acceptance"] == table
    assert {r["readout"] for r in comparison["rows"]} >= {"divisions", "proliferation_offered", "proliferation_accepted"}
    assert all(r["difference"] == 0 for r in comparison["rows"])
    changed_cycle = dict(TUMOUR, duration_hours=[40., 80.])
    run_laya(b, tmp_path/"different_cycle", provider=ConstantAcceptance(table, source=source),
             **dict(settings, cycle_config=changed_cycle))
    with pytest.raises(ValueError, match="settings differ"):
        compare_arms(tmp_path/"laya", tmp_path/"different_cycle")


    half = run_laya(b, tmp_path/"half", provider=ConstantAcceptance({"unobserved_channels": .5}, source={"kind": "declared_table"}),
                    **settings)
    asked = [d for d in read_decisions(tmp_path/"half") if d["laya"] is not None]
    deferred = [d for d in asked if d["action"] == "REST"]
    assert 0 < len(deferred) < len(asked)
    assert all(d["laya"]["probabilities"] == {"REST": .5, d["channel"]: .5} for d in asked)
    assert sum(half["laya_accepted_by_channel"].values()) == len(asked) - len(deferred)
    with pytest.raises(ValueError, match="Laya run first"):
        compare_arms(tmp_path/"same", tmp_path/"laya")
    other = run_laya(b, tmp_path/"other", provider=ConstantAcceptance(table, source=source), **dict(settings, horizon_hours=12))
    assert other["completed"]
    with pytest.raises(ValueError, match="differ in region, horizon or decision interval"):
        compare_arms(tmp_path/"laya", tmp_path/"other")


def test_control_acceptance_must_be_declared_probabilities():
    for bad in ({}, {"PROLIFERATE": 1.2}, {"DIVIDE": .5}, {"PROLIFERATE": True}, [.5]):
        with pytest.raises(ValueError):
            ConstantAcceptance(bad, source={})
    partial_table = ConstantAcceptance({"PROLIFERATE": .5}, source={})
    with pytest.raises(ValueError, match="declares no acceptance for MOVE"):
        partial_table.choose([dict(cell_id="a", channel="MOVE")], {})


# --- evidence probe -------------------------------------------------------------------------

class Probe:
    revision, device, precision = "fixture", "cpu", "fp32"

    def __init__(self, slope):
        self.slope = slope

    def accept_probabilities(self, states, question, channel):
        assert channel in question["behavior"]["criteria"]
        return [1 / (1 + math.exp(-self.slope * next(iter(s["baseline_RNA"].values()))["z"])) for s in states]


def test_evidence_probe_separates_a_responsive_model_from_a_blind_one(tmp_path):
    run_laya(bundle(n=6), tmp_path/"run", provider=RecordingFixture(), seed=5, horizon_hours=24,
             decision_interval_hours=.5, cycle_config=TUMOUR)
    responsive = probe_evidence(Probe(1.), tmp_path/"run", channel="ACTIVATE")
    assert responsive["passes"] and responsive["monotonic_mean"] and responsive["fraction_of_cases_increasing"] == 1
    assert responsive["cases"] > 1 and responsive["z_values"] == [-3., -1., 0., 1., 3.]
    blind = probe_evidence(Probe(0.), tmp_path/"run", channel="ACTIVATE")
    assert not blind["passes"] and blind["mean_change_lowest_to_highest"] == 0
    assert set(blind["mean_acceptance"]) == {.5}
    inverted = probe_evidence(Probe(-1.), tmp_path/"run", channel="ACTIVATE")
    assert not inverted["passes"] and not inverted["monotonic_mean"]
    with pytest.raises(ValueError, match="No recorded MOVE input carries a z score"):
        probe_evidence(Probe(1.), tmp_path/"run", channel="MOVE")


# --- command line ---------------------------------------------------------------------------

def test_command_line_runs_the_control_and_refuses_before_creating_a_directory(tmp_path, capsys):
    args = parser().parse_args(["run", "prepared.json", "out", "--checkpoint", "ckpt"])
    assert args.precision == "fp32" and args.min_signal_headroom == 0
    assert parser().parse_args(["probe-evidence", "run", "--checkpoint", "c", "--precision", "native"]).precision == "native"
    prepared, table, cycle = tmp_path/"prepared.json", tmp_path/"acceptance.json", tmp_path/"cycle.json"
    write_json(prepared, bundle(n=4))
    write_json(table, {"unobserved_channels": 1.0})
    write_json(cycle, TUMOUR)
    common = ["--acceptance", str(table), "--seeds", "1", "2", "--horizon-hours", "2", "--decision-interval-hours", ".5"]
    # The default cycle rule names a label of the lung example that this input does not have.
    assert main(["control-arm", str(prepared), str(tmp_path/"refused"), *common]) == 1
    assert "absent from this input" in capsys.readouterr().err and not (tmp_path/"refused").exists()
    assert main(["control-arm", str(prepared), str(tmp_path/"refused"), *common, "--cycle-config", str(cycle),
                 "--min-signal-headroom", "50"]) == 1
    assert "Signal headroom" in capsys.readouterr().err and not (tmp_path/"refused").exists()
    assert main(["control-arm", str(prepared), str(tmp_path/"control"), *common, "--cycle-config", str(cycle)]) == 0
    capsys.readouterr()
    config = json.loads((tmp_path/"control"/"config.json").read_text())
    assert config["arm"] == "constant_acceptance" and config["model"]["acceptance"] == {"unobserved_channels": 1.0}
    assert config["model"]["name"] == "constant_acceptance" and "precision" in config["model"]
    for seed in (1, 2):
        run_laya(bundle(n=4), tmp_path/"laya"/f"seed_{seed}", provider=AcceptanceFixture(), seed=seed, horizon_hours=2,
                 decision_interval_hours=.5, cycle_config=TUMOUR)
    assert main(["compare-arms", str(tmp_path/"laya"), str(tmp_path/"control"), "--csv", str(tmp_path/"arms.csv")]) == 0
    printed = json.loads(capsys.readouterr().out)
    assert printed["seeds"] == [1, 2] and all(r["difference"] == 0 for r in printed["rows"])
    lines = (tmp_path/"arms.csv").read_text().splitlines()
    assert lines[0] == "seed,readout,laya,control,difference" and len(lines) == 1 + len(printed["rows"])
    # The control can also take its table from the recorded acceptance of the Laya runs.
    assert main(["control-arm", str(prepared), str(tmp_path/"derived"), "--acceptance-from", str(tmp_path/"laya"),
                 *common[2:], "--cycle-config", str(cycle)]) == 0
    capsys.readouterr()
    derived = json.loads((tmp_path/"derived"/"seed_1"/"config.json").read_text())["model"]
    assert derived["acceptance_source"]["kind"] == "mean_recorded_acceptance" and set(derived["acceptance"].values()) == {1.0}
    initial = next(iter_frames(tmp_path/"control"/"seed_1"/"frames.jsonl"))
    assert all(c["cycle_due_hours"] is not None for c in initial["cells"].values() if c["cell_type"] == "tumour")


def test_probe_skips_unquantified_evidence(tmp_path):
    from virtualtissue_xenium.v6.control import evidence_cases

    def logged(z):
        state = {"baseline_RNA": {"cycle": {"z": z}}}
        return {"channel": "PROLIFERATE", "laya": {"model_input": {"state": state, "questions": {}}}}
    with (tmp_path / "decisions.jsonl").open("w") as handle:
        for z in (None, 0.):
            print(json.dumps(logged(z)), file=handle)
    assert evidence_cases(tmp_path, "PROLIFERATE", 10) == [logged(0.)["laya"]["model_input"]]


@pytest.mark.parametrize("interval", [0., -1., float("nan"), float("inf")])
def test_inspect_rejects_invalid_interval(interval):
    with pytest.raises(ValueError, match="decision_interval_hours"):
        inspect_bundle(bundle(n=2), interval)
