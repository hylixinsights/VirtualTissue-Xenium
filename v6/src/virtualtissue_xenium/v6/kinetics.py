"""Guarded, local Laya decisions on licensed Xenium cell-agent opportunities."""
from collections import Counter, defaultdict
from contextlib import closing
from copy import deepcopy
import json
import math
from pathlib import Path
from statistics import median

from .. import __version__
from ..v2 import simulation as kernel
from ..v2.ensemble import _write_csv
from ..v2.frame_store import FrameStore
from ..v2.guidebook import competing_risk_probabilities
from ..v2.inputs import digest, validate_prepared, write_json
from ..v2.readouts import extract_readouts
from ..v2.replay import write_replay_stream
from ..v3.ontology import lineage_rules


DEFAULT_CYCLE = {
    "duration_hours": [18., 36.],
    "refractory_hours": [2., 6.],
    "initial_cycling_fraction": 0.,
    "source": "Exploratory simulation assumptions. No cycle or refractory interval was measured in the input xenium section.",
    "by_lineage": {},
    "initial_cells": {},
    "initial_cycling_cell_types": {},
}
CYCLE_ANCHOR = {
    "url": "https://doi.org/10.1002/cyto.a.22620",
    "scope": "In-vitro A549 intermitotic time, approximately 21 h. Context only; it does not estimate these intervals or starting phases in human tissue.",
}


def _number(value, label):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{label} must be a finite number.")
    return float(value)


def _cycle_parameters(values):
    for key in ("duration_hours", "refractory_hours"):
        bounds = values[key]
        if not isinstance(bounds, (tuple, list)) or len(bounds) != 2:
            raise ValueError(f"{key} must be [minimum hours, maximum hours].")
        low, high = (_number(value, key) for value in bounds)
        if key == "duration_hours" and low <= 1.:
            raise ValueError("A complete LUAD cell cycle must take longer than one hour.")
        if low < 0 or low > high:
            raise ValueError(f"Invalid {key} range.")
    if not 0 <= _number(values["initial_cycling_fraction"], "initial_cycling_fraction") <= 1:
        raise ValueError("initial_cycling_fraction must be in [0, 1].")


def _cycle_profile(overrides, bundle):
    if overrides is None:
        overrides = {}
    if not isinstance(overrides, dict) or overrides.keys() - DEFAULT_CYCLE.keys():
        raise ValueError("Unknown cycle configuration field.")
    profile = deepcopy({**DEFAULT_CYCLE, **overrides})
    if not isinstance(profile["source"], str) or not profile["source"].strip():
        raise ValueError("A cycle parameter source or assumption statement is required.")
    _cycle_parameters(profile)
    if not isinstance(profile["by_lineage"], dict) or not isinstance(profile["initial_cells"], dict):
        raise ValueError("by_lineage and initial_cells must be objects.")
    fractions = profile["initial_cycling_cell_types"]
    if not isinstance(fractions, dict) or any(
        not isinstance(name, str) or not name or not 0 <= _number(fraction, name) <= 1
        for name, fraction in fractions.items()
    ):
        raise ValueError("initial_cycling_cell_types must map exact cell type labels to fractions in [0,1].")
    # A label that the sample never uses would silently start no cycle at all.
    known = {c["cell_type"] for c in bundle["cells"]}
    assignment = (bundle.get("annotation_provenance") or {}).get("lineage_assignment") or {}
    known.update(assignment.get("observed_cell_types", ()))
    unknown = sorted(set(fractions) - known)
    if unknown:
        raise ValueError(f"initial_cycling_cell_types names cell types absent from this input: {unknown}. "
                         f"Available cell types: {sorted(known)}. Declare the labels of this sample in the cycle "
                         "configuration, or an empty initial_cycling_cell_types for no initial cycles.")
    for lineage, values in profile["by_lineage"].items():
        if lineage not in lineage_rules() or not isinstance(values, dict) or values.keys() - {
                "duration_hours", "refractory_hours", "initial_cycling_fraction"}:
            raise ValueError(f"Invalid cycle configuration for lineage {lineage!r}.")
        _cycle_parameters({**profile, **values})
    cells = {c["cell_id"]: c for c in bundle["cells"]}
    for cid, phase in profile["initial_cells"].items():
        if cid not in cells or not isinstance(phase, dict) or set(phase) != {"remaining_hours", "source"}:
            raise ValueError(f"Invalid initial phase for cell {cid!r}; supply its remaining_hours and source.")
        remaining = _number(phase["remaining_hours"], "remaining_hours")
        settings = _settings(profile, cells[cid]["lineage"])
        if not 0 <= remaining <= settings["duration_hours"][1] or not isinstance(phase["source"], str) or not phase["source"].strip():
            raise ValueError(f"Initial phase for cell {cid!r} has an invalid time or source.")
        if bundle["guidebook"]["cells"][cid]["actions"].get("PROLIFERATE", {}).get("hazard_per_hour", 0.) <= 0.:
            raise ValueError(f"Initial cycling cell {cid!r} has no licensed proliferation channel.")
    return profile


def _settings(profile, lineage):
    return {**profile, **profile["by_lineage"].get(lineage, {})}


def _initialize_cycles(cells, bundle, profile, seed):
    for cid, cell in cells.items():
        settings = _settings(profile, cell["lineage"])
        phase = profile["initial_cells"].get(cid)
        cell.update(cycle_due_hours=None, cycle_entry_hours=None, cycle_origin=None,
                    refractory_until_hours=0., last_mitosis_hours=None)
        if phase is not None:
            cell.update(cycle_due_hours=phase["remaining_hours"], cycle_origin=phase["source"])
            continue
        action = bundle["guidebook"]["cells"][cid]["actions"].get("PROLIFERATE", {})
        fractions = profile["initial_cycling_cell_types"]
        fraction = fractions.get(cell["cell_type"], settings["initial_cycling_fraction"])
        if action.get("hazard_per_hour", 0.) > 0 and fraction:
            rng = kernel.seeded_rng(seed, "declared_initial_phase", cid)
            if rng.random() < fraction:
                duration = rng.uniform(*settings["duration_hours"])
                origin = (f"initial cell-type rule: {cell['cell_type']}; uniform residual phase assumed"
                          if cell["cell_type"] in fractions else "declared asynchronous fraction; uniform residual phase assumed")
                cell.update(cycle_due_hours=rng.uniform(0., duration), cycle_origin=origin)


CYCLE_MARKER_SIGNATURE = "cell_cycle"


def initial_cycle_support(bundle, profile, cells):
    """Audit what backs the initial cycles: label counts and cycle-marker transcripts at t0.

    The annotation label alone starts a cycle. Marker counts are reported so that the
    assumption can be read next to the measurement; they do not gate the rule.
    """
    provenance = bundle["guidebook"].get("provenance", {})
    markers = sorted(set(provenance.get("gene_sets", {}).get(CYCLE_MARKER_SIGNATURE, []))
                     & set(provenance.get("assayed_genes", [])))
    expression = {c["cell_id"]: c.get("expression", {}) for c in bundle["cells"]}
    by_type = {}
    fractions = profile["initial_cycling_cell_types"]
    active_labels = {c["cell_type"] for c in cells.values() if c["cycle_due_hours"] is not None}
    for label in sorted(fractions.keys() | active_labels):
        fraction = fractions.get(label)
        members = [cid for cid, cell in cells.items() if cell["cell_type"] == label]
        licensed = [cid for cid in members
                    if bundle["guidebook"]["cells"][cid]["actions"].get("PROLIFERATE", {}).get("hazard_per_hour", 0.) > 0]
        by_type[label] = dict(
            declared_fraction=fraction, cells=len(members), cells_with_licensed_proliferation=len(licensed),
            cycles_started=sum(cells[cid]["cycle_due_hours"] is not None for cid in members),
            cells_with_marker_transcript=(sum(any(expression[cid].get(g, 0) > 0 for g in markers) for cid in members)
                                          if markers else None))
    return dict(cycles_started_total=sum(c["cycle_due_hours"] is not None for c in cells.values()),
                marker_signature=CYCLE_MARKER_SIGNATURE, marker_genes_in_panel=markers, by_cell_type=by_type,
                semantics="Explicit cell phases take precedence. Fraction-based starts use an assumed uniform residual phase. "
                          "Marker transcript counts are an audit of that assumption and do not change it.")


def step_guard_preflight(bundle, interval):
    """Hazard burden per step before any signal, and the room left for signal-scaled activation.

    ACTIVATE hazards are multiplied by (1 + incoming abstract signal), so a bound computed at
    time zero does not hold for the whole run. ``signal_headroom`` is the incoming signal at
    which the most exposed cell reaches ``kinetics.max_step_probability`` and the run stops.
    """
    interval = _number(interval, "decision_interval_hours")
    if interval <= 0:
        raise ValueError("decision_interval_hours must be positive.")
    limit = bundle["context"]["kinetics"]["max_step_probability"]
    worst, worst_cell, room, room_cell, unit = 0., None, math.inf, None, 0.
    for cid, entry in sorted(bundle["guidebook"]["cells"].items()):
        hazards = {a: spec["hazard_per_hour"] for a, spec in entry["actions"].items() if a != "REST"}
        # EXHAUST needs a nonexhausted cell and RECOVER an exhausted one: never both in one step.
        total = sum(hazards.values()) - min(hazards.get("EXHAUST", 0.), hazards.get("RECOVER", 0.))
        activate = hazards.get("ACTIVATE", 0.)
        if total > worst:
            worst, worst_cell = total, cid
        unit = max(unit, total + activate)
        if activate > 0 and (limit / interval - total) / activate < room:
            room, room_cell = (limit / interval - total) / activate, cid
    return dict(
        max_step_probability=limit, decision_interval_hours=interval,
        worst_case_burden_without_signal=worst * interval, worst_case_cell=worst_cell,
        signal_headroom=None if room_cell is None else room, signal_headroom_cell=room_cell,
        max_interval_without_signal_hours=limit / worst if worst > 0 else None,
        max_interval_for_unit_signal_hours=limit / unit if unit > 0 else None,
        semantics="Worst case over cell states with every gated action available and no incoming signal. "
                  "Above this headroom, a stop is possible if enough channels are eligible. "
                  "max_interval_for_unit_signal_hours tolerates an incoming signal of 1.0, one secretion pulse "
                  "from a sole neighbor; larger signals remain possible.")


def _choose_opportunities(rows, cells, context, start, end, seed, step, max_population):
    offered, forced = [], []
    capacity = sum(c["status"] == "alive" for c in cells.values()) < max_population
    for row in rows:
        cid = row["cell_id"]
        cell = cells[cid]
        hazards = dict(row["effective_hazards_per_hour"])
        due = cell["cycle_due_hours"]
        # Activation and expression license entry. Their change after commitment
        # cannot restart the clock; viability and space still constrain delivery.
        room = row["observation"]["local"]["proliferation_density_factor"] > 0
        if due is not None and due <= end and room and capacity:
            forced.append(row)
            continue
        if due is not None or cell["refractory_until_hours"] > start:
            hazards.pop("PROLIFERATE", None)
        # First arrival among the eligible channel-specific Poisson clocks.
        # Thinning the nominated channel cannot turn its opportunity into another action.
        prior, _ = competing_risk_probabilities(hazards, end-start, context["kinetics"]["max_step_probability"], where=cid)
        channel = kernel.draw(prior, kernel.seeded_rng(seed, "channel_opportunity", step, cid))
        if channel == "REST":
            continue
        question = dict(row, channel=channel, channel_hazard_per_hour=hazards[channel], opportunity_prior=prior,
                        actions={k: row["actions"][k] for k in ("REST", channel)},
                        prior={"REST": 1. - prior[channel], channel: prior[channel]})
        if channel == "PROLIFERATE":
            question["actions"]["PROLIFERATE"] = "Enter a timed cell cycle; division can complete only after the licensed duration."
        question["observation"] = dict(row["observation"], cycle_due_hours=due,
                                       refractory_until_hours=cell["refractory_until_hours"])
        offered.append(question)
    return offered, forced


def _answers(provider, offered, context):
    if not offered:
        return {}
    answers = provider.choose(offered, context)
    if not isinstance(answers, dict) or set(answers) != {r["cell_id"] for r in offered}:
        raise ValueError("Laya must return one answer per licensed opportunity.")
    for row in offered:
        answer = answers[row["cell_id"]]
        weights = answer.get("probabilities") if isinstance(answer, dict) else None
        if (not isinstance(weights, dict) or set(weights) != set(row["actions"]) or
            any(type(p) not in (int, float) or not math.isfinite(p) or not 0 <= p <= 1 for p in weights.values())
            or not math.isclose(sum(weights.values()), 1., abs_tol=1e-7)):
            raise ValueError(f"Laya may only accept or defer the licensed {row['channel']} opportunity.")
        json.dumps(answer, allow_nan=False)
    return answers


def _plan(offered, forced, answers, seed, step, cells, acceptance_origin="laya_channel_acceptance"):
    proposals, entries, logs = [], [], []
    for row in [*offered, *forced]:
        cid = row["cell_id"]
        answer = answers.get(cid)
        if answer is None:
            action = "PROLIFERATE"
            origin = "scheduled_mitosis"
        else:
            action = kernel.draw(answer["probabilities"], kernel.seeded_rng(seed, "accept_channel", step, cid))
            origin = acceptance_origin
        observation = row["observation"]
        ref = kernel.evidence_reference(cells[cid]["guidebook_id"], observation["t0_evidence"])
        logs.append(dict(step=step, time_hours=observation["time_hours"], cell_id=cid,
                         channel=row.get("channel", "PROLIFERATE"), action=action, provenance=origin,
                         semantics=("complete_mitosis" if answer is None else
                                    "enter_cell_cycle" if action == "PROLIFERATE" else "instantaneous_decision"),
                         channel_hazard_per_hour=row.get("channel_hazard_per_hour"),
                         opportunity_probabilities=row.get("opportunity_prior"),
                         laya=answer, observation=kernel.logged_observation(observation, ref), excluded=row["excluded"]))
        if action == "PROLIFERATE" and answer is not None:
            entries.append(cid)
        elif action != "REST":
            proposals.append(dict(cell_id=cid, action=action, targets=row["targets"], corpses=row["corpses"],
                                  target_rule=row["target_rule"]))
    return proposals, entries, logs


def _update_cycles(cells, events, entries, now, profile, seed, step, entry_origin="laya_accepted_entry"):
    for event in events:
        if event["kind"] in {"kill", "apoptosis"}:
            cid = event["target"] if event["kind"] == "kill" else event["cell_id"]
            cell = cells[cid]
            if cell["cycle_due_hours"] is not None:
                event["cancelled_mitosis_due_hours"] = cell["cycle_due_hours"]
                cell.update(cycle_due_hours=None, cycle_entry_hours=None, cycle_origin=None)
        if event["kind"] != "division":
            continue
        parent = cells[event["cell_id"]]
        cells[event["daughter"]]["parent_id"] = event["cell_id"]
        last = parent["last_mitosis_hours"]
        event.update(scheduled_hours=parent["cycle_due_hours"], time_hours=now,
                     cycle_entry_hours=parent["cycle_entry_hours"], cycle_origin=parent["cycle_origin"],
                     intermitotic_interval_hours=None if last is None else now-last)
        for cid in (event["cell_id"], event["daughter"]):
            cell = cells[cid]
            bounds = _settings(profile, cell["lineage"])["refractory_hours"]
            length = kernel.seeded_rng(seed, "refractory", step, cid).uniform(*bounds)
            cell.update(last_mitosis_hours=now, refractory_until_hours=now+length,
                        cycle_due_hours=None, cycle_entry_hours=None, cycle_origin=None)
    for cid in entries:
        cell = cells[cid]
        if cell["status"] != "alive":
            continue
        bounds = _settings(profile, cell["lineage"])["duration_hours"]
        duration = kernel.seeded_rng(seed, "cycle_duration", step, cid).uniform(*bounds)
        # Absolute timestamps can round a duration just over one hour back to one hour.
        due = max(now + duration, math.nextafter(now + 1., math.inf))
        cell.update(cycle_entry_hours=now, cycle_due_hours=due, cycle_origin=entry_origin)
        events.append(dict(kind="cycle_entry", cell_id=cid, time_hours=now, scheduled_hours=due))


def validate_lung_scenario(context):
    if context.get("tissue_profile") != "lung_adenocarcinoma" or context.get("perturbations"):
        raise ValueError("Use the lung_adenocarcinoma tissue profile and a scenario without interventions.")


# Acceptance providers and the arm each one records. The control arm accepts a nominated
# channel with a fixed probability and reads no evidence.
ACCEPTANCE_ARMS = {"laya_local": "laya", "constant_acceptance": "constant-acceptance control"}


def plan_run(bundle, *, provider, horizon_hours=24., decision_interval_hours=.25,
             seed=21, max_population=2000, cycle_config=None, min_signal_headroom=0.):
    """Validate a run and return its configuration. Writes nothing, so a refusal leaves no output."""
    validate_prepared(bundle)
    context = bundle["context"]
    validate_lung_scenario(context)
    if (bundle["schema_version"] != "3.0" or context.get("interaction_mode") != "spatial"
        or context["kinetics"]["mode"] != "hazard_per_hour" or bundle["measurement"]["unit"] != "segmented_cell"
        or bundle["measurement"]["platform"] != "xenium"
        or kernel.lattice.enabled(context) or not kernel.dynamics.enabled(context)):
        raise ValueError("V6 requires a spatial cell-level Xenium bundle with hourly hazards.")
    arm = ACCEPTANCE_ARMS.get(getattr(provider, "name", None))
    if arm is None or not callable(getattr(provider, "choose", None)):
        raise ValueError("V6 requires a local Laya decision provider or the declared constant-acceptance control.")
    horizon = _number(horizon_hours, "horizon_hours")
    interval = _number(decision_interval_hours, "decision_interval_hours")
    if not 0 < horizon <= context["dynamics"]["max_horizon_hours"] or interval <= 0:
        raise ValueError("Choose a positive interval and a horizon within the declared dynamics.max_horizon_hours.")
    if interval < horizon / 10000:
        raise ValueError("Choose an interval that yields at most 10000 steps.")
    steps = max(1, math.ceil(round(horizon / interval, 12)))
    if not 1 <= steps <= 10000 or type(seed) is not int or type(max_population) is not int or max_population < len(bundle["cells"]):
        raise ValueError("Use 1–10000 steps, an integer seed and a population cap covering the initial ROI.")
    profile = _cycle_profile(cycle_config, bundle)
    # Fail before any output is written, not hours into a run.
    guard = step_guard_preflight(bundle, min(interval, horizon))
    headroom = guard["signal_headroom"]
    required = _number(min_signal_headroom, "min_signal_headroom")
    if guard["worst_case_burden_without_signal"] > guard["max_step_probability"]:
        raise ValueError(
            f"decision_interval_hours={interval} exceeds kinetics.max_step_probability for cell "
            f"{guard['worst_case_cell']!r} before any signal; use at most "
            f"{math.floor(guard['max_interval_without_signal_hours'] * 1000) / 1000:.3f} h.")
    if required < 0:
        raise ValueError("min_signal_headroom must not be negative.")
    if headroom is not None and headroom < required:
        raise ValueError(
            f"Signal headroom {headroom:.3f} at cell {guard['signal_headroom_cell']!r} is below the required "
            f"{required}; shorten decision_interval_hours or lower min_signal_headroom.")
    config = dict(kernel="v6_hourly_opportunities_delayed_mitosis", schema_version="3.0", engine_version=__version__,
                  bundle_fingerprint=bundle["fingerprint"], seed=seed, horizon_hours=horizon,
                  decision_interval_hours=interval, time_step_hours=interval, steps=steps, max_population=max_population, mode=arm,
                  kinetics=context["kinetics"], dynamics=context["dynamics"], ontology_version=context["ontology_version"],
                  measurement=bundle["measurement"], interaction_mode=context["interaction_mode"],
                  cycle_config=profile, cycle_contextual_reference=CYCLE_ANCHOR, step_guard=guard,
                  model={k: getattr(provider, k, None) for k in (
                      "name", "model", "revision", "device", "precision", "package_version", "prompt_version",
                      "batch_size", "runtime", "acceptance", "acceptance_source")},
                  probability_semantics="Hourly hazards nominate a single eligible channel or rest. Laya may accept that channel or defer. An accepted proliferation opportunity starts the cycle. Mitosis is committed at the first eligible step end after it is due.",
                  biological_validation="exploratory; event rates, durations and initial phases are not fitted to this ROI")
    return config


def run_laya(bundle, output_dir, *, provider, **settings):
    """Run a local cell-agent simulation and export committed frames, replay and readouts."""
    config = plan_run(bundle, provider=provider, **settings)
    directory = Path(output_dir)
    directory.mkdir(parents=True, exist_ok=True)
    lock = directory / ".running.lock"
    try:
        lock.touch(exist_ok=False)
    except FileExistsError:
        raise ValueError("Another run is using this output directory.") from None
    try:
        if any(p != lock for p in directory.iterdir()):
            raise ValueError("Use a new empty output directory to preserve existing results.")
        return _run_steps(bundle, directory, provider, config)
    finally:
        lock.unlink()


def _run_steps(bundle, directory, provider, config):
    seed, steps = config["seed"], config["steps"]
    profile, cap = config["cycle_config"], config["max_population"]
    cells = kernel.initialize(bundle, seed=seed)
    _initialize_cycles(cells, bundle, profile, seed)
    initial_cycles = initial_cycle_support(bundle, profile, cells)
    # The control arm must not sign its acceptances or its cycle entries as Laya's.
    source = "laya" if config["mode"] == "laya" else "constant"
    acceptance_origin, entry_origin = f"{source}_channel_acceptance", f"{source}_accepted_entry"
    write_json(directory / "config.json", config)
    write_json(directory / "guidebook.json", bundle["guidebook"])
    completed, error = 0, None
    counts, opportunities, accepted = Counter(), Counter(), Counter()
    lineage_events = defaultdict(Counter)
    intervals = defaultdict(list)
    n_queried, living_steps = 0, 0
    before_calls = getattr(provider, "inference_calls", 0)
    with closing(FrameStore(directory)) as frames, (directory/"decisions.jsonl").open("w", encoding="utf8") as log:
        frames.append(dict(step=0, time_hours=0., cells=cells, events=[]))
        for step in range(steps):
            start = step * config["decision_interval_hours"]
            end = config["horizon_hours"] if step+1 == steps else (step+1)*config["decision_interval_hours"]
            context = dict(bundle["context"], time_step_hours=end-start)
            try:
                rows, _ = kernel.decision_rows(cells, bundle["guidebook"], context, seed=seed, step=step, start_hours=start)
                offered, forced = _choose_opportunities(rows, cells, context, start, end, seed, step, cap)
                answers = _answers(provider, offered, context)
            except (ValueError, RuntimeError, OSError) as exc:
                error = str(exc)
                break
            proposals, entries, logs = _plan(offered, forced, answers, seed, step, cells, acceptance_origin)
            cells, events = kernel.commit(cells, proposals, max_population=cap, seed=seed, step=step, context=context, start_hours=start)
            for p in proposals:
                if p["action"] == "SECRETE" and cells[p["cell_id"]]["status"] == "alive":
                    events.append(dict(kind="secrete", cell_id=p["cell_id"], time_hours=end))
            _update_cycles(cells, events, entries, end, profile, seed, step, entry_origin)
            frames.append(dict(step=step+1, time_hours=end, cells=cells, events=events))
            completed = step+1
            for decision in logs:
                log.write(json.dumps(decision, allow_nan=False) + "\n")
            log.flush()
            n_queried += len(offered)
            living_steps += len(rows)
            opportunities.update(r["channel"] for r in offered)
            accepted.update(d["channel"] for d in logs if d["laya"] is not None and d["action"] != "REST")
            counts.update(e["kind"] for e in events)
            for e in events:
                if e["kind"] in {"division", "apoptosis", "kill", "cycle_entry"}:
                    victim_or_cell = e["target"] if e["kind"] == "kill" else e["cell_id"]
                    lineage_events[cells[victim_or_cell]["lineage"]][e["kind"]] += 1
                if e["kind"] == "division" and e["intermitotic_interval_hours"] is not None:
                    intervals[cells[e["cell_id"]]["lineage"]].append(e["intermitotic_interval_hours"])
    interval_summary = {}
    for lineage in sorted({cell["lineage"] for cell in cells.values()}):
        values = intervals[lineage]
        interval_summary[lineage] = dict(n=len(values), min=min(values) if values else None,
                                         median=median(values) if values else None, max=max(values) if values else None)
    report = dict(schema_version="3.0", kernel="cell_agent", mode=config["mode"], model=config["model"],
                  seed=seed, completed=completed == steps, completed_steps=completed, requested_steps=steps,
                  stop_reason="completed" if error is None else "stopped_before_round_commit", error=error,
                  living=sum(c["status"]=="alive" for c in cells.values()), dead=sum(c["status"]=="dead" for c in cells.values()),
                  removed=sum(c["status"]=="removed" for c in cells.values()), allocated=len(cells),
                  events=dict(counts), by_lineage=dict(lineage_events), opportunities_by_channel=dict(opportunities),
                  laya_accepted_by_channel=dict(accepted),
                  preflight={"interaction_mode": bundle["context"]["interaction_mode"], "step_guard": config["step_guard"]},
                  initial_cycles=initial_cycles,
                  observed_intermitotic_hours_by_lineage=interval_summary,
                  config_hash=digest(config), bundle_fingerprint=bundle["fingerprint"],
                  horizon_hours=config["horizon_hours"], decision_interval_hours=config["decision_interval_hours"],
                  usage=dict(http_attempts=0, living_cell_steps=living_steps, provider_cell_decisions=n_queried,
                             laya_cell_decisions=n_queried if config["mode"] == "laya" else 0,
                             local_inference_calls=getattr(provider, "inference_calls", before_calls)-before_calls),
                  biological_validation=config["biological_validation"],
                  mitotic_intervals="frames.jsonl division events record intermitotic_interval_hours. Null indicates the first observed division without a previous observed mitosis.",
                  decision_log=dict(format=kernel.DECISION_LOG_FORMAT, t0_evidence_file="guidebook.json",
                                    coverage="licensed Laya opportunities and scheduled mitoses; kernel REST steps do not invoke Laya"))
    write_json(directory / "report.json", report)
    readouts = extract_readouts(directory, context=bundle["context"])
    _write_csv(directory / "readouts.csv", [r for r in readouts if r["readout"] != "jev_prior_js_bits"])
    write_replay_stream(directory / "replay.html", directory / "frames.jsonl", report)
    return report
