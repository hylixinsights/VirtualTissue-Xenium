"""Prepare lung tissue, select a region and run local Laya in biological hours."""
import argparse
import csv
import json
import os
from pathlib import Path
import sys

from .. import __version__
from ..v2.cli import add_offline_commands
from ..v2.inputs import digest, read_json, write_json
from .inspect_bundle import inspect_bundle
from .laya_local import PRECISIONS, LocalLaya

DEFAULT_INITIAL_TYPES = {"Tumor_proliferating": 1.0}


def _provider(args):
    if args.command == "control-arm":
        from .control import ConstantAcceptance, acceptance_from_run
        if args.acceptance:
            return ConstantAcceptance(read_json(args.acceptance), source=dict(kind="declared_table", file=str(args.acceptance)))
        table, source = acceptance_from_run(args.acceptance_from)
        return ConstantAcceptance(table, source=source)
    if not args.checkpoint:
        raise ValueError("Specify --checkpoint or set LAYA_CHECKPOINT to the staged local model directory.")
    return LocalLaya(args.checkpoint, device=args.device, batch_size=args.batch_size, precision=args.precision)


def _simulate(args):
    from .kinetics import plan_run, run_laya, validate_lung_scenario
    bundle = read_json(args.prepared)
    context = bundle["context"]
    validate_lung_scenario(context)
    seeds = [args.seed] if args.command == "run" else args.seeds
    if len(set(seeds)) != len(seeds):
        raise ValueError("Each ensemble seed must be unique.")
    cycle = {"initial_cycling_cell_types": DEFAULT_INITIAL_TYPES}
    if args.cycle_config:
        overrides = read_json(args.cycle_config)
        if not isinstance(overrides, dict):
            raise ValueError("The cycle configuration must be a JSON object.")
        cycle.update(overrides)
    options = dict(horizon_hours=args.horizon_hours, decision_interval_hours=args.decision_interval_hours,
                   cycle_config=cycle, max_population=args.max_population, min_signal_headroom=args.min_signal_headroom)
    model = _provider(args)
    root = Path(args.output)
    if args.command == "run":
        return run_laya(bundle, root, provider=model, seed=args.seed, **options)
    from ..v2.ensemble import aggregate_readouts, _write_csv
    from ..v2.readouts import load_readout_spec
    plan_run(bundle, provider=model, seed=seeds[0], **options)
    root.mkdir(parents=True, exist_ok=False)
    arm = "laya" if args.command == "ensemble" else "constant_acceptance"
    # Device, precision and batch size change the sampled trajectories, so they identify the set.
    identity = {k: getattr(model, k, None) for k in (
        "name", "revision", "device", "precision", "batch_size", "package_version", "runtime", "acceptance")}
    config = dict(engine_version=__version__, bundle_fingerprint=bundle["fingerprint"], seeds=seeds, arm=arm, model_revision=model.revision,
                  model=identity, **options)
    config["fingerprint"] = digest(config)
    write_json(root / "config.json", config)
    records = []
    for seed in seeds:
        directory = root / f"seed_{seed}"
        report = run_laya(bundle, directory, provider=model, seed=seed, **options)
        if not report["completed"]:
            result = dict(completed=False, error=report["error"], failed_seed=seed)
            write_json(root / "report.json", result)
            return result
        with (directory / "readouts.csv").open(newline="", encoding="utf8") as handle:
            rows = [dict(time_hours=float(row["time_hours"]), readout=row["readout"], lineage=row["lineage"],
                         value=float(row["value"]) if row["value"] else None)
                    for row in csv.DictReader(handle)]
        records.append(dict(arm=arm, seed=seed, completed=True, readouts=rows))
    summaries = aggregate_readouts(records)["summary"]
    _write_csv(root / "summary.csv", summaries)
    result = dict(completed=True, readout_sha256=load_readout_spec()[1], excluded_arms=[], fingerprint=config["fingerprint"], seeds=seeds, horizon_hours=args.horizon_hours,
                  arm=arm, interpretation="Seed variability within one selected tissue region.")
    write_json(root / "report.json", result)
    return result


def _compare(args):
    from .control import compare_arms
    result = compare_arms(args.laya, args.control)
    if args.csv:
        with Path(args.csv).open("x", newline="", encoding="utf8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(result["rows"][0]))
            writer.writeheader()
            writer.writerows(result["rows"])
    return result


def _probe(args):
    from .control import probe_evidence
    return probe_evidence(_provider(args), args.run_directory, channel=args.channel, maximum=args.max_cases)


def _timing(run):
    run.add_argument("--horizon-hours", type=float, default=24.)
    run.add_argument("--decision-interval-hours", type=float, default=.25)
    run.add_argument("--cycle-config", help="JSON overrides for cycle duration, refractory interval and starting phases.")
    run.add_argument("--max-population", type=int, default=2000)
    run.add_argument("--min-signal-headroom", type=float, default=0.,
                     help="Refuse to start when the step guard leaves less room than this for incoming signal "
                          "(see step_guard in `vtx6 inspect`).")


def _model(run):
    run.add_argument("--checkpoint", default=os.environ.get("LAYA_CHECKPOINT"))
    run.add_argument("--device", choices=("cuda", "cpu", "mps"), default="cuda")
    run.add_argument("--batch-size", type=int, default=16)
    run.add_argument("--precision", choices=PRECISIONS, default="fp32",
                     help="fp32 uses one arithmetic on every device. native keeps the package's reduced "
                          "precision, which reproduces runs made with 6.1.0.")


def parser():
    cmd = argparse.ArgumentParser(prog="vtx6", description=__doc__)
    cmd.add_argument("--version", action="version", version=f"vtx6 {__version__}")
    sub = cmd.add_subparsers(dest="command", required=True)
    add_offline_commands(sub)
    inspect = sub.add_parser("inspect", help="Validate the bundle and summarize measured evidence.")
    inspect.add_argument("prepared")
    inspect.add_argument("--decision-interval-hours", type=float,
                         help="Interval for the step-guard summary. Defaults to the bundle's time step.")
    inspect.set_defaults(func=lambda args: inspect_bundle(read_json(args.prepared), args.decision_interval_hours))
    for name in ("run", "ensemble"):
        run = sub.add_parser(name, help="Simulate a prepared lung region with a local Laya checkpoint.")
        run.add_argument("prepared")
        run.add_argument("output")
        _model(run)
        _timing(run)
        if name == "run":
            run.add_argument("--seed", type=int, default=21)
        else:
            run.add_argument("--seeds", type=int, nargs="+", required=True)
        run.set_defaults(func=_simulate)
    control = sub.add_parser("control-arm", help="Simulate the same region with a fixed acceptance per channel and no model.")
    control.add_argument("prepared")
    control.add_argument("output")
    source = control.add_mutually_exclusive_group(required=True)
    source.add_argument("--acceptance-from", help="Laya run or ensemble directory. Uses its mean recorded acceptance per channel.")
    source.add_argument("--acceptance", help="JSON object mapping channels to acceptance probabilities.")
    _timing(control)
    control.add_argument("--seeds", type=int, nargs="+", required=True)
    control.set_defaults(func=_simulate)
    compare = sub.add_parser("compare-arms", help="Set a Laya run beside its constant-acceptance control, seed by seed.")
    compare.add_argument("laya")
    compare.add_argument("control")
    compare.add_argument("--csv", help="Also write the rows to a new CSV file.")
    compare.set_defaults(func=_compare)
    probe = sub.add_parser("probe-evidence", help="Test whether acceptance follows the z score of recorded inputs.")
    probe.add_argument("run_directory")
    _model(probe)
    probe.add_argument("--channel", default="PROLIFERATE")
    probe.add_argument("--max-cases", type=int, default=200)
    probe.set_defaults(func=_probe)
    from .training import export_cases, prepare_labels
    export = sub.add_parser("review-cases", help="Export blinded Laya inputs with blank labels for expert review.")
    export.add_argument("run_directory")
    export.add_argument("output")
    export.set_defaults(func=lambda a: export_cases(a.run_directory, a.output))
    training = sub.add_parser("training-set", help="Convert reviewed cases to local laya-train JSONL.")
    training.add_argument("reviewed")
    training.add_argument("output")
    training.set_defaults(func=lambda a: prepare_labels(a.reviewed, a.output))
    return cmd


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        result = args.func(args)
        print(json.dumps(result, indent=2, default=str, allow_nan=False))
        failed = isinstance(result, dict) and (result.get("completed") is False or result.get("passes") is False)
        return 2 if failed else 0
    except (OSError, KeyError, ValueError, RuntimeError) as exc:
        print(f"vtx6: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
