"""Summarize complete V6 ensembles from committed frames, decisions and baseline evidence.

Example:
    python analysis/cell_cycle_trajectories.py --ensemble RUN_DIRECTORY \
        --prepared ROI_DIRECTORY/prepared.json --output FIGURES_DIRECTORY
"""
import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

CYCLE = {"cycle_entry": "Cycle entries", "division": "Completed divisions",
         "apoptosis": "Apoptoses", "living": "Living cells"}
PROCESSES = {"activate": "Activation", "secrete": "Secretion", "move": "Movement",
             "clear_corpse": "Dead cell clearance", "exhaust": "Exhaustion",
             "kill": "Cytotoxic killing"}
DECISIONS = {"opportunities": "Opportunities offered", "accepted": "Acceptances drawn",
             "deferred": "Deferrals drawn", "cycle_entry": "Cycle entries executed"}
ORIGINS = {"divisions_initial": "Mitoses from initial cycles", "divisions_new": "Mitoses from cycles started later",
           "active_initial": "Initial cycles still open", "active_new": "Later cycles still open"}
COLORS = ("#185677", "#B64F2E", "#397349", "#7E5187", "#A87A24", "#38529B")
STYLES = ("-", "--", ":")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": "#B5C4C9",
                     "axes.labelcolor": "#364B55", "text.color": "#1A3540", "ytick.color": "#425A64",
                     "xtick.color": "#425A64", "axes.spines.right": False, "axes.spines.top": False,
                     "axes.titleweight": "bold", "axes.titlelocation": "left", "savefig.facecolor": "white"})


def frame_decisions(path, interval, steps):
    decisions = Counter()
    with path.open() as f:
        for line in f:
            d = json.loads(line)
            if d["channel"] != "PROLIFERATE" or d["provenance"] != "laya_channel_acceptance":
                continue
            step = d["step"]
            if (not 0 <= step < steps or d["action"] not in ("PROLIFERATE", "REST")
                    or not math.isclose(d["time_hours"], step * interval, abs_tol=1e-8)):
                raise ValueError(f"Decision out of sequence in {path}")
            # The decision at the start belongs to the frame closing this interval.
            decisions[step+1, d["action"]] += 1
    return decisions


def summarize_seed(path, seed, config, original):
    report = json.loads((path / "report.json").read_text())
    horizon, interval = config["horizon_hours"], config["decision_interval_hours"]
    steps = max(1, math.ceil(round(horizon / interval, 12)))
    if (not report["completed"] or report["seed"] != seed or report["completed_steps"] != steps
            or report["horizon_hours"] != horizon or report["decision_interval_hours"] != interval
            or report["bundle_fingerprint"] != config["bundle_fingerprint"]
            or report["model"]["revision"] != config["model_revision"]):
        raise ValueError(f"Incomplete or mismatched simulation report in {path}")
    decisions = frame_decisions(path / "decisions.jsonl", interval, steps)
    counts, outcomes = Counter(), Counter()
    previous_active = {}
    rows = []
    exposure = 0.
    with (path / "frames.jsonl").open() as f:
        for step, line in enumerate(f):
            frame = json.loads(line)
            t = frame["time_hours"]
            if frame["step"] != step or not math.isclose(t, min(step*interval, horizon), abs_tol=1e-8):
                raise ValueError(f"Invalid time in frame {step}, seed {seed}")
            cells = frame["cells"]
            living = sum(c["status"] == "alive" for c in cells.values())
            # At t0 an asynchronous cycle has no known entry time. Subsequent entries always have one.
            active = {cid: ("initial" if c["cycle_entry_hours"] is None else "new")
                      for cid, c in cells.items() if c["status"] == "alive" and c["cycle_due_hours"] is not None}
            by_origin = Counter(active.values())
            if step == 0:
                if set(cells) != original or by_origin["new"]:
                    raise ValueError(f"Invalid identity or initial cycle in seed {seed}")
                initial = len(active)
            else:
                exposure += rows[-1]["living"] * (t - rows[-1]["time_hours"])
            for event in frame["events"]:
                kind = event["kind"]
                counts[kind] += 1
                if kind == "division":
                    origin = previous_active[event["cell_id"]]
                    if (origin == "initial") != (event["cycle_entry_hours"] is None):
                        raise ValueError(f"Inconsistent mitosis origin, seed {seed}")
                    outcomes["divisions_" + origin] += 1
                elif kind in ("apoptosis", "kill") and "cancelled_mitosis_due_hours" in event:
                    cid = event["target"] if kind == "kill" else event["cell_id"]
                    outcomes["cancelled_" + previous_active[cid]] += 1
            if (initial != outcomes["divisions_initial"] + outcomes["cancelled_initial"] + by_origin["initial"]
                    or counts["cycle_entry"] != outcomes["divisions_new"] + outcomes["cancelled_new"] + by_origin["new"]):
                raise ValueError(f"Inconsistent cycle balance at {t} h, seed {seed}")
            outcomes["accepted"] += decisions[step, "PROLIFERATE"]
            outcomes["deferred"] += decisions[step, "REST"]
            row = {"seed": seed, "time_hours": t, "living": living, "initial_cycles": initial,
                   "opportunities": outcomes["accepted"] + outcomes["deferred"],
                   "accepted": outcomes["accepted"], "deferred": outcomes["deferred"]}
            row.update({key: counts[key] for key in ("cycle_entry", "division", "apoptosis", *PROCESSES, "deactivate", "recover")})
            row.update({key: outcomes[key] for key in ("divisions_initial", "divisions_new", "cancelled_initial", "cancelled_new")})
            row.update(active_initial=by_origin["initial"], active_new=by_origin["new"], active_total=len(active),
                       living_cell_hours=exposure,
                       entries_per_1000_living_cell_hours=1000 * counts["cycle_entry"] / exposure if exposure else None)
            rows.append(row)
            previous_active = active
    if (len(rows) != steps + 1 or counts != Counter(report["events"]) or rows[-1]["living"] != report["living"]
            or sum(r["living"] for r in rows[:-1]) != report["usage"]["living_cell_steps"]
            or rows[-1]["accepted"] != report["laya_accepted_by_channel"].get("PROLIFERATE", 0)
            or rows[-1]["opportunities"] != report["opportunities_by_channel"].get("PROLIFERATE", 0)):
        raise ValueError(f"Frame or decision totals differ from the report in seed {seed}")
    return rows


def time_figure(traces, metrics, title, subtitle, footer, file):
    columns = 2 if len(metrics) == 4 else 3
    fig, axes = plt.subplots(2, columns, figsize=(11.5, 7))
    fig.subplots_adjust(left=.08, right=.968, bottom=.185, top=.80, hspace=.68, wspace=.28)
    horizon = next(iter(traces.values()))[-1]["time_hours"]
    for ax, (key, name) in zip(axes.flat, metrics.items()):
        all_values = []
        for idx, (seed, pts) in enumerate(traces.items()):
            v = [p[key] for p in pts]
            all_values.extend(v)
            ax.step([p["time_hours"] for p in pts], v, where="post", color=COLORS[idx % len(COLORS)],
                    ls=STYLES[idx % len(STYLES)], linewidth=2.0, label=f"Seed {seed}", alpha=.95)
        ax.set_title(name, fontsize=12, pad=7)
        ax.grid(axis="y", alpha=.43, color="#C0CDD0", lw=.7)
        ax.set_axisbelow(True)
        ax.set_xlim(0, horizon)
        ax.set_xticks([horizon * k / 4 for k in range(5)])
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
        if key != "living":
            ymax = max(all_values)
            ax.set_ylim(-max(ymax, 1)*.035, max(ymax*1.09, 1.05))
            if not ymax:
                ax.text(.5, .45, "Zero in all seeds", transform=ax.transAxes, ha="center", color="#49626B")
    fig.text(.08, .96, title, fontsize=19, weight="bold", va="top")
    fig.text(.08, .907, subtitle, fontsize=10.6, color="#405C66", va="top")
    fig.legend(*axes.flat[0].get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(.075, .067),
               ncol=min(len(traces), 8), frameon=False, borderaxespad=0)
    fig.supxlabel("Simulated time (h)", y=.12, fontsize=10.5)
    fig.text(.08, .026, footer, fontsize=9.1, color="#49626B")
    fig.savefig(file, dpi=160)
    plt.close(fig)


def baseline_figure(guidebook, label, file):
    names = {"hypoxia": "Hypoxia", "glycolysis": "Glycolysis", "autophagy": "Macroautophagy"}
    n = len(guidebook)
    fig, ax = plt.subplots(figsize=(10.7, 4.4))
    fig.subplots_adjust(left=.20, right=.68, bottom=.25, top=.68)
    for y, signature in zip((2, 1, 0), names):
        signatures = [cell["evidence"][signature] for cell in guidebook.values()]
        count = sum(row.get("z") is not None for row in signatures)
        detected = {gene for row in signatures for gene in row.get("detected_genes", [])}
        size, = {r["signature_size"] for r in signatures if r.get("signature_size")}
        ax.barh(y, n, color="#E6EDEE", height=.42)
        ax.barh(y, count, color="#397A82", height=.42)
        ax.text(1.025, y, f"{count}/{n} cells", transform=ax.get_yaxis_transform(), va="center")
        ax.text(1.32, y, f"{len(detected)}/{size} genes", transform=ax.get_yaxis_transform(), va="center", color="#4B6269")
    ax.set(xlim=(0, n), ylim=(-.55, 2.55), yticks=[2, 1, 0], yticklabels=list(names.values()),
           xlabel="Cells with a normalized score available")
    fig.text(.08, .96, "Signature coverage in the baseline section", va="top", fontsize=18, weight="bold")
    fig.text(.08, .835, f"{label}    |    Genes detected in the region relative to the full signature", fontsize=10)
    fig.text(.08, .067, "The expression scores describe the baseline section and keep their values during the simulation.", fontsize=9)
    fig.savefig(file, dpi=160)
    plt.close(fig)


def save_rows(file, rows):
    with file.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ensemble", type=Path, required=True)
    parser.add_argument("--prepared", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--label", help="Short label for the section and the region")
    parser.add_argument("--milestones", nargs="+", type=float, help="Closing hours to summarize")
    args = parser.parse_args()
    config = json.loads((args.ensemble / "config.json").read_text())
    report = json.loads((args.ensemble / "report.json").read_text())
    bundle = json.loads(args.prepared.read_text())
    if not (report["completed"] and report["fingerprint"] == config["fingerprint"]
            and config["bundle_fingerprint"] == bundle["fingerprint"] and report["seeds"] == config["seeds"]):
        raise ValueError("The configuration, the seeds, the region and the report must match")
    label = args.label or f"{bundle['cells'][0]['sample_id']} · {args.prepared.parent.name}"
    original = {c["cell_id"] for c in bundle["cells"]}
    horizon = config["horizon_hours"]
    times = sorted(set(args.milestones or [*range(24, math.ceil(horizon), 24), horizon]))
    traces = {s: summarize_seed(args.ensemble / f"seed_{s}", s, config, original) for s in config["seeds"]}
    checkpoints = []
    for seed, pts in traces.items():
        for t in times:
            matches = [r for r in pts if math.isclose(r["time_hours"], t, abs_tol=1.e-8)]
            if len(matches) != 1:
                raise ValueError(f"{t} h does not match a completed frame in seed {seed}")
            checkpoints.append(matches[0])
    args.output.mkdir(parents=True, exist_ok=True)
    save_rows(args.output / "trajectories_by_seed.csv", [r for pts in traces.values() for r in pts])
    save_rows(args.output / "summary_by_horizon.csv", checkpoints)
    figures = [
        (CYCLE, "Cell cycle, death and population", f"{label}   |   {len(original)} initial cells   |   {config['decision_interval_hours']*60:g} min steps",
         "Entries, mitoses and apoptoses are cumulative. The living population is the count at the close of each step.", "divisions"),
        (PROCESSES, f"Cell processes over {horizon:g} hours", f"{label}   |   Executed events, cumulative in each seed",
         "Each curve is one stochastic repeat of the same region. A cell can contribute several events.", "processes"),
        (DECISIONS, "From opportunity to cycle entry", f"{label}   |   The draw uses Laya's probabilities, including for the less likely option.",
         "Counts at the close of the step. The decision is made at the start of the interval and the entries appear in the next frame.", "proliferation_decisions"),
        (ORIGINS, "Origin and follow-up of the cycles", f"{label}   |   Cumulative mitoses and living cells still cycling in each frame",
         "The initial cycle was already under way at 0 h. Cycles still open may complete mitosis after the cutoff time.", "origin_and_censoring"),
    ]
    for metrics, title, sub, note, stem in figures:
        time_figure(traces, metrics, title, sub, note, args.output / f"{stem}_{horizon:g}h.png")
    baseline_figure(bundle["guidebook"]["cells"], label, args.output / "baseline_signatures.png")


if __name__ == "__main__":
    main()
