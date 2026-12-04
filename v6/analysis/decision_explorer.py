"""Build a Laya decision explorer that opens offline in the browser.

Usage: python analysis/decision_explorer.py SEED_DIRECTORY OUTPUT.html --selection selection.json
Keep the OUTPUT_data folder next to the HTML when moving the result.
"""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile


CHUNK_SIZE = 128
TEMPLATE = Path(__file__).parent / "templates" / "decisions.html"


def compact(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def publish(path, content):
    """Replace the previous version only after the full content is written."""
    with NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        draft = Path(handle.name)
        try:
            handle.write(content)
            handle.close()
            os.replace(draft, path)
        finally:
            draft.unlink(missing_ok=True)


def read_frames(run, report, selection):
    events_by_decision = defaultdict(list)
    entries, divisions = {}, []
    times = []
    initial = None
    with (run / "frames.jsonl").open(encoding="utf-8") as stream:
        for line in stream:
            frame = json.loads(line)
            step, hour = frame["step"], frame["time_hours"]
            if step != len(times):
                raise ValueError("A frame is missing from the simulation sequence.")
            times.append(hour)
            if step == 0:
                if selection is not None and set(frame["cells"]) != set(selection["cell_ids"]):
                    raise ValueError("The initial cells differ from the given spatial selection.")
                initial = sum(c["status"] == "alive" for c in frame["cells"].values())
            for event in frame["events"]:
                record = {"frame": step, "h": hour, "event": event}
                for cid in {event.get("cell_id"), event.get("target")} - {None}:
                    events_by_decision[(step - 1, cid)].append(record)
                if event["kind"] == "cycle_entry":
                    entries[(event["cell_id"], event["time_hours"])] = record
                if event["kind"] == "division":
                    if frame["cells"][event["daughter"]]["parent_id"] != event["cell_id"]:
                        raise ValueError("The parentage in the frame differs from the division event.")
                    divisions.append(record)
    if len(times) != report["completed_steps"] + 1 or times[-1] != report["horizon_hours"]:
        raise ValueError("The recorded frames differ from the report horizon.")
    return events_by_decision, entries, divisions, times, initial


def cycle_example(entries, divisions):
    for division in reversed(divisions):
        event = division["event"]
        if event.get("cycle_origin") == "laya_accepted_entry":
            entry = entries[(event["cell_id"], event["cycle_entry_hours"])]
            return {"cell": event["cell_id"], "step": entry["frame"] - 1, "entry": entry, "division": division}
    if entries:
        entry = next(iter(entries.values()))
        return {"cell": entry["event"]["cell_id"], "step": entry["frame"] - 1, "entry": entry,
                "initial_division": divisions[0] if divisions else None}
    if divisions:
        division = divisions[0]
        return {"cell": division["event"]["cell_id"], "step": division["frame"] - 1, "division": division}
    return None


def save_chunk(sidecars, number, rows):
    content = f"window.receiveDecisions({number},{compact(rows)});\n".encode()
    # Content-addressed files let the HTML be regenerated without mixing runs.
    name = f"part_{number:04d}_{sha256(content).hexdigest()[:16]}.js"
    if not (sidecars / name).exists():
        publish(sidecars / name, content)
    return name


def generate(run, output, selection=None, tissue="", roi=""):
    with (run / "report.json").open(encoding="utf-8") as stream:
        report = json.load(stream)
    if not report["completed"] or report["mode"] != "laya":
        raise ValueError("Choose a completed Laya simulation.")
    matched, entries, divisions, times, initial = read_frames(run, report, selection)
    example = cycle_example(entries, divisions)
    sidecars = output.parent / (output.stem + "_data")
    sidecars.mkdir(parents=True, exist_ok=True)
    index, parts, buffer = [], [], []
    queries = 0
    with (run / "decisions.jsonl").open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            cid, step = row["cell_id"], row["step"]
            if not 0 <= step < report["completed_steps"] or row["time_hours"] != times[step]:
                raise ValueError("The decision time differs from the frame.")
            action = row["action"] if row["laya"] is not None else "MITOSIS"
            if example is None:
                example = {"cell": cid, "step": step}
            if example["cell"] == cid and example["step"] == step:
                example["index"] = len(index)
                if example.get("entry"):
                    if action != "PROLIFERATE" or not row["laya"]:
                        raise ValueError("The cycle entry differs from the recorded decision.")
                    example["probability"] = row["laya"]["probabilities"]["PROLIFERATE"]
            index.append([step, cid, action])
            queries += row["laya"] is not None
            buffer.append([row, matched.get((step, cid), [])])
            if len(buffer) == CHUNK_SIZE:
                parts.append(save_chunk(sidecars, len(parts), buffer))
                buffer = []
    if buffer:
        parts.append(save_chunk(sidecars, len(parts), buffer))
    if queries != report["usage"]["laya_cell_decisions"] or (example is not None and "index" not in example):
        raise ValueError("The decision log is incomplete.")
    data = dict(index=index, dir=sidecars.name, parts=parts, chunk_size=CHUNK_SIZE, times=times,
                dt=report["decision_interval_hours"], horizon=report["horizon_hours"], seed=report["seed"],
                device=report["model"]["device"], tissue=tissue or (selection or {}).get("sample_id", ""),
                roi=roi, candidate=(selection or {}).get("candidate_id", ""), initial=initial, example=example,
                queries=queries, initial_mitoses=sum(e["event"]["cycle_entry_hours"] is None for e in divisions),
                laya_mitoses=sum(e["event"]["cycle_origin"] == "laya_accepted_entry" for e in divisions),
                bundle=report["bundle_fingerprint"])
    safe_json = compact(data).replace("<", "\\u003c")
    html = TEMPLATE.read_text(encoding="utf-8").replace("__VTX_DATA__", safe_json)
    publish(output, html.encode())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--selection", type=Path, help="Manifest with the cells and the ROI ID.")
    parser.add_argument("--tissue", default="")
    parser.add_argument("--roi", default="", help="Short label for the region.")
    args = parser.parse_args()
    selection = json.loads(args.selection.read_text(encoding="utf-8")) if args.selection else None
    generate(args.run, args.output, selection, args.tissue, args.roi)
