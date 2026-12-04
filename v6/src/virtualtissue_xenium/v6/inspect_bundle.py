"""Offline checks shared by preparation and simulation."""
from collections import Counter

from ..v2.inputs import validate_prepared
from ..v5.evidence import action_evidence


def inspect_bundle(bundle, decision_interval_hours=None):
    validate_prepared(bundle)
    result = dict(cells=len(bundle["cells"]), by_lineage=dict(Counter(c["lineage"] for c in bundle["cells"])),
                  bundle_fingerprint=bundle["fingerprint"], tissue=bundle["context"]["tissue"],
                  disease=bundle["context"]["disease"], action_evidence=action_evidence(bundle))
    if bundle["context"].get("kinetics", {}).get("mode") == "hazard_per_hour":
        from .kinetics import step_guard_preflight
        interval = bundle["context"]["time_step_hours"] if decision_interval_hours is None else decision_interval_hours
        below = [c for c in bundle["guidebook"]["cells"].values() if c.get("qc") == "below_min_transcripts"]
        result.update(
            step_guard=step_guard_preflight(bundle, interval),
            cells_below_min_transcripts=dict(
                cells=len(below), by_lineage=dict(Counter(c["lineage"] for c in below)),
                policy=bundle["context"]["scoring"].get("qc_fail_policy", "rest_only")))
    return result
