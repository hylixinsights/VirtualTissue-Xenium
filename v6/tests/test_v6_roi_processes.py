import json

import pytest

from virtualtissue_xenium.v2.inputs import prepare, read_json
from virtualtissue_xenium.v3.roi_catalog import build_roi_catalog, validate_roi_selection
from virtualtissue_xenium.v3.roi_processes import BASELINE_PROCESSES
from v5_helpers import cells, context, manifest, PANEL, policy, rule


def test_lung_raw_preview_separates_local_detections_from_declared_and_imported_genes(tmp_path):
    from virtualtissue_xenium.v6.cli import main

    source_cells = cells(n=4)
    for cell in source_cells:
        cell["expression"]["LDHA"] = 0
    source_cells[0]["expression"]["LDHA"] = 2
    source = dict(cells=source_cells, assayed_genes=[*PANEL, "LDHA", "HK2"], measured_evidence=manifest())
    raw_file, ctx_file = tmp_path / "raw.json", tmp_path / "context.json"
    raw_file.write_text(json.dumps(source))
    ctx = context(tissue_profile="lung_adenocarcinoma", evidence_policy=policy(rule("PROLIFERATE", "S_CYCLE")))
    ctx_file.write_text(json.dumps(ctx))
    assert main(["roi-catalog", str(raw_file), str(tmp_path/"roi.html"), "--context", str(ctx_file)]) == 0
    catalog = read_json(tmp_path/"roi.catalog.json")
    selection = catalog["candidates"][0]["selection"]
    spec = catalog["gene_definitions"]["definitions"]["glycolysis"]
    detected = selection["diagnostics"]["gene_support"]
    assert spec["size"] == 200
    assert {"HK2", "LDHA"} <= set(spec["panel_genes"])
    assert "LDHA" in detected["processes"]["glycolysis"]["detected_genes"]
    assert "HK2" not in detected["processes"]["glycolysis"]["detected_genes"]
    assert detected["positive_cells_by_gene"]["LDHA"] == 1
    assert detected["processes"]["glycolysis"]["cells_with_rule_by_action"] is None
    assert detected["processes"]["S_CYCLE"]["cells_with_score_input"] == len(source_cells)
    saved = tmp_path/"selection.json"
    saved.write_text(json.dumps(selection))
    region_file = tmp_path/"region.json"
    assert main(["select-roi", str(raw_file), str(saved), str(region_file), "--context", str(ctx_file)]) == 0
    result = read_json(region_file)
    catalog = build_roi_catalog(result)
    rows = catalog["candidates"][0]["summary"]["gene_support"]["processes"]
    assert set(BASELINE_PROCESSES) <= rows.keys()
    assert all(rows[name]["cells_with_rule_by_action"] == {} for name in BASELINE_PROCESSES)
    assert rows["S_CYCLE"]["cells_with_rule_by_action"]["PROLIFERATE"] > 0
    # Changing a context shown at selection time invalidates the recorded source binding.
    ctx_file.write_text(json.dumps(dict(ctx, disease="changed")))
    assert main(["select-roi", str(raw_file), str(saved), str(tmp_path/"other.json"), "--context", str(ctx_file)]) == 1


def test_sparse_raw_input_and_import_manifest_without_membership_are_explicit():
    source_cells = cells(n=2)
    info = manifest()
    info["scores"]["S_CYCLE"].pop("genes_scored")
    source = dict(cells=source_cells, measured_evidence=info)
    catalog = build_roi_catalog(source, cells_per_roi=1)
    assert catalog["gene_definitions"]["panel_source"] == "input_feature_union_incomplete_if_sparse"
    selected = catalog["candidates"][0]["selection"]
    row = selected["diagnostics"]["gene_support"]["processes"]["S_CYCLE"]
    assert row["detected_genes"] is None
    assert row["cells_with_score_input"] == 1
    assert row["status"] == "missing_gene_manifest"
    assert validate_roi_selection(source, selected) == selected
    del selected["diagnostics"]["gene_support"]
    with pytest.raises(ValueError, match="differ"):
        validate_roi_selection(source, selected)


def test_lung_profile_rejects_using_descriptive_program_as_action_rule():
    ctx = context(tissue_profile="lung_adenocarcinoma", evidence_policy=policy(rule("APOPTOSIS", "autophagy", kind="gene_set")))
    with pytest.raises(ValueError, match="descriptive"):
        prepare(cells(n=2, scores=False), ctx, assayed_genes=PANEL)


def test_lung_selection_carries_observed_types_only_from_its_sample(tmp_path):
    from virtualtissue_xenium.v6.cli import main

    field = cells(n=2, scores=False)
    field.append(dict(field[0], cell_id="other01", sample_id="other", cell_type="other_only"))
    raw, ctx = tmp_path / "raw.json", tmp_path / "context.json"
    raw.write_text(json.dumps({"cells": field, "assayed_genes": PANEL}))
    ctx.write_text(json.dumps(context(tissue_profile="lung_adenocarcinoma")))
    assert main(["roi-catalog", str(raw), str(tmp_path / "roi.html"), "--cells-per-roi", "1",
                 "--context", str(ctx)]) == 0
    selection = next(c["selection"] for c in read_json(tmp_path / "roi.catalog.json")["candidates"]
                     if c["sample_id"] == "s")
    descriptor, output = tmp_path / "selection.json", tmp_path / "prepared.json"
    descriptor.write_text(json.dumps(selection))
    assert main(["select-roi", str(raw), str(descriptor), str(output), "--context", str(ctx)]) == 0
    selected = read_json(output)
    assert len(selected["cells"]) == 1
    assert selected["annotation_provenance"]["lineage_assignment"]["observed_cell_types"] == ["tcell", "tumour"]
