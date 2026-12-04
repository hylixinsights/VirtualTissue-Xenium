"""Select contiguous pilot tissue from the validated LUAD3 Xenium section."""

import argparse
import csv
import hashlib
from collections import Counter
from contextlib import contextmanager
import json
import math
from pathlib import Path

import anndata
import numpy as np
import pandas as pd

from virtualtissue_xenium.v2.inputs import digest, write_json
from virtualtissue_xenium.v2.measurement import read_lineage_map
from virtualtissue_xenium.v3.ontology import lineage_rules

HERE = Path(__file__).resolve().parent
TLS_FIELDS = ("geodesic_candidate_id", "is_candidate_core", "TLS_class", "TLS_stage", "TLS_stage_name")


H5AD = "LUAD3_TLS_GO20_UCell.h5ad"
CAVEATS = {
    "GOBP_MITOTIC_CELL_CYCLE": "Proliferation proxy from a broad GO set; scored genes include signalling regulators as well as cycling markers.",
    "GOBP_RESPONSE_TO_OXYGEN_LEVELS": "Response to oxygen levels is broader than hypoxia.",
    "GOBP_TYPE_II_INTERFERON_PRODUCTION": "Interferon-gamma production, not an interferon-response signature.",
    "GOBP_APOPTOTIC_SIGNALING_PATHWAY": "Contains pro- and anti-apoptotic regulators; the score has no single direction.",
}
GENERAL_CAVEAT = ("Expression-signature score on a 302-gene targeted panel; not an enrichment statistic or a direct measure of "
                  "pathway activity. GO sets can include regulators of both signs. Compare cells within a process, not across processes.")


def file_sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def text(value):
    return value.decode() if isinstance(value, bytes) else str(value)


def manifest(adata, source):
    """Describe each saved score from the object's own gene-set and scoring tables."""
    table, scoring = adata.uns["go20_gene_sets"], adata.uns["go20_scoring"]
    provenance = json.loads(text(scoring["source_provenance_json"]))
    parameters = dict(max_rank=int(scoring["max_rank"]), ties_method=text(scoring["ties_method"]),
                      missing_genes=text(scoring["missing_genes"]))
    scores = {}
    for _, row in table.iterrows():
        genes = [g for g in text(row["genes_available"]).split(";") if g]
        if len(genes) != int(row["n_genes_available"]):
            raise ValueError(f"Gene list and count disagree for {row['geneset']}.")
        scores[text(row["score_column"])] = dict(
            method=f"{text(scoring['method'])} {text(scoring['version'])}",
            description=f"{text(row['process'])} ({text(row['go_id'])}); UCell rank score on a 0-1 scale.",
            parameters=parameters, expression_layer=text(row["expression_layer"]),
            gene_set=text(row["geneset"]), gene_set_id=text(row["go_id"]), gene_set_version=text(row["geneset_version"]),
            source_url=text(row["source_url"]), genes_scored=genes, n_genes_set=int(row["n_genes_geneset"]),
            scored_population=text(scoring["population"]),
            missing_value="null means not calculated; zero is a calculated zero score",
            **({"caveat": CAVEATS[text(row["geneset"])]} if text(row["geneset"]) in CAVEATS else {}))
    return dict(manifest_version="v5-measured-evidence-1", scores=scores, source=source, caveat=GENERAL_CAVEAT,
                gene_set_collection=dict(url=provenance["source_url"], sha256=provenance["source_sha256"]),
                relation_to_expression="Computed from the same t0 expression layer as the cells' counts; correlated with any "
                                       "gene-set evidence the simulator computes from those counts.")


def polygons(path, wanted):
    """{cell_id: closed ring} for the wanted IDs, in file order; long CSV, exact integer IDs."""
    rings = {}
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        if header != ["cell_id", "vertex_x", "vertex_y"]:
            raise ValueError("cell_boundaries.csv must have cell_id, vertex_x, vertex_y columns.")
        for cell_id, x, y in reader:
            if cell_id in wanted:
                rings.setdefault(cell_id, []).append([float(x), float(y)])
    return rings


@contextmanager
def section(data):
    path = data / H5AD
    expected = json.loads((data / "h5ad_validation.json").read_text())["sha256"]
    actual = file_sha256(path)
    if actual != expected:
        raise ValueError("LUAD3 object does not match h5ad_validation.json.")
    adata = anndata.read_h5ad(path, backed="r")
    try:
        if not adata.obs_names.is_unique or not (adata.obs_names.astype(str) == adata.obs["cell_id"].astype(str)).all():
            raise ValueError("LUAD3 requires unique obs_names matching cell_id.")
        if not adata.var_names.is_unique or adata.uns["spatial_coordinate_metadata"]["units"] != "micrometers":
            raise ValueError("LUAD3 requires unique gene symbols and spatial coordinates in micrometres.")
        yield adata, actual
    finally:
        adata.file.close()


def identities(obs):
    labels = obs["cell_type"]  # The investigator-selected annotation, including its original subtype names.
    if labels.isna().any() or not labels.astype(str).str.strip().ne("").all():
        raise ValueError("Missing cell_type in the source annotation.")
    source = next((col for col in ("lineages", "lineage") if col in obs), None)
    if source:
        lineages = obs[source]
        if "lineage" in obs and "lineages" in obs and not lineages.astype(str).equals(obs["lineage"].astype(str)):
            raise ValueError("The two supplied lineage columns disagree.")
        provenance = {"source": "obs", "column": source}
    else:
        mapping = read_lineage_map(HERE / "lineage_map.csv")
        lineages = labels.astype(str).map(mapping)
        provenance = {"source": "explicit_cell_type_map", "mapping": mapping, "sha256": file_sha256(HERE / "lineage_map.csv")}
    if lineages.isna().any():
        missing = sorted(set(labels[lineages.isna()].astype(str)))
        raise ValueError(f"Supply reviewed lineages for the following cell types: {missing}.")
    unsupported = sorted(set(lineages.astype(str)) - set(lineage_rules()))
    if unsupported:
        raise ValueError(f"Source lineages outside the action ontology require an explicit reviewed mapping: {unsupported}.")
    provenance["observed_cell_types"] = sorted(set(labels.astype(str)))
    return labels.astype(str), lineages.astype(str), provenance


def regions(adata, grid_um):
    if not math.isfinite(grid_um) or grid_um <= 0:
        raise ValueError("grid-um must be finite and positive.")
    xy = np.asarray(adata.obsm["spatial"])
    if xy.shape != (adata.n_obs, 2) or not np.isfinite(xy).all():
        raise ValueError("LUAD3 requires two finite coordinates per cell.")
    bins = np.floor(xy / grid_um).astype(int)
    groups = pd.DataFrame(bins, columns=["gx", "gy"]).groupby(["gx", "gy"]).indices
    result = {f"W{x}_{y}": np.sort(rows) for (x, y), rows in groups.items()}
    for candidate, rows in adata.obs.groupby("geodesic_candidate_id", observed=True).indices.items():
        if int(candidate) > 0:
            result[f"B{candidate}"] = np.sort(rows)
    return result


def describe(adata, rows, lineages):
    xy = np.asarray(adata.obsm["spatial"])[rows]
    return {
        "cells": len(rows), "lineages": dict(Counter(lineages.iloc[rows])),
        "go20_scored_cells": int(adata.obs["go20_scored"].iloc[rows].sum()),
        "bounds_um": [*xy.min(axis=0).tolist(), *xy.max(axis=0).tolist()],
    }


def nearest_rows(rows, xy, ids, maximum):
    if maximum is None:
        return rows
    if maximum <= 0:
        raise ValueError("nearest must be a positive cell count.")
    center = (xy[rows].min(axis=0) + xy[rows].max(axis=0)) / 2
    d2 = np.sum((xy[rows] - center)**2, axis=1)
    return np.sort(rows[np.lexsort((ids[rows], d2))[:maximum]])


def select(data, adata, checksum, region_id, rows, grid_um, nearest, labels, lineages, provenance):
    xy = np.asarray(adata.obsm["spatial"])
    ids = adata.obs_names.astype(str).to_numpy()
    rows = nearest_rows(rows, xy, ids, nearest)
    selected = adata.obs.iloc[rows]
    genes = adata.var_names.astype(str).tolist()
    expression = adata.layers["purified_raw"][rows]
    expression = expression.toarray() if hasattr(expression, "toarray") else np.asarray(expression)
    if not np.isfinite(expression).all() or (expression < 0).any():
        raise ValueError("Invalid SPLIT-corrected expression values.")
    score_meta = manifest(adata, {"file": H5AD, "sha256": checksum, "n_cells": adata.n_obs, "n_genes": adata.n_vars})
    columns = list(score_meta["scores"])
    rings = polygons(data / "cell_boundaries.csv", set(ids[rows]))
    cells = []
    for i, row in enumerate(rows):
        cell_id = ids[row]
        annotation = selected.iloc[i]
        scores = {col: None if pd.isna(annotation[col]) else float(annotation[col]) for col in columns}
        if bool(annotation["go20_scored"]) != any(v is not None for v in scores.values()):
            raise ValueError(f"Invalid GO20 availability for {cell_id}.")
        tls = {k: (None if pd.isna(annotation[k]) else annotation[k].item()
                   if isinstance(annotation[k], np.generic) else annotation[k]) for k in TLS_FIELDS}
        cell = dict(cell_id=cell_id, sample_id="LUAD3", cell_type=labels.iloc[row], lineage=lineages.iloc[row],
                    x=float(xy[row, 0]), y=float(xy[row, 1]), tls_annotation=tls, measured_scores=scores,
                    expression={genes[j]: float(expression[i, j]) for j in np.flatnonzero(expression[i])})
        if cell_id in rings:
            cell["polygon"] = rings[cell_id]
        cells.append(cell)
    selection = dict(sample_id="LUAD3", region_id=region_id, h5ad_sha256=checksum, grid_um=grid_um,
                     nearest=nearest, cell_ids=ids[rows].tolist(), polygon_join="exact cell_id",
                     cells_with_polygon=len(rings), **describe(adata, rows, lineages))
    context = json.loads((HERE / "context.json").read_text())
    return dict(cells=cells, assayed_genes=genes, context=context, measured_evidence=score_meta,
                measurement=dict(organism="human", platform="xenium", unit="segmented_cell", panel_type="targeted",
                                 expression_layer="purified_raw", segmentation_method="supplied Xenium cell_boundaries.csv",
                                 coordinate_source="obsm/spatial in micrometres"),
                annotation_provenance=dict(annotation_column="cell_type", lineage_assignment=provenance,
                    clinical_treatment_history="unknown", source_selection=selection,
                    verification="source labels as supplied; clinical metadata unavailable")), selection


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("catalog", "select"))
    parser.add_argument("--data", type=Path, required=True, help="Folder with the validated LUAD3 H5AD and boundaries.")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--grid-um", type=float, default=200, help="Whole-section square width in micrometres.")
    parser.add_argument("--region", help="Grid window W<x>_<y> or supplied TLS candidate B<number>.")
    parser.add_argument("--nearest", type=int, help="Keep the nearest N measured cells to the region's bounding-box center.")
    args = parser.parse_args(argv)
    sidecar = args.output.with_suffix(".selection.json")
    if args.output.exists() or (args.command == "select" and (sidecar == args.output or sidecar.exists())):
        parser.error("Choose a new output path.")
    if args.command == "catalog" and (args.region or args.nearest is not None):
        parser.error("--region and --nearest apply to select.")
    with section(args.data) as (adata, checksum):
        labels, lineages, provenance = identities(adata.obs)
        choices = regions(adata, args.grid_um)
        if args.command == "catalog":
            output = dict(sample_id="LUAD3", h5ad_sha256=checksum, grid_um=args.grid_um, n_cells=adata.n_obs,
                          annotation_column="cell_type", lineage_assignment=provenance,
                          regions={key: describe(adata, rows, lineages) for key, rows in choices.items()})
        else:
            if args.region not in choices:
                parser.error("Choose --region from the catalog built with the same --grid-um.")
            output, selection = select(args.data, adata, checksum, args.region, choices[args.region], args.grid_um,
                                       args.nearest, labels, lineages, provenance)
            write_json(sidecar, dict(selection_sha256=digest(selection), **selection))
        write_json(args.output, output)
    print(args.output.resolve())


if __name__ == "__main__":
    main()
