"""Reproduce the LUAD3 section map, region gallery and chosen-ROI evidence tables."""

import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path

import numpy as np

from virtualtissue_xenium.v2.inputs import read_json, validate_prepared
from virtualtissue_xenium.v3.roi_processes import process_definitions, region_gene_support
from .build_inputs import identities, section


# Compartments and colours from the original V5 Part 1 tissue gallery.
COLORS = {
    "Tumor": "#ed8758", "Fibroblasts / CAF": "#d2bd58", "Immune": "#51b7ca",
    "Stroma / vessels": "#9d8ada", "Other epithelia": "#8baf83", "Unclassified": "#949ca8",
}
GROUPS = {
    "malignant": "Tumor", "fibroblast": "Fibroblasts / CAF", "endothelial": "Stroma / vessels",
    "B": "Immune", "plasma": "Immune", "T_CD4": "Immune", "T_CD8": "Immune",
    "myeloid": "Immune", "NK": "Immune", "epithelial": "Other epithelia",
}


def group(lineage):
    return GROUPS.get(lineage, "Unclassified")


def outline(ax, positions):
    from scipy.spatial import ConvexHull

    if len(positions) >= 3 and np.linalg.matrix_rank(positions - positions[0]) == 2:
        vertices = positions[ConvexHull(positions).vertices]
        closed = np.vstack((vertices, vertices[0]))
        ax.plot(*closed.T, color="#26344a", linestyle="--", lw=1)


def draw_gallery(catalog, catalog_dir):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Patch

    cells = {cell["cell_id"]: cell for cell in catalog["cells"]}
    choices = catalog["candidates"]
    ncol = min(3, len(choices))
    nrow = math.ceil(len(choices) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(6 if ncol == 1 else 16, 5.6*nrow), squeeze=False)
    for i, (ax, candidate) in enumerate(zip(axes.flat, choices), 1):
        ids = set(candidate["selection"]["cell_ids"])
        xmin, ymin, xmax, ymax = candidate["selection"]["window"]["bounds_um"]
        pad = max(xmax - xmin, ymax - ymin) * 0.07
        rings, colors = [], []
        for cell in cells.values():
            x, y = cell["x"], cell["y"]
            if not (xmin-pad <= x <= xmax+pad and ymin-pad <= y <= ymax+pad):
                continue
            color = COLORS[group(cell["lineage"])] if cell["cell_id"] in ids else "#e2e5e9"
            if cell["polygon"]:
                rings.append(cell["polygon"])
                colors.append(color)
            else:
                ax.plot(x, y, marker=".", color=color, ms=2)
        ax.add_collection(PolyCollection(rings, facecolors=colors, edgecolors="white", linewidths=.12))
        xy = np.array([(cells[k]["x"], cells[k]["y"]) for k in sorted(ids)])
        count = Counter(group(cells[k]["lineage"]) for k in ids)
        outline(ax, xy)
        ax.set(xlim=(xmin-pad,xmax+pad), ylim=(ymax+pad,ymin-pad), aspect="equal", xlabel="X (µm)", ylabel="Y (µm)")
        ax.set_title(f"R{i:02d} · {len(ids)} cells · center {tuple(map(int, candidate['center_um']))} µm\n"
                     f"Tumor {count['Tumor']} · Fibroblasts {count['Fibroblasts / CAF']} · Immune {count['Immune']}", fontsize=10)
    for ax in list(axes.flat)[len(choices):]:
        ax.set_visible(False)
    legend = [Patch(facecolor=color, label=label) for label, color in COLORS.items()
              if any(group(row["lineage"]) == label for row in cells.values())]
    legend.append(Patch(facecolor="#e2e5e9", label="Field cells outside the ROI"))
    fig.legend(handles=legend, loc="lower center", ncol=3)
    fig.suptitle("Choose a region of the LUAD3 field · segmentation outlines at time zero", fontsize=14)
    fig.tight_layout(rect=[0,.055,1,.96])
    fig.savefig(catalog_dir/"candidate_regions.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def draw_section(data, catalog, catalog_dir):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    with section(data) as (adata, checksum):
        provenance = catalog["annotation_provenance"]["source_selection"]
        if provenance["h5ad_sha256"] != checksum or provenance["sample_id"] != "LUAD3":
            raise ValueError("The catalog and the whole section must share the same LUAD3 source.")
        _, lineages, _ = identities(adata.obs)
        groups = lineages.map(group)
        xy = np.asarray(adata.obsm["spatial"])
    fig, ax = plt.subplots(figsize=(13, 9))
    for g, color in COLORS.items():
        points = xy[(groups == g).to_numpy()]
        if len(points):
            ax.scatter(*points.T, s=.4, color=color, alpha=.65, label=g, rasterized=True)
    map_cells = {c["cell_id"]: [c["x"], c["y"]] for c in catalog["cells"]}
    for i, candidate in enumerate(catalog["candidates"], 1):
        outline(ax, np.array([map_cells[k] for k in candidate["selection"]["cell_ids"]]))
        ax.text(*candidate["center_um"], f"R{i:02d}", fontsize=8, weight="bold",
                bbox=dict(facecolor="white", alpha=.9, edgecolor="none"))
    xmin, ymin, xmax, ymax = provenance["bounds_um"]
    ax.add_patch(Rectangle((xmin, ymin), xmax-xmin, ymax-ymin, fill=False, edgecolor="#17243a", linewidth=1.4))
    ax.set(aspect="equal", xlabel="X (µm)", ylabel="Y (µm)",
           title=f"LUAD3 Xenium section · {len(xy):,} cells · field and candidate regions")
    ax.invert_yaxis()
    ax.legend(markerscale=8, loc="upper right")
    fig.savefig(catalog_dir/"whole_section_regions.png", dpi=170, bbox_inches="tight")
    plt.close(fig)


def write_audit(bundle, output):
    validate_prepared(bundle)
    cells = bundle["cells"]
    definitions = process_definitions(bundle, cells, prepared=True)
    support = region_gene_support(cells, dict(bundle, roi_gene_definitions=definitions, source_kind="prepared_bundle"))
    with (output/"annotations.tsv").open("w", newline="", encoding="utf8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["cell_type", "lineage", "cells", "roi_fraction"])
        for (label, lineage), n in sorted(Counter((c["cell_type"], c["lineage"]) for c in cells).items()):
            writer.writerow([label, lineage, n, n/len(cells)])
    with (output/"processes.tsv").open("w", newline="", encoding="utf8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["signature", "reference_genes", "panel_genes", "genes_detected_in_roi", "detected_symbols",
                         "cells_with_any_detected_gene", "cells_with_score_input", "cells_with_normalized_score",
                         "status_by_cell", "cells_with_rule_by_action", "cells_with_changed_hazard_by_action",
                         "panel_symbols", "roi_cell_total"])
        for name, row in sorted(support["processes"].items()):
            detected = row["detected_genes"]
            hits = row["positive_cells_by_lineage"]
            genes = definitions["definitions"][name]["panel_genes"]
            writer.writerow([name, row["definition_size"], row["matching_features"], len(detected) if detected is not None else None,
                             ",".join(detected) if detected is not None else None, sum(hits.values()) if hits is not None else None,
                             row["cells_with_score_input"], row["cells_with_normalized_score"],
                             json.dumps(row["score_status_counts"]), json.dumps(row["cells_with_rule_by_action"]),
                             json.dumps(row["cells_with_changed_hazard_by_action"]), ",".join(genes) if genes is not None else None, len(cells)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--catalog", type=Path, required=True)
    parser.add_argument("--prepared", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    catalog, prepared = read_json(args.catalog), read_json(args.prepared)
    selection = prepared["annotation_provenance"]["roi_selection"]
    if not any(choice["selection"] == selection for choice in catalog["candidates"]):
        raise ValueError("The selected bundle must match one of the catalog alternatives.")
    args.output.mkdir(parents=True, exist_ok=True)
    write_audit(prepared, args.output)
    draw_section(args.data, catalog, args.output)
    draw_gallery(catalog, args.output)


if __name__ == "__main__":
    main()
