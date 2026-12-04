"""Measured t0 RNA support for the ROI picker and the human lung profile."""
from collections import Counter, defaultdict
from functools import lru_cache
import json
from statistics import median

from .ontology import DATA_ROOT, load_signatures


BASELINE_PROCESSES = {
    "hypoxia": "HALLMARK_HYPOXIA",
    "glycolysis": "HALLMARK_GLYCOLYSIS",
    "autophagy": "GOBP_MACROAUTOPHAGY",
}


@lru_cache(maxsize=1)
def lung_definitions():
    path = DATA_ROOT / "signatures" / "lung_processes_v6.json"
    resource = json.loads(path.read_text(encoding="utf8"))
    _, human = load_signatures("human")
    result = {"hypoxia": human["sets"]["hypoxia"]}
    for name, record in resource["sets"].items():
        result[name] = dict(record, source_version=resource["version"], retrieved=resource["retrieved"],
                            license=resource["license"], attribution=resource["attribution"])
    return result


def with_lung_processes(gene_sets):
    result = dict(gene_sets)
    for name, record in lung_definitions().items():
        if name in result and set(result[name]) != set(record["genes"]):
            raise ValueError(f"The lung profile reserves {name} for its versioned baseline RNA signature.")
        result[name] = list(record["genes"])
    return result


def process_definitions(source, cells, prepared):
    preview = source.get("roi_preview", {})
    context = preview.get("context", source.get("context") or {})
    provenance = source.get("guidebook", {}).get("provenance", {})
    organism = context.get("organism") or (source.get("measurement") or {}).get("organism")
    if prepared:
        gene_sets = provenance["gene_sets"]
    elif preview.get("gene_sets") is not None:
        gene_sets = preview["gene_sets"]
    elif (organism or "").strip().casefold() in ("human", "homo sapiens", "mouse", "mus musculus"):
        gene_sets, _ = load_signatures(organism)
    else:
        gene_sets = {}
    lung = context.get("tissue_profile") == "lung_adenocarcinoma"
    if lung and not prepared:
        gene_sets = with_lung_processes(gene_sets)

    panel = provenance.get("assayed_genes") if prepared else source.get("assayed_genes", context.get("assayed_genes"))
    if panel is None:
        panel = sorted({gene for cell in cells for gene in cell["expression"]})
        panel_source = "input_feature_union_incomplete_if_sparse"
    else:
        if not isinstance(panel, list) or any(not isinstance(g, str) or not g for g in panel):
            raise ValueError("An assayed panel must be a list of gene symbols.")
        panel_source = provenance.get("panel_source", "declared_assayed_genes")
    panel = set(panel)
    if any(not panel.issuperset(cell["expression"]) for cell in cells):
        raise ValueError("Expression contains symbols outside the declared gene panel.")
    definitions = {}
    for name, genes in sorted(gene_sets.items()):
        if not isinstance(genes, list) or any(not isinstance(gene, str) or not gene for gene in genes):
            raise ValueError("Each ROI signature needs a list of gene symbols.")
        members = set(genes)
        definitions[name] = dict(kind="gene_set", size=len(members), definition_genes=sorted(members),
                                 panel_genes=sorted(panel & members), scoring_genes=sorted(panel & members))
        if lung and name in BASELINE_PROCESSES:
            definitions[name]["baseline_process"] = BASELINE_PROCESSES[name]
    manifest = (source.get("measured_evidence") or {}).get("scores", {})
    for name, record in sorted(manifest.items()):
        if name in definitions:
            raise ValueError(f"Imported score and gene set share the name {name}.")
        members = record.get("genes_scored")
        if members is not None and (not isinstance(members, list) or any(not isinstance(g, str) for g in members)):
            raise ValueError("Imported score genes_scored must be a list of gene symbols.")
        definitions[name] = dict(kind="imported_score", size=record.get("n_genes_set"), definition_genes=None,
                                 panel_genes=sorted(panel.intersection(members)) if members is not None else None,
                                 scoring_genes=sorted(set(members)) if members is not None else None,
                                 method=record.get("method"))
    return dict(organism=organism, panel_source=panel_source, panel_size=len(panel), definitions=definitions,
                min_overlap=(context.get("scoring") or {}).get("min_overlap"),
                preview_options=sorted(preview))


def region_gene_support(cells, bundle):
    definitions = bundle["roi_gene_definitions"]["definitions"]
    prepared = bundle["source_kind"] == "prepared_bundle"
    entries = bundle["guidebook"]["cells"]
    counts = Counter()
    lineage_counts = Counter()
    by_gene = defaultdict(list)
    for name, row in definitions.items():
        for gene in row["panel_genes"] or []:
            by_gene[gene].append(name)
    hits = defaultdict(Counter)
    scored, available = Counter(), Counter()
    changed, applied = defaultdict(Counter), defaultdict(Counter)
    scores, statuses = defaultdict(list), defaultdict(Counter)
    for cell in cells:
        lineage = cell["lineage"]
        lineage_counts[lineage] += 1
        detected = [gene for gene, value in cell["expression"].items() if value > 0]
        counts.update(detected)
        for name in {name for gene in detected for name in by_gene.get(gene, ())}:
            hits[name][lineage] += 1
        if prepared:
            entry = entries[cell["cell_id"]]
            for name, evidence in entry["evidence"].items():
                statuses[name][evidence["status"]] += 1
                if evidence.get("auc") is not None or evidence.get("measured_value") is not None:
                    scored[name] += 1
                if evidence.get("score") is not None:
                    available[name] += 1
                    if name in BASELINE_PROCESSES:
                        scores[name].append(evidence["score"])
            for adjustment in entry["weight_adjustments"]:
                name = adjustment.get("signature")
                action = adjustment.get("action")
                if name and action in entry["actions"]:
                    applied[name][action] += 1
                    if adjustment.get("multiplier", 1.0) != 1.0:
                        changed[name][action] += 1
        else:
            scored.update(name for name, value in cell.get("measured_scores", {}).items() if value is not None)

    rows = {}
    for name, spec in definitions.items():
        genes = spec["panel_genes"]
        captured = sorted(counts.keys() & set(genes)) if genes is not None else None
        if captured is None:
            status = "missing_gene_manifest"
        elif not genes:
            status = "no_matching_features"
        elif not captured:
            status = "no_positive_counts_in_region"
        elif prepared and not available[name]:
            status = "normalized_score_unavailable"
        else:
            status = "detected"
        has_score_record = prepared or spec["kind"] == "imported_score"
        rows[name] = dict(definition_size=spec["size"], matching_features=len(genes) if genes is not None else None,
                          detected_genes=captured, status=status,
                          positive_cells_by_lineage=dict(sorted(hits[name].items())) if genes is not None else None,
                          cells_with_score_input=scored[name] if has_score_record else None,
                          cells_with_normalized_score=available[name] if prepared else None,
                          score_status_counts=dict(sorted(statuses[name].items())) if prepared else None,
                          median_baseline_score=median(scores[name]) if scores[name] else None,
                          cells_with_rule_by_action=dict(sorted(applied[name].items())) if prepared else None,
                          cells_with_changed_hazard_by_action=dict(sorted(changed[name].items())) if prepared else None)
    return dict(positive_cells_by_gene=dict(sorted(counts.items())), lineage_counts=dict(sorted(lineage_counts.items())),
                processes=rows)
