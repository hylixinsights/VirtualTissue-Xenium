"""Expression evidence and explicitly assumed action preferences, without an LLM.

Two scoring methods (context.scoring.method):
- ``rank_legacy`` (2.0.0a1): mean ranks among positively detected assayed genes,
  zero for an assayed but undetected gene; weight *= 1 + score.
- ``depth_conditioned_auc`` (v3 lane B, see scoring.py): within-type,
  depth-binned recovery-AUC percentiles; hazard *= exp(beta z)/mean_ref.
Neither is protein activity, a transition frequency or a calibrated fate probability.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path

from .context import ACTIONS, LINEAGES, modifier_matches, validate_context
from .scoring import beta_for, expression_multiplier, max_rank_for, score_population

DEFAULT_GENE_SETS = {
    "cell_cycle": ["MKI67", "TOP2A", "PCNA", "MCM2", "MCM5", "CDK1", "CCNB1", "UBE2C"],
    "cytotoxic": ["NKG7", "PRF1", "GZMB", "GNLY", "CTSW", "GZMH"],
    "activation": ["CD69", "IL2RA", "IFNG", "TNFRSF9", "FOS", "JUN"],
    "exhaustion_associated": ["PDCD1", "LAG3", "HAVCR2", "TIGIT", "TOX", "CTLA4"],
    "apoptosis_associated": ["BAX", "BAK1", "FAS", "CASP3", "CASP8", "BBC3", "PMAIP1"],
    "inflammation": ["IL1B", "TNF", "IL6", "CXCL8", "CCL2", "NFKBIA"],
    "antigen_presentation": ["HLA-DRA", "HLA-DPA1", "HLA-DPB1", "CD74", "B2M", "HLA-A"],
}
DESCRIPTIONS = {
    "REST": "Maintain the current simulated state for one step.",
    "PROLIFERATE": "Attempt one daughter cell; the runtime enforces the living population cap, without physical space or mechanics.",
    "APOPTOSIS": "Commit this cell to simulated apoptosis under an assumed action model.",
    "ACTIVATE": "Increase a simulated activation state; this does not measure protein activity.",
    "EXHAUST": "Increase a simulated exhaustion state under an explicit heuristic.",
    "RECOVER": "Decrease a simulated exhaustion state under an explicit heuristic.",
    "SECRETE": "Emit an abstract local simulated inflammatory signal.",
    "CLEAR_CORPSE": "Attempt removal of a neighboring simulated corpse.",
    "KILL": "Attempt killing of a recognized live malignant graph neighbor; local gates apply, and proximity does not establish contact.",
    "MOVE": "Attempt a seeded displacement using the declared speed and persistence; no molecular chemotaxis is inferred.",
}
# These weights describe illustrative preferences per decision, not rates.
BASE_WEIGHTS = {
    "unknown": {"REST": 1.0},
    "T_CD8": {"REST": 1.0, "PROLIFERATE": .01, "ACTIVATE": .15, "EXHAUST": .02, "RECOVER": .02, "SECRETE": .08, "APOPTOSIS": .005},
    "T_CD4": {"REST": 1.0, "PROLIFERATE": .01, "ACTIVATE": .15, "EXHAUST": .02, "RECOVER": .02, "SECRETE": .08, "APOPTOSIS": .005},
    "B": {"REST": 1.0, "PROLIFERATE": .01, "ACTIVATE": .1, "SECRETE": .04, "APOPTOSIS": .005},
    "myeloid": {"REST": 1.0, "PROLIFERATE": .005, "ACTIVATE": .1, "SECRETE": .1, "CLEAR_CORPSE": .1, "APOPTOSIS": .005},
    "microglia": {"REST": 1.0, "PROLIFERATE": .005, "ACTIVATE": .1, "SECRETE": .1, "CLEAR_CORPSE": .1, "APOPTOSIS": .005},
    "fibroblast": {"REST": 1.0, "PROLIFERATE": .02, "SECRETE": .08, "APOPTOSIS": .005},
    "endothelial": {"REST": 1.0, "PROLIFERATE": .01, "SECRETE": .04, "APOPTOSIS": .005},
    "epithelial": {"REST": 1.0, "PROLIFERATE": .02, "SECRETE": .04, "APOPTOSIS": .005},
    "malignant": {"REST": 1.0, "PROLIFERATE": .08, "SECRETE": .08, "APOPTOSIS": .005},
    "neuron": {"REST": 1.0, "ACTIVATE": .04, "APOPTOSIS": .005},
    "astrocyte": {"REST": 1.0, "PROLIFERATE": .005, "ACTIVATE": .06, "SECRETE": .04, "APOPTOSIS": .005},
    "oligodendrocyte": {"REST": 1.0, "APOPTOSIS": .005},
}
KINETICS_PATH = Path(__file__).with_name("kinetics_v3.json")


@lru_cache(maxsize=1)
def load_kinetics():
    """Packaged per-hour hazards with their anchors; see kinetics_v3.json review_status."""
    table = json.loads(KINETICS_PATH.read_text(encoding="utf-8"))
    hazards = {lineage: {action: float(row["hazard_per_hour"]) for action, row in rows.items()}
               for lineage, rows in table["hazards"].items()}
    for lineage, rows in hazards.items():
        # The hazard table licenses exactly the legacy action sets; validate_prepared relies on this.
        expected = set(BASE_WEIGHTS[lineage]) - {"REST"} | ({"KILL"} if lineage == "T_CD8" else set())
        if set(rows) != expected or any(not math.isfinite(k) or k < 0 for k in rows.values()):
            raise ValueError(f"kinetics_v3.json rows for {lineage} do not match the licensed action set.")
    return table, hazards


GATED_ACTIONS = ("KILL", "CLEAR_CORPSE")


class KineticsStepError(ValueError):
    """The declared time step is too coarse for the summed hazards of a cell."""


def competing_risk_probabilities(hazards, dt, max_burden, *, where):
    """First-event discretisation of competing Poisson processes.

    ``burden`` = sum(k) * dt. P(any event in dt) = 1 - exp(-burden); each action
    takes its share k_a / sum(k); REST = exp(-burden). At most one event per
    cell per step, so rates are under-counted by about burden / 2; the guard
    keeps that below max_burden / 2.
    """
    total = sum(hazards.values())
    burden = total * dt
    if burden > max_burden:
        # Round the suggestion down: a rounded-up step would fail again in this same state.
        safe = math.floor(max_burden / total * 1000) / 1000
        raise KineticsStepError(f"{where}: summed hazard x time step = {burden:.4f} exceeds kinetics.max_step_probability "
                                f"{max_burden}; this state needs time_step_hours <= {safe:.3f}. Signal-scaled activation and "
                                f"gated actions can need a shorter step later in a run; or lower the hazards.")
    p_any = 1 - math.exp(-burden)
    probabilities = {a: p_any * k / total for a, k in hazards.items()} if total > 0 else {a: 0.0 for a in hazards}
    probabilities["REST"] = math.exp(-burden)
    return probabilities, burden


ACTION_SIGNATURE = {
    "PROLIFERATE": "cell_cycle", "ACTIVATE": "activation", "EXHAUST": "exhaustion_associated",
    "APOPTOSIS": "apoptosis_associated", "SECRETE": "inflammation", "KILL": "cytotoxic",
}


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def _validate_cells(cells, *, lineages=LINEAGES, exact_symbols=False):
    if not isinstance(cells, list) or not cells:
        raise ValueError("cells must be a nonempty list of annotated cells.")
    checked, ids, type_lineages = [], set(), {}
    for cell in cells:
        if not isinstance(cell, dict):
            raise ValueError("Every cell must be an object.")
        for field in ("cell_id", "cell_type", "lineage"):
            if not isinstance(cell.get(field), str) or not cell[field].strip():
                raise ValueError(f"Every cell needs a nonempty {field}.")
        if cell["cell_id"] in ids:
            raise ValueError("cell_id values must be unique.")
        ids.add(cell["cell_id"])
        if cell["lineage"] not in lineages:
            raise ValueError(f"Unsupported lineage {cell['lineage']!r}; provide an explicit supported mapping.")
        previous = type_lineages.setdefault(cell["cell_type"], cell["lineage"])
        if previous != cell["lineage"]:
            raise ValueError("A cell_type cannot map to multiple lineages; refine the annotation or mapping.")
        expression = cell.get("expression")
        if not isinstance(expression, dict):
            raise ValueError("Every cell needs an expression gene-to-nonnegative-count map.")
        normalized = {}
        for gene, value in expression.items():
            if not isinstance(gene, str) or not gene.strip():
                raise ValueError("Expression gene names must be nonempty strings.")
            symbol = gene.strip() if exact_symbols else gene.strip().upper()
            if symbol in normalized:
                raise ValueError("Expression genes must be unique after case normalization.")
            if type(value) not in (int, float) or not math.isfinite(value) or value < 0:
                raise ValueError("Expression values must be finite nonnegative numbers, not booleans.")
            normalized[symbol] = float(value)
        checked.append(dict(cell, expression=normalized))
    return checked


def _rank_evidence(expression, panel, gene_sets):
    # Average ranks for ties; no arbitrary gene-name tie breaking.
    values = defaultdict(list)
    for gene, value in expression.items():
        if value > 0:
            values[value].append(gene)
    ranks, offset = {}, 0
    n_positive = sum(map(len, values.values()))
    for value in sorted(values):
        genes = values[value]
        rank = (offset + (len(genes) + 1) / 2) / n_positive
        ranks.update({gene: rank for gene in genes})
        offset += len(genes)
    result = {}
    for name, genes in gene_sets.items():
        overlap = sorted(set(genes) & panel)
        detected = [gene for gene in overlap if expression.get(gene, 0) > 0]
        score = sum(ranks.get(gene, 0) for gene in overlap) / len(overlap) if len(overlap) >= 3 else None
        result[name] = {
            "score": score, "assayed_genes": overlap, "detected_genes": detected,
            "signature_size": len(genes), "panel_coverage": len(overlap) / len(genes),
            "detected_fraction_of_assayed": len(detected) / len(overlap) if overlap else None,
            "status": "available" if score is not None else "insufficient_panel_overlap",
        }
    return result


def build_guidebook(cells: list[dict], context: dict, gene_sets: dict | None = None,
                    measured_evidence: dict | None = None) -> dict:
    """Build auditable per-cell action weights and per-type summaries.

    A diagnosis or intervention is passed to Jev as context, but changes these
    weights only through an explicit ``context_modifiers`` rule. Missing panel
    support remains null and cannot be interpreted as biological inactivity.

    With ``context.evidence_policy`` (v5, schema 3.0) the declared rules replace
    the global ACTION_SIGNATURE table and may use ``measured_evidence``: per-cell
    scores imported with a provenance manifest. Without a policy the result is
    the v4 guidebook.
    """
    c = validate_context(context)
    v3 = c["schema_version"] == "3.0"
    policy = c.get("evidence_policy")
    if measured_evidence is not None and policy is None:
        raise ValueError("Measured scores are used only through a declared evidence_policy; add one to the context.")
    ontology, profile, signature_source = None, None, None
    if v3:
        from ..v3.ontology import kinetics_for, load_platform, load_signatures
        kinetics_table, hazards, ontology, profile = kinetics_for(c)
        lineages = ontology["lineages"]
        platform_profile = load_platform(c["platform"])
    else:
        lineages = LINEAGES
    checked = _validate_cells(cells, lineages=lineages, exact_symbols=v3)
    if gene_sets is None:
        if v3:
            gene_sets, signature_source = load_signatures(c["organism"])
        elif c["organism"].casefold() not in ("human", "homo sapiens"):
            raise ValueError("Default signatures use human symbols. Supply reviewed gene_sets for another organism.")
        else:
            gene_sets = DEFAULT_GENE_SETS
    if not isinstance(gene_sets, dict) or not gene_sets:
        raise ValueError("gene_sets must be a nonempty name-to-gene-list map.")
    lung_baseline = c.get("tissue_profile") == "lung_adenocarcinoma"
    if lung_baseline:
        from ..v3.roi_processes import BASELINE_PROCESSES, lung_definitions, with_lung_processes
        if any(rule["evidence"] in BASELINE_PROCESSES for rule in (policy or {}).get("rules", [])):
            raise ValueError("The lung profile reserves hypoxia, glycolysis and autophagy for descriptive baseline RNA scores.")
        gene_sets = with_lung_processes(gene_sets)
    signatures = {}
    for name, genes in gene_sets.items():
        if not isinstance(name, str) or not name.strip() or not isinstance(genes, list) or not genes:
            raise ValueError("Each gene set needs a nonempty name and gene list.")
        if any(not isinstance(g, str) or not g.strip() for g in genes):
            raise ValueError("Gene-set symbols must be nonempty strings.")
        signatures[name] = sorted({gene.strip() if v3 else gene.strip().upper() for gene in genes})
    observed = {g for cell in checked for g in cell["expression"]}
    explicit_panel = "assayed_genes" in c
    panel = set(c.get("assayed_genes", observed))
    if not panel:
        raise ValueError("Declare assayed_genes when the expression matrix has no features.")
    if explicit_panel and observed - panel:
        raise ValueError("Expression contains genes outside context.assayed_genes.")
    hazard_mode = c["kinetics"]["mode"] == "hazard_per_hour"
    dt = c["time_step_hours"]
    if not v3:
        kinetics_table, hazards = load_kinetics() if hazard_mode else (None, None)
    scoring = c["scoring"]
    depth_mode = scoring["method"] in ("depth_conditioned_auc", "tiered_panel_auc")
    qc_fail = {cell["cell_id"] for cell in checked
               if depth_mode and sum(cell["expression"].values()) < scoring["min_transcripts"]}
    if depth_mode:
        population, references = score_population(checked, panel, signatures, dict(scoring, _qc_fail=qc_fail))
    rules = None
    if policy is not None:
        from ..v5 import evidence as v5_evidence
        v5_evidence.check_references(policy, signatures, measured_evidence)
        rules = v5_evidence.rule_index(policy, lineages)
        if measured_evidence is not None:
            measured, measured_references = v5_evidence.score_measured(checked, measured_evidence, scoring, qc_fail)
            for cell_id, scores in measured.items():
                population[cell_id].update(scores)
            references.update(measured_references)
    records, grouped, worst_case_burden = {}, defaultdict(list), 0.0
    for cell in sorted(checked, key=lambda x: x["cell_id"]):
        lineage = cell["lineage"]
        evidence = population[cell["cell_id"]] if depth_mode else _rank_evidence(cell["expression"], panel, signatures)
        if hazard_mode:
            weights = dict(hazards[lineage])
            can_kill = lineages[lineage]["can_kill"] if v3 else lineage == "T_CD8"
            if not (can_kill and c["recognition"]):
                weights.pop("KILL", None)
            if v3 and (not c["dynamics"]["movement_enabled"] or c["interaction_mode"] != "spatial"):
                weights.pop("MOVE", None)
            weights["REST"] = None  # residual; computed after conversion
        else:
            weights = deepcopy(BASE_WEIGHTS[lineage])
            if lineage == "T_CD8" and c["recognition"]:
                weights["KILL"] = .1
        # Overrides cannot create a lineage-incompatible action. This prevents
        # a typo or context modifier from making mature neurons divide.
        overrides = c["action_priors"].get(lineage, {})
        if set(overrides) - set(weights) or (hazard_mode and "REST" in overrides):
            raise ValueError(f"Action override is incompatible with lineage {lineage}, recognition licensing, or hazard mode (REST is residual).")
        weights.update(overrides)
        qc_gate = cell["cell_id"] in qc_fail
        # Declared alternative to freezing: the cell keeps its lineage hazards and no expression effect.
        baseline_only = qc_gate and scoring.get("qc_fail_policy") == "lineage_baseline"
        if qc_gate and not baseline_only:
            # Too few transcripts to say anything: the cell stays in the graph and only rests, visibly.
            weights = {"REST": None if hazard_mode else 1.0}
        prior_weights = dict(weights)
        audit = []
        if qc_gate:
            audit.append({"source": "qc_gate", "applied": True, "min_transcripts": scoring["min_transcripts"],
                          "assumption": ("Below min_transcripts the cell keeps its lineage baseline hazards without "
                                         "expression modulation; not evidence of average behavior."
                                         if baseline_only else
                                         "Below min_transcripts the cell is REST-only; not evidence of quiescence.")})
        for action, weight in list(weights.items()):
            rule = rules.get((lineage, action)) if rules is not None else None
            signature = ACTION_SIGNATURE.get(action) if rules is None else (rule["evidence"] if rule else None)
            if weight is None or baseline_only or signature not in evidence:
                continue
            if depth_mode:
                beta = beta_for(scoring, action)
                if rule is not None and rule["direction"] == "opposes":
                    beta = -beta
                multiplier, normaliser = expression_multiplier(evidence[signature], references[signature], beta)
                weights[action] = weight * multiplier
                audit.append({"action": action,
                              "source": "measured_score" if rule is not None and rule["kind"] == "measured_score" else scoring["method"],
                              "signature": signature,
                              "z": evidence[signature]["z"], "status": evidence[signature]["status"],
                              "reference": evidence[signature]["reference"], "beta": beta,
                              "normaliser": normaliser, "multiplier": multiplier,
                              "assumption": ("Bounded within-cell panel-rank heuristic; no population mean preservation or biological calibration"
                                  if evidence[signature].get("status") == "available_panel_heuristic" else
                                  "m = exp(beta*z)/mean_ref(exp(beta*z)); preserves the reference-group mean; uncalibrated beta"),
                              **({"evidence_rule": {k: rule[k] for k in ("kind", "direction", "rationale", "review_status")}}
                                 if rule is not None else {})})
                continue
            score = evidence[signature].get("score")
            if score is not None:
                multiplier = 1 + score
                weights[action] = weight * multiplier
                audit.append({"action": action, "source": "expression_rank_heuristic", "signature": signature,
                              "multiplier": multiplier, "assumption": "weight *= 1 + score; uncalibrated"})
        for index, rule in enumerate(c["context_modifiers"]):
            applies = lineage in rule["lineages"] and modifier_matches(rule, c) and weights.get(rule["action"]) is not None
            if applies:
                weights[rule["action"]] *= rule["multiplier"]
            audit.append({"source": "declared_context_modifier", "rule_index": index, "applied": applies,
                          "action": rule["action"], "multiplier": rule["multiplier"], "reason": rule["reason"]})
        if any(w is not None and not math.isfinite(w) for w in weights.values()):
            raise ValueError("Action weights overflowed; reduce prior or modifier magnitudes.")
        if hazard_mode:
            limit = c["kinetics"]["max_step_probability"]
            hazard_rows = {a: k for a, k in weights.items() if a != "REST"}
            # Gated actions (KILL, CLEAR_CORPSE) only enter the menu with a local target, so
            # the build-time guard covers the always-available actions; the kernel guards the
            # actual gated menu every step and preflight reports the gated worst case.
            ungated = {a: k for a, k in hazard_rows.items() if a not in GATED_ACTIONS}
            competing_risk_probabilities(ungated, dt, limit, where=f"Cell {cell['cell_id']!r} (ungated actions)")
            probabilities, burden = competing_risk_probabilities(hazard_rows, dt, float("inf"), where="")
            worst_case_burden = max(worst_case_burden, burden)
            actions = {a: {"weight": p, "probability": p, "step_probability": p,
                           "hazard_per_hour": weights[a] if a != "REST" else None,
                           "prior_hazard_per_hour": prior_weights[a] if a != "REST" else None,
                           "prior_weight": prior_weights[a] if a != "REST" else None,
                           "description": DESCRIPTIONS[a],
                           "provenance": "competing_risk_first_event: p_a = (1-exp(-sum(k)*dt)) * k_a/sum(k); REST = exp(-sum(k)*dt); uncalibrated anchors"}
                       for a, p in sorted(probabilities.items()) if p > 0}
        else:
            total = sum(weights.values())
            if not math.isfinite(total) or total <= 0 or weights["REST"] <= 0:
                raise ValueError("Finite action weights and a positive REST fallback are required.")
            actions = {a: {"weight": w, "prior_weight": prior_weights[a], "probability": w / total, "description": DESCRIPTIONS[a],
                           "provenance": "uncalibrated_assumed_preference_per_decision"}
                       for a, w in sorted(weights.items()) if w > 0}
        expression_total = sum(cell["expression"].values())
        if not math.isfinite(expression_total):
            raise ValueError("Expression total overflowed; supply finite counts within numeric range.")
        record = {"cell_type": cell["cell_type"], "lineage": lineage, "actions": actions,
                  "qc": "below_min_transcripts" if cell["cell_id"] in qc_fail else "pass",
                  "evidence": evidence, "weight_adjustments": audit,
                  "detected_genes": sum(v > 0 for v in cell["expression"].values()),
                  "expression_total": expression_total,
                  "local_gates_required": ["KILL requires a recognized, live malignant neighbor and effector competence",
                                           "CLEAR_CORPSE requires a neighboring corpse",
                                           "PROLIFERATE requires remaining living population capacity; there is no mechanics or space exclusion"]}
        records[cell["cell_id"]] = record
        grouped[cell["cell_type"]].append(record)
    by_type = {}
    for name, group in sorted(grouped.items()):
        by_type[name] = {
            "n_cells": len(group), "lineage": group[0]["lineage"],
            "actions": sorted({a for item in group for a in item["actions"]}),
            "signatures": {signature: {
                "mean_score": (sum(values) / len(values)) if values else None,
                "available_cells": len(values), "missing_cells": len(group) - len(values)}
                for signature in signatures
                for values in [[item["evidence"][signature]["score"] for item in group
                                if item["evidence"][signature]["score"] is not None]]},
        }
    result = {
        "schema_version": c["schema_version"], "context": c, "cells": records, "by_cell_type": by_type,
        "provenance": {
            "guidebook_version": "v2-guidebook-1", "context_sha256": _digest(c),
            "default_action_weights": deepcopy(BASE_WEIGHTS),
            "recognition_licensed_kill_weight": .1,
            "kinetics_mode": c["kinetics"]["mode"],
            "kinetics_version": kinetics_table["kinetics_version"] if hazard_mode else None,
            "kinetics_sha256": _digest(kinetics_table) if hazard_mode else None,
            "default_hazards_per_hour": deepcopy(hazards) if hazard_mode else None,
            "kinetics_review_status": kinetics_table["review_status"] if hazard_mode else None,
            "kinetics_worst_case_step_burden": worst_case_burden if hazard_mode else None,
            "kinetics_recommended_max_time_step_hours": (
                c["kinetics"]["max_step_probability"] * dt / worst_case_burden if hazard_mode and worst_case_burden > 0 else None),
            "input_sha256": _digest(checked), "gene_sets_sha256": _digest(signatures),
            "gene_sets": signatures, "assayed_genes": sorted(panel),
            "panel_source": "context.assayed_genes" if explicit_panel else "input_feature_union_incomplete_if_sparse",
            "score_method": ("depth_conditioned_recovery_auc_within_cell_type; z=probit(mid-rank percentile); m=exp(beta z)/mean_ref"
                             if depth_mode else
                             "mean_positive_expression_rank_with_undetected_assayed_genes_zero; minimum_overlap=3"),
            "scoring": deepcopy(scoring),
            "scoring_max_rank": max_rank_for(len(panel), scoring) if depth_mode else None,
            "qc_fail_cells": len(qc_fail),
            "scoring_coverage": ({name: dict(Counter(population[cid][name]["status"] for cid in population))
                                  for name in signatures} if depth_mode else None),
            "symbol_normalization": "uppercase; no orthology inference",
            "probability_semantics": "Uncalibrated heuristic action preferences conditional on the offered menu; not learned fate probabilities or rates.",
            "time_semantics": ("Per-hour hazards; first-event competing-risk discretisation per step (at most one event per cell per step); "
                               "rates are under-counted by about sum(k)*dt/2, bounded by kinetics.max_step_probability."
                               if hazard_mode else
                               "One preference distribution per decision; changing the decision interval changes the model and requires calibration."),
            "limitations": [
                "Expression is fixed baseline evidence; dynamic states are simulated, not remeasured.",
                "Exhaustion-associated and apoptosis-associated transcripts do not establish functional exhaustion or impending death.",
                "No disease or treatment name guarantees proliferation, killing, exhaustion, or therapeutic response.",
                "Enrichment and missing populations affect interactions and composition; no whole-tissue reconstruction is inferred.",
                "Default weights and expression/context multipliers are assumptions requiring experimental calibration.",
            ],
        },
    }
    if v3:
        provenance = result["provenance"]
        if lung_baseline:
            provenance["baseline_process_definitions"] = deepcopy(lung_definitions())
        provenance.update(
            guidebook_version="v3-guidebook-1", default_action_weights=None,
            recognition_licensed_kill_weight=None,
            symbol_normalization="exact case-preserved symbols; no runtime orthology inference",
            ontology_version=c["ontology_version"], ontology_sha256=_digest(ontology),
            ontology_hashes=ontology["hashes"], lineage_rules=deepcopy(lineages),
            signature_source=signature_source or {"source": "explicit_user_gene_sets", "review_status": "investigator_declared"},
            platform_profile=platform_profile, tissue_profile=profile,
            beta_table=kinetics_table.get("beta_by_action", {}),
            coverage_warnings={name: "fewer_than_half_signature_genes_assayed"
                               for name, genes in signatures.items() if len(set(genes) & panel) / len(genes) < .5},
            unexpected_lineages=sorted({cell["lineage"] for cell in checked} - set(profile["expected_lineages"])) if profile else [],
        )
        if depth_mode:
            provenance["scoring_reference_coverage"] = {
                name: dict(Counter(population[cid][name].get("reference") or population[cid][name]["status"]
                                   for cid in population)) for name in signatures}
        if scoring["method"] == "tiered_panel_auc":
            provenance["score_method"] = "tiered_panel_auc_v1: sample/type/depth, then sample/type, then bounded within-cell random-gene rank reference"
            provenance["limitations"].append("The panel-only fallback is a weak heuristic, not a calibrated cell-type percentile; its multiplier does not preserve a population mean.")
        for record in records.values():
            record["lineage_rules"] = deepcopy(lineages[record["lineage"]])
            record["local_gates_required"][-1] = "PROLIFERATE is subject to declared local crowding and living population capacity."
            if "PROLIFERATE" in record["actions"]:
                record["actions"]["PROLIFERATE"]["description"] = "Attempt one daughter cell with declared radius, local crowding and soft repulsion."
        if policy is not None:
            provenance.update(
                guidebook_version=v5_evidence.GUIDEBOOK_VERSION, evidence_policy=deepcopy(policy),
                evidence_policy_sha256=_digest(policy),
                evidence_policy_semantics="Declared rules replace the v4 action-to-signature table; one evidence source per "
                                          "lineage and action; gates, kinetics, beta and the multiplier law are unchanged.",
                measured_scores=sorted(measured_evidence["scores"]) if measured_evidence is not None else [])
            if measured_evidence is not None:
                # What the provider is told about each imported score; the full manifest stays in the bundle.
                provenance["measured_definitions"] = dict(
                    scores={name: {k: spec[k] for k in ("method", "description", "genes_scored", "n_genes_set", "caveat")
                                   if spec.get(k) is not None}
                            for name, spec in sorted(measured_evidence["scores"].items())},
                    **({"caveat": measured_evidence["caveat"]} if measured_evidence.get("caveat") else {}))
                provenance["measured_coverage"] = {
                    name: dict(Counter(population[cid][name]["status"] for cid in population))
                    for name in sorted(measured_evidence["scores"])}
                provenance["limitations"].append(
                    "Measured scores were computed outside the simulator from the same t0 counts; their definitions and "
                    "limitations are those of the declared manifest, and they are standardised within sample and type here.")
    return result
