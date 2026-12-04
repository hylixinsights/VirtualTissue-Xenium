# Genes and biological processes in the selected ROI

Open the offline catalog and choose a region on the map or in the list. The original cell type and lineage counts, signature coverage and local gene detections update with the choice. Expand a signature to view its genes.

```sh
vtx6 roi-catalog sample.json regions.html --context lung_context.json --cells-per-roi 1000
vtx6 select-roi sample.json region.selection.json region.json --context lung_context.json
vtx6 roi-catalog region.json prepared-region.html
```

Set the target number of cells before opening the picker. The default is 1,000. Each center takes the closest measured centroids in its sample/input field. Ties resolve by cell ID. Small fields use all available cells and carry the `undersized` flag. A link of the form `regions.html#roi_…` opens a specific catalog candidate. A link to the plain HTML initially leaves the choice open.

The first catalog shows the positive RNA counts for each gene and the signature genes detected in the candidate region. If you supply custom definitions with `--gene-sets`, use the same file for both commands. Raw files with an embedded lung context can use it directly. To inspect an existing prepared bundle, pass the bundle directly to `roi-catalog`. A new catalog generated from the prepared selection shows its fitted scores and action rules. Selecting a smaller population can change the reference distribution.

Each signature lists the number of genes in its definition, matching input features, detected genes, cells with any detected member per lineage, cells with a raw score, cells with a normalized score and the count of cells whose starting action hazard was changed by this evidence. “Detected” means a strictly positive count in the supplied expression layer. A gene can be assayed and contribute zero counts locally. With an inferred feature list, the status of omitted genes is unknown. For an externally imported score, its manifest supplies the original scoring inputs. Missing gene names or total membership are displayed as unknown. The counts of changed hazards describe the initial rulebook, before spatial gating or event sampling.

## Descriptive programs in human lung adenocarcinoma

The `lung_adenocarcinoma` tissue profile scores three simultaneous baseline RNA programs per cell using the chosen scoring method and its configured overlap, QC and reference requirements. Their normalized scores and support status are in the prepared guidebook and in the ROI summaries. These are descriptive readouts. Event probabilities are driven by separately declared action evidence and timing rules. RNA enrichment alone cannot measure oxygen tension, glycolytic rate or autophagic flux.

| Program | Versioned human definition | Genes |
| --- | --- | ---: |
| Hypoxia | Packaged V5 Hallmark membership, MSigDB v7.0 | 200 |
| Glycolysis | MSigDB Hallmark, M5937 | 200 |
| Autophagy | MSigDB GOBP macroautophagy, GO:0016236 | 365 |

Membership of the two added definitions was retrieved on 2026-12-03 and ships in `v3/data/signatures/lung_processes_v6.json`. Human genes use exact-case symbols. Membership and measured counts are available offline. Sources and attribution are recorded with the signatures. [MSigDB Hallmark hypoxia](https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/HALLMARK_HYPOXIA) · [MSigDB Hallmark glycolysis](https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/HALLMARK_GLYCOLYSIS) · [MSigDB macroautophagy](https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/GOBP_MACROAUTOPHAGY)
