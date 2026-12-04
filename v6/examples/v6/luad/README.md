# Run a lung adenocarcinoma region from your own data

Run the commands from the `v6` directory after installing the `xenium` and `laya` extras and setting `LAYA_CHECKPOINT` as described in the [installation guide](../../../README.md). The simulation supports human lung adenocarcinoma modeled as segmented Xenium cells with spatial interactions, hourly hazards and no simulated intervention. Use fresh output paths.

## An annotated Xenium region in AnnData

Start with an H5AD containing one region from your specimen. Give each cell a unique ID in `obs_names` and each assayed gene a unique symbol in `var_names`. Provide finite, nonnegative expression counts in `X` or a named layer, measured coordinates in `obsm["spatial"]`, and a reviewed cell type and supported model lineage for each cell.

```sh
mkdir -p runs/my-lung
cp examples/v6/luad/context.json runs/my-lung/context.json
```

Edit the copied context to describe your specimen and sampling design. Review the scoring settings, cell recognition assumption and interaction distance. The template sets `recognition` to false and uses lineage baseline hazards for cells below its transcript threshold.

```sh
vtx6 prepare /path/to/region.h5ad runs/my-lung/context.json runs/my-lung/prepared.json \
  --cell-type-key cell_type --lineage-key lineage --layer counts
```

Change the column and layer names to match your file. Omit `--layer counts` when counts are in `X`. If coordinates need conversion to micrometres, set `--coordinate-scale` to the conversion factor. If you have cell types alone, replace `--lineage-key lineage` with `--lineage-map /path/to/reviewed-map.csv` containing `cell_type,lineage` columns. The default preparation limit is 1,000 cells. If you deliberately prepare a larger region, set `--max-cells` during preparation and a `--max-population` during simulation that accommodates starting cells and growth.

## Extract an ROI from the validated LUAD3 study files

The study-specific extractor expects the following three files in one directory.

- `LUAD3_TLS_GO20_UCell.h5ad` with the original LUAD3 schema. It reads the `purified_raw` layer, `obsm["spatial"]` coordinates declared in micrometres, unique cell IDs matching `obs["cell_id"]`, unique gene symbols, original `cell_type`, TLS annotations, `go20_scored`, the score columns and the `uns["go20_gene_sets"]` and `uns["go20_scoring"]` provenance tables. It uses supplied `lineages` or `lineage` annotations when present and otherwise uses this example’s reviewed mapping.
- `h5ad_validation.json` with a `sha256` field holding the expected checksum of the H5AD.
- `cell_boundaries.csv` with columns `cell_id,vertex_x,vertex_y` in that order. Vertices join to cells by exact ID.

```sh
DATA=/path/to/LUAD3
OUT=runs/luad3
PROFILE=examples/v6/luad
mkdir -p "$OUT"
python -m examples.v6.luad.build_inputs catalog --data "$DATA" --grid-um 1000 \
  --output "$OUT/fields.json"
```

Choose an occupied field listed in `fields.json`. The example below uses `W5_2`. Use the same grid width to extract the field. Then create an offline selector with candidate regions of up to 1,000 cells.

```sh
python -m examples.v6.luad.build_inputs select --data "$DATA" --grid-um 1000 \
  --region W5_2 --output "$OUT/object.json"
vtx6 roi-catalog "$OUT/object.json" "$OUT/roi.html" --context "$PROFILE/context.json" \
  --cells-per-roi 1000 --grid-um 500 --max-candidates 50
```

Open the generated `roi.html`, choose a candidate, and save its selection JSON as `runs/luad3/region.selection.json`. On a headless server, copy the HTML to your computer, then return the saved JSON to that path on the server. The extractor’s `object.selection.json` records membership of the entire source field. The HTML download records the specific candidate to pass to the next command. Keep the source object and catalog context together.

```sh
vtx6 select-roi "$OUT/object.json" "$OUT/region.selection.json" "$OUT/prepared.json" \
  --context "$PROFILE/context.json" --evidence-policy "$PROFILE/evidence_policy_go20.json"
```

The GO20 policy expects the matching imported UCell scores and provenance. Its links from scores to simulated actions are modeling assumptions specific to this example. For other specimens, use the AnnData workflow above and review any evidence policy against the scores you actually measured.

## Run a prepared bundle

Set `BUNDLE` to the JSON created by either workflow or supplied by a collaborator. Inspect the cell count, evidence coverage and step guard at the intended decision interval, then run with the local checkpoint. The example runs one simulated hour on CPU. Set `--device cuda` on a CUDA server or `--device mps` on a supported Apple GPU.

```sh
BUNDLE=runs/my-lung/prepared.json
vtx6 inspect "$BUNDLE" --decision-interval-hours 0.25
vtx6 run "$BUNDLE" runs/my-lung/run-01 --checkpoint "$LAYA_CHECKPOINT" \
  --device cpu --horizon-hours 1 --decision-interval-hours 0.25 --seed 21
```

By default, the model initializes eligible cells labeled `Tumor_proliferating` as already cycling. If your sample uses other labels, set `initial_cycling_cell_types` to a reviewed label-to-fraction mapping in a JSON file and pass it with `--cycle-config`. Use `{"initial_cycling_cell_types": {}}` to start with no cells already cycling.

Use a shorter interval if the step guard requires it. Open the generated `replay.html` alongside its `replay_frames/` directory, or read `report.json` and `readouts.csv` on the server. Cell identities, coordinates and baseline expression come from the input. Later divisions, deaths and lineage counts are simulated outcomes conditioned on the chosen region, assumptions and seed.
