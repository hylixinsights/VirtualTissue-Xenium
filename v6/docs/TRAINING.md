# Specializing Laya with Xenium samples

The pilot uses the pretrained checkpoint. Expression, location and cell type provide the initial state. A single slide does not tell which action each cell took afterwards. A first fine-tune can teach Laya expert criteria for accepting or deferring an opportunity. Biological durations stay in the simulator and can be assessed separately by sensitivity analysis.

1. **Set aside the evaluation material before the review.** When other samples exist, split patients into training and evaluation before selecting ROIs. With LUAD3 alone, reserve spatially separate regions with no overlapping neighborhoods. Keep all seeds, steps and descendants of a region in the same group. Label that result as an internal evaluation of the specimen.
2. **Export cases from each region.** Each line holds the same state and question shown to the model, an empty choice (`gold.behavior`) and the origin. The reviewer receives the cases without Laya's answers. Also sample rare lineages and different kinds of opportunity.
3. **Curate.** For each interpretable case, fill in `reviewer` and give `gold.behavior` exactly one of the names listed in `questions.behavior.criteria`. Use `REST` to defer the opportunity. Keep `null` when the evidence is insufficient. Record the reviewers' criteria and disagreements. The training export checks the options, verifies that the state was not altered and omits unanswered cases. The review file keeps the link to the cell, while the training file contains only the state, the question and the label.
4. **Start by training only the decision layer.** Use training and evaluation cases reviewed separately. Laya computes the loss against the reviewed options. A computer with a GPU and the local weights is enough. Use new folders so the original checkpoint can be reproduced.
5. **Compare the two checkpoints before adopting the new one.** On the held-out set, measure agreement by lineage and kind of opportunity and, if there are enough cases, compare Brier score and calibration. Also compare replays on the same ROIs, parameters and seeds, including opportunities offered, fraction accepted, divisions and intervals between mitoses. Agreement with the reviewers evaluates the learned criterion. Accuracy on future biological events requires independent temporal observations.

Below, `/runs/train` and `/runs/eval` are two regions separated beforehand. Between the first two pairs of commands, edit the review files to add the labels. The training output directory must be writable.

```sh
vtx6 review-cases /runs/train /runs/review-train.jsonl
vtx6 review-cases /runs/eval /runs/review-eval.jsonl

vtx6 training-set /runs/review-train.jsonl /runs/train.jsonl
vtx6 training-set /runs/review-eval.jsonl /runs/eval.jsonl

HF_HUB_OFFLINE=1 laya-train --dry-run --base "$LAYA_CHECKPOINT" --data /runs/train.jsonl \
  --max-len 2048 --head-max-len 256

HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 laya-train \
  --base "$LAYA_CHECKPOINT" --out /models/laya-luad-reviewed \
  --data /runs/train.jsonl --eval /runs/eval.jsonl \
  --device cuda --freeze-encoder --loss soft-ce --seed 21 \
  --max-len 2048 --head-max-len 256

vtx6 run /data/prepared.json /runs/luad24-reviewed \
  --checkpoint /models/laya-luad-reviewed --horizon-hours 24 --seed 21
```

Even with a specialized checkpoint, the model can only answer the process opportunity that the simulator offered. Expert labels describe decision preferences. Timing measurements or experimental outcomes obtained later must keep their own provenance. [Documentation of the Laya version used](https://pypi.org/project/laya/0.4.14/)
