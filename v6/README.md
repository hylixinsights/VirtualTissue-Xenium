# VirtualTissue-Xenium 6.1.2 with local Laya

Simulate a segmented human lung adenocarcinoma region in biological hours. The simulator uses each cell’s lineage, local neighbors and eligible RNA evidence to offer an event. Laya accepts or defers the event using a local checkpoint. Accepted cell-cycle entry starts a clock before division.

Start with the 12 invented cells below. The demo exercises the complete workflow, from preparing counts and coordinates to opening a replay. The demo uses the public weights linked below and runs offline once installed.

## Install the Laya engine

Use Python 3.12 and a separate environment for v6. The commands below assume a shell on macOS or Linux.

```sh
git clone --depth 1 --branch v6.1.2 https://github.com/hylixinsights/VirtualTissue-Xenium.git
cd VirtualTissue-Xenium/v6
python3.12 -m venv .venv
source .venv/bin/activate
```

Install PyTorch for the machine where the simulation will run. On an Apple Silicon Mac with macOS 14 or later, the following build supports CPU and MPS.

```sh
python -m pip install 'torch==2.15.0'
```

On a Linux CPU server, use the CPU wheel.

```sh
python -m pip install 'torch==2.15.0' --index-url https://download.pytorch.org/whl/cpu
```

On an NVIDIA server, install the PyTorch CUDA wheel for your driver in the active environment. If a server environment or PyTorch container already supplies CUDA-enabled PyTorch and Python 3.12, use its Python directly and skip virtual environment creation. Check GPU access from that same Python before continuing. [PyTorch installation selector](https://pytorch.org/get-started/locally/)

```sh
python -c 'import torch; assert torch.cuda.is_available(), "CUDA unavailable"; print(torch.__version__, torch.cuda.get_device_name())'
```

From the `v6` directory, install VirtualTissue and Laya 0.4.14 while preserving the selected Torch build. The synthetic demo and prepared JSON inputs use the `laya` extra. For Xenium H5AD preparation use `.[laya,xenium]` in the same command.

```sh
torch_constraint=$(mktemp)
python -c 'import torch; print("torch==" + torch.__version__)' > "$torch_constraint"
python -m pip install -c "$torch_constraint" '.[laya]'
vtx6 --version
```

## Download the checkpoint once

The public multilingual Laya checkpoint is about 678 MB. Choose a writable destination. On an offline server, copy the downloaded folder with all its contents from a connected machine. The checkpoint is distributed by Convai Innovations under Apache-2.0. [Checkpoint files and license](https://huggingface.co/convaiinnovations/laya/tree/7b928d828b7b0e022f929d9bd2e44165aa270148/multilingual)

```sh
weights_dir="$HOME/.cache/virtualtissue/laya"
hf download convaiinnovations/laya --revision 7b928d828b7b0e022f929d9bd2e44165aa270148 \
  --include 'multilingual/*' --local-dir "$weights_dir"
export LAYA_CHECKPOINT="$weights_dir/multilingual"
export HF_HUB_OFFLINE=1
```

Use `--device cpu` in the demo, `--device cuda` on the GPU server, or `--device mps` on a Mac where `python -c 'import torch; print(torch.backends.mps.is_available())'` returns `True`. For a server job, set `LAYA_CHECKPOINT` inside the job environment and choose a fresh writable output directory on persistent storage.

## Run the synthetic example

From the `v6` directory, choose a fresh writable output directory. Set `device=cpu` for a first run, `device=mps` on Apple Silicon or `device=cuda` on an NVIDIA server. You can point `run_dir` at a mounted results directory.

```sh
device=cpu
run_dir="$(mktemp -d "${TMPDIR:-/tmp}/vtx6-demo.XXXXXX")"
vtx6 prepare examples/synthetic_lung/cells.json examples/synthetic_lung/context.json "$run_dir/prepared.json"
vtx6 inspect "$run_dir/prepared.json" --decision-interval-hours 0.25
vtx6 run "$run_dir/prepared.json" "$run_dir/simulation" --device "$device" --seed 21 --horizon-hours 6
echo "$run_dir/simulation"
```

On the reference CPU run, `report.json` recorded 24 completed steps, six Laya decisions and zero HTTP attempts. Look at `completed`, `model.device`, `usage.local_inference_calls` and `usage.laya_cell_decisions` to verify your own run. Open `replay.html` to see the tissue, and keep the neighboring `replay_frames/` directory when copying it from a server. `readouts.csv` contains the trajectories and `config.json` records the engine version and run settings.

For a notebook, install the `notebook` extra in the same environment and open the [synthetic Laya notebook](examples/synthetic_lung/laya_quickstart.ipynb). It can also export the replay for download from a remote Jupyter session.

```sh
python -m pip install -c "$torch_constraint" '.[laya,notebook]'
jupyter lab examples/synthetic_lung/laya_quickstart.ipynb
```

## Use a server or your own sample

For a server with CUDA-enabled PyTorch, run the same example using `device=cuda`. On a DGX Spark, follow the [GPU container instructions](docs/SERVER.md) for a read-only project mount and a writable results mount.

Use the [own-data guide](examples/v6/luad/README.md) for an annotated H5AD, the study-specific LUAD3 extractor or a previously prepared bundle. The [ROI guide](docs/ROI.md) explains signature support and region selection. For a multi-seed run on a prepared bundle:

```sh
vtx6 ensemble /data/prepared.json /runs/ensemble-01 --device cuda \
  --horizon-hours 24 --decision-interval-hours 0.25 --seeds 21 22 23
```

Each seed has its own report, readouts and replay. Check the ensemble's `report.json` for completion. Seed-to-seed variability describes the selected region. The kinetic rates and 18–36 h default cycle duration are exploratory assumptions. Biological prediction requires independent time-resolved observations. See the [reviewed settings and comparison controls](docs/CORRECTIONS_6.1.1.md) and [local training guide](docs/TRAINING.md).

## Software and model attribution

The simulator is distributed under the [MIT license](LICENSE). The bundled gene signatures retain source and license information in the [signature data](src/virtualtissue_xenium/v3/data/signatures). Cite the dataset and model used for each study. [Laya 0.4.14](https://pypi.org/project/laya/0.4.14/) · [Multilingual checkpoint](https://huggingface.co/convaiinnovations/laya/tree/7b928d828b7b0e022f929d9bd2e44165aa270148/multilingual)
