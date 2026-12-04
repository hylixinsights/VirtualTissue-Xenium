# Run v6.1.2 on an NVIDIA server

Use an existing Python 3.12 environment with CUDA-enabled PyTorch, or run the example below in a GPU container. The example uses NVIDIA's 25.11 PyTorch image, which includes Python 3.12. Select an image supported by the server's GPU and driver. [NVIDIA PyTorch release notes](https://docs.nvidia.com/deeplearning/frameworks/pytorch-release-notes/rel-25-11.html) · [DGX Spark container example](https://build.nvidia.com/spark/multi-modal-inference/instructions)

## Start a container

Run these commands on the host from the tagged checkout's `v6` directory. Set `LAYA_CHECKPOINT` to the downloaded `multilingual` directory as described in the [quickstart](../README.md). Choose a writable location for results.

```sh
export RESULTS="$PWD/runs"
mkdir -p "$RESULTS"
docker run --rm -it --gpus all --ipc=host \
  -v "$PWD:/project:ro" -v "${LAYA_CHECKPOINT:?Set LAYA_CHECKPOINT first}:/model:ro" \
  -v "$RESULTS:/runs" -e LAYA_CHECKPOINT=/model \
  nvcr.io/nvidia/pytorch:25.11-py3 bash
```

## Install and check the GPU

Inside the container, check GPU access before installing. Copy the source into writable scratch space for the build. Keep the checkout, input files and weights on their read-only mounts.

```sh
python -c 'import sys, torch; assert (3, 12) <= sys.version_info[:2] < (3, 14); assert torch.cuda.is_available(); print(torch.__version__, torch.cuda.get_device_name())'
project_dir="$(mktemp -d)"
cp -R /project/src /project/pyproject.toml /project/README.md /project/LICENSE "$project_dir/"
python -c 'import torch; print("torch==" + torch.__version__)' > "$project_dir/torch.txt"
python -m pip install -c "$project_dir/torch.txt" "$project_dir[laya]"
vtx6 --version
```

Use the synthetic example to check that the server can run the entire pipeline. The output directory is unique and persists on the host after the container exits.

```sh
export HF_HUB_OFFLINE=1
run_dir="$(mktemp -d /runs/laya-demo.XXXXXX)"
vtx6 prepare /project/examples/synthetic_lung/cells.json /project/examples/synthetic_lung/context.json "$run_dir/prepared.json"
vtx6 inspect "$run_dir/prepared.json" --decision-interval-hours 0.25
vtx6 run "$run_dir/prepared.json" "$run_dir/simulation" --device cuda --horizon-hours 6 --seed 21
echo "$run_dir/simulation"
```

Check `simulation/report.json` for `completed: true`, `model.device: "cuda"`, the GPU name in `model.runtime.gpu` and a positive `usage.local_inference_calls`. The engine stops if Laya changes to a different device. On a headless server, copy the simulation directory to your computer and open `replay.html`. This procedure was exercised on CPU and Apple Silicon with the same checkpoint. CUDA execution needs verification on the target server.

For your own prepared input, also mount its directory at `/data:ro` when starting the container. Pass `/data/prepared.json` to `inspect`, `run` or `ensemble`. When preparing H5AD on the server, use the `[laya,xenium]` extras in the install command. [Own-data instructions](../examples/v6/luad/README.md)
