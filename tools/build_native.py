"""Compile the standalone audited CPU/CUDA readout against the installed tmol headers."""

import argparse
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parents[1] / "native"


def build(out, cuda, arch=None, review=False):
    root = Path(importlib.util.find_spec("tmol").origin).resolve().parents[1]
    out.mkdir(parents=True, exist_ok=True)
    includes = ["-I" + str(root), "-I" + str(root / "tmol/extern")]
    if cuda:
        import torch

        if arch is None:
            arch = "".join(map(str, torch.cuda.get_device_capability()))
        nvcc = shutil.which("nvcc") or str(
            Path(os.environ.get("CUDA_HOME", "/usr/local/cuda")) / "bin/nvcc"
        )
        cmd = [
            nvcc,
            "-O3",
            "-std=c++17",
            "--shared",
            "-Xcompiler=-fPIC",
            "-arch=sm_" + arch,
            *includes,
            str(HERE / "direct.cu"),
        ]
    else:
        cmd = [
            os.environ.get("CXX", "c++"),
            "-O3",
            "-std=c++17",
            "-shared",
            "-fPIC",
            *includes,
            str(HERE / ("selected_fp64.cpp" if review else "direct.cpp")),
        ]
    target = out / (
        "review_cpu.so" if review else "direct_cuda.so" if cuda else "direct_cpu.so"
    )
    with tempfile.TemporaryDirectory(dir=out) as temp:
        output = Path(temp) / target.name
        subprocess.run([*cmd, "-o", str(output)], check=True)
        output.replace(target)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cuda", action="store_true")
    ap.add_argument("--arch", help="CUDA SM version, e.g. 86 or 120")
    args = ap.parse_args()
    build(args.out, False)
    build(args.out, False, review=True)
    if args.cuda:
        build(args.out, True, args.arch)
