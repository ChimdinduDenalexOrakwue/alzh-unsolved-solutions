#!/usr/bin/env python3
"""Minimal Colab GPU smoke test (zero PII, zero local paths)."""
import platform
import subprocess
import sys

print("PYTHON:", sys.version.split()[0])
print("PLATFORM:", platform.platform())

res = subprocess.run(
    ["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv"],
    capture_output=True,
    text=True,
)
print("NVIDIA_SMI_RC:", res.returncode)
print(res.stdout.strip() if res.returncode == 0 else res.stderr.strip())

try:
    import torch
    print("TORCH_VERSION:", torch.__version__)
    print("CUDA_AVAILABLE:", torch.cuda.is_available())
    if torch.cuda.is_available():
        props = torch.cuda.get_device_properties(0)
        print("TORCH_DEVICE:", props.name)
        print("TORCH_VRAM_GB:", round(props.total_memory / (1024**3), 2))
        x = torch.randn(512, 512, device="cuda")
        y = (x @ x.T).mean().item()
        print("CUDA_MATMUL_OK:", round(y, 6))
except Exception as e:
    print("TORCH_ERR:", e)
