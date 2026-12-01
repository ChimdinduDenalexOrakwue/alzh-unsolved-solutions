import subprocess, sys, torch
print("PY:", sys.version.split()[0], "TORCH:", torch.__version__, "CUDA:", torch.cuda.is_available())
if torch.cuda.is_available():
    p = torch.cuda.get_device_properties(0)
    print("GPU:", p.name, f"VRAM_GB={p.total_memory/1e9:.2f}")
    x = torch.randn(512, 512, device="cuda")
    print("MATMUL_OK:", float((x @ x.T).mean().item()))
res = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv"], capture_output=True, text=True)
print(res.stdout.strip())
