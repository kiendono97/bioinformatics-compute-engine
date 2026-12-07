"""Dispatch fixed commands without executing config text as code or shell."""
import json
import os
from pathlib import Path
import subprocess


def public_file(value):
    if not isinstance(value, str): raise ValueError("Input path must be text")
    root = Path("public-inputs").resolve()
    path = Path(value).resolve()
    if root not in path.parents or not path.is_file() or path.stat().st_size > 100*1024**2:
        raise ValueError("Use existing files <=100 MiB under public-inputs/")
    return str(path)


def main():
    task = os.environ.get("COMPUTE_TASK", "smoke")
    if task == "smoke":
        subprocess.run(["bash", "scripts/smoke.sh"], check=True)
        return
    if task != "public-analysis" or os.environ.get("PUBLIC_CONFIRMED") != "true":
        raise ValueError("Public analysis requires explicit public-data confirmation")
    path = Path(os.environ.get("COMPUTE_CONFIG", "examples/public-analysis.json")).resolve()
    if Path.cwd().resolve() not in path.parents or not path.is_file() or path.stat().st_size > 65536:
        raise ValueError("Config must be a repository JSON file <=64 KiB")
    config = json.loads(path.read_text())
    allowed = {
        "bulk": {"matrix", "metadata", "reference", "treatment", "method"},
        "microarray": {"matrix", "metadata", "reference", "treatment"},
        "gsea": {"ranks", "gmt"}, "peaks": {"bed", "tss", "genome"}, "qc": {"matrix"}}
    module = config.get("module")
    if module not in allowed or set(config) != allowed[module] | {"module"}:
        raise ValueError("Config fields do not match a supported module")
    args = []
    for name in sorted(allowed[module]):
        value = config[name]
        if not isinstance(value, str) or not value or len(value) > 4096 or "\n" in value:
            raise ValueError("Config values must be nonempty text")
        if name in {"matrix", "metadata", "ranks", "gmt", "bed", "tss"}: value = public_file(value)
        args.extend(["--"+name, value])
    if module == "qc":
        command = ["python", "scripts/qc.py", *args, "--out", "results/analysis"]
    else:
        command = ["Rscript", "scripts/run.R", "--module", module, *args, "--out", "results/analysis"]
    subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
