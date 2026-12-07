"""Bound artifact size and record SHA256 hashes without uploading input matrices."""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

root = Path(sys.argv[1])
root.mkdir(parents=True,exist_ok=True)
files = sorted(p for p in root.rglob("*") if p.is_file() and "input" not in p.relative_to(root).parts and p.name != "manifest.json")
if sum(p.stat().st_size for p in files) > 20 * 1024**2:
    raise SystemExit("Artifact output exceeds 20 MiB cap")
commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=False).stdout.strip()
manifest = {"commit": commit or "uncommitted-local",
            "github_run_id": os.environ.get("GITHUB_RUN_ID"),
            "files": [{"path": str(p.relative_to(root)), "bytes": p.stat().st_size,
                       "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in files]}
(root/"manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
print(f"Artifact manifest: {len(files)} files, {sum(p.stat().st_size for p in files)} bytes")
