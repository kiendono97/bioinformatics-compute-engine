"""Inventory actual outputs; missing and failed tests are never null results."""
import csv, gzip, hashlib, json, os
from pathlib import Path

root = Path("results")
root.mkdir(exist_ok=True)
if not (root / "status.tsv").exists():
    (root / "status.tsv").write_text("dataset\tstatus\n" + os.getenv("SERIES", "unknown") + "\tfailed: process did not write final status; inspect job logs\n")
records = []
for p in sorted(root.rglob("*")):
    if not p.is_file():
        continue
    if p.name.endswith("error.txt"):
        records.append({"path": str(p.relative_to(root)), "status": "failed", "reason": p.read_text()})
    elif p.name == "not_tested.tsv" or p.name == "pathways_not_tested.tsv":
        rows = list(csv.DictReader(p.open(), delimiter="\t"))
        state = "failed" if any(r.get("status") == "failed" for r in rows) else "missing"
        records.append({"path": str(p.relative_to(root)), "status": state, "reason": p.read_text()})
    elif p.name == "differential.tsv":
        records.append({"path": str(p.relative_to(root)), "status": "tested", "reason": "Interpret effect, CI and FDR together; nonsignificant does not demonstrate equivalence"})
    elif p.name == "gsea.tsv":
        records.append({"path": str(p.relative_to(root)), "status": "tested", "reason": "NES and pathway FDR available"})
with (root / "outcomes.tsv").open("w") as f:
    w = csv.DictWriter(f, fieldnames=["path", "status", "reason"], delimiter="\t")
    w.writeheader(); w.writerows(records)
if any(r["status"] == "failed" for r in records):
    status = root / "status.tsv"
    with status.open("a") as f:
        f.write(os.getenv("SERIES", "unknown") + "\tpartial_failed: inspect outcomes and job logs\n")
manifest = {"schema_version": 1, "commit": os.getenv("GITHUB_SHA"), "run_id": os.getenv("GITHUB_RUN_ID"),
            "series": os.getenv("SERIES"), "species_and_design_pooling": False,
            "state_labels": "exploratory fixed markers; composition and within-state expression separated",
            "outcomes": records, "files": []}
# Deterministic gzip then checksums of exactly the uploaded files.
for p in sorted(root.rglob("*.tsv")):
    if p.name == "status.tsv":
        continue
    with p.open("rb") as src, (p.with_suffix(p.suffix + ".gz")).open("wb") as out:
        with gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as gz:
            while b := src.read(1024 * 1024): gz.write(b)
    p.unlink()
for p in sorted(root.rglob("*")):
    if p.is_file() and p.name not in {"manifest.json", "SHA256SUMS.txt"}:
        manifest["files"].append({"path": str(p.relative_to(root)), "bytes": p.stat().st_size,
                                  "sha256": hashlib.sha256(p.read_bytes()).hexdigest()})
(root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
with (root / "SHA256SUMS.txt").open("w") as f:
    for p in sorted(root.rglob("*")):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            f.write(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(root)}\n")
print(json.dumps({"series": manifest["series"], "outcomes": [{"path": r["path"], "status": r["status"]} for r in records]}, indent=2))
if any(r["status"] == "failed" for r in records):
    raise SystemExit(1)
