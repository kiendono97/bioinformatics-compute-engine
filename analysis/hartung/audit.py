"""Fetch the Hartung supplements, inventory each sheet and verify the GEO comparator."""
import csv
import hashlib
import re
import subprocess
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import openpyxl

out = Path("hartung-audit")
out.mkdir(exist_ok=True)
base = "https://media.springernature.com/full/springer-static/esm/art%3A10.1007%2Fs00204-026-04574-x/MediaObjects/204_2026_4574_MOESM"
files = [
    ("Hartung_S1.xlsx", base + "1_ESM.xlsx", "9b1ad7b56553eb5f995043216da9f2fe1dd839480226b05a8355b36cf847bcf9"),
    ("Hartung_S2.docx", base + "2_ESM.docx", "e8cbb96af3e92c8aca28527a985747728fc85987b4385fa841fe91ef60591eb9"),
    ("GSE315350_counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315350/suppl/GSE315350_raw_counts_All_Samples.csv.gz", "21cea5c45da4da08902ad5471e8b63a86355c68b97a1ea900cf1eff2ef22450c"),
]
with (out / "inputs.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["file", "url", "sha256"])
    for name, url, sha in files:
        local = out / name
        subprocess.run(["curl", "-fsSL", "--retry", "3", "--max-time", "100", "-o", str(local), url], check=True)
        if hashlib.sha256(local.read_bytes()).hexdigest() != sha:
            raise ValueError(f"Source revision changed: {name}")
        w.writerow([name, url, sha])

wb = openpyxl.load_workbook(out / "Hartung_S1.xlsx", read_only=True, data_only=True)
with (out / "hartung-targets.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["sheet", "rows", "gene", "published_log2FC", "published_p_adjust", "status"])
    for sheet in wb:
        # The published workbook incorrectly declares each used range as A1.
        sheet.reset_dimensions()
        rows = iter(sheet.values)
        if tuple(next(rows))[:3] != ("Symbol", "Log2FC", "p.adjust"):
            raise ValueError(sheet.title)
        records = [r for r in rows if r[0] is not None]
        for gene in ["GSN", "CYP1A1", "CYP1B1"]:
            hits = [r for r in records if str(r[0]).strip().upper() == gene]
            if len(hits) > 1:
                raise ValueError(f"Duplicate {gene} in {sheet.title}")
            result = [*hits[0][1:3], "listed"] if hits else ["NA", "NA", "not listed"]
            w.writerow([sheet.title, len(records), gene, *result])
with zipfile.ZipFile(out / "Hartung_S2.docx") as z:
    root = ET.fromstring(z.read("word/document.xml"))
    text = " ".join(el.text or "" for el in root.iter("{http://schemas.openxmlformats.org/wordprocessingml/2006/main}t"))
    keys = re.findall(r"\b(?:GSN|gelsolin|GSE\d+|PRJ(?:NA|EB)\d+|SRP\d+)\b", text, re.I)
    (out / "supplement2-text-scan.txt").write_text(f"Matched text tokens: {keys}\nScan of text and tables. Embedded images excluded.\n")
