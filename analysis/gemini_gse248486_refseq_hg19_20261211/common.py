"""Shared helpers and canonical RefSeq hg19 constants for GSE248486 Gemini reanalysis."""
import gzip
import hashlib
import json
import pathlib
import subprocess
import time

ROOT = pathlib.Path(__file__).resolve().parent

# Exact verified full-protein SHA256 hashes (RefSeq NP_937895.1 and NP_000168.1)
CGSN_731AA_SHA256 = "39f060b451831ec21a1d7f8be354667cc427c7899e2862545938a847de7d7e49"
PGSN_782AA_SHA256 = "b13f1564c054f946fde347fba7bbbbac5e63b0ac47361b165d7dae0d63362dbf"
ALT_742AA_SHA256 = "073571fc96a9dad9214fb312aa1cb30fd84351d8ffcca503b2412d0bfd4f825e"

# Official NCBI RefSeq GRCh37.p13 (2024-09-07) pinned source URLs and SHA256 checksums
NCBI_GRCH37_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.25_GRCh37.p13/"
NCBI_GRCH37_FILES = {
    "GCF_000001405.25_GRCh37.p13_genomic.gtf.gz": "40ca240eeca72bac12edff9a8f36cef98d1f1d56a8e2052bd7bd11dfedd39965",
    "GCF_000001405.25_GRCh37.p13_rna.fna.gz": "0f48eeebe6e5631ff8b346e41db8a9e0d7a3506e1acc9df3fcdcdac8139beb2b",
    "GCF_000001405.25_GRCh37.p13_protein.faa.gz": "7697d816c1a1639ed304e0fc0fff6867d55df91a5e50f6b6f7287055f389f514",
    "GCF_000001405.25_GRCh37.p13_assembly_report.txt": "0097e6b24cc9ae5cb4fb5c075dffbae36b4ec0c90a61d428f039eb82e64e4a17",
}

# Predeclared GSN RefSeq hg19 anchor accessions
ANCHOR_MODELS = {
    "NM_001353053.1": {"tss0": 123963760, "alias": "upstream_cGSN_P0_RefSeq_v1"},
    "NM_001353054.1": {"tss0": 123963760, "alias": "upstream_cGSN_P0_RefSeq_v2"},
    "NM_198252.3": {"tss0": 124030439, "alias": "canonical_cGSN_P1"},
    "NM_000177.5": {"tss0": 124062108, "alias": "canonical_pGSN_P2"},
}

PREDECLARED_ENDPOINTS = [
    "GSN__cGSN_731aa_TSS123963760",
    "GSN__cGSN_731aa_TSS124030439_NM198252",
    "GSN__cGSN_731aa_TSS124030439_otherUTR",
    "GSN__cGSN_731aa_TSS124032202",
    "GSN__pGSN_782aa_TSS124062108_NM000177",
    "GSN__alt_742aa_TSS124030439",
    "GSN__alt_other_proteins_origins",
    "GSN__cGSN_731aa_TSS124030439_all11",
    "GSN__cGSN_731aa_total",
]


def save(obj, path):
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def run(args, **kwargs):
    print("EXEC", args, flush=True)
    return subprocess.run(args, check=True, **kwargs)


def digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url, path, size=None, md5=None, sha256=None, max_seconds=2100):
    p = pathlib.Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if p.exists() and (size is not None or md5 is not None or sha256 is not None):
        already_ok = True
        if size is not None:
            already_ok = already_ok and (p.stat().st_size == int(size))
        if md5 is not None:
            already_ok = already_ok and (digest(p, "md5") == md5)
        if sha256 is not None:
            already_ok = already_ok and (digest(p, "sha256") == sha256)
        if already_ok:
            print("CACHE_HIT", str(p), flush=True)
            return p
    start = time.monotonic()
    for attempt in range(8):
        print("DOWNLOAD", url, "attempt", attempt + 1, flush=True)
        args = [
            "curl", "-fL", "--retry", "2", "--retry-delay", "3",
            "--retry-all-errors", "--connect-timeout", "25",
            "--max-time", str(min(900, max_seconds)),
            "--speed-time", "45", "--speed-limit", "1000",
            "--continue-at", "-", "-o", str(p), url,
        ]
        code = subprocess.run(args).returncode
        ok = code == 0 and p.exists()
        if ok and size is not None:
            ok = p.stat().st_size == int(size)
        if ok and md5 is not None:
            ok = digest(p, "md5") == md5
        if ok and sha256 is not None:
            ok = digest(p, "sha256") == sha256
        if ok:
            return p
        if code == 0 or (p.exists() and p.stat().st_size < 10000):
            p.unlink(missing_ok=True)
        if time.monotonic() - start > max_seconds:
            break
        time.sleep(3)
    raise RuntimeError(f"Download or checksum failed: {url}")


def fasta(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        head = None
        seq = []
        for line in f:
            if line.startswith(">"):
                if head is not None:
                    yield head, "".join(seq).rstrip("*")
                head = line[1:].strip()
                seq = []
            else:
                seq.append(line.strip())
        if head is not None:
            yield head, "".join(seq).rstrip("*")


def samples():
    return json.loads((ROOT / "samples.json").read_text())
