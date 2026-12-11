"""Full paired-end SRA verification, RefSeq hg19 Salmon quantification (50 bootstraps), and full-genome hg19 HISAT2 alignment."""
import collections
import gzip
import json
import os
import pathlib
import shutil
import subprocess
import sys
import urllib.request
import pysam
from common import digest, download, run, samples, save

stage = sys.argv[2] if len(sys.argv) > 2 else "all"
assert stage in ["all", "prepare", "quantify", "align"]
sid = sys.argv[1]
s = next(x for x in samples() if x["sample_alias"] == sid)
acc = s["run_accession"]
out = pathlib.Path("samples") / sid
out.mkdir(parents=True, exist_ok=True)


def normalize_ucsc_chrom(name):
    if name.startswith("chr"):
        return name
    if name in ("MT", "M"):
        return "chrM"
    if name in [str(i) for i in range(1, 23)] + ["X", "Y"]:
        return "chr" + name
    return name


if stage in ["quantify", "align"]:
    cache = json.loads((out / "raw_preparation.json").read_text())
    paths = cache["paths"]
    transfers = cache["transfers"]
    raw = cache["raw"]
else:
    assert s["library_layout"] == "PAIRED"
    paths = []
    transfers = []
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}"
    with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60) as h:
        expected = int(h.headers["Content-Length"])
    sra_dir = pathlib.Path("raw_sra")
    sra_dir.mkdir(exist_ok=True)
    archive = download(url, sra_dir / acc, size=expected, max_seconds=2100)
    sha = digest(archive)
    run(["vdb-validate", str(archive)])

    reads = pathlib.Path("raw") / acc
    reads.mkdir(parents=True, exist_ok=True)
    free_gb = shutil.disk_usage(".").free / (1024 ** 3)
    print(f"DISK_FREE_GB_BEFORE_EXTRACT {free_gb:.2f}", flush=True)

    extracted_via = None
    if free_gb >= 42.0 and shutil.which("fasterq-dump") and shutil.which("pigz"):
        fq_tmp = pathlib.Path("fqtmp_" + acc)
        fq_tmp.mkdir(exist_ok=True)
        try:
            with open(out / "fastq_dump.log", "w") as log:
                run(
                    [
                        "fasterq-dump", "--split-files", "--skip-technical",
                        "--threads", "4", "--mem", "2G", "--bufsize", "100M",
                        "--temp", str(fq_tmp), "-O", str(reads), str(archive),
                    ],
                    stdout=log,
                    stderr=subprocess.STDOUT,
                )
            r1_raw = sorted(reads.glob("*_1.fastq"))
            r2_raw = sorted(reads.glob("*_2.fastq"))
            assert len(r1_raw) == 1 and len(r2_raw) == 1, (r1_raw, r2_raw)
            archive.unlink()
            shutil.rmtree(fq_tmp, ignore_errors=True)
            # Compress sequentially with pigz -p 4 to keep peak disk usage low
            run(["pigz", "-p", "4", str(r1_raw[0])])
            run(["pigz", "-p", "4", str(r2_raw[0])])
            p1 = reads / f"{acc}_1.fastq.gz"
            p2 = reads / f"{acc}_2.fastq.gz"
            if pathlib.Path(str(r1_raw[0]) + ".gz") != p1:
                pathlib.Path(str(r1_raw[0]) + ".gz").rename(p1)
            if pathlib.Path(str(r2_raw[0]) + ".gz") != p2:
                pathlib.Path(str(r2_raw[0]) + ".gz").rename(p2)
            paths = [str(p1), str(p2)]
            extracted_via = "fasterq-dump+pigz"
        except Exception as exc:
            print("FASTERQ_FALLBACK", str(exc), flush=True)
            shutil.rmtree(fq_tmp, ignore_errors=True)
            for leftover in reads.glob("*"):
                leftover.unlink(missing_ok=True)
            if not archive.exists():
                archive = download(url, sra_dir / acc, size=expected, max_seconds=2100)
                assert digest(archive) == sha
            extracted_via = None

    if extracted_via is None:
        with open(out / "fastq_dump.log", "w") as log:
            run(
                ["fastq-dump", "--gzip", "--split-files", "--skip-technical", "-O", str(reads), str(archive)],
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        archive.unlink(missing_ok=True)
        paths = [str(reads / f"{acc}_{i}.fastq.gz") for i in (1, 2)]
        extracted_via = "fastq-dump--gzip"

    assert all(pathlib.Path(x).is_file() for x in paths), paths
    assert len(list(reads.glob("*.fastq.gz"))) == 2
    transfers = [{
        "source": "full-quality normalized SRA, not SRA Lite",
        "url": url,
        "archive_bytes": expected,
        "archive_sha256": sha,
        "vdb_validate": "passed",
        "extraction_method": extracted_via,
        "generated_fastq_sha256": {p: digest(p) for p in paths},
        "generated_fastq_bytes": {p: pathlib.Path(p).stat().st_size for p in paths},
    }]

    run([
        "fastp", "-i", paths[0], "-I", paths[1],
        "--disable_adapter_trimming", "--disable_quality_filtering", "--disable_length_filtering",
        "--thread", "4", "--json", str(out / "fastp.json"), "--html", str(out / "fastp.html"),
    ])
    q = json.loads((out / "fastp.json").read_text())
    raw = q["summary"]["before_filtering"]
    assert raw["total_reads"] == 2 * int(s["read_count"]), (raw, s)
    assert raw["total_bases"] == int(s["base_count"]), (raw, s)
    save({"paths": paths, "transfers": transfers, "raw": raw}, out / "raw_preparation.json")
    save(transfers, out / "transfers.json")

if stage == "prepare":
    print("RAW_PREPARATION_COMPLETE", sid, raw["total_reads"], "reads", raw["total_bases"], "bases", flush=True)
    sys.exit(0)

if stage != "align":
    run([
        "salmon", "quant", "-i", "reference/index", "-l", "A",
        "-1", paths[0], "-2", paths[1], "-p", "4",
        "--validateMappings", "--seqBias", "--gcBias", "--numBootstraps", "50",
        "-o", str(out / "quant"),
    ])
    salmon = json.loads((out / "quant/aux_info/meta_info.json").read_text())
    assert salmon["num_processed"] == int(s["read_count"]), (salmon["num_processed"], s["read_count"])
    assert salmon["num_bootstraps"] == 50, salmon["num_bootstraps"]
else:
    salmon = json.loads((out / "quant/aux_info/meta_info.json").read_text())

if stage == "quantify":
    save({
        "sample": sid,
        "reference": "NCBI RefSeq GCF_000001405.25_GRCh37.p13 (hg19)",
        "raw_pairs": int(s["read_count"]),
        "mapping": salmon["percent_mapped"],
        "library_types": salmon.get("library_types", []),
        "num_bootstraps": salmon.get("num_bootstraps", 0),
        "complete": True,
    }, out / "quantification_complete.json")
    print("QUANTIFICATION_COMPLETE", sid, salmon["percent_mapped"], salmon.get("library_types"), flush=True)
    sys.exit(0)

# Stage 3: Full-genome native hg19 HISAT2 alignment with RefSeq hg19 known splice sites and --rna-strandness RF
hisat_url = "https://genome-idx.s3.amazonaws.com/hisat/hg19_genome.tar.gz"
archive = download(hisat_url, "hisat_hg19.tar.gz", max_seconds=2100)
hisat_sha = digest(archive)
hisat_bytes = archive.stat().st_size
run(["tar", "-xzf", str(archive)])
archive.unlink()

ht2_first = next(pathlib.Path(".").glob("hg19*/genome.1.ht2"), None)
if ht2_first is None:
    ht2_first = next(pathlib.Path(".").rglob("*.1.ht2"))
index = ht2_first.as_posix().removesuffix(".1.ht2")

# Use hisat2-inspect-s (C++ binary) directly to avoid Ubuntu 24.04 Python 3.12 'import imp' failure in hisat2-inspect
inspect_bin = shutil.which("hisat2-inspect-s") or shutil.which("hisat2-inspect-l")
assert inspect_bin is not None, "hisat2-inspect-s binary not found"
names = subprocess.check_output([inspect_bin, "-n", index], text=True).splitlines()
valid_names = set(names)
assert "chr9" in valid_names or "9" in valid_names, names[:30]

ss = pathlib.Path("known_splicesites_hg19_index_names.tsv")
applied_sites = 0
with open("reference/known_splicesites_hg19.tsv") as f, open(ss, "w") as w:
    for line in f:
        a = line.rstrip("\n").split("\t")
        c = a[0]
        bare = c.removeprefix("chr")
        choices = [c, bare, "MT" if bare == "M" else bare, "chrM" if bare in ("M", "MT") else c]
        mapped = next((x for x in choices if x in valid_names), None)
        if mapped is None:
            continue
        a[0] = mapped
        w.write("\t".join(a) + "\n")
        applied_sites += 1
assert applied_sites > 200000, applied_sites

# Confirm library orientation is ISR (matching HISAT2 RF)
lib_types = salmon.get("library_types", [])
strand_flag = "RF" if any("SR" in lt for lt in lib_types) else ("FR" if any("SF" in lt for lt in lib_types) else "")
assert strand_flag == "RF", f"Expected ISR/RF library orientation for GSE248486, got Salmon library_types={lib_types}"

cmd = [
    "hisat2", "-x", index, "-p", "4", "--reorder",
    "--rna-strandness", strand_flag,
    "--known-splicesite-infile", str(ss),
    "-1", paths[0], "-2", paths[1],
    "--summary-file", str(out / "hisat2_summary.txt"),
]

targets = json.loads(pathlib.Path("reference/refseq_gsn_junction_targets.json").read_text())
target_keys = {(x["chrom"], x["start0"], x["end0"], x["strand"]): x for x in targets}
cov_targets = json.loads(pathlib.Path("reference/refseq_gsn_coverage_targets.json").read_text())

counts = collections.Counter()
proper_counts = collections.Counter()
gsn_locus_queries = []  # tuples: (junction_id, query_name, proper_pair_int, annotated_gsn_int)
cov_sense = collections.Counter()
cov_antisense = collections.Counter()

current = None
pending = set()
pending_proper = set()
cov_sense_pending = set()
cov_antisense_pending = set()
unique_flag = False
proper_unique_flag = False
unique_fragments = 0
proper_unique_fragments = 0
read_pairs_seen = 0


def flush():
    global unique_fragments, proper_unique_fragments, read_pairs_seen
    if current is None:
        return
    read_pairs_seen += 1
    if unique_flag:
        unique_fragments += 1
    if proper_unique_flag:
        proper_unique_fragments += 1
    for k in pending:
        counts[k] += 1
        is_pp = 1 if k in pending_proper else 0
        if is_pp:
            proper_counts[k] += 1
        c, a0, b0, st = k
        if c == "chr9" and st == "+" and 123960000 <= a0 < b0 <= 124100000:
            is_ann = 1 if k in target_keys else 0
            gsn_locus_queries.append((f"{c}:{a0}-{b0}:{st}", current, is_pp, is_ann))
    for cid in cov_sense_pending:
        cov_sense[cid] += 1
    for cid in cov_antisense_pending:
        cov_antisense[cid] += 1


with open(out / "hisat2.stderr.log", "w") as err:
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err)
    with pysam.AlignmentFile(proc.stdout, "r") as sam:
        for read in sam:
            if read.query_name != current:
                flush()
                current = read.query_name
                pending = set()
                pending_proper = set()
                cov_sense_pending = set()
                cov_antisense_pending = set()
                unique_flag = False
                proper_unique_flag = False
            if (
                read.is_unmapped
                or read.is_secondary
                or read.is_supplementary
                or read.mapping_quality < 20
                or not read.has_tag("NH")
                or read.get_tag("NH") != 1
            ):
                continue
            unique_flag = True
            if read.is_proper_pair:
                proper_unique_flag = True
            chrom = normalize_ucsc_chrom(read.reference_name)
            strand = read.get_tag("XS") if read.has_tag("XS") else "."

            # Strand-specific coverage on GSN locus targets under RF (ISR):
            # + strand transcript: R1 is reverse (is_reverse=True), R2 is forward (is_reverse=False)
            if chrom == "chr9" and read.reference_end > 123960000 and read.reference_start < 124100000:
                tx_strand = "+" if ((read.is_read1 and read.is_reverse) or (read.is_read2 and not read.is_reverse)) else "-"
                blocks = read.get_blocks()
                for ct in cov_targets:
                    cs0, ce0, cst = ct["start0"], ct["end0"], ct["strand"]
                    if any(min(b, ce0) - max(a, cs0) >= 8 for a, b in blocks):
                        if tx_strand == cst:
                            cov_sense_pending.add(ct["id"])
                        else:
                            cov_antisense_pending.add(ct["id"])

            pos = read.reference_start
            cig = read.cigartuples or []
            for idx, (op, n) in enumerate(cig):
                if op == 3 and 0 < idx < len(cig) - 1:
                    la = cig[idx - 1][1] if cig[idx - 1][0] in (0, 7, 8) else 0
                    ra = cig[idx + 1][1] if cig[idx + 1][0] in (0, 7, 8) else 0
                    if min(la, ra) >= 8:
                        jk = (chrom, pos, pos + n, strand)
                        pending.add(jk)
                        if read.is_proper_pair:
                            pending_proper.add(jk)
                if op in (0, 2, 3, 7, 8):
                    pos += n
    flush()
    ret = proc.wait()
    assert ret == 0, f"HISAT2 failed with exit code {ret}"

assert read_pairs_seen == int(s["read_count"]), (read_pairs_seen, s["read_count"])

with gzip.open(out / "genome_junction_counts.tsv.gz", "wt") as f:
    f.write("junction_id\tchrom\tstart0\tend0\tstrand\tunique_pair_names\tproper_pair_names\n")
    for (c, a0, b0, st), n in sorted(counts.items()):
        f.write(f"{c}:{a0}-{b0}:{st}\t{c}\t{a0}\t{b0}\t{st}\t{n}\t{proper_counts.get((c, a0, b0, st), 0)}\n")

support = []
for x in targets:
    k = (x["chrom"], x["start0"], x["end0"], x["strand"])
    support.append({
        **x,
        "unique_pair_names": counts.get(k, 0),
        "proper_pair_names": proper_counts.get(k, 0),
        "minimum_anchor": 8,
        "NH": 1,
        "MAPQ_min": 20,
    })
save(support, out / "GSN_junction_support.json")

with gzip.open(out / "GSN_locus_junction_queries.tsv.gz", "wt") as f:
    f.write("junction_id\tquery_name\tis_proper_pair\tis_annotated_gsn\n")
    for jid, qname, is_pp, is_ann in gsn_locus_queries:
        f.write(f"{jid}\t{qname}\t{is_pp}\t{is_ann}\n")

cov_out = {}
for ct in cov_targets:
    cid = ct["id"]
    s_cnt = cov_sense[cid]
    a_cnt = cov_antisense[cid]
    cov_out[cid] = {
        **ct,
        "sense_unique_pair_names": s_cnt,
        "antisense_unique_pair_names": a_cnt,
        "sense_fraction": (s_cnt / (s_cnt + a_cnt)) if (s_cnt + a_cnt) > 0 else None,
        "unit_note": "Primary NH=1 MAPQ>=20 >=8bp exon overlap, RF strand-specific union per query_name; not UMI/PCR deduplicated.",
    }
save(cov_out, out / "first_exon_coverage.json")

fastp_full = json.loads((out / "fastp.json").read_text())
qc = {
    "sample": s,
    "raw": raw,
    "duplication_rate": fastp_full.get("duplication", {}).get("rate"),
    "insert_size_peak": fastp_full.get("insert_size", {}).get("peak"),
    "salmon": salmon,
    "whole_genome_unique_pair_names": unique_fragments,
    "whole_genome_proper_unique_pair_names": proper_unique_fragments,
    "whole_genome_input_pair_names": read_pairs_seen,
    "paired_name_grouping": "HISAT2 --reorder --rna-strandness RF; per-query union across mates; one count per junction per query name",
    "reference": {
        "assembly": "GRCh37.p13 / hg19",
        "HISAT2_index_url": hisat_url,
        "HISAT2_index_archive_bytes": hisat_bytes,
        "HISAT2_index_archive_sha256": hisat_sha,
        "HISAT2_inspect_binary": inspect_bin,
        "known_splicesites": "NCBI RefSeq GCF_000001405.25_GRCh37.p13 primary chromosomes",
        "known_splicesites_applied": applied_sites,
        "Salmon": "Whole-transcriptome NCBI RefSeq GRCh37.p13 primary curated NM_/NR_ deduplicated, no genomic decoys, no GENCODE mixing",
    },
    "junction_count_unit": "unique primary NH=1 MAPQ>=20 paired query names, anchor>=8; proper_pair tracked separately; not PCR/UMI deduplication",
    "no_raw_read_subsampling": True,
}
save(qc, out / "qc.json")
save(transfers, out / "transfers.json")

for tool in ["salmon", "hisat2", "fastp", "fasterq-dump", "vdb-validate"]:
    if shutil.which(tool):
        with open(out / f"{tool}_version.txt", "w") as vf:
            subprocess.run([tool, "--version"], stdout=vf, stderr=subprocess.STDOUT)

print(
    "SAMPLE_COMPLETE_REFSEQ_HG19",
    sid,
    "raw_pairs", read_pairs_seen,
    "Salmon_mapping", salmon["percent_mapped"],
    "unique_hg19_pairs", unique_fragments,
    "proper_hg19_pairs", proper_unique_fragments,
    "gsn_locus_junc_queries", len(gsn_locus_queries),
    flush=True,
)
