"""Non-biological operational compatibility gate for RefSeq hg19 pipeline tools.

Verifies on high-complexity deterministic synthetic data before raw SRA transfers:
1. QC-only fastp (no -o/-O flags, no trimming/filtering)
2. Salmon index + quant with --validateMappings --seqBias --gcBias --numBootstraps 2 (no --seed)
3. HISAT2 build + hisat2-inspect-s (bypassing Ubuntu 24.04 Python 3.12 'imp' bug in hisat2-inspect)
4. HISAT2 --reorder --rna-strandness RF --known-splicesite-infile piped into pysam
   recovering exact 0-based half-open intron coordinates and XS:A:+ tag
5. fasterq-dump, vdb-validate, pigz CLI availability
"""
import gzip
import json
import pathlib
import random
import subprocess
import tempfile
import pysam
from common import run


def revcomp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def rand_dna(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


with tempfile.TemporaryDirectory() as tmp:
    t = pathlib.Path(tmp)
    rng = random.Random(20261211)
    # Build synthetic 1000bp genome with 2 unique high-complexity exons: [200, 400) and [600, 800)
    # separated by canonical GT..AG intron [400, 600)
    up = rand_dna(rng, 200)
    ex1 = rand_dna(rng, 200)
    intron = "GT" + rand_dna(rng, 196) + "AG"
    ex2 = rand_dna(rng, 200)
    dn = rand_dna(rng, 200)
    genome = up + ex1 + intron + ex2 + dn
    tx_seq = ex1 + ex2  # 400 bp

    assert len(up) == 200 and len(ex1) == 200 and len(intron) == 200 and len(ex2) == 200 and len(genome) == 1000
    genome_fa = t / "chr9_syn.fa"
    genome_fa.write_text(f">chr9\n{genome}\n")
    tx_fa = t / "tx_syn.fa"
    tx_fa.write_text(f">NM_SYN.1\n{tx_seq}\n")

    # Known splice site in HISAT2 0-based format: left_last_exon_base = 400-1 = 399, right_first_exon_base = 600
    ss_file = t / "known_ss.tsv"
    ss_file.write_text("chr9\t399\t600\t+\n")

    # Generate 6 synthetic ISR (RF) paired 100bp reads:
    # Read 1 is antisense (revcomp of 3' end of fragment), Read 2 is sense (5' end of fragment)
    # Junction in transcript coordinates is at position 200
    frag_coords = [
        (120, 320),  # R2 [120,220) spans junction (80bp/20bp); R1 revcomp [220,320) in ex2
        (140, 340),  # R2 [140,240) spans junction (60bp/40bp); R1 revcomp [240,340) in ex2
        (160, 360),  # R2 [160,260) spans junction (40bp/60bp); R1 revcomp [260,360) in ex2
        (50, 260),   # R2 [50,150) in ex1; R1 revcomp [160,260) spans junction (40bp/60bp)
        (40, 240),   # R2 [40,140) in ex1; R1 revcomp [140,240) spans junction (60bp/40bp)
        (80, 280),   # R2 [80,180) in ex1; R1 revcomp [180,280) spans junction (20bp/80bp)
    ] * 4
    r1 = t / "syn_1.fastq.gz"
    r2 = t / "syn_2.fastq.gz"
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for i, (fs, fe) in enumerate(frag_coords, 1):
            s2 = tx_seq[fs : fs + 100]
            s1 = revcomp(tx_seq[fe - 100 : fe])
            assert len(s1) == 100 and len(s2) == 100
            f1.write(f"@SYN.{i}\n{s1}\n+\n{'I' * 100}\n")
            f2.write(f"@SYN.{i}\n{s2}\n+\n{'I' * 100}\n")

    # 1. fastp QC-only check
    run([
        "fastp", "-i", str(r1), "-I", str(r2),
        "--disable_adapter_trimming", "--disable_quality_filtering", "--disable_length_filtering",
        "--thread", "2", "--json", str(t / "fastp.json"), "--html", str(t / "fastp.html"),
    ])
    fp = json.loads((t / "fastp.json").read_text())
    assert fp["summary"]["before_filtering"]["total_reads"] == 2 * len(frag_coords)

    # 2. Salmon index + quant check (no --seed)
    run(["salmon", "index", "-t", str(tx_fa), "-i", str(t / "sidx"), "-p", "2"])
    run([
        "salmon", "quant", "-i", str(t / "sidx"), "-l", "A",
        "-1", str(r1), "-2", str(r2), "-p", "2",
        "--validateMappings", "--seqBias", "--gcBias", "--numBootstraps", "2",
        "-o", str(t / "squant"),
    ])
    smeta = json.loads((t / "squant/aux_info/meta_info.json").read_text())
    assert smeta["num_processed"] == len(frag_coords)
    assert smeta["num_bootstraps"] == 2
    assert len(smeta["library_types"]) >= 1, smeta["library_types"]

    # 3. HISAT2 build + hisat2-inspect-s check (bypasses Ubuntu 24.04 Python 3.12 imp bug!)
    run(["hisat2-build", "-q", str(genome_fa), str(t / "hidx")])
    contigs = subprocess.check_output(["hisat2-inspect-s", "-n", str(t / "hidx")], text=True).splitlines()
    assert "chr9" in contigs, contigs

    # 4. HISAT2 RF alignment piped into pysam verifying exact BED0 intron (400, 600) & XS=+
    cmd = [
        "hisat2", "-x", str(t / "hidx"), "-p", "2", "--reorder",
        "--rna-strandness", "RF", "--known-splicesite-infile", str(ss_file),
        "-1", str(r1), "-2", str(r2),
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    juncs_found = set()
    plus_strand_reads = 0
    minus_strand_reads = 0
    with pysam.AlignmentFile(proc.stdout, "r") as sam:
        for rd in sam:
            if rd.is_unmapped or rd.is_secondary or rd.is_supplementary:
                continue
            is_plus = (rd.is_read1 and rd.is_reverse) or (rd.is_read2 and not rd.is_reverse)
            if is_plus:
                plus_strand_reads += 1
            else:
                minus_strand_reads += 1
            pos = rd.reference_start
            cig = rd.cigartuples or []
            for idx, (op, n) in enumerate(cig):
                if op == 3 and 0 < idx < len(cig) - 1:
                    la = cig[idx - 1][1] if cig[idx - 1][0] in (0, 7, 8) else 0
                    ra = cig[idx + 1][1] if cig[idx + 1][0] in (0, 7, 8) else 0
                    if min(la, ra) >= 8:
                        xs = rd.get_tag("XS") if rd.has_tag("XS") else "."
                        juncs_found.add((rd.reference_name, pos, pos + n, xs))
                if op in (0, 2, 3, 7, 8):
                    pos += n
    stderr_txt = proc.stderr.read().decode()
    assert proc.wait() == 0, stderr_txt
    assert ("chr9", 400, 600, "+") in juncs_found, (juncs_found, stderr_txt)
    assert plus_strand_reads >= len(frag_coords) and minus_strand_reads == 0, (plus_strand_reads, minus_strand_reads, stderr_txt)

    # 5. Verify SRA & compression tools
    for tool in ["fasterq-dump", "fastq-dump", "vdb-validate", "pigz", "salmon", "hisat2", "fastp"]:
        res = subprocess.run([tool, "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        line0 = next((ln.strip() for ln in res.stdout.splitlines() if ln.strip()), "")
        assert line0, f"Tool {tool} produced no version output"
        print("TOOL_VERSION", tool, line0, flush=True)

print(
    "COMPATIBILITY_OK_REFSEQ_HG19",
    json.dumps({"contigs": contigs, "juncs_found": [list(x) for x in juncs_found], "salmon_lib": smeta["library_types"]}),
    flush=True,
)
