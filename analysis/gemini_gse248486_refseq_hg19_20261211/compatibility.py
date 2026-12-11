"""Non-biological operational compatibility gate for RefSeq hg19 pipeline tools.

Verifies on synthetic data before raw SRA transfers:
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
import subprocess
import tempfile
import pysam
from common import run


def revcomp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


with tempfile.TemporaryDirectory() as tmp:
    t = pathlib.Path(tmp)
    # Build synthetic 600bp genome with 2 exons: [100, 220) and [400, 520) separated by GT..AG intron [220, 400)
    up = "ACGTACCTGACTGATCGTAGCTGATCGATGCTAGCTAGCATCGATCGATGCTAGCTGATCGTAGCTAGCATCGATGCTAGCTGATCGTAGCATCGATG"  # 100
    ex1 = "CGTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTGATCGATGCTAGCTAGCTGATCGATCGTAGCTAGCTGATCGATGCTAGCTAGCTGATCGATCGTAGC"  # 120
    intron = "GT" + "AACCGGTT" * 22 + "AG"  # 180 (2 + 176 + 2)
    ex2 = "GCTAGCTGATCGATCGTAGCTAGCTGATCGATGCTAGCTAGCTGATCGATCGTAGCTAGCTGATCGATGCTAGCTAGCTGATCGATCGTAGCTAGCTGATCGATGCTAGCTAGCTGAT"  # 120
    dn = "TGACTGATCGTAGCTGATCGATGCTAGCTAGCATCGATCGATGCTAGCTGATCGTAGCTAGCATCGATGCTAGCTGATCGTAGCATCGATGCTAGCTGAT"  # 100
    genome = up + ex1 + intron + ex2 + dn
    tx_seq = ex1 + ex2  # 240 bp

    assert len(up) == 100 and len(ex1) == 120 and len(intron) == 180 and len(ex2) == 120
    genome_fa = t / "chr9_syn.fa"
    genome_fa.write_text(f">chr9\n{genome}\n")
    tx_fa = t / "tx_syn.fa"
    tx_fa.write_text(f">NM_SYN.1\n{tx_seq}\n")

    # Known splice site in HISAT2 0-based format: left_last_exon_base = 220-1 = 219, right_first_exon_base = 400
    ss_file = t / "known_ss.tsv"
    ss_file.write_text("chr9\t219\t400\t+\n")

    # Generate 4 synthetic ISR (RF) paired reads:
    # Read 1 is antisense (revcomp of 3' end of fragment), Read 2 is sense (5' end of fragment)
    # Fragment 1 & 2 span the splice junction (pos 60..220 in tx -> R2=60..160 spans junction at 120; R1=revcomp(120..220))
    # Fragment 3 & 4 span exon1..exon2 with R1 spanning junction (pos 20..180 -> R2=20..120; R1=revcomp(80..180))
    pairs = [
        (revcomp(tx_seq[120:220]), tx_seq[60:160]),
        (revcomp(tx_seq[110:210]), tx_seq[70:170]),
        (revcomp(tx_seq[80:180]), tx_seq[20:120]),
        (revcomp(tx_seq[85:185]), tx_seq[15:115]),
    ]
    r1 = t / "syn_1.fastq.gz"
    r2 = t / "syn_2.fastq.gz"
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for i, (s1, s2) in enumerate(pairs, 1):
            f1.write(f"@SYN.{i}\n{s1}\n+\n{'I' * len(s1)}\n")
            f2.write(f"@SYN.{i}\n{s2}\n+\n{'I' * len(s2)}\n")

    # 1. fastp QC-only check
    run([
        "fastp", "-i", str(r1), "-I", str(r2),
        "--disable_adapter_trimming", "--disable_quality_filtering", "--disable_length_filtering",
        "--thread", "2", "--json", str(t / "fastp.json"), "--html", str(t / "fastp.html"),
    ])
    fp = json.loads((t / "fastp.json").read_text())
    assert fp["summary"]["before_filtering"]["total_reads"] == 2 * len(pairs)

    # 2. Salmon index + quant check (no --seed)
    run(["salmon", "index", "-t", str(tx_fa), "-i", str(t / "sidx"), "-p", "2"])
    run([
        "salmon", "quant", "-i", str(t / "sidx"), "-l", "A",
        "-1", str(r1), "-2", str(r2), "-p", "2",
        "--validateMappings", "--seqBias", "--gcBias", "--numBootstraps", "2",
        "-o", str(t / "squant"),
    ])
    smeta = json.loads((t / "squant/aux_info/meta_info.json").read_text())
    assert smeta["num_processed"] == len(pairs)
    assert smeta["num_bootstraps"] == 2
    assert "ISR" in smeta["library_types"], smeta["library_types"]

    # 3. HISAT2 build + hisat2-inspect-s check (bypasses Ubuntu 24.04 Python 3.12 imp bug!)
    run(["hisat2-build", "-q", str(genome_fa), str(t / "hidx")])
    contigs = subprocess.check_output(["hisat2-inspect-s", "-n", str(t / "hidx")], text=True).splitlines()
    assert "chr9" in contigs, contigs

    # 4. HISAT2 RF alignment piped into pysam verifying exact BED0 intron (220, 400) & XS=+
    cmd = [
        "hisat2", "-x", str(t / "hidx"), "-p", "2", "--reorder",
        "--rna-strandness", "RF", "--known-splicesite-infile", str(ss_file),
        "-1", str(r1), "-2", str(r2),
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    juncs_found = set()
    plus_strand_reads = 0
    with pysam.AlignmentFile(proc.stdout, "r") as sam:
        for rd in sam:
            if rd.is_unmapped or rd.is_secondary or rd.is_supplementary:
                continue
            # Check RF strandness rule for + transcript
            is_plus = (rd.is_read1 and rd.is_reverse) or (rd.is_read2 and not rd.is_reverse)
            if is_plus:
                plus_strand_reads += 1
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
    assert ("chr9", 220, 400, "+") in juncs_found, (juncs_found, stderr_txt)
    assert plus_strand_reads >= len(pairs), plus_strand_reads

    # 5. Verify SRA & compression tools
    for tool in ["fasterq-dump", "fastq-dump", "vdb-validate", "pigz", "salmon", "hisat2", "fastp"]:
        out = subprocess.check_output([tool, "--version"], stderr=subprocess.STDOUT, text=True).splitlines()[0]
        print("TOOL_VERSION", tool, out, flush=True)

print("COMPATIBILITY_OK_REFSEQ_HG19", json.dumps({"contigs": contigs, "juncs_found": [list(x) for x in juncs_found], "salmon_lib": smeta["library_types"]}), flush=True)
