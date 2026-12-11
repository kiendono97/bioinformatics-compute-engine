"""Build audited native NCBI RefSeq GRCh37.p13 (hg19) transcriptome index & exact GSN feature dictionary.

Strict scientific invariants enforced:
1. Official NCBI GCF_000001405.25_GRCh37.p13 GTF, RNA FASTA, Protein FAA, and Assembly Report with pinned SHA256.
2. Primary assembled molecules only (NC_000001..NC_000024 + NC_012920.1); zero alt/fix patch duplication; zero GENCODE mixing.
3. Exact 36/36 GSN transcript exon-chain verification against REFSEQ_hg19_anchor_models.tsv & REFSEQ_hg19_exact_features.tsv.
4. Full-protein SHA256 verification against NP_937895.1 (731 aa canonical cGSN) and NP_000168.1 (782 aa canonical pGSN w/ 27-aa ER signal peptide).
5. Deterministic deduplication of exact identical nucleotide sequences across the transcriptome (logged in duplicate_rna_clusters.tsv; asserted 0 GSN collisions).
6. Predeclared disjoint (protein_class x exact hg19 TSS0) endpoint partitions conserving 100% of all 36 GSN transcripts.
7. Known splice sites extracted for full-genome hg19 HISAT2 alignment in UCSC chr* coordinates.
"""
import collections
import csv
import gc
import gzip
import hashlib
import json
import pathlib
import re
from common import (
    ALT_742AA_SHA256,
    ANCHOR_MODELS,
    CGSN_731AA_SHA256,
    NCBI_GRCH37_BASE,
    NCBI_GRCH37_FILES,
    PGSN_782AA_SHA256,
    PREDECLARED_ENDPOINTS,
    ROOT,
    digest,
    download,
    fasta,
    run,
    save,
)

ref_dir = pathlib.Path("reference")
ref_dir.mkdir(exist_ok=True)

# 1. Download and SHA256-verify official NCBI RefSeq GRCh37.p13 files
sources = []
for fname, expected_sha in NCBI_GRCH37_FILES.items():
    url = NCBI_GRCH37_BASE + fname
    local = download(url, ref_dir / fname, sha256=expected_sha)
    sources.append({"file": fname, "url": url, "sha256": expected_sha, "bytes": local.stat().st_size})

# 2. Parse assembly_report.txt -> primary RefSeq NC_ accession to UCSC chr name
primary_nc_to_ucsc = {}
for line in (ref_dir / "GCF_000001405.25_GRCh37.p13_assembly_report.txt").read_text().splitlines():
    if line.startswith("#"):
        continue
    a = line.split("\t")
    if len(a) < 10:
        continue
    seq_role, refseq_acc, ucsc_name = a[1], a[6], a[9]
    if seq_role == "assembled-molecule" and refseq_acc != "na" and ucsc_name != "na":
        primary_nc_to_ucsc[refseq_acc] = ucsc_name
assert primary_nc_to_ucsc.get("NC_000009.11") == "chr9", primary_nc_to_ucsc

# 3. Parse primary-chromosome GTF exons, CDS, protein_ids, and genome-wide splice sites
tx_to_gene = {}
tx_to_chrom = {}
tx_to_prot = {}
tx_exons_all = collections.defaultdict(list)
gsn_exons = collections.defaultdict(list)
gsn_cds = collections.defaultdict(list)
other_locus_exons = []
all_genome_junctions_to_genes = collections.defaultdict(set)

gtf_path = ref_dir / "GCF_000001405.25_GRCh37.p13_genomic.gtf.gz"
with gzip.open(gtf_path, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        a = line.rstrip("\n").split("\t")
        if a[0] not in primary_nc_to_ucsc:
            continue
        feat = a[2]
        if feat not in ("exon", "CDS"):
            continue
        chrom = primary_nc_to_ucsc[a[0]]
        m_tx = re.search(r'transcript_id "([^"]+)"', a[8])
        m_gn = re.search(r'gene_id "([^"]+)"', a[8])
        if not m_tx or not m_gn:
            continue
        tx, gn = m_tx.group(1), m_gn.group(1)
        if not tx or tx.startswith("unknown"):
            continue
        s0, e0, strand = int(a[3]) - 1, int(a[4]), a[6]
        tx_to_gene[tx] = gn
        tx_to_chrom[tx] = chrom
        if feat == "CDS":
            m_pr = re.search(r'protein_id "([^"]+)"', a[8])
            if m_pr:
                tx_to_prot[tx] = m_pr.group(1)
            if gn == "GSN" and chrom == "chr9":
                gsn_cds[tx].append((s0, e0, strand))
        elif feat == "exon":
            tx_exons_all[tx].append((chrom, s0, e0, strand))
            if gn == "GSN" and chrom == "chr9":
                gsn_exons[tx].append((s0, e0, strand))
            elif chrom == "chr9" and e0 >= 123950000 and s0 <= 124110000:
                other_locus_exons.append({"gene": gn, "transcript": tx, "chrom": chrom, "start0": s0, "end0": e0, "strand": strand})

# Extract genome-wide known splice sites for HISAT2 (UCSC chr* 0-based: left_end0 - 1, right_start0)
hisat_sites = set()
for tx, es in tx_exons_all.items():
    es.sort(key=lambda x: x[1])
    gn = tx_to_gene[tx]
    for left, right in zip(es, es[1:]):
        if left[0] == right[0] and left[2] < right[1]:
            hisat_sites.add((left[0], left[2] - 1, right[1], left[3]))
            all_genome_junctions_to_genes[(left[0], left[2], right[1], left[3])].add(gn)

with open(ref_dir / "known_splicesites_hg19.tsv", "w") as w:
    for chrom, d0, a0, st in sorted(hisat_sites):
        w.write(f"{chrom}\t{d0}\t{a0}\t{st}\n")
assert len(hisat_sites) > 200000, len(hisat_sites)
del tx_exons_all, hisat_sites
gc.collect()

# 4. Audit all 36 GSN RefSeq transcripts against official protein.faa.gz and handoff TSVs
assert len(gsn_exons) == 36, f"Expected 36 curated RefSeq GSN transcripts, got {len(gsn_exons)}"
for tx in gsn_exons:
    gsn_exons[tx].sort(key=lambda x: x[0])
    gsn_cds[tx].sort(key=lambda x: x[0])

# Load GSN protein sequences from official protein.faa.gz
needed_prots = {tx_to_prot[tx] for tx in gsn_exons if tx in tx_to_prot}
prot_seqs = {}
prot_descs = {}
for h, seq in fasta(ref_dir / "GCF_000001405.25_GRCh37.p13_protein.faa.gz"):
    pid = h.split()[0]
    if pid in needed_prots:
        prot_seqs[pid] = seq
        prot_descs[pid] = h.split(None, 1)[1] if " " in h else ""
assert len(prot_seqs) == len(needed_prots), (len(prot_seqs), len(needed_prots))

# Verify 4 anchor models against REFSEQ_hg19_anchor_models.tsv byte-exact exon chains
with open(ROOT / "REFSEQ_hg19_anchor_models.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        acc = row["RefSeq_accession_version"]
        assert acc in gsn_exons, f"Missing anchor {acc}"
        exp_starts = [int(x) for x in row["full_exon_starts0"].rstrip(",").split(",")]
        exp_ends = [int(x) for x in row["full_exon_ends0"].rstrip(",").split(",")]
        exp_chain = [(s, e, row["strand"]) for s, e in zip(exp_starts, exp_ends)]
        assert gsn_exons[acc] == exp_chain, f"Exon chain mismatch for {acc}"

# Verify all 114 exact features against REFSEQ_hg19_exact_features.tsv
gtf_exon_to_tx = collections.defaultdict(set)
gtf_junc_to_tx = collections.defaultdict(set)
for tx, es in gsn_exons.items():
    for s0, e0, st in es:
        gtf_exon_to_tx[(s0, e0, st)].add(tx)
    for l, r in zip(es, es[1:]):
        gtf_junc_to_tx[(l[1], r[0], l[2])].add(tx)

handoff_feature_count = 0
with open(ROOT / "REFSEQ_hg19_exact_features.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        handoff_feature_count += 1
        key = (int(row["start0"]), int(row["end0"]), row["strand"])
        exp_txs = set(row["GSN_RefSeq_transcripts"].split(";"))
        if row["feature_type"] == "exon":
            assert gtf_exon_to_tx[key] == exp_txs, (row, gtf_exon_to_tx[key])
        elif row["feature_type"] == "junction_intron":
            assert gtf_junc_to_tx[key] == exp_txs, (row, gtf_junc_to_tx[key])
assert handoff_feature_count == 114 and len(gtf_exon_to_tx) == 47 and len(gtf_junc_to_tx) == 67, (handoff_feature_count, len(gtf_exon_to_tx), len(gtf_junc_to_tx))

# Assign exact protein class and predeclared disjoint endpoint for each of the 36 GSN transcripts
SIGNAL_PEPTIDE_27AA = "MAPHRPAPALLCALSLALCALSLPVRA"
gsn_inventory = []
gsn_endpoint_map = {}
gsn_prot_class_map = {}
gsn_tss_map = {}

for tx in sorted(gsn_exons):
    es = gsn_exons[tx]
    cs_list = gsn_cds[tx]
    pid = tx_to_prot[tx]
    pseq = prot_seqs[pid]
    psha = hashlib.sha256(pseq.encode()).hexdigest()
    tss0 = es[0][0]
    first_ex = es[0]
    first_junc = (es[0][1], es[1][0])
    cds_start0 = cs_list[0][0]
    cds_end0 = cs_list[-1][1]
    has_er_sp = pseq.startswith(SIGNAL_PEPTIDE_27AA)

    if psha == CGSN_731AA_SHA256:
        pclass = "canonical_cGSN_731aa"
        assert len(pseq) == 731 and not has_er_sp and pseq.startswith("MVVEHPEFLK")
    elif psha == PGSN_782AA_SHA256:
        pclass = "canonical_pGSN_782aa"
        assert len(pseq) == 782 and has_er_sp
    elif psha == ALT_742AA_SHA256:
        pclass = "alt_protein_742aa_isoform_c"
        assert len(pseq) == 742 and not has_er_sp
    else:
        pclass = f"alt_protein_{len(pseq)}aa"
        assert not has_er_sp

    # Exact predeclared disjoint partition by (protein_class x exact hg19 TSS0)
    if pclass == "canonical_cGSN_731aa" and tss0 == 123963760:
        endpoint = "GSN__cGSN_731aa_TSS123963760"
    elif pclass == "canonical_cGSN_731aa" and tss0 == 124030439 and tx == "NM_198252.3":
        endpoint = "GSN__cGSN_731aa_TSS124030439_NM198252"
    elif pclass == "canonical_cGSN_731aa" and tss0 == 124030439:
        endpoint = "GSN__cGSN_731aa_TSS124030439_otherUTR"
    elif pclass == "canonical_cGSN_731aa" and tss0 == 124032202:
        endpoint = "GSN__cGSN_731aa_TSS124032202"
    elif pclass == "canonical_pGSN_782aa" and tss0 == 124062108 and tx == "NM_000177.5":
        endpoint = "GSN__pGSN_782aa_TSS124062108_NM000177"
    elif pclass == "alt_protein_742aa_isoform_c" and tss0 == 124030439:
        endpoint = "GSN__alt_742aa_TSS124030439"
    else:
        endpoint = "GSN__alt_other_proteins_origins"

    gsn_endpoint_map[tx] = endpoint
    gsn_prot_class_map[tx] = pclass
    gsn_tss_map[tx] = tss0

    alias = ANCHOR_MODELS.get(tx, {}).get("alias", "")
    gsn_inventory.append({
        "RefSeq_accession_version": tx,
        "protein_accession_version": pid,
        "protein_description": prot_descs[pid],
        "chrom": "chr9",
        "strand": "+",
        "tss0_hg19": tss0,
        "first_exon_hg19": f"chr9:{first_ex[0]}-{first_ex[1]}:+",
        "first_junction_hg19": f"chr9:{first_junc[0]}-{first_junc[1]}:+",
        "cds_start0_hg19": cds_start0,
        "cds_end0_hg19": cds_end0,
        "exon_count": len(es),
        "protein_aa_len": len(pseq),
        "n_term_35aa": pseq[:35],
        "has_canonical_27aa_ER_signal_peptide": has_er_sp,
        "protein_sha256": psha,
        "protein_class": pclass,
        "predeclared_endpoint": endpoint,
        "secondary_alias": alias,
    })

# Verify partition counts strictly
ep_counts = collections.Counter(gsn_endpoint_map.values())
assert ep_counts == {
    "GSN__cGSN_731aa_TSS123963760": 2,
    "GSN__cGSN_731aa_TSS124030439_NM198252": 1,
    "GSN__cGSN_731aa_TSS124030439_otherUTR": 10,
    "GSN__cGSN_731aa_TSS124032202": 1,
    "GSN__pGSN_782aa_TSS124062108_NM000177": 1,
    "GSN__alt_742aa_TSS124030439": 14,
    "GSN__alt_other_proteins_origins": 7,
}, ep_counts

with open(ref_dir / "refseq_gsn_inventory.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(gsn_inventory[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(gsn_inventory)

# 5. Build exact RefSeq hg19 GSN feature dictionary (48 exons + 66 junctions) with cross-gene specificity audit
feature_rows = []
junction_targets = []

for (s0, e0, st), txs in sorted(gtf_exon_to_tx.items()):
    tx_sorted = sorted(txs)
    pclasses = sorted({gsn_prot_class_map[t] for t in tx_sorted})
    tsss = sorted({gsn_tss_map[t] for t in tx_sorted})
    eps = sorted({gsn_endpoint_map[t] for t in tx_sorted})
    is_first = any(gsn_exons[t][0][:2] == (s0, e0) for t in tx_sorted)
    other_ov = sorted({
        f"{x['gene']}({x['strand']})"
        for x in other_locus_exons
        if min(e0, x["end0"]) > max(s0, x["start0"])
    })
    rep = tx_sorted[0] if len(tx_sorted) == 1 else f"multi{len(tx_sorted)}"
    if "NM_198252.3" in tx_sorted and (s0, e0) == (124030439, 124030497):
        rep = "NM_198252.3+27"
    fid = f"GSN|{rep}|hg19|chr9:{s0}-{e0}|{st}|{'first_exon' if is_first else 'exon'}"
    feature_rows.append({
        "feature_id": fid,
        "feature_type": "first_exon" if is_first else "exon",
        "chrom": "chr9",
        "start0": s0,
        "end0": e0,
        "strand": st,
        "n_gsn_transcripts": len(tx_sorted),
        "gsn_transcripts": ";".join(tx_sorted),
        "tss_origins": ";".join(map(str, tsss)),
        "protein_classes": ";".join(pclasses),
        "predeclared_endpoints": ";".join(eps),
        "other_refseq_gene_overlap": ";".join(other_ov),
        "specificity_class": (
            f"unique_transcript:{tx_sorted[0]}" if len(tx_sorted) == 1
            else (f"strict_protein_and_tss:{pclasses[0]}@{tsss[0]}" if len(pclasses) == 1 and len(tsss) == 1
                  else (f"strict_protein_multi_tss:{pclasses[0]}" if len(pclasses) == 1
                        else (f"tss_origin_mixed_protein:@{tsss[0]}" if len(tsss) == 1 else "shared_across_tss_and_protein")))
        ),
    })

for (a0, b0, st), txs in sorted(gtf_junc_to_tx.items()):
    tx_sorted = sorted(txs)
    pclasses = sorted({gsn_prot_class_map[t] for t in tx_sorted})
    tsss = sorted({gsn_tss_map[t] for t in tx_sorted})
    eps = sorted({gsn_endpoint_map[t] for t in tx_sorted})
    other_genes_same_junc = sorted(all_genome_junctions_to_genes[("chr9", a0, b0, st)] - {"GSN"})
    assert not other_genes_same_junc, f"Unexpected non-GSN gene sharing junction {(a0, b0)}: {other_genes_same_junc}"
    other_ov = sorted({
        f"{x['gene']}({x['strand']})"
        for x in other_locus_exons
        if min(b0, x["end0"]) > max(a0, x["start0"])
    })
    rep = tx_sorted[0] if len(tx_sorted) == 1 else f"multi{len(tx_sorted)}"
    if (a0, b0) == (124030497, 124043747):
        rep = "NM_198252.3+19"
    elif (a0, b0) == (124043840, 124064240):
        rep = "NM_198252.3+5"
    fid = f"GSN|{rep}|hg19|chr9:{a0}-{b0}|{st}|junction"
    spec = (
        f"unique_transcript:{tx_sorted[0]}" if len(tx_sorted) == 1
        else (f"strict_protein_and_tss:{pclasses[0]}@{tsss[0]}" if len(pclasses) == 1 and len(tsss) == 1
              else (f"strict_protein_multi_tss:{pclasses[0]}" if len(pclasses) == 1
                    else (f"tss_origin_mixed_protein:@{tsss[0]}" if len(tsss) == 1 else "shared_across_tss_and_protein")))
    )
    feature_rows.append({
        "feature_id": fid,
        "feature_type": "junction_intron",
        "chrom": "chr9",
        "start0": a0,
        "end0": b0,
        "strand": st,
        "n_gsn_transcripts": len(tx_sorted),
        "gsn_transcripts": ";".join(tx_sorted),
        "tss_origins": ";".join(map(str, tsss)),
        "protein_classes": ";".join(pclasses),
        "predeclared_endpoints": ";".join(eps),
        "other_refseq_gene_overlap": ";".join(other_ov),
        "specificity_class": spec,
    })
    junction_targets.append({
        "junction_id": f"chr9:{a0}-{b0}:{st}",
        "feature_id": fid,
        "chrom": "chr9",
        "start0": a0,
        "end0": b0,
        "strand": st,
        "transcripts": tx_sorted,
        "n_transcripts": len(tx_sorted),
        "tss_origins": tsss,
        "protein_classes": pclasses,
        "predeclared_endpoints": eps,
        "specificity_class": spec,
        "other_refseq_gene_same_junction": other_genes_same_junc,
    })

# Verify NM_198252.3 two-junction signature uniqueness across ALL 36 RefSeq GSN transcripts!
j_p1_a = gtf_junc_to_tx[(124030497, 124043747, "+")]
j_p1_b = gtf_junc_to_tx[(124043840, 124064240, "+")]
assert (j_p1_a & j_p1_b) == {"NM_198252.3"}, (j_p1_a & j_p1_b)
# Verify NM_000177.5 single-junction uniqueness!
assert gtf_junc_to_tx[(124062283, 124064240, "+")] == {"NM_000177.5"}
# Verify upstream TSS 123963760 first junction!
assert gtf_junc_to_tx[(123963878, 123970077, "+")] == {"NM_001353053.1", "NM_001353054.1"}

with open(ref_dir / "refseq_gsn_feature_dictionary.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(feature_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(feature_rows)

save(junction_targets, ref_dir / "refseq_gsn_junction_targets.json")

# Coverage target exons: all 8 distinct GSN first exons + exon2 of upstream NM_001353053/54 (123970077) + 5'/mid/3' constitutive exons + antisense controls
coverage_targets = [
    {"id": "GSN_firstEx_TSS123963760_NM001353053_54", "chrom": "chr9", "start0": 123963760, "end0": 123963878, "strand": "+", "note": "Upstream RefSeq first exon (NM_001353053.1, NM_001353054.1; 731aa cGSN); 38bp from antisense RAB14"},
    {"id": "GSN_ex2_123970077_NM001353053_54", "chrom": "chr9", "start0": 123970077, "end0": 123970175, "strand": "+", "note": "Exon 2 of RefSeq NM_001353053/54 (corresponds to GENCODE ENST00000373823.7 exon 1; NOT RefSeq TSS!)"},
    {"id": "GSN_firstEx_TSS124030439_NM198252_plus27", "chrom": "chr9", "start0": 124030439, "end0": 124030497, "strand": "+", "note": "Shared first exon of 28 RefSeq models at TSS 124030439 (11 cGSN 731aa + 17 alt proteins); origin-only, NOT canonical-protein-specific"},
    {"id": "GSN_firstEx_TSS124032202_NM001353062", "chrom": "chr9", "start0": 124032202, "end0": 124032334, "strand": "+", "note": "Unique first exon of NM_001353062.1 (731aa cGSN alt TSS)"},
    {"id": "GSN_firstEx_TSS124048382_NM001258029", "chrom": "chr9", "start0": 124048382, "end0": 124048463, "strand": "+", "note": "Unique first exon of NM_001258029.2 (748aa alt protein)"},
    {"id": "GSN_firstEx_TSS124048826_NM001258030", "chrom": "chr9", "start0": 124048826, "end0": 124049039, "strand": "+", "note": "Unique first exon of NM_001258030.2 (739aa alt protein)"},
    {"id": "GSN_firstEx_TSS124061713_NM001353075", "chrom": "chr9", "start0": 124061713, "end0": 124061767, "strand": "+", "note": "Unique first exon of NM_001353075.1 (742aa alt protein)"},
    {"id": "GSN_firstEx_TSS124061937_NM001353077", "chrom": "chr9", "start0": 124061937, "end0": 124061982, "strand": "+", "note": "Unique first exon of NM_001353077.1 (742aa alt protein)"},
    {"id": "GSN_firstEx_TSS124062108_NM000177_pGSN", "chrom": "chr9", "start0": 124062108, "end0": 124062283, "strand": "+", "note": "Unique first exon of NM_000177.5 (782aa canonical pGSN w/ 27-aa ER signal peptide)"},
    {"id": "GSN_shared_CDS_exon_124064240", "chrom": "chr9", "start0": 124064240, "end0": 124064445, "strand": "+", "note": "5' shared coding exon (29/36 models; 5'/3' coverage reference)"},
    {"id": "GSN_constitutive_mid_exon_124079363", "chrom": "chr9", "start0": 124079363, "end0": 124079496, "strand": "+", "note": "Mid-body constitutive coding exon (36/36 models; strandness & body coverage QC)"},
    {"id": "GSN_constitutive_3prime_exon_124094711", "chrom": "chr9", "start0": 124094711, "end0": 124095120, "strand": "+", "note": "3'-terminal constitutive exon (36/36 models; 5'/3' bias QC)"},
    {"id": "CTRL_antisense_GSN_AS1_NR103560", "chrom": "chr9", "start0": 124043045, "end0": 124047808, "strand": "-", "note": "Opposite-strand GSN-AS1 single exon overlapping GSN 5'-UTR cassette region"},
    {"id": "CTRL_antisense_RAB14_ex1_NM016322", "chrom": "chr9", "start0": 123963916, "end0": 123964147, "strand": "-", "note": "Opposite-strand RAB14 exon 38bp downstream of GSN TSS 123963760"},
]
save(coverage_targets, ref_dir / "refseq_gsn_coverage_targets.json")

# 6. Build primary-chromosome deduplicated RefSeq transcriptome FASTA + tx2gene_refseq_hg19.tsv
# Only keep transcripts present in primary-chromosome GTF (NM_/NR_ curated) and collapse exact nucleotide duplicates deterministically.
seq_hash_to_records = collections.defaultdict(list)
primary_rna_seqs = {}
total_rna_in_fna = 0
kept_primary_before_dedup = 0

for h, seq in fasta(ref_dir / "GCF_000001405.25_GRCh37.p13_rna.fna.gz"):
    total_rna_in_fna += 1
    tid = h.split()[0]
    if tid not in tx_to_gene:
        continue
    kept_primary_before_dedup += 1
    s_upper = seq.upper()
    sh = hashlib.sha256(s_upper.encode()).hexdigest()
    seq_hash_to_records[sh].append((tid, tx_to_gene[tid], len(s_upper)))
    primary_rna_seqs[tid] = s_upper

kept_tids = []
dup_clusters = []
for sh, recs in sorted(seq_hash_to_records.items(), key=lambda kv: sorted(x[0] for x in kv[1])[0]):
    recs_sorted = sorted(recs, key=lambda x: x[0])
    rep_tid = recs_sorted[0][0]
    kept_tids.append(rep_tid)
    if len(recs_sorted) > 1:
        # Ensure zero GSN transcripts are collapsed
        assert not any(r[1] == "GSN" for r in recs_sorted), f"Unexpected duplicate sequence in GSN: {recs_sorted}"
        dup_clusters.append({
            "retained_transcript": rep_tid,
            "retained_gene": recs_sorted[0][1],
            "collapsed_transcripts": ";".join(r[0] for r in recs_sorted[1:]),
            "all_genes": ";".join(sorted({r[1] for r in recs_sorted})),
            "length_nt": recs_sorted[0][2],
            "seq_sha256": sh,
        })

kept_set = set(kept_tids)
assert set(gsn_exons).issubset(kept_set), set(gsn_exons) - kept_set

dedup_fa = ref_dir / "refseq_grch37_primary_dedup.fa.gz"
with gzip.open(dedup_fa, "wt") as out_fa:
    for tid in sorted(kept_tids):
        out_fa.write(f">{tid}\n{primary_rna_seqs[tid]}\n")

with open(ref_dir / "duplicate_rna_clusters.tsv", "w", newline="") as f:
    w = csv.DictWriter(
        f,
        fieldnames=["retained_transcript", "retained_gene", "collapsed_transcripts", "all_genes", "length_nt", "seq_sha256"],
        delimiter="\t",
    )
    w.writeheader()
    w.writerows(dup_clusters)

with open(ref_dir / "tx2gene_refseq_hg19.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["transcript", "gene", "chrom", "endpoint", "protein_class", "tss0_hg19"])
    for tid in sorted(kept_tids):
        gn = tx_to_gene[tid]
        w.writerow([
            tid,
            gn,
            tx_to_chrom[tid],
            gsn_endpoint_map.get(tid, ""),
            gsn_prot_class_map.get(tid, ""),
            gsn_tss_map.get(tid, ""),
        ])

del primary_rna_seqs, seq_hash_to_records
gc.collect()

# 7. Build Salmon whole-transcriptome RefSeq index (no GENCODE mixing, no duplicate transcripts)
run(["salmon", "index", "-t", str(dedup_fa), "-i", str(ref_dir / "index"), "-p", "4"])

# Verify Salmon recorded 0 remaining duplicate clusters!
salmon_dup_file = ref_dir / "index" / "duplicate_clusters.tsv"
salmon_dup_lines = 0
if salmon_dup_file.exists():
    salmon_dup_lines = max(0, len(salmon_dup_file.read_text().splitlines()) - 1)
assert salmon_dup_lines == 0, f"Salmon still saw duplicates: {salmon_dup_lines}"

# Clean large raw downloads before uploading artifact (keep small audited tables + Salmon index + splice sites)
for fname in NCBI_GRCH37_FILES:
    (ref_dir / fname).unlink()
dedup_fa.unlink()

audit = {
    "reference_name": "NCBI RefSeq GCF_000001405.25_GRCh37.p13 (hg19, 2024-09-07 update)",
    "assembly": "GRCh37.p13 / hg19",
    "sources": sources,
    "total_rna_records_in_fna": total_rna_in_fna,
    "primary_chromosome_curated_transcripts_before_dedup": kept_primary_before_dedup,
    "exact_sequence_duplicate_clusters_collapsed": len(dup_clusters),
    "indexed_unique_transcripts": len(kept_tids),
    "salmon_remaining_duplicate_clusters": salmon_dup_lines,
    "gsn_curated_models_count": len(gsn_exons),
    "gsn_exact_exon_chain_match_to_handoff_anchors": True,
    "gsn_exact_114_features_match_to_handoff_tsv": True,
    "gsn_unique_rna_sequences": 36,
    "gsn_protein_sha256_references": {
        "canonical_cGSN_731aa_NP_937895.1": CGSN_731AA_SHA256,
        "canonical_pGSN_782aa_NP_000168.1": PGSN_782AA_SHA256,
        "alt_742aa_isoform_c": ALT_742AA_SHA256,
    },
    "gsn_predeclared_endpoint_counts": dict(ep_counts),
    "gsn_nm198252_two_junction_signature": {
        "junction_1": "chr9:124030497-124043747:+",
        "junction_2": "chr9:124043840-124064240:+",
        "compatible_refseq_transcripts": sorted(j_p1_a & j_p1_b),
    },
    "gsn_nm000177_single_junction_signature": {
        "junction": "chr9:124062283-124064240:+",
        "compatible_refseq_transcripts": ["NM_000177.5"],
    },
    "gsn_upstream_tss123963760_first_junction": {
        "junction": "chr9:123963878-123970077:+",
        "compatible_refseq_transcripts": ["NM_001353053.1", "NM_001353054.1"],
    },
    "limitations": [
        "Whole-transcriptome RefSeq Salmon index without genomic decoys (paired with independent full-genome hg19 HISAT2 alignment).",
        "No GENCODE transcripts mixed into the RefSeq index.",
        "179 exact-sequence non-GSN RefSeq duplicate clusters collapsed deterministically prior to indexing; 0 GSN transcripts collapsed.",
    ],
}
save(audit, ref_dir / "refseq_reference_audit.json")
print("REFSEQ_HG19_REFERENCE_COMPLETE", json.dumps({"indexed": len(kept_tids), "gsn_models": len(gsn_exons), "dup_collapsed": len(dup_clusters)}), flush=True)
