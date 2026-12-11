"""Joint paired-query junction signatures across all 36 curated RefSeq hg19 GSN models.

Audits both:
1. All primary NH=1 MAPQ>=20 anchor>=8 paired query names (clean annotated GSN junction intersection)
2. Strict sensitivity: proper-pair only with zero unannotated GSN-locus junctions
Explicitly distinguishes query-name union counts from UMI/PCR molecular deduplication and full-length protein phasing.
"""
import collections
import csv
import gzip
import json
import pathlib
from common import samples, save

out = pathlib.Path("report")
out.mkdir(exist_ok=True)

inv = list(csv.DictReader(open("reference/refseq_gsn_inventory.tsv"), delimiter="\t"))
assert len(inv) == 36
SET_CGSN_731 = {r["RefSeq_accession_version"] for r in inv if r["protein_class"] == "canonical_cGSN_731aa"}
SET_CGSN_P0 = {r["RefSeq_accession_version"] for r in inv if r["predeclared_endpoint"] == "GSN__cGSN_731aa_TSS123963760"}
SET_CGSN_P1_ALL11 = {
    r["RefSeq_accession_version"]
    for r in inv
    if r["predeclared_endpoint"] in ("GSN__cGSN_731aa_TSS124030439_NM198252", "GSN__cGSN_731aa_TSS124030439_otherUTR")
}
SET_PGSN_782 = {"NM_000177.5"}
SET_ALT_742 = {r["RefSeq_accession_version"] for r in inv if r["protein_class"] == "alt_protein_742aa_isoform_c"}
SET_TSS124030439_ALL28 = {r["RefSeq_accession_version"] for r in inv if int(r["tss0_hg19"]) == 124030439}

assert len(SET_CGSN_731) == 14
assert SET_CGSN_P0 == {"NM_001353053.1", "NM_001353054.1"}
assert len(SET_CGSN_P1_ALL11) == 11
assert len(SET_ALT_742) == 16
assert len(SET_TSS124030439_ALL28) == 28

targets = json.loads(pathlib.Path("reference/refseq_gsn_junction_targets.json").read_text())
junc_to_tx = {x["junction_id"]: set(x["transcripts"]) for x in targets}

J_P1_A = "chr9:124030497-124043747:+"
J_P1_B = "chr9:124043840-124064240:+"
J_P2 = "chr9:124062283-124064240:+"
assert (junc_to_tx[J_P1_A] & junc_to_tx[J_P1_B]) == {"NM_198252.3"}
assert junc_to_tx[J_P2] == {"NM_000177.5"}

SIG_NAMES = [
    "SIG_NM198252_exact",
    "SIG_cGSN_731aa_TSS123963760",
    "SIG_cGSN_731aa_TSS124030439_strict",
    "SIG_cGSN_731aa_strict_class",
    "SIG_pGSN_782aa_NM000177_exact",
    "SIG_alt_742aa_strict_class",
]

rows = []
rows_proper = []
nm198252_details = []
unannotated_junc_summary = collections.Counter()

for s in samples():
    sid = s["sample_alias"]
    p = pathlib.Path("samples") / sid
    qc = json.loads((p / "qc.json").read_text())
    assert qc["whole_genome_input_pair_names"] == int(s["read_count"])

    q_ann = collections.defaultdict(set)
    q_unann = collections.defaultdict(set)
    q_all_proper = collections.defaultdict(lambda: True)

    with gzip.open(p / "GSN_locus_junction_queries.tsv.gz", "rt") as f:
        for rec in csv.DictReader(f, delimiter="\t"):
            qn = rec["query_name"]
            jid = rec["junction_id"]
            is_pp = int(rec["is_proper_pair"]) == 1
            is_ann = int(rec["is_annotated_gsn"]) == 1
            if not is_pp:
                q_all_proper[qn] = False
            else:
                _ = q_all_proper[qn]
            if is_ann:
                q_ann[qn].add(jid)
            else:
                q_unann[qn].add(jid)
                unannotated_junc_summary[(sid, jid)] += 1

    cnt = collections.Counter()
    cnt_pp = collections.Counter()
    diag = collections.Counter()

    all_qnames = set(q_ann) | set(q_unann)
    for qn in all_qnames:
        ann_js = q_ann.get(qn, set())
        unann_js = q_unann.get(qn, set())
        is_pp = q_all_proper[qn]
        has_unann = len(unann_js) > 0

        if not ann_js:
            diag["only_unannotated_gsn_locus_junction"] += 1
            continue

        diag["total_annotated_gsn_queries"] += 1
        if has_unann:
            diag["annotated_plus_unannotated_junction_queries"] += 1
            continue

        compat = set.intersection(*(junc_to_tx[j] for j in ann_js))
        if not compat:
            diag["incompatible_with_any_single_refseq_model"] += 1
            continue

        has_p1_pair = (J_P1_A in ann_js) and (J_P1_B in ann_js)
        if has_p1_pair:
            diag["explicit_NM198252_two_junction_pair_queries"] += 1
            if is_pp:
                diag["explicit_NM198252_two_junction_pair_proper_queries"] += 1

        matched_any_sig = False
        if compat == {"NM_198252.3"}:
            cnt["SIG_NM198252_exact"] += 1
            if is_pp:
                cnt_pp["SIG_NM198252_exact"] += 1
            matched_any_sig = True
            nm198252_details.append({
                "sample": sid,
                "condition": s["condition"],
                "query_name": qn,
                "is_proper_pair": int(is_pp),
                "junctions": ";".join(sorted(ann_js)),
                "n_junctions": len(ann_js),
                "has_canonical_two_junction_pair": int(has_p1_pair),
            })
        if compat <= SET_CGSN_P0:
            cnt["SIG_cGSN_731aa_TSS123963760"] += 1
            if is_pp:
                cnt_pp["SIG_cGSN_731aa_TSS123963760"] += 1
            matched_any_sig = True
        if compat <= SET_CGSN_P1_ALL11:
            cnt["SIG_cGSN_731aa_TSS124030439_strict"] += 1
            if is_pp:
                cnt_pp["SIG_cGSN_731aa_TSS124030439_strict"] += 1
            matched_any_sig = True
        if compat <= SET_CGSN_731:
            cnt["SIG_cGSN_731aa_strict_class"] += 1
            if is_pp:
                cnt_pp["SIG_cGSN_731aa_strict_class"] += 1
            matched_any_sig = True
        if compat == SET_PGSN_782:
            cnt["SIG_pGSN_782aa_NM000177_exact"] += 1
            if is_pp:
                cnt_pp["SIG_pGSN_782aa_NM000177_exact"] += 1
            matched_any_sig = True
        if compat <= SET_ALT_742:
            cnt["SIG_alt_742aa_strict_class"] += 1
            if is_pp:
                cnt_pp["SIG_alt_742aa_strict_class"] += 1
            matched_any_sig = True

        if not matched_any_sig:
            if compat <= SET_TSS124030439_ALL28:
                diag["ambiguous_TSS124030439_mixed_protein_queries"] += 1
            elif len(compat) >= 35:
                diag["constitutive_shared_35_36_models_queries"] += 1
            else:
                diag["other_alt_or_shared_queries"] += 1

    rows.append({
        "sample": sid,
        "condition": s["condition"],
        "genome_unique_pair_names": qc["whole_genome_unique_pair_names"],
        **{k: cnt[k] for k in SIG_NAMES},
        **{k: diag[k] for k in sorted(diag)},
    })
    rows_proper.append({
        "sample": sid,
        "condition": s["condition"],
        "genome_proper_unique_pair_names": qc["whole_genome_proper_unique_pair_names"],
        **{k: cnt_pp[k] for k in SIG_NAMES},
    })

all_keys = list(dict.fromkeys(k for r in rows for k in r))
with open(out / "refseq_joint_signature_counts.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=all_keys, restval=0)
    w.writeheader()
    w.writerows(rows)

with open(out / "refseq_joint_signature_counts_proper_pair.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows_proper[0].keys()), restval=0)
    w.writeheader()
    w.writerows(rows_proper)

with gzip.open(out / "refseq_NM198252_exact_queries.tsv.gz", "wt", newline="") as f:
    w = csv.DictWriter(
        f,
        fieldnames=["sample", "condition", "query_name", "is_proper_pair", "junctions", "n_junctions", "has_canonical_two_junction_pair"],
        delimiter="\t",
    )
    w.writeheader()
    w.writerows(nm198252_details)

# Top unannotated GSN-locus junctions audit
unann_by_j = collections.defaultdict(lambda: {s["sample_alias"]: 0 for s in samples()})
for (sid, jid), n in unannotated_junc_summary.items():
    unann_by_j[jid][sid] = n
unann_rows = []
for jid, smap in sorted(unann_by_j.items(), key=lambda kv: -sum(kv[1].values())):
    tot = sum(smap.values())
    if tot >= 3:
        unann_rows.append({"junction_id": jid, "total_6_samples": tot, **smap})
with open(out / "GSN_locus_unannotated_junctions_audit.csv", "w", newline="") as f:
    fns = ["junction_id", "total_6_samples"] + [s["sample_alias"] for s in samples()]
    w = csv.DictWriter(f, fieldnames=fns)
    w.writeheader()
    w.writerows(unann_rows)

save({
    "reference": "NCBI RefSeq GCF_000001405.25_GRCh37.p13 (hg19), all 36 curated GSN models",
    "predeclared_signatures": SIG_NAMES,
    "NM198252_two_junction_pair": [J_P1_A, J_P1_B],
    "NM198252_pair_intersection_across_36_refseq_models": sorted(junc_to_tx[J_P1_A] & junc_to_tx[J_P1_B]),
    "NM000177_single_junction": J_P2,
    "NM000177_junction_compatible_models": sorted(junc_to_tx[J_P2]),
    "scope": "Primary NH=1 MAPQ>=20 anchor>=8 union paired query names; excludes queries with unannotated GSN-locus junctions; proper-pair sensitivity reported separately. Not UMI/PCR deduplicated molecules or full-length proteins.",
}, out / "refseq_signature_design.json")

print("JOINT_SIGNATURES_REFSEQ_COMPLETE", json.dumps(rows), flush=True)
