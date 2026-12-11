"""Compile QC, per-sample RefSeq TPM/estimated counts, first-exon/5'-3' coverage, plots, and SHA256 manifest."""
import json
import pathlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import digest, samples, save

out = pathlib.Path("report")
out.mkdir(exist_ok=True)

mapping = pd.read_csv("reference/tx2gene_refseq_hg19.tsv", sep="\t").set_index("transcript")
gsn_map = mapping[mapping["gene"] == "GSN"]
assert len(gsn_map) == 36

rows = []
qcs = []
cov_rows = []
tx_rows = []
junc_rows = []

for s in samples():
    sid = s["sample_alias"]
    p = pathlib.Path("samples") / sid
    qc = json.loads((p / "qc.json").read_text())
    tr = json.loads((p / "transfers.json").read_text())[0]
    cov = json.loads((p / "first_exon_coverage.json").read_text())
    q = pd.read_csv(p / "quant/quant.sf", sep="\t")
    assert len(q) == len(mapping) and set(q["Name"]) == set(mapping.index)

    q["gene"] = q["Name"].map(mapping["gene"])
    gsn = q[q["gene"] == "GSN"].copy()
    gsn["endpoint"] = gsn["Name"].map(mapping["endpoint"])
    gsn["protein_class"] = gsn["Name"].map(mapping["protein_class"])
    gsn["tss0_hg19"] = gsn["Name"].map(mapping["tss0_hg19"])
    gsn["sample"] = sid
    gsn["condition"] = s["condition"]
    tx_rows.append(gsn)

    z = {"sample": sid, "run": s["run_accession"], "condition": s["condition"]}
    for ep, g in gsn.groupby("endpoint"):
        z[ep + "_TPM"] = float(g["TPM"].sum())
        z[ep + "_est_counts"] = float(g["NumReads"].sum())
    z["GSN__cGSN_731aa_TSS124030439_all11_TPM"] = z["GSN__cGSN_731aa_TSS124030439_NM198252_TPM"] + z["GSN__cGSN_731aa_TSS124030439_otherUTR_TPM"]
    z["GSN__cGSN_731aa_TSS124030439_all11_est_counts"] = z["GSN__cGSN_731aa_TSS124030439_NM198252_est_counts"] + z["GSN__cGSN_731aa_TSS124030439_otherUTR_est_counts"]
    z["GSN__cGSN_731aa_total_TPM"] = float(gsn.loc[gsn["protein_class"] == "canonical_cGSN_731aa", "TPM"].sum())
    z["GSN__cGSN_731aa_total_est_counts"] = float(gsn.loc[gsn["protein_class"] == "canonical_cGSN_731aa", "NumReads"].sum())
    z["GSN__total_all36_TPM"] = float(gsn["TPM"].sum())
    z["GSN__total_all36_est_counts"] = float(gsn["NumReads"].sum())
    disjoint_sum = sum(
        z[ep + "_TPM"]
        for ep in [
            "GSN__cGSN_731aa_TSS123963760",
            "GSN__cGSN_731aa_TSS124030439_NM198252",
            "GSN__cGSN_731aa_TSS124030439_otherUTR",
            "GSN__cGSN_731aa_TSS124032202",
            "GSN__pGSN_782aa_TSS124062108_NM000177",
            "GSN__alt_742aa_TSS124030439",
            "GSN__alt_other_proteins_origins",
        ]
    )
    assert np.isclose(z["GSN__total_all36_TPM"], disjoint_sum, rtol=1e-6)
    rows.append(z)

    # 5'/3' coverage and strandness QC from first_exon_coverage.json
    mid_sense = cov["GSN_constitutive_mid_exon_124079363"]["sense_unique_pair_names"]
    mid_anti = cov["GSN_constitutive_mid_exon_124079363"]["antisense_unique_pair_names"]
    ex3_sense = cov["GSN_constitutive_3prime_exon_124094711"]["sense_unique_pair_names"]
    ex5_cds = cov["GSN_shared_CDS_exon_124064240"]["sense_unique_pair_names"]

    qcs.append({
        "sample": sid,
        "run_accession": s["run_accession"],
        "condition": s["condition"],
        "sra_archive_bytes": tr["archive_bytes"],
        "sra_archive_sha256": tr["archive_sha256"],
        "extraction_method": tr.get("extraction_method"),
        "raw_pairs": int(s["read_count"]),
        "raw_bases": int(s["base_count"]),
        "read1_mean_length": qc["raw"]["read1_mean_length"],
        "read2_mean_length": qc["raw"]["read2_mean_length"],
        "q30_rate": qc["raw"]["q30_rate"],
        "duplication_rate": qc.get("duplication_rate"),
        "insert_size_peak": qc.get("insert_size_peak"),
        "salmon_refseq_mapping_pct": qc["salmon"]["percent_mapped"],
        "salmon_library_types": ";".join(qc["salmon"].get("library_types", [])),
        "salmon_bootstraps": qc["salmon"].get("num_bootstraps"),
        "hisat2_hg19_unique_pair_names": qc["whole_genome_unique_pair_names"],
        "hisat2_hg19_unique_fraction": qc["whole_genome_unique_pair_names"] / int(s["read_count"]),
        "hisat2_hg19_proper_unique_pair_names": qc["whole_genome_proper_unique_pair_names"],
        "hisat2_hg19_index_sha256": qc["reference"]["HISAT2_index_archive_sha256"],
        "gsn_mid_exon_sense_fraction": mid_sense / (mid_sense + mid_anti) if (mid_sense + mid_anti) > 0 else np.nan,
        "gsn_5primeCDS_to_3primeExon_ratio": ex5_cds / ex3_sense if ex3_sense > 0 else np.nan,
    })

    for cid, cinfo in cov.items():
        cov_rows.append({
            "sample": sid,
            "condition": s["condition"],
            "target_id": cid,
            "chrom": cinfo["chrom"],
            "start0": cinfo["start0"],
            "end0": cinfo["end0"],
            "strand": cinfo["strand"],
            "sense_unique_pair_names": cinfo["sense_unique_pair_names"],
            "antisense_unique_pair_names": cinfo["antisense_unique_pair_names"],
            "sense_fraction": cinfo["sense_fraction"],
            "note": cinfo["note"],
        })

    for x in json.loads((p / "GSN_junction_support.json").read_text()):
        junc_rows.append({
            "sample": sid,
            "condition": s["condition"],
            **{k: (";".join(map(str, v)) if isinstance(v, list) else v) for k, v in x.items()},
        })

d = pd.DataFrame(rows).sort_values("sample")
d.to_csv(out / "refseq_sample_endpoint_TPM_and_est_counts.csv", index=False)
pd.DataFrame(qcs).sort_values("sample").to_csv(out / "refseq_sample_QC.csv", index=False)
pd.DataFrame(cov_rows).to_csv(out / "refseq_first_exon_and_5to3_coverage.csv", index=False)
pd.concat(tx_rows).to_csv(out / "refseq_all36_GSN_transcripts_per_sample.csv", index=False)
pd.DataFrame(junc_rows).to_csv(out / "refseq_GSN_junction_support_all_samples.csv", index=False)

# Plot key predeclared RefSeq hg19 endpoints (TPM)
plot_eps = [
    ("GSN__cGSN_731aa_TSS123963760", "Upstream cGSN\nTSS 123963760 (2 txs)"),
    ("GSN__cGSN_731aa_TSS124030439_NM198252", "NM_198252.3\nTSS 124030439 (1 tx)"),
    ("GSN__cGSN_731aa_TSS124030439_all11", "cGSN 731aa\nTSS 124030439 (11 txs)"),
    ("GSN__cGSN_731aa_total", "cGSN 731aa total\n(14 txs)"),
    ("GSN__pGSN_782aa_TSS124062108_NM000177", "pGSN NM_000177.5\nTSS 124062108 (1 tx)"),
    ("GSN__alt_742aa_TSS124030439", "Alt 742aa iso-c\nTSS 124030439 (14 txs)"),
]
fig, axs = plt.subplots(1, len(plot_eps), figsize=(17, 4.3))
for ax, (ep, title) in zip(axs, plot_eps):
    for i, cond in enumerate(["control", "ZNF750_KD"]):
        y = d.loc[d["condition"] == cond, ep + "_TPM"]
        ax.scatter(np.linspace(i - 0.08, i + 0.08, len(y)), y, color=["#2563eb", "#dc2626"][i], s=42)
        ax.hlines(y.mean(), i - 0.18, i + 0.18, color="black", lw=1.8)
    ax.set_title(title, fontsize=9)
    ax.set_xticks([0, 1], ["Ctrl", "KD"])
    ax.set_ylabel("TPM")
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("GSE248486 | Native NCBI RefSeq GRCh37.p13 (hg19) | 6 complete raw libraries (n=3/group, poly(I:C))")
fig.tight_layout()
fig.savefig(out / "refseq_hg19_GSN_endpoints_TPM.png", dpi=180)
plt.close(fig)

# Checksum manifest
manifest = []
for fp in sorted(out.rglob("*")):
    if fp.is_file() and fp.name != "checksums.json":
        manifest.append({"path": str(fp), "bytes": fp.stat().st_size, "sha256": digest(fp)})
save(manifest, out / "checksums.json")
save({"sample_count": len(d), "complete": True, "reference": "NCBI RefSeq GCF_000001405.25_GRCh37.p13 (hg19)"}, out / "completion.json")
print("SUMMARY_REFSEQ_HG19_COMPLETE", len(d), flush=True)
