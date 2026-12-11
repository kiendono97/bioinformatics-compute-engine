#!/usr/bin/env python3
"""Summarize genome-wide DTU results, generate publication plot, and write SHA256 manifest."""
import csv
import hashlib
import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPORT = "dtu_report"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv_rows(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def build_plot():
    boot_rows = read_csv_rows(f"{REPORT}/GSN_paired_50bootstrap_isoform_balance.csv")
    acc_rows = read_csv_rows(f"{REPORT}/GSN_hg19_acceptor_clusters_DTU_satuRn.csv")

    samples = ["GSM7915839", "GSM7915840", "GSM7915841", "GSM7915842", "GSM7915843", "GSM7915844"]
    labels = ["Ctrl1\n(839)", "Ctrl2\n(840)", "Ctrl3\n(841)", "KD1\n(842)", "KD2\n(843)", "KD3\n(844)"]
    colors = ["#2b6cb0"] * 3 + ["#c53030"] * 3

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), dpi=180)

    # Panel A: Paired 50-bootstrap cGSN/pGSN TPM ratio
    sub_r = {r["sample"]: r for r in boot_rows if r["metric"] == "cGSN_over_pGSN_TPM"}
    pts = [float(sub_r[s]["point_estimate"]) for s in samples]
    lo = [pts[i] - float(sub_r[samples[i]]["paired_alloc_CI95_low"]) for i in range(6)]
    hi = [float(sub_r[samples[i]]["paired_alloc_CI95_high"]) - pts[i] for i in range(6)]
    x = np.arange(6)
    axes[0].bar(x, pts, color=colors, alpha=0.85, edgecolor="black", linewidth=0.6)
    axes[0].errorbar(x, pts, yerr=[lo, hi], fmt="none", ecolor="black", capsize=4, linewidth=1.2)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, fontsize=8.5)
    axes[0].set_ylabel("cGSN (731aa) / pGSN (782aa) TPM ratio")
    axes[0].set_title("A. RefSeq hg19 cGSN/pGSN Ratio\n(bars: point; error: paired 50-boot 95% alloc CI)", fontsize=9.5)
    axes[0].grid(axis="y", linestyle=":", alpha=0.5)

    # Panel B: Paired 50-bootstrap cGSN / (cGSN + pGSN) share
    sub_s = {r["sample"]: r for r in boot_rows if r["metric"] == "cGSN_share_of_cp_TPM"}
    pts_s = [float(sub_s[s]["point_estimate"]) * 100 for s in samples]
    lo_s = [pts_s[i] - float(sub_s[samples[i]]["paired_alloc_CI95_low"]) * 100 for i in range(6)]
    hi_s = [float(sub_s[samples[i]]["paired_alloc_CI95_high"]) * 100 - pts_s[i] for i in range(6)]
    axes[1].bar(x, pts_s, color=colors, alpha=0.85, edgecolor="black", linewidth=0.6)
    axes[1].errorbar(x, pts_s, yerr=[lo_s, hi_s], fmt="none", ecolor="black", capsize=4, linewidth=1.2)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels, fontsize=8.5)
    axes[1].set_ylabel("cGSN / (cGSN + pGSN) usage (%)")
    axes[1].set_title("B. RefSeq hg19 cGSN Usage Share\n(paired 50-bootstrap allocation CI)", fontsize=9.5)
    axes[1].set_ylim(0, 50)
    axes[1].grid(axis="y", linestyle=":", alpha=0.5)

    # Panel C: Direct hg19 chr9:124064240:+ acceptor cluster usage (ZERO Salmon EM)
    acc_124064240 = [r for r in acc_rows if r["cluster_id"] == "chr9:124064240:+"]
    j_c = next((r for r in acc_124064240 if r["junction_id"] == "chr9:124043840-124064240:+"), None)
    j_p = next((r for r in acc_124064240 if r["junction_id"] == "chr9:124062283-124064240:+"), None)
    if j_c and j_p:
        c_cnts = [float(j_c[s]) for s in samples]
        p_cnts = [float(j_p[s]) for s in samples]
        tot_cl = [sum(float(r[s]) for r in acc_124064240) for s in samples]
        prop_c = [c_cnts[i] / tot_cl[i] * 100 for i in range(6)]
        prop_p = [p_cnts[i] / tot_cl[i] * 100 for i in range(6)]
        axes[2].bar(x - 0.18, prop_c, width=0.36, color="#d69e2e", edgecolor="black", linewidth=0.6, label="cGSN 124043840-124064240")
        axes[2].bar(x + 0.18, prop_p, width=0.36, color="#2f855a", edgecolor="black", linewidth=0.6, label="pGSN 124062283-124064240")
        axes[2].set_xticks(x)
        axes[2].set_xticklabels(labels, fontsize=8.5)
        axes[2].set_ylabel("Direct splice-acceptor usage (%)")
        axes[2].set_title("C. Direct hg19 Acceptor chr9:124064240:+\n(ZERO Salmon EM; unique HISAT2 RF reads)", fontsize=9.5)
        axes[2].set_ylim(0, 100)
        axes[2].legend(fontsize=7.5, loc="upper right")
        axes[2].grid(axis="y", linestyle=":", alpha=0.5)

    plt.tight_layout()
    plt.savefig(f"{REPORT}/DTU_GSN_isoform_balance_summary.png", dpi=180)
    plt.close(fig)


def main():
    build_plot()
    # Consolidate checksums for every file in dtu_report/
    manifest = {}
    for fn in sorted(os.listdir(REPORT)):
        p = os.path.join(REPORT, fn)
        if os.path.isfile(p) and fn != "checksums.json":
            manifest[fn] = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
    with open(f"{REPORT}/checksums.json", "w") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
    print(f"DTU summary complete: {len(manifest)} files hashed in {REPORT}/checksums.json")


if __name__ == "__main__":
    main()
