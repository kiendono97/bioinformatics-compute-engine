# Validation status

**Observed result: SUCCESS**, 2026-12-07. [GitHub Actions run #1](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/47793680067) executed commit [`04c3a5be076c65276199e4dfa77a814b7d45b21e`](https://github.com/kiendono97/bioinformatics-compute-engine/commit/04c3a5be076c65276199e4dfa77a814b7d45b21e) on the standard `ubuntu-24.04` runner. Job logs and final API status were checked; every setup, compute, summary and artifact upload step succeeded. Run duration was about 5 minutes including a clean dependency install. Later documentation-only commits do not change the tested pipeline.

| Check | Local macOS | GitHub Linux |
| --- | --- | --- |
| DESeq2, edgeR QL, limma-voom | PASS | PASS |
| Microarray limma | PASS | PASS |
| fgsea GSEA, positive/negative sets | PASS | PASS |
| GenomicRanges peaks/TSS, coordinates/strand/ties/build | PASS | PASS |
| Count/sample/batch validation | PASS | PASS |
| Python QC, 2 test methods + CLI | PASS | PASS |
| Resource-limited dispatch and artifact creation | Local smoke only | PASS |

Runtime on GitHub: R 4.5.0 / Bioconductor 3.21 / Python 3.11.11; DESeq2 1.48.2, edgeR 4.6.3, limma 3.64.3, fgsea 1.34.2, GenomicRanges 1.60.0, GEOquery 2.76.0, NumPy 1.26.4, pandas 2.2.3, SciPy 1.13.1. GEOquery was installed; live data retrieval was not tested. Local R used the same main package versions except limma 3.64.1; Python was 3.9 with the same pinned Python packages. Local CLI microarray and dispatcher rejection checks also passed. All 30 published source/doc files were compared byte-for-byte with the local tested files before the run.

The optional artifact `public-omics-47793680067` was uploaded successfully (186,183 bytes), with automatic expiry **2026-12-08 18:53 JST**. Download it from the run page while available. Runtime/package records, summary, synthetic result tables, QC PDFs and SHA256 manifests are included. Logs and this [permanent validation record](validation-run.json) remain the provenance references after artifact expiry; GitHub retention policies still apply.

GSEA emitted expected numerical warnings for extremely strong synthetic sets (p below the configured eps=1e-8) and an imprecise pathway estimate (`log2err=NA`). Warnings are preserved in logs; PASS checks signal direction and recovery, not precision of extreme p-values. No biological conclusion is inferred from these synthetic results.

The full suite requires PASS for DESeq2, edgeR QL, limma-voom, limma microarray, fgsea GSEA, GenomicRanges peak/TSS annotation and input validation. It then runs Python QC assertions and a separate QC CLI invocation. Synthetic inputs use seed 20261207, 1,200 genes, ten samples and known up/down effects. Tests check effect direction/recovery, adjusted p-value range, enrichment direction, coordinate/strand/tie handling, numeric input rejection, sample-ID alignment and batch confounding. Outputs include QC PDF, tables, package/session records and SHA256 manifest.

Not validated by synthetic suite: live GEO downloads, any actual biological study, raw sequencing/CEL preprocessing, ChIPseeker, complex designs, clinical interpretation, all operating systems or every resource boundary. No full environment lock or dependency security audit is claimed. Upstream repository/license/commit checks establish provenance, not a security or scientific certification.
