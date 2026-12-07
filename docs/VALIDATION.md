# Validation status

See the [Actions workflow runs](https://github.com/kiendono97/bioinformatics-compute-engine/actions/workflows/compute.yml) for the actual tested commit and status. A workflow file existing does not imply a successful run. This document is updated with observed results after execution.

The full suite requires PASS for DESeq2, edgeR QL, limma-voom, limma microarray, fgsea GSEA, GenomicRanges peak/TSS annotation and input validation. It then runs Python QC assertions and a separate QC CLI invocation. Synthetic inputs use seed 20261207, 1,200 genes, ten samples and known up/down effects. Tests check effect direction/recovery, adjusted p-value range, enrichment direction, coordinate/strand/tie handling, numeric input rejection, sample-ID alignment and batch confounding. Outputs include QC PDF, tables, package/session records and SHA256 manifest.

Not validated by synthetic suite: live GEO downloads, any actual biological study, raw sequencing/CEL preprocessing, ChIPseeker, complex designs, clinical interpretation, all operating systems or every resource boundary. No full environment lock or dependency security audit is claimed. Upstream repository/license/commit checks establish provenance, not a security or scientific certification.
