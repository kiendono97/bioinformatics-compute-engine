# Input contracts

All CLI commands run from repository root. Tables use TSV (`.tsv`) or CSV (`.csv`); first matrix column is unique feature/gene ID. Numeric matrix values must be finite. Limits: <=100 MiB/file, 2..60,000 features, 4..100 samples, <=5 million cells. Paths and IDs are treated as public information in GitHub runs.

## Bulk counts and microarray

`counts.tsv` (raw integer counts, gene rows; never TPM/FPKM/log values):

```text
gene_id	s1	s2	s3	s4
GENE_A	100	120	400	420
GENE_B	80	90	20	25
```

The tiny table illustrates the schema only: bulk models require at least 20 genes after `filterByExpr`. Use genome-consistent, unique gene identifiers; decide aggregation of duplicate gene IDs scientifically before input. Size factor/TMM normalization occurs inside each bulk method.

`samples.tsv`:

```text
sample	condition
s1	control
s2	control
s3	treated
s4	treated
```

IDs must match matrix columns exactly; row ordering is aligned by sample ID. At least two independent biological replicates per group (more are recommended). Explicit `reference` and `treatment` determine direction: positive log2FC = higher in treatment. Optional categorical `batch` adds `~batch+condition`; rank-deficient/confounded or saturated designs fail. Other metadata columns are ignored; complex designs require modifying and reviewing the analysis.

For microarray use the same layout, but values must already be appropriately normalized log2 intensities. The engine cannot infer scale from values; it applies no silent log/quantile transform. Keep probe/feature IDs unless a documented probe-to-gene mapping and aggregation is supplied externally. No raw CEL preprocessing is performed.

## GSEA

Ranks TSV: `gene_id`, `stat`, one unique gene per row, finite signed test statistic. Bulk `ranks.tsv` is suitable: Wald stat (DESeq2), signed sqrt(F) (edgeR QL), moderated t (voom). Missing statistics are omitted, not replaced by zero.

GMT: each tab-separated line is `PATHWAY_NAME<TAB>DESCRIPTION<TAB>GENE1<TAB>GENE2...`. Genes and ranks must share species and ID namespace. Pathways with 10..500 rank-overlapping genes are tested; FDR refers to supplied tested sets. Supply licensed gene sets yourself; no gene sets are redistributed. Tied rank warnings require review; no random jitter is added. Multilevel fgsea uses seed 42, eps 1e-8 and BiocParallel SerialParam.

## Peaks and TSS

BED: no header; at least `chrom`, `start`, `end`. BED coordinates are **0-based half-open**. Additional columns are ignored. At most 100,000 peaks. Input order generates stable `peak_1` IDs.

TSS TSV columns: `gene_id`, `chrom`, `tss`, `strand`, `genome`. `tss` is **1-based**, `strand` is `+` or `-`, one representative TSS per unique gene; <=100,000 TSS. Every `genome` must equal the explicit CLI genome build. BED itself has no build metadata: you must independently verify its build and chromosome naming. Do not mix GRCh37/GRCh38 or `1`/`chr1` conventions.

Nearest TSS is chosen on the same chromosome from peak midpoint (rounded down). Distance is exact midpoint minus TSS, multiplied by -1 for minus-strand genes; negative means upstream. Equidistant ties choose lexicographically first gene_id. Unmatched chromosome yields NA; entirely nonoverlapping naming fails. `within_3kb_tss` is a symmetric proximity flag, not a regulatory annotation. No transcript isoform, exon/intron, enhancer or causal target inference is made.

## QC and provenance

R QC uses method-specific log normalized expression, unscaled centered PCA and Pearson sample correlation; PDF has PCA and correlation heatmap. Python QC uses log2(CPM+1), unscaled centered SVD PCA and Pearson correlation. Their PCA values need not match because transforms differ. Python flags raw library size <20% of median for manual review; no automatic exclusion. Count/processed matrix QC cannot substitute for FastQC, alignment QC or assay-specific QC.

Inputs, contrast, design, runtime packages and session information are written with results. Hashes identify files, not biological correctness or authorization. Review all plots, library distributions, study design and preprocessing before interpreting p-values.
