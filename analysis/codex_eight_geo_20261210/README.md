# Independent eight-GEO cGSN / pGSN analysis

Base: `analysis/znf750-klf4-gsn-20261210` at `5c7bf37057847a5bc23f4266d8a009d2c0fba4c1`.
Isolated branch: `analysis/codex-eight-geo-20261210`. Only this directory and eight `codex-eight-gse*.yml` workflows are added. No main changes, no cancellation of existing runs. Each study has an independent workflow, sample matrix and run-specific artifacts; no TPM pooling.

## Verified designs and claim boundaries

| GEO | Selected assay and units | Analysis |
|---|---|---|
| GSE201094 | 6 RNA libraries; Alpha/Golf/Hotel progenitor–96h differentiation pairs | Paired log expression and log odds of isoform usage; donor omission; full-genome HISAT2 split reads |
| GSE73305 | 6 RNA libraries; UD,24–120h; one per time | Descriptive time course and correlations; no inferential replication |
| GSE228631 | 15 RNA libraries; pooled neonatal cells, 3 replicates in each of 5 groups | Sample-level exploratory correlation; categorical group adjustment; no invented donor pairing |
| GSE107871 | 24 RNA libraries; KC and skin separately; PP/PN patients 1–4, NN controls 5–8 | PP/PN–NN Welch log-expression models, paired PP–PN; independent-donor correlation subsets |
| GSE35468 | 3 RNA libraries; d0,d3,d6 | Descriptive only, no replicated DE |
| GSE76647 | 10 RNA libraries; FOXC1 KD/control × basal/day5, 2–3 replicates/cell | Stage-specific perturbation and differentiation contrasts; unknown donor; exploratory |
| GSE110014 | 6 RNA libraries: total 1/control +1/KD, polysome 2/control +2/KD | Descriptive YBX1 effects within fraction; no translation efficiency significance |
| GSE84662 | 52 mixed-assay samples, ChIP subset only for this pipeline | Publisher hg19 bigWig promoter/locus measurements; other assays inventoried and excluded |

The JSON files preserve GEO titles, explicit metadata and SRX accessions. Every RNA preparation rechecks live GEO identity and ENA sample/run mapping. GEO SOFT snapshots have SHA256; ENA transfer bytes and MD5 are verified before quantification. Multiple runs are combined at biological sample, not treated as replicates. ENA mate files are selected explicitly when orphan files also exist.

## Reference and isoform audit

GENCODE v47 complete human transcriptome index, Salmon selective alignment (`--validateMappings`), automatic library type, sequence/GC bias, 20 inferential bootstraps. No genome decoys: this limitation and mapping QC are explicit. All GSN transcripts map to exact RefSeq full protein sequence equality with cGSN NP_937895.1 or pGSN NP_000168.1; all other GSN transcripts stay unclassified. Classification must exactly agree with validated run 48448412089. Every reference is hashed, with protein length and sequence hashes retained. Unclassified does not imply absent or nonfunctional protein. Class-summed TPM and estimated fragments are kept separate from total GSN.

GSE201094 junction evidence uses complete FASTQs and the GRCh38 whole-genome HISAT2 index. Counts are unique fragment names with NH=1, MAPQ>=20 and >=8bp aligned anchors on both sides. Junctions are marked class-specific only if all annotated GSN transcripts using them belong to one class; shared and unclassified junctions remain visible. This is distinct from the annotation target list. Other RNA studies explicitly report junction alignment not run.

## Statistics and QC

10 candidates: ZNF750 KLF4 AHR SRF YBX1 YBX3 BACH1 NME2 EHF ZNF302. Markers: KRT14 KRT10 IVL FLG LOR; FOXC1 is an additional manipulation check.

Effects are differences in mean `log2(TPM+0.1)` (paired t or Welch t where supportable), with 95% t confidence intervals and BH adjustment within each contrast across reported features. Usage is exploratory log2 isoform odds with a 0.1 pseudocount, not a dedicated count-based DTU method. The estimated counts and effective lengths permit later tximport/count-model work. Current output is not DESeq2 or a negative-binomial DE analysis. Quantification uncertainty is archived but not propagated into between-sample models.

Pearson and Spearman are computed within study/subset on log expression. Pearson/partial CI uses Fisher transformation; Spearman CI uses a deterministic 1000-resample bootstrap. Partial Pearson requires independent units and residual df>=5; model rank/covariates/df are reported. FDR includes all 30 candidate–isoform tests per subset/method. Time-course pseudoreplication and repeated donor points receive descriptive correlations without inferential p/CI. GSE107871 correlation subsets contain one condition per donor; donor omission is descriptive. Pooled-culture experimental replicates do not imply donor-level replication. Leave-one-donor-out is available only for identified donor designs.

Sample outputs include complete Salmon quant.sf and auxiliary files, read depth, mapped fraction, library type, raw FASTQ quality reports, PCA and robust-distance flags. No automatic outlier exclusion. Mapping <50% and processed fragments <1 million are flags, not universal biological exclusion thresholds. Single-end libraries use assumed fragment mean=200, SD=80, disclosed in QC.

## Epigenomics

GSE84662 processed ChIP bigWigs are analyzed in their deposited hg19 build with hg19 RefSeq GSN NM_198252 and NM_000177 promoter windows (TSS ±1kb). The locus includes ±100kb flanks and 2kb signal bins. SHA256, coverage and local background are reported. Ratios are not ChIP/input enrichment; there is no new raw alignment, peak calling, FRiP or IDR. Two-donor histone data and single EHF track support descriptive chromatin context only. Promoter overlap does not prove isoform-specific regulation, and absent candidate ChIP is missing evidence.

## Runtime and evidence

Ubuntu 24.04 / Python 3.11; apt tool versions are logged, Python statistics versions pinned in YAML. Disposable runners remove unused Android/.NET/GHC/CodeQL directories to fit full FASTQ downloads. Each sample has a 330-minute bound; full RNA workflows can take hours. No read subsampling is presented as complete data. Partial/failing samples upload whatever was produced; report manifests name missing samples. Workflow success alone is not scientific validity. Read actual logs, counts, QC and report status before reporting any biological finding.
