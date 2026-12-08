# Public skin series repair

Scope: repair the four failed jobs in run 48002397842 and audit GSE316224 /
GSE316225. The original GSE32685 scientific outputs are not recomputed; their
archive SHA-256 is `2c843f8b8d2d30b6fffa4f9ed312c65e6749d53294d878e3dd1a0a1e574600f9`.
A separate job verifies the original output checksums and preserves them for
90 days. Each new dataset artifact requests 90 days, subject to GitHub limits.

## Dataset rules

* GSE274560: remove only the documented numeric prefix before `UH-` in GEO
  identifiers. Require a complete bijection for all 16 raw-count libraries.
  Eight healthy versus eight lesional CD45-negative epidermal samples; no
  unsupported pairing or cell-state interpretation of bulk tissue.
* GSE171170: parse quoted `Ensembl.version|symbol` identifiers, map the Ensembl
  component, retain supplied symbols and conflicts. Six groups of three wells;
  the source paper explicitly says triplicate cultures, not independent donors.
  TMM/voom contrasts and log-scale TWEAK x TNF / TWEAK x IL17 interactions are
  exploratory within this culture experiment. No donor block is fabricated.
* GSE173706: each CSV contains raw counts on an Ensembl gene axis. Unambiguous
  Ensembl-to-symbol mapping precedes marker scoring; many-to-one raw counts
  are summed. All 33 schemas must be inspected. Basal/spinous/granular labels
  are exploratory fixed-marker assignments, not author labels. Report lineage
  marker means, detection fractions, exclusions, composition and donor coverage.
  At least 20 cells per library/state and three biological donors per contrast
  are required. Ambiguous 3696/30696, 30696V3 and 6215A/B identities are excluded
  from inference, rather than collapsed into guessed donors. Other exact GEO
  subject IDs define donors. PN/PP comparisons use complete paired donors.
  Difference-in-differences is explicitly computed once per complete donor on
  TMM logCPM before a one-sample moderated model, so cells are never replicates.
* GSE254707: the FACS table alone is insufficient. The author-supplied GEO Series
  Matrix contains explicit donor, diagnosis, region, class, QC and cell-type
  fields for 4,988 cells. The supplementary filename gives the exact cell ID
  joining this metadata to FACS `cell.id` and the counts. Author `singlet`
  labels, >50,000 counts, >1,500 features and ERCC <0.15 precede exploratory
  marker states and donor pseudobulk. FSC width does not replace author labels.
  Select exact author-analyzed cells before numeric validation: the larger
  matrix also includes all-NA columns absent from author metadata. These are
  excluded by the explicit crosswalk, never imputed as zero counts.
  Missing/ambiguous joins stop analysis. Author suprabasal labels are not
  assumed to distinguish spinous from granular states.
* GSE316224 (day 36) and GSE316225 (day 50) are mouse sorted skin lineage
  experiments. The paper describes dorsal skin tdTomato-positive upper hair
  follicle/JZ/infundibular cells, 3 control / 4 KO and 3 / 3, respectively.
  GEO lists heterogeneous control ZNF750 genotypes and reporter discrepancies.
  The available expression files contain noninteger author-normalized values;
  `GSE316225.txt.gz` is a series descriptor, not a raw-count matrix. Source
  columns (`6F_KO_S92`, `UB3_control_S3`, etc.) have no verified one-to-one GSM /
  animal crosswalk. Preserve these facts in artifacts. Produce QC, native mouse
  expression, documented ortholog mappings and descriptive target/signature
  differences only. Do not round values or feed them into raw-count models.
  No animal-level FDR/CI, pathway NES, or genotype x time interaction is issued
  until animal identity/independence, normalization and batch are established.
  Time is also confounded with series/processing. No species, cell types or
  incompatible datasets are pooled.

## Results and provenance

Genome-wide tables contain log2FC, 95% CI, p-value and BH FDR. Gene-level target
tables preserve all mapped features; missing/filtered features are not null
effects. Gene filters, normalization factors, design matrices, PCA and library
QC are retained. GSEA reports NES/FDR and leading edges for Hallmark/Reactome
and an explicitly labelled custom ISR transcriptional proxy. Transcript scores
cannot establish PERK activity, eIF2alpha phosphorylation, XBP1 splicing,
cGAS/STING activation or a direct ZNF750-GSN mechanism.

`outcomes.tsv.gz` distinguishes tested, missing and failed contrasts/pathways.
The dataset `status.tsv` is not evidence that every scientific contrast is
testable: inspect outcomes and method notes. Finalization runs even on timeout
or process failure and records an explicit failure if final status is absent.
Input URLs/bytes/SHA-256, package versions, commit/run identity, artifact file
inventory and final SHA-256 checksums accompany the outputs. A tested FDR >=.05
is nonsignificant, not evidence of equivalence.

## Validation

`Rscript tests/test_public_skin_repair.R` tests quote/version/pipe parsing,
valid/invalid bijections, estimable and confounded designs, and verifies that
the fitted interaction equals the mean of independent donor differences.
Paired donor model nuisance-column names are made syntactically valid before
limma contrast construction (a further issue exposed by the design tests).
With the public files in `evidence/`, `TEST_REAL_DATA=1` additionally checks both
bulk bijections, all 33 single-cell libraries, the 4,988-cell author metadata
join and mouse species. Data are not committed. The workflow repeats fixture
tests before scientific execution and writes provenance for downloaded inputs.

Sources:

* https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274560
* https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171170
* https://pmc.ncbi.nlm.nih.gov/articles/PMC8756771/ (culture/replication methods)
* https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173706
* https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254707
* https://doi.org/10.1093/bjd/ljae210 (additional data available on request)
* https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316224
* https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316225
* https://pmc.ncbi.nlm.nih.gov/articles/PMC13456081/ (mouse tissue and design)
