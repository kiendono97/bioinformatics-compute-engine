# Local and manual Actions usage

After installing dependencies, generate synthetic example inputs:

```bash
Rscript tests/make_synthetic.R
Rscript scripts/run.R --module bulk --method deseq2 --matrix test-output/input/counts.tsv --metadata test-output/input/samples.tsv --reference control --treatment treated --out results/deseq2
Rscript scripts/run.R --module bulk --method edger --matrix test-output/input/counts.tsv --metadata test-output/input/samples.tsv --reference control --treatment treated --out results/edger
Rscript scripts/run.R --module bulk --method voom --matrix test-output/input/counts.tsv --metadata test-output/input/samples.tsv --reference control --treatment treated --out results/voom
Rscript scripts/run.R --module microarray --matrix test-output/input/microarray.tsv --metadata test-output/input/samples.tsv --reference control --treatment treated --out results/microarray
Rscript scripts/run.R --module gsea --ranks results/deseq2/ranks.tsv --gmt test-output/input/sets.gmt --out results/gsea
Rscript scripts/run.R --module peaks --bed test-output/input/peaks.bed --tss test-output/input/tss.tsv --genome synthetic_v1 --out results/peaks
python scripts/qc.py --matrix test-output/input/counts.tsv --out results/python-qc
```

For real public processed data replace the input paths and explicitly set group labels/genome build. Use a new output directory for each run; existing filenames are overwritten. Do not mix old result directories with new analyses.

## Manual Actions public analysis configuration

Commit only publishable processed inputs under `public-inputs/`. The default example config selects bulk DESeq2. Other supported exact config shapes:

```json
{"module":"microarray","matrix":"public-inputs/log2.tsv","metadata":"public-inputs/samples.tsv","reference":"control","treatment":"treated"}
```

```json
{"module":"gsea","ranks":"public-inputs/ranks.tsv","gmt":"public-inputs/sets.gmt"}
```

```json
{"module":"peaks","bed":"public-inputs/peaks.bed","tss":"public-inputs/tss.tsv","genome":"GRCh38"}
```

```json
{"module":"qc","matrix":"public-inputs/counts.tsv"}
```

Each dispatch runs one module, writing `results/analysis/`. Use bulk `method: edger` or `voom` for alternatives. No custom code, shell text or URLs can be passed as config fields. GSEA is a separate dispatch; only publish rank tables if both data and study direction may be public. Private analyses should run in a separate private compute environment.

GEO helper, **network opt-in and not included in smoke tests**:

```bash
Rscript scripts/geo_matrix.R --accession GSE00000 --platform-index 1 --out data/geo --public-data-confirmed yes
```

`GSE00000` is a placeholder, not a tested dataset. Read GEO processing and platform details, choose the ExpressionSet index explicitly and curate `sample/condition` metadata. This helper downloads GEO series matrices; it does not fetch raw SRA reads or guarantee raw count scale. Review metadata before publishing any output. No human dataset is bundled.

## Troubleshooting

- Package installation failure: read the failing step and repository availability; do not mark a skipped suite as passed. Re-run manually after fixing dependencies. No unbounded retries or automatic larger runner fallback.
- Missing R packages locally: use `Rscript scripts/install.R`, then `export R_LIBS_USER="$PWD/.Rlib"`. Supported base is R 4.5.x/Bioconductor 3.21. Linux source installs may need compilers/libcurl/libxml2/OpenSSL; r-lib/actions/pak installs system requirements on Actions.
- fgsea/Boost C++ errors: recent Boost headers need C++14. Workflow sets `CXX11STD = -std=gnu++14`. On local systems configure an appropriate compiler rather than silently changing packages.
- OOM/time/size limit: reduce to an appropriate processed matrix or move computation to suitable infrastructure. Raising runner size can incur charges.
- `SMOKE_SCOPE=core Rscript tests/smoke.R` is a **partial diagnostic** without DESeq2/fgsea; only `full` is used by the GitHub smoke workflow. Partial results must never be reported as full success.
