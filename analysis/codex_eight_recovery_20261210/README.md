# Verified recovery paths

These scripts repair specific observed failures without changing existing workflows or other agents' runs. Reference/metadata artifacts are reused only from named successful preparation jobs on this isolated branch.

- Some valid older SRX accessions return a header-only ENA filereport. Search by experiment accession, then cross-check SRA/run-level ENA when necessary.
- Interrupted public downloads resume. FASTQ responses must match ENA byte count and MD5. HTML redirects reporting HTTP success are rejected and retried; HTTP transport is allowed for public FASTQ only with trusted HTTPS metadata and a full MD5 check. Wrong responses are never analyzed.
- fastp paired QC uses report-only mode without output FASTQ names. Native Ubuntu fastp 0.23.4 compatibility run 48501885318 checked 200 synthetic reads, exact counts and unchanged inputs; this is an operational check, not a biological result.
- GSE201094 has PAIRED library metadata but zero SRA spots with mates in the checked run and one 150bp read per archived spot. Per-run SRA checks determine effective single-end handling; the biological Alpha/Golf/Hotel pairing remains. The SRA path reads the official full-quality NCBI public AWS archive, validates with vdb-validate, then requires exact complete read/base totals after conversion. It does not synthesize mates or use SRA Lite. Archive and generated FASTQ SHA256 hashes are retained; generated FASTQ formatting is not claimed to match ENA MD5.
- Verified-QC recovery workflows for GSE228631/GSE73305/GSE35468 request zero Salmon inferential bootstraps. Point estimates use the same full transcriptome, mapping and bias settings. The required between-sample confidence intervals and correlation analyses are calculated separately from experimental units. Quantification uncertainty is not propagated and is a limitation. Existing other runs retain their immutable 20-bootstrap setting.
- Complete source artifacts can be assembled with complete repair artifacts. A sample needs quant.sf, QC, metadata and transfers; incomplete artifacts are recorded and omitted. The final study report declares missing samples; data are never pooled across studies.

The original README describes the scientific models and exclusions. All reported tests remain exploratory unless a separate count-model analysis is explicitly completed and inspected.
