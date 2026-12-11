# Kế hoạch phân tích GSE248486 chuẩn RefSeq hg19 (chốt trước khi xem DE)

Ngày chốt kế hoạch: 2026-12-11 (trước khi quan sát bất kỳ kết quả DE/TPM nào từ lượt raw mới).

## 1. Hệ tham chiếu và thống nhất định danh
- **Reference chính (Primary):** NCBI RefSeq `GCF_000001405.25_GRCh37.p13` (`hg19` / `GRCh37.p13`, cập nhật 2024-09-07), khớp chính xác 36/36 curated `NM_*` GSN models và 114/114 exact exon/junction features trong `REFSEQ_hg19_anchor_models.tsv` và `REFSEQ_hg19_exact_features.tsv`.
- **Whole-transcriptome Salmon:** 90.351 curated `NM_`/`NR_` transcripts trên primary assembled chromosomes (`NC_000001`–`NC_000024`, `NC_012920.1`), khử trùng lặp xác định các trình tự nucleotide giống hệt nhau (179 cụm, 0 cụm thuộc GSN; cả 36 transcript GSN có 36 trình tự RNA duy nhất). Không trộn GENCODE vào index. Ghi nhận giới hạn: transcriptome-only index không có genomic decoys.
- **Full-genome alignment:** HISAT2 trên toàn hệ gen `hg19` (`hg19_genome.tar.gz`) với `--known-splicesite-infile` trích từ toàn bộ primary RefSeq GRCh37.p13 GTF và `--rna-strandness RF` (khớp hướng thư viện `ISR` đã xác minh). Sử dụng `hisat2-inspect-s` để tránh lỗi Python 3.12 `import imp` của wrapper `/usr/bin/hisat2-inspect` trên Ubuntu 24.04.
- **Bằng chứng bổ trợ (Supplemental):** Thu kết quả Salmon + 50 bootstraps đã hoàn tất ở Codex run `48628926285` (GENCODE v47 / GRCh38, reference run `48612358493`) kèm đối chiếu sequence/boundary 1-1 giữa hg19 và hg38. Không đổi tên cột GENCODE thành RefSeq.

## 2. Phân loại toàn bộ 36 RefSeq GSN models theo (Full-Protein SHA256 × Exact hg19 TSS0)
Kiểm chứng trực tiếp từ `GCF_000001405.25_GRCh37.p13_protein.faa.gz` và NCBI nuccore cho thấy 36 models phân rã thành **8 exact hg19 TSS0** và **8 chuỗi protein đầy đủ khác nhau**:

| Endpoint ID (Disjoint Partition) | Protein class (verified SHA256) | Exact hg19 TSS0 (`chr9,+`) | RefSeq models (`n = 36`) | Alias phụ |
|---|---|---:|---|---|
| `GSN__cGSN_731aa_TSS123963760` | Canonical cGSN 731 aa (`NP_937895.1`, `39f060b...`, no ER signal peptide) | `123963760` | 2: `NM_001353053.1`, `NM_001353054.1` | upstream cGSN (`P0`-RefSeq; khác GENCODE `123970077`) |
| `GSN__cGSN_731aa_TSS124030439_NM198252` | Canonical cGSN 731 aa (`NP_937895.1`) | `124030439` | 1: `NM_198252.3` | canonical cGSN (`P1` anchor) |
| `GSN__cGSN_731aa_TSS124030439_otherUTR` | Canonical cGSN 731 aa (`NP_937895.1`) | `124030439` | 10: `NM_001127662.2`, `NM_001127664.2`, `NM_001127665.2`, `NM_001353055.2`–`NM_001353061.2` | alt-5'UTR cGSN cùng TSS `124030439` |
| `GSN__cGSN_731aa_TSS124032202` | Canonical cGSN 731 aa (`NP_937895.1`) | `124032202` | 1: `NM_001353062.1` | alt-TSS cGSN `124032202` |
| `GSN__pGSN_782aa_TSS124062108_NM000177` | Canonical secreted pGSN 782 aa (`NP_000168.1`, `b13f156...`, 27-aa ER signal peptide `MAPHRPAPALLCALSLALCALSLPVRA`) | `124062108` | 1: `NM_000177.5` | canonical pGSN (`P2`) |
| `GSN__alt_742aa_TSS124030439` | Alternate isoform c 742 aa (`MEKLFCCFPNS...`, `073571f...`, không có ER signal peptide chuẩn) | `124030439` | 14: `NM_001127666.2`, `NM_001127667.2`, `NM_001353063.2`–`NM_001353074.2` | alt-protein 742 aa tại `124030439` |
| `GSN__alt_other_proteins_origins` | Alternate proteins/TSS khác (`767aa`, `748aa`, `739aa`, `742aa@124061713/124061937`, `755aa`, `513aa`) | 5 TSS khác nhau | 7: `NM_001127663.2`, `NM_001258029.2`, `NM_001258030.2`, `NM_001353075.1`, `NM_001353076.2`, `NM_001353077.1`, `NM_001353078.2` | alt-protein/origin khác |

Hai tổ hợp tổng hợp bảo toàn tổng GSN (chạy trong mô hình `tximport` riêng với length offsets tương ứng):
- `GSN__cGSN_731aa_TSS124030439_all11`: gộp 11 transcript cùng TSS `124030439` và cùng protein chuẩn 731 aa (`NM_198252.3` + 10 alt-5'UTR).
- `GSN__cGSN_731aa_total`: gộp toàn bộ 14 transcript mã hóa protein chuẩn 731 aa (`NP_937895.1`), KHÔNG gồm `pGSN` (782 aa) và KHÔNG gồm 21 alternate-protein models.

## 3. Ba họ kiểm định thống kê độc lập (tách biệt BH-FDR)
Thiết kế thí nghiệm: `~condition`, tương phản `ZNF750_KD - control` (`n = 3` libraries/nhóm, đều có poly(I:C), donor pairing chưa xác lập -> không ghép cặp giả định), `minReplicatesForReplace = Inf` để bảo toàn Cook-filtered `NA`.
1. **Họ RNA (RefSeq whole-transcriptome `tximport` + `DESeq2`):** 9 predeclared GSN RNA endpoints (BH-FDR `n = 9`, đồng thời báo genome-wide BH-FDR từng model và `txOut = TRUE` cho cả 36 transcript). 50 Salmon inferential bootstraps/library báo riêng trong-thư-viện (`within-library allocation CI95%` & CV), không thay thế biological CI/FDR.
2. **Họ Genome-wide Splice Junction (`hg19` HISAT2 `NH=1, MAPQ>=20, primary, anchor>=8`, union paired `query_name`):** filter group-blind `>= 5` query names ở `>= 3/6` mẫu; fixed-length size factors từ whole-transcriptome gene estimated counts. Báo riêng `FDR_genomewide_junctions` và `FDR_GSN_66_junction_family` (`n = 66` annotated GSN junctions).
3. **Họ Joint Paired-Query Signatures (`n = 6` predeclared signatures):** giao tập transcript tương thích của mọi annotated GSN junctions trong cùng paired `query_name` (kèm sensitivity check lọc `is_proper_pair` và kiểm tra unannotated junctions trong locus GSN):
   - `SIG_NM198252_exact` (cặp `chr9:124030497-124043747:+` ∩ `chr9:124043840-124064240:+` duy nhất tương thích `NM_198252.3` trong toàn bộ 36 RefSeq GSN models)
   - `SIG_cGSN_731aa_TSS123963760` (`{NM_001353053.1, NM_001353054.1}`)
   - `SIG_cGSN_731aa_TSS124030439_strict` (tập con bất kỳ của 11 transcript 731 aa tại `124030439`)
   - `SIG_cGSN_731aa_strict_class` (tập con bất kỳ của 14 transcript 731 aa chuẩn)
   - `SIG_pGSN_782aa_NM000177_exact` (`chr9:124062283-124064240:+` duy nhất `NM_000177.5`)
   - `SIG_alt_742aa_strict_class` (tập con bất kỳ của 16 transcript isoform c 742 aa)
   Mô hình DESeq2 trên nền genome-wide junctions với median-ratio size factors từ background junctions; BH-FDR `n = 6` tách biệt hoàn toàn với RNA FDR.
