# Tám pipeline GEO độc lập — cGSN, pGSN và GSN chưa phân loại

Nhánh riêng: `analysis/codex-eight-geo-20261210`, tách từ `analysis/znf750-klf4-gsn-20261210` tại `5c7bf37057847a5bc23f4266d8a009d2c0fba4c1`. Không cập nhật main hoặc nhánh của người/agent khác. Chỉ các lượt Codex dư thừa hoặc bị thay thế trong đợt này được hủy; artifact mẫu đã hoàn chỉnh được giữ và kiểm tra trước khi dùng lại.

## Workflow chuẩn cho lần chạy mới

Mỗi series có `.github/workflows/codex-eight-<gse>.yml`, một matrix mẫu và artifact gắn run ID riêng. Push thay đổi file workflow của series hoặc JSON metadata tương ứng trên nhánh này sẽ chọn riêng workflow đó. Các workflow cũng khai báo `workflow_dispatch`; nếu GitHub chưa hiển thị workflow chỉ tồn tại trên nhánh không mặc định, dùng cách push đã xác minh. Các nhóm concurrency mang tiền tố riêng và `cancel-in-progress: false`. Các file recovery/diagnostic khác ghi lại lịch sử thực thi với run ID cố định; dùng tám workflow chuẩn để khởi động đợt mới.

| GEO | Đơn vị, nhóm đã đối chiếu GEO | Phân tích và giới hạn |
|---|---|---|
| GSE201094 | 6 thư viện; Alpha/Golf/Hotel, progenitor và biệt hóa 96h | Mô hình counts ghép cặp donor; log-TPM, usage thăm dò; LODO; toàn bộ read căn GRCh38 để đếm junction |
| GSE73305 | UD và 24–120h, 6 thư viện, một mẫu/timepoint | Mô tả time course và tương quan; không p/CI suy luận từ timepoint |
| GSE228631 | 15 thư viện, pooled neonatal cells, 3 mẫu mỗi nhóm Basal/Basal_NoEpi/Diff_24hs/Diff_48hs/Diff_92hs | Counts theo nhóm; tương quan mức mẫu, partial điều chỉnh nhóm; không suy ra donor từ nhãn replicate |
| GSE107871 | 24 thư viện; KC/skin riêng; PP/PN ở bệnh nhân 1–4; NN ở 5–8 | PP/PN–NN độc lập và PP–PN ghép donor trong từng mô; tương quan có một điều kiện/donor; hai mô không phải hai quần thể độc lập |
| GSE35468 | d0/d3/d6, 3 thư viện, một mẫu/timepoint | Mô tả; không replicated DE hoặc p-value time course |
| GSE76647 | Basal: control 2, KD 3; biệt hóa 5 ngày: control 3, KD 2 | Bốn nhóm counts; partial điều chỉnh đủ bốn cell group; không có donor; nguồn BAM-derived 49 bp, xáo trộn FASTA và kiểm chứng junction genome-wide |
| GSE110014 | Total: 1 control + 1 KD; polysome: 2 control + 2 KD | Chỉ mô tả theo phân đoạn; không suy luận hiệu suất dịch mã |
| GSE84662 | 52 mẫu nhiều assay; chọn 24 ChIP tracks, kiểm kê/loại 28 mẫu assay khác | BigWig hg19 công bố; chromatin context mô tả, không xử lý reads ChIP mới |

GSE110014: total-control là GSM2976411, total-KD là GSM2976414; polysome-control là GSM2976412/13, polysome-KD là GSM2976415/16. Thứ tự accession không xác định cặp sinh học.

Mỗi lần chuẩn bị RNA kiểm tra trực tiếp GEO: title, organism, SRX, assay và mọi characteristic đã dùng khi curate nhóm. Thay đổi metadata làm dừng để tránh dùng thiết kế cũ. ENA/SRA được đối chiếu accession; nhiều run kỹ thuật trong một GSM không trở thành nhiều replicate.

## Nguồn read, QC và tính đầy đủ

FASTQ ENA phải khớp kích thước và MD5 từ metadata HTTPS; redirect HTML hoặc file gián đoạn bị từ chối. SRA dùng URL **full-quality normalized SRA** công khai của NCBI AWS, kiểm tra identity/read/base/mate metadata, SHA-256 và `vdb-validate`. Không yêu cầu SRA Lite. FASTQ tái tạo từ SRA được kiểm tra đủ read/base, không tuyên bố byte-identical với FASTQ ENA.

GSE201094 khai báo paired-end nhưng normalized SRA không có mate association dùng được. Hai FASTQ gốc được NCBI liệt kê, nhưng kiểm tra truy cập cloud ẩn danh trả 403; ENA submitted-file fields trống. Pipeline giữ tất cả biological reads dưới dạng single-read, không tự ghép mate theo thứ tự file. SRA có thể có hai read slot nhưng mỗi spot chỉ có một biological read không rỗng; `fastq-dump --stdout --split-spot --skip-technical --readids` giữ chúng, kèm kiểm tra tổng read/base. Ghép cặp donor sinh học vẫn giữ. Counts/junction là read equivalents hoặc tên read lưu trữ, không bảo đảm là fragment/molecule gốc độc lập.

GSE76647 có nguồn nộp BAM đã căn chỉnh; FASTQ tái tạo 49 bp không chứng minh đầy đủ thư viện thô 100 bp ban đầu. SeqKit chuyển toàn bộ chuỗi sang FASTA, xáo trộn hai lượt với seed 20261210, kiểm tra lại số read/base và lưu hash trước/sau. Các giá trị chất lượng base có dấu hiệu thang mã hóa bất thường; không giả định Phred+64 khi chưa xác minh. GSE35468 có profile gần đồng nhất Q30. Q20/Q30 encoded được giữ riêng; cột tỷ lệ có thể diễn giải để trống khi không đủ căn cứ. Giá trị đồng nhất không tự chứng minh nguồn SRA Lite. Mapping, read count, GC, chiều dài và source provenance vẫn được báo cáo.

Mapping <50% và độ sâu <1 triệu là cảnh báo, không tự loại mẫu. PCA/outlier distances chỉ dùng panel được báo cáo, không phải PCA genome-wide. Raw fastp JSON/HTML được giữ. Không subsample rồi gọi là toàn bộ dữ liệu.

## Reference và định nghĩa isoform

Toàn bộ transcriptome người GENCODE v47 GRCh38 được đưa vào Salmon, không dùng index chỉ chứa GSN. Publisher MD5, SHA-256 reference, protein sequence hash và độ dài được lưu. Không có genome decoy; đây là giới hạn. Library type tự nhận diện; sequence/GC bias bật; default 0 inferential bootstraps vì các mô hình hiện tại không truyền bất định định lượng vào CI giữa mẫu. Đây là một giới hạn, không phải CI từ bootstrap định lượng.

`validated_classification.tsv` và provenance nằm trong `analysis/codex_eight_recovery_20261210/`. Bảng đã khớp artifact được xác minh trước và được audit lại với toàn bộ protein RefSeq: cGSN NP_937895.1, pGSN NP_000168.1. Mỗi lần chuẩn bị reference tiếp tục so khớp toàn bộ protein; không phụ thuộc artifact cũ hết hạn. Có 2 transcript cGSN, 1 pGSN và 13 unclassified. Unclassified gồm transcript khác protein tham chiếu hoặc không mã hóa; không được gộp thành cGSN/pGSN. Tổng ba class phải bằng tổng GSN. LOR được ánh xạ đúng từ LORICRIN (NCBI Gene 4014); thiếu feature trong annotation làm dừng, không tự xuất số 0.

## Mô hình thống kê

10 candidate: ZNF750, KLF4, AHR, SRF, YBX1, YBX3, BACH1, NME2, EHF, ZNF302. Marker: KRT14, KRT10, IVL, FLG, LOR. FOXC1 là manipulation check bổ sung.

GSE201094/228631/107871/76647 có mô hình estimated counts qua tximport và DESeq2 với transcript-length offsets. GSE201094 dùng `~donor+group`; GSE228631 `~group`; GSE107871 phân tích riêng mô, ghép donor chỉ cho PP–PN; GSE76647 dùng bốn cell group `~condition`. Ba class thay thế tổng GSN trong ma trận để tránh cộng trùng. Báo cáo log2FC Wald chưa shrink, CI 95% xấp xỉ, p và BH-FDR genome-wide theo từng contrast, có independent filtering. Thiết kế có replicate không định danh donor chỉ hỗ trợ suy luận mức mẫu/culture có điều kiện.

Mô hình log2(TPM+0.1), paired/Welch t CI và BH trong panel được báo cáo vẫn giữ như phân tích thăm dò riêng. Usage là log2 isoform odds với pseudocount 0.1, không phải kiểm định DTU chuyên biệt. Không gộp raw TPM giữa nghiên cứu; không nhầm scale/FDR của hai loại mô hình. Bất định phân bổ read giữa isoform chưa được truyền vào CI của counts. R giữ nguyên Cook distance filter mặc định, xuất diagnostics theo mẫu/feature và lý do p/FDR thiếu; CI Wald còn hiển thị không xác nhận ý nghĩa khi p bị lọc.

Pearson/Spearman theo từng study/subset; Pearson/partial dùng Fisher CI, Spearman bootstrap percentile 1.000 lần có seed. Partial chỉ khi đơn vị phù hợp và residual df ≥5, ghi rank/covariate/df. BH gồm 30 phép thử class × candidate trong mỗi subset/method. GSE201094 có repeated donor và time courses không có lặp chỉ nhận tương quan mô tả. GSE107871 mỗi subset có một điều kiện/donor. LODO của tương quan và hiệu ứng log-TPM chỉ có khi donor được xác định; đây là sensitivity mô tả, không phải chạy lại DESeq2 hay tạo donor từ replicate index.

## Read-level junctions

GSE201094 và GSE76647 chuẩn dùng toàn bộ chuỗi lưu trữ, căn against full GRCh38 HISAT2 rồi đếm primary, nonsupplementary, NH=1, MAPQ≥20, anchor≥8 bp hai bên. GSE76647 dùng FASTA vì encoding quality không rõ. Shared junctions và unclassified junctions được giữ. Định nghĩa class-specific chỉ trong annotation GSN; unique genome mapping không phasing được một transcript protein đầy đủ. Đếm query name riêng trong từng junction không phải PCR/UMI/molecular deduplication, không cộng các junction thành số molecule độc lập. Với archive single-read không có mate association, có thể tính hai end của một fragment gốc thành hai read.

Junction JSON và count unit được lưu; thiếu junction bắt buộc làm trạng thái partial. Không yêu cầu số đọc phải dương để thành công tính toán. Số junction đặc hiệu ít/0 không chứng minh protein vắng mặt, nhưng làm giảm độ chắc chắn của định lượng isoform. Một mẫu GSE228631 trong đợt 2026-12-10 cũng được kiểm chứng genome-wide độc lập khi đổi sang SRA.

## GSE84662 epigenomics

Tách riêng khỏi RNA. Tín hiệu bigWig hg19 ở hai cửa sổ RefSeq GSN NM_198252/NM_000177 (TSS±1 kb) cùng locus/flank được đo; SHA-256, coverage và local background được lưu. Hai cửa sổ không đại diện toàn bộ promoter của mọi transcript. Ratio không phải ChIP/input enrichment; không có raw ChIP alignment, peak calling, FRiP, IDR mới. Histone data hai donor và một EHF track chỉ cung cấp context mô tả. Track TF không có là thiếu dữ liệu, không phải bằng chứng không binding. Không suy ra secretion hoặc protein từ chromatin/RNA.

## Trạng thái và bằng chứng

Ubuntu 24.04, Python 3.11, phiên bản công cụ/R packages được ghi log/sessionInfo. Disposable runner xóa phần mềm cài sẵn không dùng để đủ đĩa; không xóa dữ liệu của người dùng. Mỗi mẫu có giới hạn thời gian; full-library RNA có thể mất nhiều giờ. Artifact/report gắn run ID; partial sample chỉ dùng lại sau kiểm tra đầy đủ quant.sf, QC, metadata và transfers. Thiếu mẫu được ghi rõ. Thành công workflow không tự xác nhận giá trị sinh học: đọc status, log, checksum, QC, CI/FDR và junction trước diễn giải.
