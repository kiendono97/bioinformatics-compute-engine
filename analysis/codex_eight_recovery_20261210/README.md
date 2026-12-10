# Runtime repairs và các entrypoint đã xác minh

Đọc [thiết kế/mô hình chuẩn](../codex_eight_geo_20261210/README.md) trước khi diễn giải kết quả. Tám workflow chuẩn `codex-eight-gse<id>.yml` chuẩn bị reference/metadata mới; các workflow `recovery`, `completion`, `diagnostic`, `final-analysis` khác lưu lịch sử đợt chạy và có thể trỏ artifact/run ID cụ thể có hạn lưu.

- `metadata.py`: kiểm tra organism, title, assay, characteristics và SRX; ENA search/SRA cross-check xử lý SRX cũ trả header-only.
- `reference.py`: audit lại GENCODE v47/protein RefSeq với bảng `validated_classification.tsv` đã lưu phiên bản; SHA/provenance giữ riêng, không cần artifact baseline hết hạn.
- `common.py`: transfer có resume, xác minh MD5/size; HTTP chỉ cho FASTQ công khai khi có MD5 từ metadata HTTPS. HTML redirect không được nhận làm dữ liệu.
- `quantify_fastpoint.py`: toàn bộ FASTQ ENA, report-only fastp, point quantification không dùng inferential bootstraps; kiểm tra tổng read/base.
- `reads_sra.py` + `quantify_sra_any.py`: full normalized SRA, `vdb-validate`, whole-library checks; paired chỉ khi mate metadata phù hợp. Single-read SRA dùng stdout/split-spot và không suy ra mate từ số file fasterq xuất ra. GSE201094 giữ biological donor pairing nhưng xử lý archive read không ghép mate.
- `quantify_bam_derived.py`: GSE76647; source XML, FASTA, xáo trộn hai lượt SeqKit seed 20261210, whole-read/base/hash conservation, Salmon point estimates. Quality encoding không rõ được ghi và không dùng để lọc base/read.
- `junctions_fasta.py`, `aggregate_junctions.py`: kiểm chứng genome-wide độc lập cho GSE76647; dùng FASTA, NH/MAPQ/anchor filters, query-name counts riêng từng junction. Canonical workflow có thể chạy cùng sample quantification; workflow bổ sung của đợt này có input/reference được ghim để audit.
- `analyze_final.py`: alias LORICRIN→LOR, ba class GSN, panel QC/PCA, explicit encoded-quality flags, effects/usage, Pearson/Spearman/partial, df, CI/BH và LODO có donor. Thiếu mẫu/junction bắt buộc là partial.
- `count_models.R`: tximport transcript-length offsets + DESeq2 cho bốn series có thiết kế phù hợp; CI có điều kiện theo counts, bất định isoform không được truyền vào mô hình.
- `assemble_samples.py`: chỉ nhận artifact hoàn chỉnh có quant.sf, QC, metadata và transfers; ghi nguồn/hash/missing; không gộp study và không nhận artifact bị cắt giữa chừng như kết quả hoàn chỉnh.

Các lỗi thực đã xử lý gồm: reset giữa tải lớn; redirect HTML trả HTTP 200; fastp paired không nhận hai output cùng `/dev/null`; archive read slot không đồng nghĩa với usable mate pair; tùy chọn SeqKit mới không có ở bản Ubuntu; LOR đã đổi symbol trong annotation; quality profile cao bất thường/đồng nhất ở archive cũ. Kiểm tra bằng dữ liệu thực và control tổng hợp được ghi tách biệt. Control tổng hợp không phải kết quả GEO.

Tính toán RNA giữ class cGSN/pGSN/unclassified theo protein tham chiếu chính xác. Số ít read/junction đặc hiệu vẫn làm định lượng isoform bất định; p/FDR nhỏ trên estimated counts không thay thế bằng chứng transcript-specific, full-length phasing hay protein. Nguồn BAM-derived có thể đã qua xử lý trước khi nộp.
