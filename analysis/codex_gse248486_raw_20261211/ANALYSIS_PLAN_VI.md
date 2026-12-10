# GSE248486: phân tích lại raw reads với promoter P0/P1/P2

## Câu hỏi và endpoint đã xác định trước

Kiểm tra ZNF750 KD có đi kèm tăng cGSN tổng và giảm pGSN hay không, đồng thời phân giải cGSN từ promoter P0 và P1. Sáu thư viện RNA-seq paired-end được dùng toàn bộ, không subsampling; CTLi GSM7915839/40/41 và KD GSM7915842/43/44. Cả hai nhóm có poly(I:C). Donor identity/pairing chưa được xác lập; thiết kế `~condition`, KD − control, ba library/nhóm. Không tự coi hậu tố 1/2/3 là donor ghép cặp.

Các endpoint RNA lên kế hoạch: cGSN_P0, cGSN_P1, pGSN_P2, unclassified GSN và cGSN_total. Total GSN gene-level là đối chiếu bổ sung. Nhóm unclassified không bị ép vào cGSN/pGSN theo TSS.

## Sửa tên promoter trước khi chạy

Theo cách gọi P0/P1/P2 của dự án: P0 upstream cGSN, P1 cGSN NM_198252-like, P2 pGSN NM_000177-like. Hai tên cGSN_P1/cGSN_P2 vận hành trong báo cáo ngày 10/12 bị ngừng sử dụng: chúng lần lượt là P0 và P1 trong quy ước hiện tại. Protein cGSN/pGSN tổng không bị đảo trong bảng phân loại; lỗi nằm ở tên promoter và việc gán viewpoint/diễn giải promoter.

|Endpoint mới|GENCODE v47 transcript|GRCh38 tss0|hg19 vị trí tham chiếu|
|---|---|---:|---:|
|cGSN_P0|ENST00000373823.7|121207799|123970077|
|cGSN_P1|ENST00000432226.7|121268161|124030439, NM_198252|
|pGSN_P2|ENST00000373818.8|121299792|124062070 GENCODE; 124062108 NM_000177|

Tọa độ BED 0-based. Đã đọc trực tiếp UCSC GENCODE Comp V19 và RefSeq curated trên hg19 tại locus. GENCODE v19 ENST00000432226.1 ở TSS124030337 là transcript chưa đủ CDS; không đồng nhất nó với v47 ENST00000432226.7 chỉ bằng stable ID. Annotation/version được lưu kèm. Không khẳng định nhãn P0/P1/P2 là trường annotation chính thức của RefSeq/GENCODE.

Raw quantification và genome alignment dùng GRCh38 đồng nhất với GENCODE v47, để tái sử dụng và audit classifier đã kiểm chứng; tọa độ hg19 phục vụ crosswalk locus, không trộn vào alignments. Bản báo cáo phải nêu rõ điều này.

## Phương pháp và bằng chứng cần có

1. Audit GENCODE v47 fasta/translation/GTF bằng SHA256 đã lưu. Phân loại theo full-protein sequence SHA256 khớp NP_937895.1 hoặc NP_000168.1; kiểm tra bảng hai cGSN, một pGSN, 13 unclassified khớp audit trước.
2. Full transcriptome Salmon, sequence/GC bias correction, inferred library orientation, 50 inferential bootstraps được giữ. Không có genome decoys: phải nêu giới hạn này. Không dùng GSN-only index.
3. ENA FASTQ nguyên vẹn với byte count và MD5. Nếu nguồn không tải được, full-quality normalized SRA được `vdb-validate`, giải nén đầy đủ; không SRA Lite. FASTQ phải khớp toàn bộ số pairs/bases công khai trước khi phân tích. fastp chỉ QC, không tự lọc reads.
4. Genome-wide HISAT2 với annotated splice sites, không chỉ căn locus. Junction counts yêu cầu primary/non-supplementary, NH=1, MAPQ≥20, anchor≥8, union hai mate theo query name. Query-name dedup không phải UMI/PCR molecular dedup.
5. Mỗi junction được audit với toàn bộ 16 GSN transcript: strict canonical-endpoint-specific, protein-class-specific, hoặc chỉ origin-family-specific. Junction dùng chung với unclassified không được gọi là canonical protein-specific. First-exon coverage là hỗ trợ promoter, không chứng minh full-length protein.
6. tximport estimated counts với transcript-length offsets và DESeq2. Report log2FC, fold change, CI95% Wald chưa shrink, p, BH-FDR genome-wide theo model và BH trên năm endpoint đã định trước. CI có điều kiện theo estimated counts, chưa truyền bất định allocation; bootstrap được lưu để đánh giá sau, không đổi tên CI thành bao gồm mọi nguồn bất định.
7. Junction DE dùng genome-wide junction universe, filter không dựa nhãn nhóm (≥5 query names ở ≥3/6 mẫu), DESeq2 `~condition`; fixed-length features, size factors từ whole-transcriptome gene estimated counts. Report CI/p/FDR genome-wide junction và family GSN riêng. Giữ zero quan sát sau complete alignment, phân biệt với mẫu/assay chưa chạy.

## Cửa kiểm tra và giới hạn kết luận

- Chỉ phân tích đủ sáu sample đúng identity; giữ QC, mapping, library orientation, raw counts/bases, transcript allocations, PCA, Cook filtering và diagnostics. Không tự bỏ outlier hoặc bật lại p bị lọc.
- Xác nhận chiều cGSN_total↑ và pGSN_P2↓ dựa effect/CI/FDR đã định, đồng thời đánh giá junction độc lập. Nếu junction đặc hiệu không tồn tại trong annotation hoặc không đủ reads, phải ghi rõ chưa kiểm chứng được mức promoter/canonical transcript dù estimated counts có tín hiệu.
- Không coi RNA response là bằng chứng điều hòa trực tiếp, RNA tuyệt đối mỗi tế bào, protein, secretion hoặc Hub3 contact.
- Không gộp TPM với các dataset khác. Không chỉnh marker biệt hóa như covariate hậu can thiệp trong mô hình KD chính; marker được dùng để diễn giải thay đổi trạng thái.
- Nhánh, workflow và artifact mang tên Codex riêng; không chạm main hoặc thay đổi/cancel các lượt Antigravity/Gemini/Carbon.

Đây là thiết kế và phạm vi được xác định trước khi chạy, chưa phải kết quả thực nghiệm.
