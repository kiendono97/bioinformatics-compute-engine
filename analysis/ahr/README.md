# AHR, tapinarof và hai dạng gelsolin ở da

Báo cáo kết quả và bảng số liệu nằm trong [results/ahr](../../results/ahr/). Phân tích dùng dữ liệu công khai ở cấp RNA.

## Dữ liệu và đối chứng

| Nguồn | Đơn vị phân tích | Đối chứng và phép so sánh |
|---|---|---|
| [E-MTAB-17266 / PRJEB115779](https://www.ebi.ac.uk/ena/browser/view/PRJEB115779) | 6 thư viện NHEK, 3 ngày | Hồ sơ thí nghiệm ghi tapinarof 1 µM và DMSO. Mã F chưa ghép được với điều trị và donor. Phân tích riêng từng thư viện. |
| [GSE315350](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315350) | 18 thư viện KC, 6 điều kiện | Count matrix tải toàn bộ. Mô hình gene dùng CON, ACNE, TAPI (9 thư viện). Phân tích isoform dùng toàn bộ FASTQ của 3 ACNE và 3 ACNE + TAPI. GEO ghi replicate, không xác minh được 3 donor riêng. |
| [GSE47944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47944) | 84 thư viện, 8 bệnh nhân và 5 người khỏe | Trong từng loại da, so FICZ 250 nM hoặc CH-223191 3 µM với vehicle sau 16 giờ, ghép theo donor. Giữ mẫu lấy trước nuôi trong bảng dữ liệu. |
| [GSE47607](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47607) | 12 mẫu da chuột, 3 mẫu mỗi ô | So KO với HET trước IMQ và sau 2 ngày IMQ. Kiểm định tương tác (KO ngày 2 − KO ngày 0) − (HET ngày 2 − HET ngày 0). |
| [Hartung et al., 2026](https://doi.org/10.1007/s00204-026-04574-x) | HaCaT WT và AHR-mutant, tapinarof 1 µM trong 24 giờ | Đọc ba sheet của bảng tác giả. Mục Data availability dẫn tới phụ lục hoặc tác giả. Bảng WT tapinarof, WT BaP và so sánh kiểu gene tại DMSO thiếu dữ liệu để dựng tương tác genotype × tapinarof cho GSN. |

## Định nghĩa cGSN và pGSN

Dùng chuỗi tọa độ của toàn bộ phần exon mã hóa trên GRCh38. Nhóm cGSN có CDS trùng RefSeq NM_198252.3 (cytoplasmic isoform b). Nhóm pGSN có CDS trùng NM_000177.5 (plasma precursor). Với mọi transcript GSN trong UCSC RefSeq Curated cùng GENCODE v47 comprehensive, chỉ giữ junction đi vào vùng đầu CDS được hỗ trợ độc quyền bởi một nhóm. Một junction riêng nằm phía hạ lưu và chung cho nhiều isoform là đối chứng độ phủ. Các dạng có CDS khác được xét khi loại junction mơ hồ.

Một read bắc qua junction là bằng chứng cho transcript có cấu trúc tương thích với isoform. Read trong exon chung không phân giải được hai dạng. Số junction trên một triệu fragment chỉ là chỉ dấu biểu hiện. Số vị trí đặc hiệu, hiệu suất thu bắt đầu 5′ và đường nối thay thế khác nhau giữa các dạng. Tỷ lệ read c:p không ước lượng tỷ lệ mol của hai protein. Phân tích không đo vị trí protein hoặc lượng gelsolin tiết ra.

## Pipeline đã sử dụng

- Với FASTQ KC, dùng dnaio và tìm chuỗi khớp chính xác hai chiều qua junction, với 16 nucleotide mỗi bên. Kiểm MD5 ENA từng file, đọc toàn bộ file, gộp read đôi theo fragment và chỉ tính mỗi lớp một lần cho mỗi fragment. E-MTAB-17266 có một file single-end 101 nt cho mỗi run dù mô tả chung đề cập paired-end. GSE315350 có hai mate. File [fastq.tsv](fastq.tsv) lưu tất cả URL, layout, kích thước và MD5.
- Với GSE47944, dùng junction do STAR/Monorail của [recount3](https://github.com/LieberInstitute/recount3) căn chỉnh trên GRCh38. Nối ba file matrix, tọa độ, ID với metadata và QC theo rail_id, sau đó nối về GSM và donor. Chuẩn hóa theo số đọc mapped của chính thư viện. Với một feature, hiệu ứng là trung bình chênh lệch log₂ chuẩn hóa trong donor sau cộng 0,5 vào số đếm. CI 95% dùng phân bố t của chênh lệch, p hai phía dùng tất cả hoán đổi dấu. BH trên 18 phép kiểm, gồm 3 mô × 2 điều trị × 3 feature. Kiểm tỷ lệ c:p thực hiện riêng trên 6 đối chiếu.
- Với bảng count KC và da người, dùng [edgeR](https://github.com/bioc/edgeR), filterByExpr, TMM và quasi-likelihood robust. Mỗi mô có mô hình riêng với donor là hiệu ứng cố định. Ở GSE315350, mô hình gồm 3 nhóm để ước lượng dispersion. FDR điều chỉnh trên tất cả gene được kiểm trong từng contrast.
- Với microarray, dùng [limma](https://bioconductor.org/packages/limma/) trên ma trận tác giả đã RMA. Mỗi probe set có ước lượng, CI và FDR riêng. Đối chiếu 25-mer của bộ chip với cDNA Gsn RefSeq Curated trên mm39. Các probe x_at có thêm nguy cơ lai chéo.
- [nf-core/rnaseq](https://github.com/nf-core/rnaseq) hỗ trợ Salmon và STAR. Workflow này dùng junction quan sát trực tiếp để bằng chứng cGSN không phụ thuộc vào cách mô hình phân bổ read chung giữa các transcript.

Các workflow được kích hoạt theo thay đổi trên nhánh phân tích. Bảng [downloads.tsv](downloads.tsv) khóa nội dung các input ma trận, phụ lục và recount3 bằng SHA-256. Phiên bản R và Bioconductor dùng trong phép kiểm nằm ở [R-session.txt](../../results/ahr/R-session.txt). Các file FASTQ lớn được tải lên runner qua URL trong manifest và không được đưa vào lịch sử Git.

Phiên chạy khôi phục đọc các archive SRA công khai từ S3 của NCBI, kiểm kích thước và MD5 trong [sra_archives.tsv](sra_archives.tsv), rồi dùng fastq-dump xuất FASTQ. Số đọc trên mỗi run E-MTAB được đối chiếu với ENA. Để tái tạo bảng junction, tải ba nguồn trong [marker_sources.tsv](marker_sources.tsv) vào thư mục raw với tên ở cột file. Chạy `python analysis/ahr/markers.py raw` và đối chiếu kết quả với markers.tsv. Trong dữ liệu raw, mỗi fragment được tính một lần cho mỗi lớp có marker. Trong recount3, phép đo là tổng lượt đọc bắc qua các junction của lớp. Giá trị tuyệt đối giữa hai nền tảng có đơn vị thu nhận khác nhau.
