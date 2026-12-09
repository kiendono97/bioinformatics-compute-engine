# Tapinarof, AhR và RNA mã hóa gelsolin trong keratinocyte và da vảy nến

**Kết luận.** Trong KC người được kích thích bằng *C. acnes*, tapinarof làm tăng GSN tổng 1,26 lần (edgeR, FDR 0,0096). Tín hiệu junction 5′ của cGSN thay đổi 1,65 lần (p hoán vị 0,100). Ở da tổn thương vảy nến, FICZ kích hoạt CYP1A1 và CYP1B1, trong khi ước lượng cGSN là 0,83 lần so với DMSO (8 bệnh nhân, IC 95% 0,61–1,11 lần). Cả sáu mẫu NHEK E-MTAB-17266 đều đã được định lượng. Bộ dữ liệu hiện có chưa xác lập cơ chế AHR điều hòa chọn lọc cGSN.

## Sáu mẫu NHEK của E-MTAB-17266

Thiết kế ở cấp nghiên cứu là tapinarof 1 µM trong 72 giờ đối chiếu DMSO. Sáu run có đúng một read 101 nucleotide mỗi fragment. Số đọc đã xử lý trùng số ENA công bố cho từng run. Bảng giữ nguyên mã F vì ENA và BioSamples không chỉ rõ mẫu nào thuộc nhóm điều trị nào, còn SDRF của BioStudies không truy cập được lúc phân tích.

| Mẫu | Tổng read | Read cGSN | Read pGSN | cGSN / triệu | pGSN / triệu |
|---|---:|---:|---:|---:|---:|
| F371 | 23,189,710 | 3 | 0 | 0,13 | 0,00 |
| F375 | 26,394,990 | 11 | 0 | 0,42 | 0,00 |
| F388 | 27,407,747 | 19 | 0 | 0,69 | 0,00 |
| F392 | 24,398,720 | 9 | 0 | 0,37 | 0,00 |
| F405 | 22,006,545 | 18 | 1 | 0,82 | 0,05 |
| F409 | 28,987,973 | 17 | 1 | 0,59 | 0,03 |

Cả 6/6 mẫu có tín hiệu cGSN, tổng cộng 77 read. Trong đó 74 read bắc qua cùng junction chính chr9:121281562→121301962 (GRCh38, tọa độ biên exon 0-based). Với pGSN chỉ có 2 read trong cả sáu thư viện. Số 0 ở bốn mẫu là dưới ngưỡng phát hiện của bộ marker, chưa chứng minh mất biểu hiện pGSN.

Các cột cGSN/pGSN đếm read bắc qua junction đặc hiệu đã định nghĩa. Số read trên một triệu dùng để so cùng dạng giữa các thư viện có độ sâu khác nhau. Tên file, thứ tự accession và cường độ biểu hiện không đủ để gán nhóm điều trị hoặc ghép donor.

## Tapinarof trong KC có kích thích C. acnes

Tải bảng raw counts của 18 thư viện. Mô hình edgeR dùng 3 CON, 3 ACNE và 3 TAPI. Contrast chính là TAPI trên nền ACNE so với ACNE. Kiểm trực tiếp toàn bộ FASTQ của sáu thư viện trong contrast chính. CYP1A1 tăng +9,59 log₂FC và CYP1B1 tăng +4,01 log₂FC (cả hai FDR < 10⁻⁶). GSN tổng tăng +0,328 log₂FC. Riêng ACNE so với CON cho GSN tổng −0,070 log₂FC, FDR 0,701.

| Tín hiệu | Thay đổi log₂ | Tỷ số TAPI/ACNE | p hai phía | FDR trong 4 phép kiểm |
|---|---:|---:|---:|---:|
| Junction cGSN | 0,725 | 1,65 | 0,100 | 0,133 |
| Junction pGSN | -0,255 | 0,84 | 0,300 | 0,300 |
| Junction chung | 0,319 | 1,25 | 0,100 | 0,133 |
| Tỷ lệ tín hiệu cGSN:pGSN | 0,979 | 1,97 | 0,100 | 0,133 |

Kiểm định hoán vị hai phía trên 3 so với 3 thư viện chỉ có 20 cách gán nhóm. Giá trị p nhỏ nhất là 0,10. FDR ở cấp gene và p ở cấp junction đến từ hai mô hình khác nhau. GEO không xác nhận các mã rep1–3 là ba donor riêng. Xem từng mẫu trong [fastq_samples.tsv](fastq_samples.tsv).

## Explant da người GSE47944

Bộ dữ liệu gồm 84 thư viện. Trong mỗi loại mô, ghép FICZ 250 nM hoặc CH-223191 3 µM với DMSO sau 16 giờ từ cùng donor. Có bằng chứng junction của cả cGSN và pGSN trong 84/84 thư viện. Trong da tổn thương, FICZ làm tăng CYP1A1 +5,23 log₂FC (FDR 0,00012) và CYP1B1 +1,61 log₂FC (FDR 0,00023).

| Mô | Điều trị | Donor | cGSN log₂FC [IC 95%] | p cGSN | pGSN log₂FC | Thay đổi log₂ tỷ lệ c:p (p) |
|---|---|---:|---:|---:|---:|---:|
| Tổn thương | FICZ | 8 | -0,28 [-0,70, 0,15] | 0,125 | -0,06 | -0,22 (0,500) |
| Tổn thương | CH-223191 | 8 | -0,32 [-0,85, 0,21] | 0,203 | 0,27 | -0,59 (0,055) |
| Không tổn thương | FICZ | 8 | -0,04 [-0,36, 0,29] | 0,828 | 0,05 | -0,08 (0,812) |
| Không tổn thương | CH-223191 | 8 | 0,01 [-0,20, 0,22] | 0,938 | 0,53 | -0,52 (0,266) |
| Da khỏe | FICZ | 5 | -0,10 [-0,50, 0,30] | 0,500 | -0,22 | 0,12 (0,750) |
| Da khỏe | CH-223191 | 5 | -0,02 [-0,58, 0,54] | 1,000 | -0,06 | 0,04 (0,875) |

Ở da tổn thương, 7/8 donor có tín hiệu cGSN thấp hơn dưới FICZ so với DMSO. Cả chất đối kháng cũng có ước lượng cGSN âm. FICZ so với DMSO cho GSN tổng −0,033 log₂FC (FDR 1,00). Mẫu da toàn lớp có nhiều loại tế bào, nên dữ liệu này không định vị được thay đổi vào riêng keratinocyte. [Từng donor và từng junction](skin_junctions.tsv) · [Hiệu ứng ở cấp gene và đối chứng AhR](gene_contrasts.tsv)

## AHR-mutant HaCaT và da chuột

**Hartung et al.** Phụ lục 1 có ba sheet so sánh tapinarof với DMSO trong WT, BaP với DMSO trong WT, và AHR-mutant với WT ở điều kiện DMSO. GSN vắng mặt trong cả ba danh sách. Ở sheet WT tapinarof, CYP1A1 có log₂FC +9,29 và CYP1B1 +4,79. GSN vắng mặt khỏi bảng đã chọn lọc không cho biết kích thước hiệu ứng hay p của GSN. Bảng và văn bản phụ lục 2 không cung cấp số đếm cho tương tác genotype × tapinarof của cGSN. [Kết quả tra phụ lục](hartung.tsv) · [Bài gốc và phụ lục](https://doi.org/10.1007/s00204-026-04574-x)

**GSE47607.** Phân tích limma trên 12 mẫu chuột (Ahr KO/HET × untreated/IMQ ngày 2, n = 3/ô). Có 6 probe set Gsn và 66 probe 25-mer. 41 probe khớp cả 7/7 cDNA Gsn RefSeq đã duyệt trên mm39, 25 probe không khớp hoàn toàn cDNA nào. Không có probe khớp riêng một tập con. Probe set 1415812_at có cả 11 probe khớp mọi transcript. Với probe set này, KO so với HET ngày 2 có log₂FC −0,385 (FDR 0,330), còn tương tác genotype × IMQ là −0,710 (FDR 0,253). FDR tương tác nhỏ nhất trong sáu probe set là 0,126. [Kết quả limma](mouse_contrasts.tsv) · [Đối chiếu 66 probe](mouse_probe_mapping.tsv)

## Bằng chứng phân giải isoform

![Tín hiệu theo thư viện và thay đổi ghép cặp của da tổn thương](isoform_evidence.svg)

Hai ô đầu biểu diễn số fragment đặc hiệu trên một triệu fragment đã đọc. Ở ô da tổn thương, mỗi đường nối hai đáp ứng so với DMSO của cùng một bệnh nhân. Đây là phép đo RNA. Chưa có phép đo protein cGSN nội bào hoặc pGSN được tiết trong phân tích này.

Định nghĩa lớp bằng trình tự mã hóa tương ứng NM_198252.3 và NM_000177.5, sau đó xác định junction 5′ đặc hiệu bằng RefSeq Curated và GENCODE v47. Tìm motif với 16 base ở mỗi phía và kiểm tra cả hai chiều trên bộ gene GRCh38 primary assembly và transcriptome GENCODE v47. Junction cGSN chính được ghi nhận trong cả RefSeq và GENCODE. Bốn junction cGSN còn lại xuất hiện trong RefSeq và không có hit trong transcriptome GENCODE v47. Năm junction hỗ trợ cGSN, một hỗ trợ pGSN và một junction chung làm đối chứng. Các transcript có CDS khác vẫn được xét để loại junction mơ hồ. Số đọc của các loại marker không thể chuyển trực tiếp thành phần trăm protein hay phần trăm transcript. [Bảng marker](../../analysis/ahr/markers.tsv) · [Kiểm tính đặc hiệu](human_specificity.tsv) · [Nguồn gốc sinh học của hai dạng](https://pubmed.ncbi.nlm.nih.gov/2828382/)

## Tái lập

Toàn bộ số fragment của 12 run khớp số spot tham chiếu của ENA. Một run (SRR36648112) còn được xử lý độc lập từ FASTQ của ENA và archive SRA của NCBI, thu được đúng 34.762.289 fragment, với 101 cGSN, 12 pGSN và 235 junction chung ở cả hai nhánh.

[Mã, phương pháp và pipeline GitHub](../../analysis/ahr/README.md) · [Manifest FASTQ ENA](../../analysis/ahr/fastq.tsv) · [Bản lưu NCBI và MD5](../../analysis/ahr/sra_archives.tsv) · [URL và SHA-256 của ma trận](../../analysis/ahr/downloads.tsv) · [Thông tin mẫu E-MTAB-17266](E-MTAB-17266_metadata.tsv)

[Bốn file GEO gốc đã lưu](../../public-inputs/ahr/) · [Run định lượng 12 thư viện](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48392147807) · [Run mô hình](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48390184248) · [Kiểm specificity](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48391943648) · [Kiểm định isoform và hình](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48394781520)
