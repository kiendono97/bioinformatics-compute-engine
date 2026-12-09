# Hartung 2026 và giả thuyết tapinarof điều hòa gelsolin nội bào

Ngày kiểm tra 10/12/2026 (Nhật Bản).

**Kết luận.** Dữ liệu Hartung công khai xác nhận đáp ứng phiên mã với tapinarof ở các gene đích AHR. Chúng chưa cho phép ước lượng đáp ứng của RNA mã hóa cGSN hoặc kiểm định sự phụ thuộc của đáp ứng này vào AHR. Ở một mô hình keratinocyte độc lập, GSN tổng tăng có ý nghĩa thống kê. Bằng chứng đặc hiệu cho cGSN còn mang tính thăm dò.

## Hartung và cộng sự

Bài báo so sánh HaCaT WT và dòng AHR-mutant DU26, mỗi dòng có ba điều kiện DMSO 0,1%, tapinarof 1 µM và benzo[a]pyrene 2,5 µM trong 24 giờ. Hình 2 ghi n = 3. Tác giả định lượng theo transcript bằng Salmon rồi tổng hợp theo gene. [Bài gốc, Hình 2 và Data availability](https://doi.org/10.1007/s00204-026-04574-x).

PMID 42907557 không trả về liên kết GEO DataSets, SRA hoặc BioProject qua NCBI ELink lúc kiểm tra. Truy vấn GEO DataSets bằng “tapinarof” trả về bốn series GSE315350, GSE282371, GSE269640 và GSE181089, cùng bảy hồ sơ mẫu. Cả bốn series thuộc nghiên cứu khác. Truy vấn bổ sung theo tên tác giả hoặc DU26 kết hợp keratinocyte/HaCaT cũng không xác minh được series phù hợp. Công bố dẫn người đọc đến phụ lục hoặc tác giả liên hệ. Kết quả tra cứu chỉ phản ánh các hồ sơ công khai, có thể nhận dạng vào ngày kiểm tra.

GitHub Actions tải lại cả hai phụ lục, kiểm tra SHA-256 và đọc toàn bộ các dòng thực tế của từng sheet. Các bảng tác giả dùng ngưỡng |log₂FC| ≥ 1,5.

| Đối chiếu công bố | Số dòng gene | GSN | CYP1A1 log₂FC | CYP1B1 log₂FC |
|---|---:|---|---:|---:|
| WT, tapinarof so với DMSO | 2.363 | Vắng trong danh sách | +9,295 | +4,792 |
| WT, BaP so với DMSO | 2.948 | Vắng trong danh sách | +9,204 | +4,583 |
| DU26 so với WT, cả hai dùng DMSO | 2.267 | Vắng trong danh sách | −5,729 | −3,425 |

Phụ lục 2 chứa hình bổ sung và bảng mồi/kháng thể. Trong các tệp công khai đã kiểm tra, thiếu số liệu GSN chưa lọc theo mẫu. Sự vắng mặt trong danh sách gene chọn lọc không cung cấp ước lượng hiệu ứng, khoảng tin cậy hay p cho GSN. Đặc biệt, thay đổi ở isoform có thể bị che khuất khi gộp theo gene.

## Kiểm tra độc lập trong GSE315350 của Lee và cộng sự

Mẫu là keratinocyte biểu bì người nguyên phát. So sánh chính gồm ba thư viện có tapinarof sau kích thích *C. acnes* và ba thư viện chỉ có kích thích. Hồ sơ mẫu mô tả 24 giờ kích thích, thay môi trường rồi xử lý thêm 24 giờ. Hồ sơ công khai liệt kê một dải nồng độ trong protocol. Chưa xác minh liều duy nhất cho từng thư viện hoặc ba donor riêng. [Hồ sơ GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315350) · [Hồ sơ mẫu](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9426105).

Workflow tải lại ma trận số đếm và dùng edgeR quasi-likelihood robust, filterByExpr và TMM. Ba thư viện control cùng tham gia mô hình để ước lượng dispersion. BH-FDR cấp gene áp dụng trên 16.653 gene được kiểm định trong contrast. Phân tích junction tính lại contrast từ số fragment đã định lượng trong FASTQ ở lần chạy trước. Mỗi fragment được đếm tối đa một lần cho mỗi lớp marker. Kiểm định hai phía hoán vị toàn bộ nhãn ba so với ba, hiệu chỉnh BH cho bốn phép kiểm junction, gồm cả junction chung.

| Đại lượng | log₂FC | Tỷ số điều trị/đối chứng | p | BH-FDR |
|---|---:|---:|---:|---:|
| GSN tổng | +0,328 | 1,26 | 0,000824 | 0,00958 |
| Junction đặc hiệu RNA mã hóa cGSN | +0,725 | 1,65 | 0,100 | 0,133 |
| Junction đặc hiệu RNA mã hóa pGSN | −0,255 | 0,84 | 0,300 | 0,300 |
| Junction chung | +0,319 | 1,25 | 0,100 | 0,133 |
| Tỷ lệ tín hiệu junction c:p | +0,979 | 1,97 | 0,100 | 0,133 |

Cả ba thư viện xử lý có tín hiệu cGSN cao hơn cả ba đối chứng sau chuẩn hóa (2,61–2,91 so với 1,37–1,98 fragment trên một triệu). Chỉ có 20 cách phân bổ nhãn, nên p hai phía nhỏ nhất là 0,10. Tín hiệu này phù hợp với giả thuyết cGSN tăng, nhưng độ phân giải thống kê hiện có chưa xác lập thay đổi đặc hiệu isoform. CYP1A1 và CYP1B1 lần lượt tăng +9,59 và +4,01 log₂FC, phù hợp với đáp ứng AHR trong mô hình. Không có nhánh AHR-mutant trong đối chiếu này. Đây là mô hình viêm do *C. acnes*, giới hạn suy rộng sang da vảy nến.

## Dữ liệu để trả lời câu hỏi cơ chế

Đầu vào cần bổ sung từ Hartung là FASTQ hoặc tệp Salmon quant.sf từng mẫu kèm đúng phiên bản tham chiếu, metadata kiểu gene, điều trị, lần lặp và batch. So sánh chính là (tapinarof − DMSO) ở WT trừ (tapinarof − DMSO) ở DU26. Có thể kiểm tra tương tác này ở GSN tổng bằng mô hình hai yếu tố, sau đó kiểm tra riêng RNA mã hóa cGSN bằng junction 5′ phân biệt isoform hoặc định lượng transcript có đánh giá độ bất định. Ma trận gene-level chưa lọc chỉ giải quyết được phần GSN tổng. Thí nghiệm không can thiệp GSN và RNA-seq không đo ái lực gắn hay protein nội bào. Do đó chưa thể suy ra cGSN là đích gắn của thuốc hoặc chất trung gian bắt buộc cho tác dụng của thuốc.

[Workflow và mã nguồn ở phiên bản đã chạy](https://github.com/kiendono97/bioinformatics-compute-engine/tree/643874d555188980e180e0b8d67d8a47d7470d2f/analysis/hartung) · [Lần chạy GitHub Actions](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48397622811) · [Tải hai phụ lục, ma trận GEO và các bảng kết quả](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48397622811/artifacts/16333150993) · [Lần định lượng FASTQ](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48392147807).
