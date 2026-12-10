# Kết quả tám GEO datasets đã kiểm chứng — 10/12/2026

Ngày 10/12/2026 (JST). Đã hoàn tất bảy nghiên cứu RNA (70/70 thư viện) và nhánh 24 processed ChIP tracks của GSE84662; đã đọc log thật và kiểm tra artifact SHA256. Không gộp TPM giữa nghiên cứu.

**Kết quả rõ nhất: pGSN RNA tăng khi biệt hóa; cGSN không tăng nhất quán.** Trong GSE201094, ba cặp donor cho pGSN log2FC +4,705 (CI [4,021; 5,389], FDR 5,55×10⁻⁴⁰), có junction đặc hiệu hỗ trợ cả ba donor; cGSN gần như không đổi (FDR 0,878). GSE228631 có xu hướng tương tự, hai time courses chỉ cung cấp bằng chứng mô tả. Chưa xác nhận một candidate điều hòa trực tiếp, đặc hiệu cGSN/pGSN và tái lập độc lập xuyên nghiên cứu.

GSE76647 có ít read đặc hiệu pGSN; GSE107871 có Cook outliers và tương quan phụ thuộc mô; GSE110014 thiếu lặp để suy luận translation efficiency. GSE84662 là chromatin context từ processed tracks, không phải một lượt raw ChIP pipeline mới.

| Dataset | Mẫu/track | Run báo cáo thực | Trạng thái |
|---|---:|---|---|
| [GSE201094](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201094) | 6 RNA | [48520787636](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48520787636) | success |
| [GSE73305](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73305) | 6 RNA | [48531170880](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48531170880) | success |
| [GSE228631](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE228631) | 15 RNA | [48531170777](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48531170777) | success |
| [GSE107871](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107871) | 24 RNA | [48534950089](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48534950089) | success |
| [GSE35468](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35468) | 3 RNA | [48529258629](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48529258629) | success |
| [GSE76647](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76647) | 10 RNA | [48520787714](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48520787714) | success |
| [GSE110014](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110014) | 6 RNA | [48515983513](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48515983513) | success |
| [GSE84662](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84662) | 24 ChIP tracks | [48494781918](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48494781918) | success |

Nhánh triển khai độc lập từ `analysis/znf750-klf4-gsn-20261210` tại `5c7bf37057847a5bc23f4266d8a009d2c0fba4c1`. Implementation commit `d405a2339900cf1bf0872142d636a49470599a57`; không ghi main/base và không sửa/hủy runs Antigravity/Gemini/Carbon.

GSE76647 junction validation: [48524993771](https://github.com/kiendono97/bioinformatics-compute-engine/actions/runs/48524993771); cả 10 mẫu, chỉ 7 tên read ở pGSN-specific junction trên 4 mẫu. GSE201094 pGSN-specific junction counts basal→diff: Alpha 51→822, Golf 24→1090, Hotel 34→2012; không phải molecule/PCR dedup hoặc bằng chứng protein tiết.

Đã xác minh đủ 70 mẫu, 1.120 dòng transcript GSN (16 transcript × 70 mẫu), tổng TPM từng thư viện và bảo toàn TPM/counts ba class. Tất cả 70 tổng raw read/base đã qua kiểm tra và số read khớp processed units theo layout. Có 697 dòng junction ở 17 mẫu (6 GSE201094, 10 GSE76647, 1 GSE228631). Chưa chạy junction ở các mẫu khác được ghi `not_run`, không điền 0.

| Dataset | n | Salmon mapping min–max | Quality encoding bị gắn cờ | Mẫu có genome junctions |
|---|---:|---|---:|---:|
| GSE201094 | 6 | 93.80–95.32% | 0 | 6 |
| GSE73305 | 6 | 87.99–89.96% | 0 | 0 |
| GSE228631 | 15 | 79.79–82.81% | 0 | 1 |
| GSE107871 | 24 | 88.47–94.49% | 0 | 0 |
| GSE35468 | 3 | 63.38–77.99% | 3 | 0 |
| GSE76647 | 10 | 92.02–93.68% | 10 | 10 |
| GSE110014 | 6 | 91.59–93.68% | 0 | 0 |

Không mẫu nào dưới ngưỡng cảnh báo mapping 50% hoặc dưới một triệu processed units; điều này không xác nhận mọi mẫu có chất lượng tốt. GSE35468 vẫn có mapping thấp hơn các nghiên cứu khác và quality profile không thể diễn giải. QC đầy đủ có PCA/outlier metrics của panel; các mẫu gắn cờ không tự bị loại.

[Manifest run/job/artifact/digest](execution_manifest.json) và [QC theo nghiên cứu](QC_summary_by_study.csv). Mỗi run có report artifact và log thật; artifact có hạn lưu theo metadata GitHub. Báo cáo đầy đủ, CSV, plots, logs và 70 full quant.sf đã được lưu riêng trong bộ deliverables. No pooled raw TPM; chỉ ba donor ở nghiên cứu ghép cặp. Tất cả giá trị báo cáo lấy từ artifact thực; control tổng hợp không được dùng làm kết quả sinh học.
