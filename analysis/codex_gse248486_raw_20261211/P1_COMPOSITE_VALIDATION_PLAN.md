# Bổ sung kiểm chứng P1 bằng tổ hợp junction trong cùng query name

Đăng ký trước khi xem counts alignment của sáu mẫu mới. Audit annotation cho thấy P1 không có single junction duy nhất, nhưng có một cặp junction cùng tương thích duy nhất với ENST00000432226.7 trong 16 GSN transcript:

- GRCh38 `9:121268219-121281469:+` (P1 origin, dùng chung với một số unclassified).
- GRCh38 `9:121281562-121301962:+` (cGSN class, dùng chung P0/P1).

Giao hai tập transcript là canonical P1. Bảng query names ở từng junction được lưu từ whole-genome primary NH=1, MAPQ≥20, anchor≥8 alignments. Cùng paired query name hỗ trợ hai junction có thể phân giải transcript tốt hơn một junction đơn. Đếm union theo query name để không đếm trùng hai mate. Đây không phải PCR/UMI dedup hoặc chứng minh full-length protein; điều kiện tương thích giới hạn trong annotated GSN junctions đã lưu, không có proper-pair flag trong bảng lưu để thêm cửa lọc đó hồi cứu.

Count signatures canonical P0/P1/pP2 được suy từ giao mọi junction GSN của cùng query name. Model bổ sung dùng background junction toàn genome và filter group-blind ≥5 counts ở ≥3/6 thư viện, DESeq2 ~condition, size factors median-ratio background junction. CI95% Wald và BH theo ba signature endpoints là kiểm chứng read-evidence thăm dò, tách khỏi năm RNA endpoints chính. Không dùng FDR signature thay thế FDR RNA. Nếu không có đủ query names, giữ kết luận không phân giải được.
