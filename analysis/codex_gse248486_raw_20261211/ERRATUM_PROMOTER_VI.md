# Đính chính tên promoter GSN và phạm vi loop

Ngày 11/12/2026. Tên promoter trong các báo cáo ngày 10/12 và bảng đối chiếu đầu ngày 11/12 đã dùng quy ước cGSN_P1/cGSN_P2 cho hai transcript cGSN. Quy ước đó khác cách gọi P0/P1/P2 của dự án và phải được thay thế bằng bảng sau. Không có đảo protein class cGSN/pGSN trong bảng full-protein classifier; lỗi ảnh hưởng tên promoter và cách gán viewpoint.

|Tên đúng trong dự án|Tên vận hành cũ|hg19 tss0 tham chiếu|Canonical transcript GENCODE v47|
|---|---|---:|---|
|cGSN_P0|cGSN_P1|123970077|ENST00000373823.7|
|cGSN_P1|cGSN_P2|124030439, NM_198252|ENST00000432226.7|
|pGSN_P2|pGSN|124062070 GENCODE; 124062108 NM_000177|ENST00000373818.8|

P0/P1/P2 là quy ước của dự án, không phải một trường tên promoter chính thức trong GTF. RefSeq có thêm nhiều alternative TSS/transcript, không chỉ ba mô hình này. Đã đọc trực tiếp GENCODE Comp V19 và RefSeq curated trên hg19; phiên bản v19 ENST00000432226.1 là CDS chưa đủ, không được gán protein như v47 ENST00000432226.7 chỉ bằng stable ID.

Các kết quả phải gắn lại đúng tên:

- H3K27ac KD/control tại cửa sổ P0: 0,840. Đây là fixed-window signal, coverage thay đổi; không chứng minh mất acetylation tuyệt đối.
- H3K27ac tại P1 thật: 1,170; pGSN_P2: 1,056. Hub3 vẫn 2,162, không đổi vì peak coordinate không đổi.
- Trong GSE201094, nhận định ≥99,50% TPM cGSN từ transcript ở 124030439 thuộc **P1**, không phải tên P2 của quy ước hiện tại.
- Viewpoint bait 123968883–123972630 và contact b2b_86069 thuộc **P0**. Khoảng cách 1.024 bp tới peak Hub3 và khác HindIII fragment vẫn đúng, nhưng không phải phép kiểm Hub3–P1 hiện tại.
- P1 thực nằm trong fragment 124024687–124031083, xuất hiện như non-bait; Hub3 fragment cũng là non-bait. Bảng bait–genome/bait–bait không đo hệ thống cặp hai non-bait này, nên thiếu called contact không được dùng làm bằng chứng loop P1–Hub3 không tồn tại.
- Đã kiểm tra lại bốn sparse maps tại đúng P1 bin chr9:124030000–124035000. Tổng incident raw counts chỉ 0/0/0/1 (control1/control2/KD1/KD2); không có row cặp P1–Hub3. Dữ liệu quá thưa, không có validated GSN-targeted 4C viewpoint, nên chưa kiểm định được loop thay đổi.

Lượt raw GSE248486 mới dùng tên đã sửa và đồng thời báo protein class, transcript ID, hg38 coordinates cho read alignment và crosswalk hg19 cho locus. Kết quả phân biệt P1 cần xem cả annotated junction support, tổ hợp junction cùng query name và estimated transcript abundance; không được chỉ đổi tên bảng cũ thành kết luận promoter mới.
