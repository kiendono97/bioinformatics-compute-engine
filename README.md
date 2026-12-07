# bioinformatics-compute-engine

Bộ công cụ R/Bioconductor và Python tái sử dụng cho **dữ liệu omics đã xử lý và được phép công khai**. Repo độc lập, không kết nối hay sao chép repository nghiên cứu private. Không cần secret hoặc token riêng để chạy workflow.

| Module | Thực thi | Đầu vào |
| --- | --- | --- |
| Bulk RNA-seq | DESeq2; edgeR quasi-likelihood; limma-voom | Raw integer gene counts + biological sample metadata |
| GSEA | fgseaMultilevel, single process | Signed gene ranks + user-supplied licensed GMT |
| ChIP-seq peak annotation | GenomicRanges, nearest TSS + strand-aware distance | Processed BED + representative TSS table, same genome build |
| Microarray | limma empirical Bayes | Already normalized log2 expression + metadata |
| QC | R PCA/correlation PDF; Python NumPy/pandas/SciPy | Processed expression or counts as appropriate |
| GEO retrieval | GEOquery helper, opt-in network | Public GSE series matrix; manual metadata curation required |

## Chạy kiểm thử trên GitHub

1. Mở [Actions → Public omics compute](https://github.com/kiendono97/bioinformatics-compute-engine/actions/workflows/compute.yml).
2. Chọn **Run workflow → task: smoke**. Không cần cung cấp dataset.
3. Giữ `upload_results: false` nếu chỉ cần status/logs. Bật khi muốn tải outputs giả lập; artifacts tồn tại 1 ngày.
4. Đọc kết quả từng bước và summary. Dấu xanh chỉ xác nhận phần mềm chạy được trên dữ liệu giả lập; không xác nhận kết luận sinh học.

Workflow **chỉ manual dispatch**, không chạy khi push/PR, không có lịch tự động. `ubuntu-24.04` standard runner, tối đa 60 phút/job (gồm cài dependencies), analysis tối đa 14 phút + 30 giây dừng, giới hạn virtual memory 10 GiB/process, file tối đa 100 MiB, luồng BLAS/OpenMP tối đa 2. Một nhóm concurrency dùng chung cho repo. Giới hạn ảo từng process không phải cgroup cap toàn job; R/GSEA chạy serial và pipeline không chủ động chạy nhiều analyses song song.

## Chạy dữ liệu public của bạn

Chuẩn bị các file đã được phép công khai dưới `public-inputs/`, ghi nguồn dataset, giấy phép/quyền dùng, genome build và các bước preprocessing. Chỉnh [examples/public-analysis.json](examples/public-analysis.json), rồi chọn `task: public-analysis`, nhập đường dẫn JSON và xác nhận `public_data_confirmed`. Workflow chỉ đọc đường dẫn dưới `public-inputs/`; không nhận shell, R expression, private repo hoặc URL tùy ý từ form dispatch. `upload_results` mặc định tắt.

Đầu vào: [docs/INPUTS.md](docs/INPUTS.md). Ví dụ lệnh: [docs/USAGE.md](docs/USAGE.md). Quyền riêng tư và chi phí: [docs/PRIVACY_COST.md](docs/PRIVACY_COST.md). Nguồn, giấy phép và commit đã kiểm tra: [docs/UPSTREAM.md](docs/UPSTREAM.md), [upstream-audit.json](upstream-audit.json). Trạng thái kiểm thử thực tế: [docs/VALIDATION.md](docs/VALIDATION.md).

## Cài và chạy local

Chạy từ thư mục gốc repo, dùng **R 4.5.x** và **Python 3.9–3.12**. Workflow chuẩn dùng R 4.5.0, Python 3.11.11, Bioconductor 3.21 (historical release được chọn chủ động cho bộ kiểm thử này).

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
Rscript scripts/install.R
export R_LIBS_USER="$PWD/.Rlib"
bash scripts/smoke.sh
```

R packages được giới hạn theo Bioconductor release; phiên bản patch và CRAN dependencies có thể thay đổi. Python direct dependencies pin phiên bản, transitive dependencies chưa khóa toàn bộ. Đây **chưa phải environment lock bit-for-bit**. Mỗi analysis ghi `sessionInfo.txt`, danh sách package/version/license, input MD5; Python ghi SHA256, phiên bản; artifacts có SHA256 manifest và commit. Với nghiên cứu xuất bản, lưu runtime/package manifest, dữ liệu nguồn và bổ sung lockfile/container digest sau khi chốt môi trường.

## Phạm vi và giới hạn

- Bulk: thiết kế hai nhóm độc lập, có thể thêm batch; tối thiểu 2 biological replicates/nhóm. Không tự suy luận paired design, covariates liên tục, interactions hoặc technical replicate handling.
- Không dùng TPM/FPKM/log-expression làm count DESeq2/edgeR. Ma trận microarray phải được chuẩn hóa và log2 trước; raw CEL/RMA/oligo chưa tích hợp.
- Peak annotation là nearest representative TSS theo midpoint và cờ khoảng cách ±3 kb; không phân loại exon/intron và không chứng minh gene đích. [ChIPseeker](https://github.com/YuLab-SMU/ChIPseeker) được audit như lựa chọn mở rộng, **không cài/chạy trong core suite**.
- GEOquery helper chưa kiểm thử tải GSE live; không tự biến series matrix thành RNA-seq raw counts, không tự gán nhóm. GSEA dùng namespace gene thống nhất; không kèm MSigDB hay tải gene sets có điều kiện giấy phép.
- Chưa có FASTQ alignment, SRA downloads, peak calling, single-cell, WGCNA hoặc clinical workflow. Chuyển tác vụ lớn sang HPC/cloud thích hợp sau khi ước lượng tài nguyên.

## License và đóng góp

Mã glue gốc dùng MIT. Các dependency giữ nguyên license của họ (bao gồm GPL/LGPL/Artistic/BSD/MIT/CC0); MIT của repo không đổi license của dependency hoặc dữ liệu. Không vendoring/copy mã upstream. Thay đổi pipeline cần chạy lại smoke suite và xem lại upstream audit. Không đưa thông tin nghiên cứu chưa công bố vào issue, PR hoặc commit.
