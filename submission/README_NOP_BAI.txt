TÁI LẬP MÔ PHỎNG - Wang et al., "Joint Optimization of UAV Trajectory and Sensor Uploading
Powers for UAV-Assisted Data Collection in Wireless Sensor Networks", IEEE IoT-J 9(13), 2022
====================================================================================

Lần chạy   : 2026-12-19, 186 điểm mô phỏng (192 job; 6 job ablation eq.(42) như bản in không chạy được,
             xem mục 5.4 trong README.md)
src_hash   : 904f21045735a446 (cả 186 kết quả cùng một phiên bản code, không trộn)
Kiểm tra   : tests 18/18 PASS; 0 điểm vi phạm ràng buộc năng lượng cảm biến

XEM NHANH
---------
1. reproduction_wang2022/README.md                        - mô tả, giả định, ánh xạ phương trình -> code, kết quả
2. reproduction_wang2022/figures/*.png (.pdf = bản vector) - Fig. 3, 4, 6, 7, 8, 9 tái lập
3. reproduction_wang2022/results/tables/error_vs_paper_by_figure.csv - sai số so với bài báo theo từng hình

NỘI DUNG GÓI
------------
figures/                       Fig. 3, 4, 6, 7, 8, 9 (PNG + PDF)
results/tables/
  error_vs_paper_by_figure.csv      sai số theo hình
  error_vs_paper_summary.csv        sai số theo panel / đường cong
  error_vs_paper_all_points.csv     sai số từng điểm (252 điểm) + nghiệm tham chiếu "treo trên mọi cảm biến"
  table2_runtime_seconds.csv        Table II (thời gian chạy) tái lập + số của bài báo
  all_results.csv                   toàn bộ 192 kết quả dạng bảng (năng lượng bay/treo, runtime, ...)
results/raw/*.json             kết quả thô từng điểm: thứ tự phục vụ, P, Q (quỹ đạo), lịch sử JAPQ, src_hash
paper_digitized/
  paper_values.csv                  252 giá trị số hoá từ hình của bài báo
  qa_overview.jpg                   điểm số hoá (dấu + đỏ) vẽ đè lên hình gốc của bài báo, 18 panel
  digitize.py, panels.py, qa_overlay.py   script số hoá (chạy lại được từ PDF)
config/, src/uavdc/            mã nguồn mô phỏng (Table I, mô hình, Cutting-Plane TSP, PSPSCA, AQSCA, JAPQ, benchmark)
experiments/, scripts/, tests/, jobs/jobs.txt   chạy job, vẽ hình, lập bảng sai số, kiểm tra
logs/run_all.log, tests.log, figures.log        log tổng của lần chạy

KẾT QUẢ CHÍNH
-------------
- 210/252 điểm (83%) trong dung sai (max(độ bất định số hoá, 5%)); các thuật toán chính PSPSCA, AQSCA,
  alternate P,Q ở Fig. 3/4: sai số TB 0.2-0.5%, lớn nhất 1.4%.
- 42 điểm ngoài dung sai thuộc 5 nhóm đã giải thích trong README mục 5.4: sequential pattern search;
  Fig. 6(c) Case 2; relaxation of A ở Fig. 7(d); Fig. 8 Case 1 với D=40/80 Mb; Fig. 9 với E0=0.05 J.
  Ở hai nhóm cuối, cả 24 giá trị của bài báo còn cao hơn nghiệm tầm thường "treo ngay trên mọi cảm biến".
- Eq. (42) của bài báo in sai dấu (vi phạm 3 điều kiện SCA); mô phỏng dùng dấu đã sửa.
- D = 20 Mbits theo Table I (văn bản bài báo ghi 6 Mbits, mâu thuẫn).

KHÔNG ĐƯA VÀO GÓI (để nhẹ, đều tạo lại được)
--------------------------------------------
.venv/ (môi trường Python), paper_digitized/pages/ (ảnh trích từ PDF: pdftoppm + pdfimages),
paper_digitized/qa/ (ảnh QA từng panel: qa_overlay.py), logs/jobs/ (log chi tiết từng job), __pycache__/

CHẠY LẠI
--------
cd reproduction_wang2022
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
nohup setsid bash scripts/run_all.sh > logs/run_all.log 2>&1 < /dev/null &
