# Tái lập mô phỏng: Wang et al., *Joint Optimization of UAV Trajectory and Sensor Uploading Powers for UAV-Assisted Data Collection in WSNs*, IEEE IoT-J 9(13), 2022, pp. 11214–11226

Mục tiêu: chạy lại **đúng các bước thuật toán của tác giả** (Algorithm 1 JAPQ, Algorithm 2 PSPSCA,
Algorithm 3 AQSCA, Cutting-Plane TSP, các benchmark của Sec. V) và tái tạo Fig. 3, 4, 6, 7, 8, 9 và Table II.
Tác giả dùng MATLAB + CVX; ở đây dùng Python + CVXPY (solver Clarabel) + SciPy/HiGHS.

## 1. Cấu trúc thư mục

```
reproduction_wang2022/
├── README.md                 <- file này
├── requirements.txt          <- numpy, scipy, cvxpy, clarabel, matplotlib, pandas
├── config/params.py          <- Table I + các tham số thuật toán (giả định được đánh dấu ASSUMPTION)
├── src/uavdc/
│   ├── system_model.py       <- eq. (1)-(11), (16)-(20), l0, y(q) (33), l^{-1} (35), g(y) (32), f~(x) (23)
│   ├── scenarios.py          <- toạ độ cảm biến Case 1/2/3 (số hoá từ Fig. 2 / Fig. 5), điểm đầu/cuối
│   ├── order_opt.py          <- Sec. III: Cutting-Plane TSP (+ dummy node) và benchmark "relaxation of A"
│   ├── pattern_search.py     <- pattern search kiểu MATLAB patternsearch (GPS 2N)
│   ├── pq_solvers.py         <- Sec. IV: SCA (21)/(25), PSPSCA (Alg. 2), AQSCA (Alg. 3, (39)-(42)),
│   │                            benchmark "sequential pattern search", "alternate P,Q"
│   └── japq.py               <- Algorithm 1 (JAPQ): luân phiên A <-> (P,Q)
├── experiments/
│   ├── run_job.py            <- chạy 1 điểm mô phỏng -> results/raw/<job_id>.json
│   ├── make_jobs.py          <- sinh jobs/jobs.txt (mọi điểm của Fig. 3,4,6,7,8,9; trùng lặp chỉ chạy 1 lần)
│   ├── make_figures.py       <- vẽ figures/ và bảng results/tables/
│   └── make_error_tables.py  <- bảng sai số so với giá trị số hoá từ bài báo
├── paper_digitized/          <- số hoá đường cong của bài báo: digitize.py, panels.py, qa_overlay.py,
│                                paper_values.csv, pages/ (ảnh gốc trích từ PDF), qa/ (ảnh kiểm tra)
├── scripts/run_all.sh        <- driver: tests -> 192 jobs song song -> figures
├── tests/run_tests.py        <- 18 kiểm tra (model, đạo hàm, dấu eq. (42), TSP vs brute force, ...)
├── jobs/jobs.txt             <- danh sách job
├── results/raw/*.json        <- kết quả từng job (kèm src_hash, tham số, P, Q, thứ tự, lịch sử JAPQ)
├── results/tables/*.csv      <- all_results, Table II, error_vs_paper_* (bảng sai số)
├── figures/*.png|pdf         <- Fig. 3, 4, 6, 7, 8, 9 tái lập + ablation
└── logs/                     <- run_all.log, tests.log, figures.log, logs/jobs/<job>.log
```

## 2. Cách chạy

```bash
cd JointOptimization/reproduction_wang2022
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python tests/run_tests.py                                   # 18/18 PASS
nohup setsid bash scripts/run_all.sh > logs/run_all.log 2>&1 < /dev/null &   # NPROC=14 mặc định
tail -f logs/run_all.log                                              # theo dõi; kết thúc bằng ALL_DONE
# bảng sai số so với bài báo (sau khi chạy xong):
cd paper_digitized && ../.venv/bin/python digitize.py && ../.venv/bin/python qa_overlay.py && cd ..
.venv/bin/python experiments/make_error_tables.py
```
Mỗi job ghi file JSON một lần (ghi tạm rồi rename); chạy lại sẽ bỏ qua job đã xong. Mọi JSON lưu
`src_hash` của `config/` + `src/uavdc/` → `make_figures.py` in ra danh sách hash để chắc chắn không trộn
kết quả của hai phiên bản code.

## 3. Ánh xạ bài báo → code

| Bài báo | Code |
|---|---|
| (1)–(4) kênh, tốc độ; (6) thời gian upload; (7)–(8) năng lượng cảm biến | `Model.rate`, `upload_time`, `sensor_energy` |
| (9)–(11) năng lượng UAV bay + treo | `Model.uav_energy` |
| (16) l~(p), (18) p^(1), P~max = min(p^(1), Pmax), (20) l(p) | `Model.ltilde`, `_solve_p1`, `Pt`, `l` |
| Sec. III, (13)–(14): TSP, Cutting-Plane, dummy node khi đầu≠cuối | `order_opt.cutting_plane_order` |
| (21)–(25): SCA trên Q với P cố định, Q[0] = vị trí cảm biến | `Solvers.sca_Q_given_P` (+ `_Prob25`, CVXPY) |
| Algorithm 2 PSPSCA: pattern search trên P, mỗi P chạy bước 3–6 | `Solvers.pspsca` |
| Lemma 1 (26): p* = min(l^{-1}(‖q−w‖), P~max) | `Model.lemma1_power` (l^{-1} chính xác bằng Lambert W_{-1}, (35)) |
| (30) l0; Lemma 2 (32)–(38) g(y), y(q) | `Model.l0`, `Model.y_of_d2`, `g_and_derivs` |
| y0 = điểm uốn của g; y1 = σ²D ln2 H²/(β0E0B) | `inflection_y0` (=0.12103), `Model.y1` (=6.93e-3) |
| (39)/(40)–(42), Algorithm 3 AQSCA | `Solvers.aqsca`, `gtilde_cuts`, `gtilde_value` |
| Algorithm 1 JAPQ | `japq.japq` |
| Benchmark "sequential pattern search", "alternate P,Q", "relaxation of A" | `seq_pattern`, `alternate_pq`, `relaxation_order` |

## 4. Những điểm bài báo KHÔNG cho → giả định (tất cả đều ghi trong `config/params.py`)

1. **D = 20 Mbits (Table I)**. Văn bản Sec. V-A ghi 6 Mbits, mâu thuẫn với Table I. Với D = 20 Mb,
   p^(1) = 19.98 dBm → đúng "khuỷu" của Fig. 3 (đường cong phẳng từ ~21 dBm) và mức trần của
   "alternate P,Q" ≈ 4.2×10⁴ J (treo ngay trên cảm biến). Với 6 Mb thì p^(1) = 26 dBm > Pmax, không khớp Fig. 3.
2. **Toạ độ cảm biến** không được công bố → số hoá từ hình vector trong PDF (render 400–600 dpi,
   tìm tâm vòng tròn bằng Hough transform, quy đổi theo khung trục). Sai số ước tính ±2 m (Case 1, 3), ±0.5 m (Case 2).
   Điểm đầu/cuối: (−500,−500) và (500,−500) [Case 2: (−150,−150), (150,−150)]; Fig. 2 = Case 1 "different".
3. **Dấu của số hạng bậc hai trong eq. (42).** Bản in: g(y) **+** g''(y^k)/2 (y−y^k)². Vì y^k < y0 nên
   g''(y^k) < 0 ⇒ hàm này **không lồi và không phải cận trên** của g, tức là vi phạm chính 3 điều kiện SCA
   mà bài báo khẳng định ("It can be easily proved that g~ satisfies all the three conditions").
   Với dấu **−** g''(y^k)/2 thì cả 3 điều kiện + tính lồi đều thoả (kiểm chứng số trong `tests/run_tests.py`).
   ⇒ dùng dấu đã sửa; bản in được chạy riêng như ablation (`--eq42_sign 1`, hình `extra_eq42_sign_ablation`).
4. **Giải (40) "bằng CVX":** g~ không phải hàm chuẩn của CVX/CVXPY. g~ lồi, không giảm ⇒ biểu diễn chính xác
   bằng max của các tiếp tuyến (đặt thích nghi, sai số tương đối ≤ 0.1%, **đúng tuyệt đối tại y^k** nên tại
   điểm hội tụ SCA không còn sai số). Hàm mục tiêu cuối cùng luôn được tính lại bằng công thức chính xác (11).
5. **Pattern search:** dùng mặc định của MATLAB `patternsearch` (GPS 2N, mesh ban đầu 1, ×2 / ×0.5,
   MeshTolerance 1e-6, poll cơ hội) trên biến chuẩn hoá x = p/P~max ∈ [1e-3, 1], P^(0) = P~max.
6. **Sequential pattern search:** pattern search 1 chiều lần lượt trên từng p_n, lặp các vòng cho đến khi một
   vòng cải thiện < 1e-6 (tương đối).
7. **Alternate P,Q:** P^(0) = P~max; bước Q giải (21); bước P lấy p_n lớn nhất khả thi = min(P~max, l^{-1}(d_n)).
8. **Relaxation of A:** nới lỏng bài toán (14) (thêm ràng buộc C2 của (12): mỗi cảm biến được phục vụ đúng
   1 lần, cấm self-loop) thành LP, giải bằng HiGHS, rồi làm tròn ma trận A nới lỏng về hoán vị gần nhất
   (Hungarian). Quy tắc làm tròn bài báo không nêu.
9. **Dừng/khởi tạo:** SCA dừng khi |ΔJ|/J < 1e-6 (tối đa 100 vòng); JAPQ dừng khi thứ tự phục vụ không đổi
   (hoặc lặp lại), tối đa 20 vòng; khởi tạo P[0] = P~max, Q[0] = vị trí cảm biến (như sau (24)).
10. **Thời gian chạy (Table II)** phụ thuộc phần cứng/ngôn ngữ; chỉ so sánh **tỉ lệ** giữa các thuật toán.
    Các job chạy song song 14 tiến trình, mỗi tiến trình 1 luồng BLAS.
11. Lemma 2 (xấp xỉ W_{-1}) có sai số tăng theo khoảng cách: +0.7% tại y=y1, +7% tại y=0.2, +25% tại y=0.5
    (xem `logs/tests.log`). Đây là đặc tính của chính thuật toán AQSCA; năng lượng báo cáo luôn tính chính xác.

## 5. Kết quả (lần chạy 2026-12-19, src_hash 904f21045735a446)

186/186 job chính xong, **cùng một src_hash, 0 điểm vi phạm ràng buộc**. Hình: `figures/`; bảng: `results/tables/`.

### 5.1 Số hoá giá trị của bài báo (`paper_digitized/`)

Bài báo không công bố số liệu, nên 252 điểm trên các đường năng lượng của Fig. 3, 4, 6, 7, 8(b,d,f), 9(b,d,f)
được số hoá **bằng script** (`paper_digitized/digitize.py`, cấu hình trục ở `panels.py`):
- Fig. 3/4 là hình vector (render 300 dpi). Fig. 6–9 là ảnh nhúng trong PDF, trích ở độ phân giải gốc 600 ppi bằng `pdfimages`.
- Khung trục được dò tự động. Trục y hiệu chỉnh theo tick mark và nhãn tick in trên hình (phần dư ≤ 2 px).
- Mỗi đoạn nối giữa hai Pmax được khớp thẳng bằng RANSAC trên phần giữa đoạn, loại vùng ô chú thích.
  Giá trị tại Pmax là giao của hai đoạn kề nhau.
- Đường bị đường vẽ sau che hoàn toàn (trùng nhau trong bài, vd. PSPSCA ≈ AQSCA ≈ seqPS ở Fig. 3/4) lấy giá trị của
  đường che, chọn theo màu còn ló ra quanh marker. Các điểm này có cờ `occluded_by_*`.
- Kiểm tra bằng mắt: `paper_digitized/qa/*.png` vẽ các điểm số hoá (dấu + đỏ) đè lên hình gốc; cả 18 panel đều trùng tâm marker.

### 5.2 Bảng sai số (`experiments/make_error_tables.py`)

- `results/tables/error_vs_paper_all_points.csv`: từng điểm gồm giá trị bài báo, giá trị tái lập, sai số J và %,
  độ bất định số hoá, cờ `within_tolerance`, và nghiệm tham chiếu "treo ngay trên mọi cảm biến" (`E_hover_above_J`).
- `results/tables/error_vs_paper_summary.csv`: theo từng panel và đường cong.
- `results/tables/error_vs_paper_by_figure.csv`: theo từng hình.

Dung sai: |E_tái lập − E_bài báo| ≤ max(độ bất định số hoá, 5%), với độ bất định = 2 px × (J/px của panel) + phần dư hiệu chỉnh.

| Hình | Số điểm | Sai số tuyệt đối TB | Trong dung sai |
|---|---|---|---|
| Fig. 3 | 24 | 2.2% | 20 |
| Fig. 4 | 24 | 1.5% | 22 |
| Fig. 6 | 48 | 4.0% | 42 |
| Fig. 7 | 48 | 7.6% | 42 |
| Fig. 8 | 54 | 10.8% | 42 |
| Fig. 9 | 54 | 9.0% | 42 |
| **Tổng** | **252** | | **210 (83%)** |

**Toàn bộ 42 điểm ngoài dung sai thuộc 5 nhóm dưới đây; mọi điểm còn lại (202/202) đều trong dung sai.**
Riêng các đường chính (PSPSCA, AQSCA/JAPQ, alternate P,Q) ở Fig. 3/4 có sai số TB 0.2–0.5%, lớn nhất 1.4%.

### 5.3 Khớp với bài báo
- **Fig. 3/4**: PSPSCA, AQSCA và alternate P,Q khớp mọi điểm (lớn nhất 1.4%), kể cả "khuỷu" ở p^(1) và bước nhảy của alternate P,Q.
- **Fig. 6**: Case 1, Case 2-different và Case 3 khớp (≤ 5%). AQSCA ≈ PSPSCA.
- **Fig. 7**: đường JAPQ khớp ở cả 4 panel (≤ 1.2%). "Relaxation of A" khớp ở 3/4 panel (3–4%).
- **Fig. 8/9**: Case 2, Case 3 (D thay đổi), và Case 1 với D = 20 Mb, E0 = 0.2/0.5 J đều khớp (≤ 5%). Xu hướng
  "D tăng hoặc E0 giảm ⇒ UAV bay sát cảm biến hơn, năng lượng tăng" được tái lập.
- **Table II**: AQSCA nhanh hơn PSPSCA ~5–55 lần, nhanh hơn sequential PS ~7–220 lần. Tỉ lệ giữ đúng; giá trị tuyệt đối
  nhỏ hơn bài báo vì CVXPY biên dịch DPP một lần (CVX của MATLAB dựng lại bài toán mỗi lần gọi).

### 5.4 Không khớp (ghi nhận trung thực, KHÔNG chỉnh code để ép khớp)
1. **Sequential pattern search (Fig. 3/4)**: 6/12 điểm lệch 7–22%, tái lập *cao hơn* bài báo. Thuật toán hội tụ (60 vòng
   quét) nhưng dừng ở 25 373 J (≥21 dBm, E0=0.2) thay vì ≈22 600 J: tìm kiếm từng toạ độ bị kẹt vì các p_n ràng buộc chéo.
   Bài báo chỉ mô tả thuật toán này bằng một câu, nên cách hiện thực của tác giả có thể khác.
2. **Fig. 6(c), Case 2-identical**: ở 15–17 dBm tái lập *thấp hơn* bài báo 30–32% (3 545 / 3 120 J so với 5 234 / 4 476 J).
   AQSCA ở 19–21 dBm thấp hơn 14–20% (3 043 J so với 3 807 / 3 551 J). PSPSCA ở 19–21 dBm khớp gần như tuyệt đối (3 043 J cả hai), nên mô hình và toạ độ
   đúng; bài báo đã dừng ở nghiệm cục bộ kém hơn (bài báo cũng tự nhận AQSCA "trapped in a local optimum" ở Case 2).
3. **Fig. 7(d) relaxation of A (Case 3-different)**: bài báo ≈ 48 300 J, tái lập ≈ 25 000 J (−48%). Bài báo không nêu
   quy tắc làm tròn A (lệch −45% đến −48%); kết luận định tính (Cutting-Plane tốt hơn relaxation) vẫn giữ.
4. **Fig. 8(b) Case 1, D = 40/80 Mb**: bài báo ≈ 69 200 / 110 700 J, tái lập 36 500 / 62 600 J (−47% / −43%).
5. **Fig. 9(b),(f), E0 = 0.05 J (Case 1, Case 3)**: bài báo ≈ 46 400 / 39 100 J, tái lập 29 500 / 26 200 J (−36% / −33%).

   Ở nhóm 4 và 5, **cả 24 giá trị của bài báo đều cao hơn nghiệm tầm thường "treo ngay trên mọi cảm biến"**
   (cột `paper_above_hover_ref`), mà nghiệm này khả thi theo đúng mô hình của bài. Vậy các điểm đó của bài báo là nghiệm
   kém hoặc dùng tham số không được nêu; kết quả tái lập vẫn khả thi và tốt hơn.
6. **Ablation eq. (42) như bản in** (`--eq42_sign 1`): 6 job dừng ngay khi dựng bài toán (log: "Parameter value must
   be nonnegative"). Với dấu in, g~ có đoạn dốc âm, không lồi, nên không thể đưa vào bài toán lồi (40); CVX cũng sẽ báo
   lỗi DCP. Đây là thêm một bằng chứng eq. (42) in sai dấu. Không sửa code để chạy lại, tránh đổi src_hash và trộn kết quả.
