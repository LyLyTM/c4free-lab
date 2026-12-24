# c4free-lab

Thí nghiệm exact về đồ thị không chứa chu trình 4 đỉnh (`C4`-free) và số
cực trị `ex(n, C4)`, gợi ý từ abstract của bài "Improved upper bounds for
$C_4$-free graphs" (Tianchi Yang, Xingxing Yu, arXiv:2612.38189, nộp
23/12/2026). Abstract khẳng định các cận trên cải thiện cho `ex(n,C4)`,
chặt tới sai số `O(n^{31/32})` khi `n = q^2-q+1+c`, `3q/2 <= c <= 2q`,
`q` là lũy thừa nguyên tố, bằng ước lượng quasirandom có trọng số kết hợp
lập luận thiếu hụt bậc (degree-deficiency).

Lab này chỉ đọc abstract, không tái lập chứng minh hay các cận của tác giả.
Thay vào đó lab tính exact những gì tính được ở quy mô nhỏ và đo các cấu
trúc cổ điển một cách exact: `ex(n,C4)` tới `n=13` bằng liệt kê dãy bậc +
backtracking hiện thực hoá, đồ thị polarity `ER_q` trên `GF(q)` tự cài,
việc xoá đỉnh vào đúng dải `n` của abstract, đồ thị incidence hai phía,
saturation, số Zarankiewicz hai phía, và các cận dưới heuristic có seed cố
định. Tiêu chí xuyên suốt: đồ thị `C4`-free iff mọi cặp đỉnh có tối đa một
đỉnh kề chung (codegree `<= 1`), đối chiếu với liệt kê chu trình 4 brute
force trong test. Chỉ dùng thư viện chuẩn Python.

## Phát hiện chính (số liệu từ `benchmarks/bench.py`, 10 bảng, ~80 giây)

- **`ex(n,C4)` exact tới n=13:** `0,1,3,4,6,7,9,11,13,16,18,21,24` cho
  `n=1..13`. Cận Reiman `floor(n/4 (1+sqrt(4n-3)))` chặt tới `n=5`, sau đó
  hở 1–2 cạnh (n=13: 24 so với 26). Hồ sơ bậc cực trị đổi pha rõ rệt:
  `n<=7` là đồ thị friendship một đỉnh hub (n=7: bậc `6,2,2,2,2,2,2`,
  thiếu hụt codegree `C(n,2)-sum C(d,2)` bằng 0), còn `n>=8` gần đều
  (n=13: chín đỉnh bậc 4, bốn đỉnh bậc 3 — đúng hồ sơ của `ER_3`).
  Chứng minh exact ở đây là bác bỏ mọi `m` trên giá trị bằng cách liệt kê
  mọi dãy bậc thỏa ngân sách codegree rồi backtracking hiện thực hoá có
  phá đối xứng đỉnh tương đương; `n=14` (heuristic đạt 27, Reiman 28)
  chưa bác bỏ được trong ngân sách nút của lab.
- **Polarity graph `ER_q` gần như chạm cận Reiman.** Với
  `q = 2,3,4,5,7,8,9,11,13`: `n=q^2+q+1`, bậc `q` hoặc `q+1` (đúng `q+1`
  điểm tuyệt đối bậc `q`, tạo thành tập độc lập), số cạnh
  `9,24,50,90,224,324,450,792,1274`, hở so với Reiman chỉ
  `1,2,2,3,4,4,5,6,7`. Thiếu hụt codegree đúng `q(q+1)` mọi `q` đã kiểm,
  nên tỉ lệ cặp đỉnh chưa có đỉnh kề chung tiến về 0. Tỉ số
  `edges/(n^{3/2}/2)` lớn hơn 1 (1,043 tại q=5) và giảm dần về 1
  (1,029 tại q=13) — số hạng bậc hai trong khai triển là thật, không
  phải nhiễu.
- **Trong dải của abstract, xoá đỉnh khỏi `ER_q` mất dần độ chặt.** Dải
  `n=q^2-q+1+c`, `3q/2<=c<=2q` tương ứng xoá `d=2q-c` đỉnh khỏi `ER_q`
  (diễn giải của lab). Xoá tối ưu exact (q<=9): độ hở so với Reiman tăng
  đơn điệu khi `c` giảm, ví dụ q=9 hở 5 tại c=18 lên 10 tại c=14; q=13
  (xoá tham lam) hở 7 lên 20. Điểm đáng chú ý cho lập luận
  degree-deficiency: từ `d>=3`, xoá tối ưu **thắng** chiến lược chỉ xoá
  điểm tuyệt đối bậc thấp nhất 1–3 cạnh (q=8, d=4: 294 so với 292), vì
  cạnh nội bộ giữa các đỉnh bị xoá bù lại bậc cao hơn — chỉ nhìn bậc
  từng đỉnh là chưa đủ, phải tính cả cấu trúc giữa các đỉnh thiếu hụt.
- **Đồ thị incidence hai phía thua xa polarity ở cùng thang.** Incidence
  của mặt phẳng xạ ảnh (2(q^2+q+1) đỉnh, (q+1)-đều, girth 6) chỉ đạt
  0,717–0,750 của cận Reiman tại số đỉnh của nó, tiến về `1/sqrt(2)`,
  trong khi `ER_q` đạt 0,90–0,989 và tiến về 1. Thiếu hụt codegree của
  incidence là khoảng một nửa mọi cặp đỉnh (0,503 tại q=9) so với 0,022
  của `ER_9`.
- **Heuristic chạm cực trị nhỏ nhưng hụt dần.** Random greedy + local
  search nhiễu loạn (seed cố định) khôi phục đúng `ex` tại n=10, 13, và
  trong 200 lần greedy tại n=13 có lần đạt 24; nhưng cận dưới heuristic
  hở Reiman ngày càng rộng: n=20 đạt 44/48, n=30 đạt 79/88. Phân phối
  greedy tại n=30 là min 65, trung bình 70,5, max 74 — mọi đầu ra đều
  maximal nhưng trải rộng, nên "maximal" và "cực trị" cách nhau xa.
- **Saturation nhảy bậc tại n=7.** Số cạnh ít nhất của đồ thị `C4`-free
  maximal, exact n=3..7: `3,4,5,6,8` — không có đồ thị maximal 7 cạnh
  trên 7 đỉnh. Đồ thị friendship (9 cạnh) maximal nhưng không tối thiểu
  tại n=5 và n=7; cực tiểu n=7 có hồ sơ bậc `(5,3,2,2,2,1,1)` và đúng
  5040 bản gán nhãn, tức duy nhất sai khác đẳng cấu với nhóm tự đẳng cấu
  tầm thường.
- **Phía hai phía, cận dãy bậc chặt hoàn toàn ở quy mô đã kiểm.**
  `z(m,n;2,2)` exact bằng cận `sum C(d,2) <= C(n,2)` (và đối xứng) tại
  mọi `2<=m,n<=7` — 36/36 ô, ví dụ z(7,7)=21. Đối lập với đồ thị thường,
  nơi cận Reiman (cùng một ngân sách codegree) đã hở từ n=6: tính hai
  phía loại bỏ đúng phần cấu trúc làm cận lỏng ở quy mô này.
- **Thiếu hụt codegree bằng 0 không có nghĩa cực trị.** Friendship graph
  có thiếu hụt 0 mọi kích thước (mọi cặp đỉnh đúng một đỉnh kề chung)
  nhưng số cạnh chỉ tuyến tính; `ER_q` thiếu hụt `q(q+1)` mà gần cực
  trị. Ngân sách codegree phải đi cùng phân phối bậc gần đều mới ép được
  số cạnh lớn.

## Bắt và sửa trong lúc làm

- Test bắt được lỗi cắt tỉa forward-check trong backtracking hiện thực
  hoá dãy bậc (chặn `rem[u] > n-v-2` thay vì `n-v-1`, cắt mất cả trường
  hợp n=4, m=4). Sau khi sửa, toàn bộ chứng minh exact n=11,12,13 được
  chạy lại từ đầu và giữ nguyên kết quả; một lỗi đếm chu trình trong
  brute-force đối chứng của test cũng được sửa (chuẩn hoá cặp đối diện).
- Backtracking Zarankiewicz nổ tại (8,8) và bác bỏ `ex(14)=28` vượt ngân
  sách nút, nên hai bảng đó dừng ở quy mô đã chứng minh được thay vì
  ngoại suy.

## Giới hạn

- Chỉ abstract của arXiv:2612.38189 được đọc; cận cải thiện, ước lượng
  quasirandom và lập luận degree-deficiency của tác giả không được tái
  lập, và việc diễn giải dải `n` thành xoá đỉnh khỏi `ER_q` là của lab.
- `ex(n,C4)` exact chỉ tới n=13 bằng phương pháp của lab; các giá trị
  n>=14 trong benchmark là cận dưới heuristic có seed cố định, không
  phải giá trị cực trị đã chứng minh.
- Xoá đỉnh tối ưu exact chỉ tới q=9; q=11, 13 dùng xoá tham lam theo bậc
  nhỏ nhất nên số cạnh trong dải là cận dưới cho cấu trúc xoá tốt nhất.

## Chạy

```bash
python3 -m unittest discover -s tests   # 17 test
python3 -m benchmarks.bench             # 10 bảng, ~80 giây
```

## English summary

Exact small-scale experiments on C4-free graphs, prompted by the abstract
of arXiv:2612.38189 (improved upper bounds for ex(n,C4), tight up to
O(n^{31/32}) in the band n = q^2-q+1+c). The lab proves ex(n,C4) for
n <= 13 by degree-sequence enumeration plus symmetry-breaking
realisation backtracking (values 0,1,3,4,6,7,9,11,13,16,18,21,24; the
Reiman bound is tight only up to n=5), builds polarity graphs ER_q over
a hand-rolled GF(q) (codegree deficit exactly q(q+1), gap to Reiman
growing like q/2), deletes vertices optimally into the abstract's band
(best deletion beats deleting only low-degree absolute points once
d >= 3, because internal edges among deleted vertices compensate),
contrasts incidence graphs (ratio to Reiman -> 1/sqrt(2)) with polarity
graphs (-> 1), and computes exact saturation numbers (3,4,5,6,8 for
n=3..7, with a jump at n=7) and Zarankiewicz numbers z(m,n;2,2), where
the degree-sequence bound is tight on all 36 cells with 2<=m,n<=7.
Standard library only; heuristic numbers use fixed seeds and are lower
bounds, never claimed exact.
