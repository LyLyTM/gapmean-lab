# gapmean-lab — Số mũ khoảng trống trung bình trong nửa nhóm hai phần tử sinh

Mô phỏng chính xác bài báo TianChi Huang, *Mean gap exponents and
irrationality measures in two-generator semigroups*
([arXiv:2612.29229](https://arxiv.org/abs/2612.29229), nộp 17/12/2026).
Với `0 < alpha < 1` vô tỉ và `Q > 1`, sắp xếp các số `Q^(a*alpha+b)`
(`a, b >= 0`) tăng dần thành `(x_i)`, đặt
`R_i = log(x_i/(x_{i+1}-x_i)) / log log x_i` cho `x_i > e`, và lấy
trung bình các `R_i >= 0` tới chỉ số `k` được `A_k`.

- **Theorem 1.1**: `liminf A_k = 1` và `limsup A_k = mu(alpha) - 1`,
  với `mu` là số mũ vô tỉ (có thể vô hạn). Hội tụ khi và chỉ khi
  `mu(alpha) = 2`, và giới hạn khi đó bằng `1`.
- **Corollary 1.2**: với hai nguyên tố cố định `p < q`, trung bình
  tương tự `B_k` trên `{p^a q^b}` tiến tới `1` (trả lời Question 4.1
  của Languasco–Luca–Moree–Togbé; đầu vào số học là định lý chu kỳ
  đường cong thực của OpenAI cho `mu(log p / log q) = 2`).

Chứng minh dùng tịnh tiến lưới (Lemma 2.2: điểm trong `a, b > T^beta`
có khoảng trống kế tiếp `h(t) <= |d*alpha - u|` với mọi `d <= T^beta`)
và xấp xỉ hữu tỉ (Lemma 3.1: tại các chiều cao chọn lọc
`T = alpha*d/4`, mọi khoảng trống `>= alpha/(8T)`).

## Mô hình

Thứ tự và khoảng trống đều chính xác hoặc có chứng nhận, thư viện
chuẩn thuần:

- `alpha` bậc hai `(u + v*sqrt(d))/w`: điểm `a*alpha+b` có dạng
  `(P + Q*sqrt(d))/w` với `P, Q` nguyên; so sánh thứ tự và khoảng
  trống là kiểm dấu nguyên thuần túy.
- `alpha` cho bởi tiền tố liên phân số: `alpha` bị kẹp giữa hai hội
  tụ liên tiếp (khoảng hữu tỉ chính xác); so sánh `m*alpha - n` được
  chứng nhận khi khoảng không chứa `n/m` (đúng cho mọi `|m|` nhỏ hơn
  tổng hai mẫu số, theo tính chất Farey), và bị từ chối tường minh
  khi không chứng nhận được.
- `alpha` hữu tỉ: so sánh nguyên chính xác, điểm trùng được đếm.
- Cặp nguyên tố: sắp xếp theo số nguyên chính xác `p^a q^b`.

Điểm `R(t) = -log(Q^h - 1) / log(t log Q)` (phương trình (1.1), `h`
là khoảng trống kế tiếp trong không gian `t = a*alpha+b`) tính bằng
float64 từ dạng khoảng trống chính xác `h = m*alpha - n`, đối chiếu
với `Decimal` 50 chữ số trong test.

## Phát hiện chính (benchmark 15 bảng)

- **Hội tụ về 1 chậm kiểu `1 + c/log T`**: với mọi `alpha` có
  `mu = 2` kiểm được (`sqrt2-1`, `sqrt3-1`, `(sqrt5-1)/2`, `e-2`,
  `[0;1,2,3,...]` thương riêng không bị chặn), `M(T)` (trung bình
  theo chiều cao, phương trình (2.1)) giảm đơn điệu về phía 1 từ
  trên nhưng tại `T = 320` vẫn còn 1,24–1,35; `(M-1) log T` nằm
  quanh 1,4–2,0. Giới hạn 1 của Theorem 1.1 không quan sát trực tiếp
  được ở bất kỳ chiều cao khả thi nào — nó chỉ lộ qua tốc độ `1/log T`.
- **Một xấp xỉ ngoại lệ nâng toàn bộ trung bình, không chỉ một
  khoảng trống**: họ trồng gai `[0;2,2,5,27^s,1,1,...]` có
  `|27*alpha-11| ~ 27^-(s+1)`, số mũ xấp xỉ `e(27) = s+1`. Trung
  bình `M(T)` đạt đỉnh quanh `T ~ 55–61` (thang `d^(1/beta)` của
  chứng minh) với chiều cao 1,56 / 1,86 / 2,54 / 3,18 / 3,84 cho
  `s = 0..4`: mỗi bậc gai cộng ~0,65 vào trung bình toàn cục,
  ~0,90 vào trung bình điểm trong, và đẩy cả **trung vị** của `R`
  lên (tại `s = 3`, 69,6% điểm có `R > 2`, trung vị `R = 3,75` so
  với 1,51 khi không gai) — đúng cơ chế tịnh tiến Lemma 2.2, vì
  phép tịnh tiến `(a-27, b+11)` khả dụng tại hầu hết mọi điểm.
  Sau đỉnh, `M(T)` giảm chậm nhưng tại `T = 320` vẫn còn 2,65
  (`s = 3`): một gai duy nhất để lại dấu vết ở mọi chiều cao lớn
  hơn, chỉ pha loãng theo tỉ lệ điểm mang được tịnh tiến.
- **`Q` biến mất ở giới hạn nhưng áp đảo ở `T` hữu hạn**: cùng
  `alpha = sqrt2-1`, `T = 160`, `M` bằng 275,2 tại `Q = 1,01`
  (và trung bình rỗng = 0 theo quy ước bài báo khi `T <= 100`, vì
  điều kiện `x_i > e` đòi `t > 1/log Q`), 4,01 tại `Q = 1,1`, 1,41
  tại `Q = 2`, 0,86 tại `Q = 10`, 0,65 tại `Q = 100`. Phía `Q` lớn
  tiến về 1 từ dưới, phía `Q` nhỏ từ trên; tại `T = 320` khoảng
  trải vẫn là 0,69–57,2.
- **Lemma 2.2 đúng tuyệt đối nhưng không bao giờ chặt**: 0 vi phạm
  trên 7.473 điểm trong (`T = 160`, `beta = 0,8`), nhưng khoảng
  trống kế tiếp luôn nhỏ hơn hẳn độ dịch tịnh tiến: tỉ lệ
  `h/|d*alpha-u|` tối đa 0,586 và trung bình 0,243 tại `d = 29`
  (hội tụ tốt nhất), 0,10 tại `d = 5`. Điểm tịnh tiến gần như không
  bao giờ là điểm kế tiếp thật.
- **Lemma 3.1 lỏng đúng ~4 lần một cách ổn định**: tại chiều cao
  tách `T = alpha*d/4` với `d` mẫu số hội tụ của `sqrt2-1`, khoảng
  trống tối thiểu bằng 3,98–4,12 lần cận `alpha/(8T)`, và
  `min gap * T ~ 0,21` không đổi theo thang — cận đúng cấp độ lớn,
  hằng số thừa gần như không đổi.
- **Khoảng trống có rất ít dạng**: tại `T = 320` (`sqrt2-1`) toàn bộ
  124.155 khoảng trống kế tiếp chỉ thuộc 15 dạng `m*alpha-n`, dạng
  trội nhất `(169, 70)` chiếm 48%; số dạng tăng như `log T`
  (9 → 10 → 12 → 13 → 15 khi `T` gấp đôi). Trong từng khoảng đơn vị
  `[j, j+1)` tối đa 3 dạng (định lý ba khoảng cách), đạt 3 ngay từ
  `j` nhỏ ở mọi `alpha` kiểm được kể cả họ gai và `pi-3`.
- **Điểm trong thấp hơn điểm biên**: tại `T = 320`, `beta = 0,8`,
  trung bình điểm trong 1,281 so với biên 1,380 (điểm biên thiên về
  `t` nhỏ hơn, nơi `R` lớn hơn); `beta = 0,95` làm tập trong rỗng
  hoàn toàn ở thang này — chế độ `beta -> 1` của chứng minh nằm
  ngoài mọi `T` khả thi.
- **`alpha` hữu tỉ sụp về 0 nhưng cũng chậm**: `alpha = 2/5` cho
  khoảng trống tối thiểu đúng `1/5`, điểm trùng áp đảo (127.840
  trùng so với 1.599 điểm phân biệt tại `T = 320`), và `M` giảm
  1,50 → 0,49; `alpha = 41/100` chưa có điểm trùng nào tới `T = 20`
  (cần `a = 100`) và `M` vẫn trên 1 tại `T = 320`. Tính vô tỉ là
  thiết yếu nhưng không phân biệt được ở chiều cao nhỏ.
- **Cặp nguyên tố tiến về 1 từ cả hai phía, không đơn điệu**:
  `B_k` tại chiều cao `T = 100` (`n <= q^100`) bằng 1,115 cho
  `(2,3)` (giảm rồi tăng trở lại), 0,995 cho `(2,5)` (xuyên xuống
  dưới 1), 0,899 cho `(3,5)`, 0,868 cho `(3,7)`, 1,045 cho `(2,11)`
  (tăng xuyên qua 1). Điểm bị loại cuối cùng rất nhỏ (`n <= 9` ở
  mọi cặp kiểm được) — Lemma 2.1 "hầu hết được giữ" đúng ngay từ
  đầu, toàn bộ độ lệch nằm ở giá trị `R` chứ không ở việc cắt lọc.
- **Đếm và kẹp (2.2)**: `#S_T / (T^2/(2*alpha))` giảm 1,073 → 1,004
  khi `T` đi 20 → 320; hiệu `N(t) - (-log h - c)` nằm trong
  `[-0,060, -0,001]`, hẹp hơn nhiều so với kẹp `[-log Q, 0] =
  [-0,693, 0]` của bài báo vì khoảng trống điển hình nhỏ.
- **`pi-3` mang dấu gai 292**: tiền tố liên phân số của `pi-3` cho
  `M(320) = 2,10`, cao hơn hẳn mọi `alpha` `mu = 2` (1,24–1,35),
  dù `mu(pi)` chưa biết — một thương riêng lớn duy nhất đã đủ nâng
  trung bình ở mọi thang khả thi, đúng phía `limsup` của định lý.

## Chạy

```bash
python3 -m unittest discover -s tests   # 28 test, ~3 giây
python3 benchmarks/bench_gapmean.py     # 15 bảng, ~23 giây
```

Thư viện chuẩn thuần, Python >= 3.10, không phụ thuộc ngoài.

## English summary

Exact simulation of Huang (arXiv:2612.29229) on mean gap exponents
in two-generator semigroups: for irrational `0 < alpha < 1`, the
mean `A_k` of retained scores `R_i = log(x_i/(x_{i+1}-x_i))/log log
x_i` over `x_i = Q^(a*alpha+b)` has `liminf 1` and `limsup
mu(alpha)-1`; for prime pairs the mean tends to 1. Ordering and
gaps are exact (integer sign tests for quadratic alpha, certified
continued-fraction intervals, exact integers `p^a q^b` for prime
pairs); scores are float64 from exact gap forms, cross-checked
against 50-digit Decimal. Findings: for `mu = 2` alphas `M(T)`
decreases to 1 like `1 + c/log T` with `c ~ 1.4-2.0`, still
1.24-1.35 at `T = 320`; a single planted continued-fraction spike
`[0;2,2,5,27^s,...]` lifts the whole mean (peak 1.56 to 3.84 for
`s = 0..4` near `T ~ 55-61`, median score included) via the
translation mechanism of Lemma 2.2, which itself is never tight
(max gap/displacement 0.586); Lemma 3.1's separation bound is
loose by a stable factor ~4; all 124,155 successor gaps at
`T = 320` take only 15 forms `m*alpha-n`; `Q` is invisible in the
limit but spreads finite-`T` means from 0.65 to 275; rational
alpha collapses to 0 with min gap exactly `1/v`; prime-pair means
approach 1 from both sides non-monotonically (0.868-1.115 at height
100); the `pi-3` continued-fraction prefix (partial quotient 292)
keeps `M(320) = 2.10`, far above every `mu = 2` alpha.
