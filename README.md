# toeplitz-lab

Lab exact (Fraction, thư viện chuẩn thuần) về **vector riêng trội của ma
trận covariance Toeplitz**: xấp xỉ circulant gợi ý vector riêng là hàm mũ
phức cắt cụt (cửa sổ chữ nhật), nhưng vector riêng cực trị thật mang bao
hình sin `sin(mπk/(N+1))` của minimum-bias multitaper, và trị riêng lớn
thứ j hụt khỏi đỉnh phổ một lượng `κ_j π²/(N+1)²` với `κ` là các số
`a_p m²` xếp tăng dần. Lab kiểm chứng các cơ chế này bằng số học exact ở
những chỗ làm được, float ghi rõ ở những chỗ còn lại (Jacobi eigensolver,
bao hình sin, góc).

> **English summary.** Exact-arithmetic toy inspired only by the abstract
> of arXiv:2612.41330 (dominant eigenvectors of Toeplitz covariance
> matrices). The rectangular (circulant) envelope has spectral second
> moment exactly 2/N, while the sine envelope has ~π²/(N+1)² — 13.4x
> smaller at N=64 — and the rational parabolic envelope sits in between
> with limit 10/(N+1)² vs π²/(N+1)², only 1.3% worse than optimal. For
> the tridiagonal covariance (r1=1/2) the top-eigenvalue deficit times
> (N+1)² converges to π²/2 and mode m loses m² times more, matching the
> κ = a·m² ordering; curvatures (1,4,9) produce exact eigenvalue
> clusters at κ=4,9,16,36 where only the eigenspace is identified. The
> circulant approximation overstates λmax (exactly 2 vs Toeplitz
> 1+cos(π/(N+1))) although the two matrices differ only in two corner
> entries (Frobenius² = 1/2). Finite-N honesty: on AR(1) covariance the
> sine envelope beats the rectangular one only once N exceeds roughly
> five correlation lengths (crossover N=4, 20, 46, 98, 517 for
> ρ=1/2, 4/5, 9/10, 19/20, 99/100); at ρ=99/100, N=64 rectangular still
> wins 52.23 vs 45.03. For a real narrowband peak the top two
> eigenvalues cluster (14.21, 14.03, then 7.08) and the sine-envelope
> phase is nearly free (Rayleigh quotient range 0.012 over 8 phases).
> Under deterministic covariance perturbation ε=0.2 the sample
> eigenvector overfits (true RQ 2.9470) while the fixed sine filter
> keeps 2.9509. Standard library only.

## Nguồn cảm hứng và giới hạn

Chỉ đọc abstract của arXiv:2612.41330, "On Dominant Eigenvectors of
Toeplitz Covariance Matrices" (Cristian R. Rojas; nộp 24/12/2026):
vector riêng trội của covariance N mẫu liên tiếp của quá trình dừng định
nghĩa cơ sở Karhunen–Loève, eigenfilter công suất cực đại và không gian
con tín hiệu trội; xấp xỉ circulant gợi ý hàm mũ phức cắt cụt nhưng sai
với vector riêng cực trị. Với phổ liên tục đạt cực đại tại hữu hạn tần số
ω₁..ω_P và giảm bậc hai gần mỗi đỉnh (đạo hàm cấp hai khác nhau a_p),
trị riêng lớn thứ j hụt khỏi cực đại `κ_j π²/(N+1)² + o(N⁻²)` với κ là
các số a_p m² xếp tăng dần; vector riêng tiến tới sinusoid e^{ikω_p} với
bao hình sin(mπk/(N+1)), và khi trị riêng cụm lại thì không gian riêng
hội tụ. Quá trình narrowband thực đỉnh ω₀∈(0,π): hai vector riêng trội
là cos và sin tại ω₀ cùng bao hình nửa-sin, pha nào cũng tối ưu tiệm
cận — cho eigenfilter dạng đóng gần tối ưu, ít nhạy lỗi ước lượng
covariance hơn vector riêng mẫu. Chứng minh không cần spectral gap (vốn
thất bại ở đây): tách vector trọng số thành một thành phần baseband mỗi
đỉnh bằng bank notch filter, rút về phương trình dây rung −f″=μf,
f(0)=f(1)=0.

Lab này **không** tái lập chứng minh/notch filter/số đo gốc. Nó tự hình
thức hoá phần kiểm chứng được: năng lượng Dirichlet (mô-men phổ cấp hai)
của bao hình chữ nhật/parabol/sin exact, covariance ba đường chéo
(r₁=1/2, vector riêng sin exact), covariance AR(1) ρ hữu tỉ, thứ tự
κ=a_p m² và cụm trị riêng, circulant vs Toeplitz ở góc ma trận, đỉnh
narrowband thực cos/sin, điểm giao hữu hạn N giữa bao hình sin và chữ
nhật, và độ nhạy với nhiễu covariance. Quy ước độ cong của lab:
S(ω) ≈ Smax − c(ω−ω₀)² nên hụt dự đoán là c·m²π²/(N+1)².

## Phát hiện chính (benchmark 12 bảng, ~4 giây; 25 test)

1. **Mô-men phổ cấp hai của bao hình**: chữ nhật đúng 2/N (exact), sin
   2−2cos(π/(N+1)) ~ π²/(N+1)² — nhỏ hơn 13,38 lần ở N=64; parabol hữu
   tỉ (k+1)(N−k) có năng lượng exact 5/13, 5/41, 1/29, 1/109… với giới
   hạn 10/(N+1)², chỉ kém sin tối ưu 1,3% (10 vs π²). Đây là lý do hụt
   công suất của cửa sổ chữ nhật là O(1/N) còn bao hình sin là O(1/N²).
2. **Ba đường chéo a=1/2**: λ₁=1+cos(π/(N+1)), hụt×(N+1)² → π²/2
   (4,885 ở N=8 → 4,935 ở N=128); gap λ₁−λ₂ cũng O(1/N²) với hằng số
   3π²/2; mode m hụt gấp m² (m=3 gấp 9 lần m=1). Parabol đạt RQ kém λ₁
   chưa tới 1e-4 ở N=32, trong khi chữ nhật exact (2N−1)/2N hụt O(1/N).
3. **Circulant phóng đại λmax**: ma trận circulant ba đường chéo có
   λmax=2 exact (vector ones), Toeplitz chỉ 1+cos(π/(N+1)); hai ma trận
   chỉ khác hai phần tử góc, ||hiệu||_F²=1/2 exact mọi N — xấp xỉ
   circulant xoá đúng hiệu ứng biên quyết định bao hình.
4. **Thứ tự κ và cụm**: độ cong (1,4,9) cho cụm exact tại κ=4
   {(0,2),(1,1)}, 9 {(0,3),(2,1)}, 16, 36 — ở đó từng vector riêng
   không xác định, chỉ không gian riêng; độ cong generic (1,2) không
   cụm nào. Đỉnh cong gấp 4 lần vẫn đóng góp mode thứ hai ngang mode
   đầu của đỉnh phẳng.
5. **AR(1) hữu hạn N — tiệm cận đến muộn**: hụt λ₁×(N+1)² tiến tới
   cπ² từ dưới (ρ=1/2, c=6 exact: 45,1 → 51,8 → 55,5 so với 59,2);
   ρ=9/10 (c=1710) ở N=64 mới đạt 9320/16877. Bao hình sin chỉ thắng
   chữ nhật khi N ≳ 5 lần độ dài tương quan 1/(1−ρ): điểm giao
   N=4, 20, 46, 98, 517 cho ρ=1/2, 4/5, 9/10, 19/20, 99/100. Ở
   ρ=99/100, N=64 chữ nhật thắng đậm 52,23 vs 45,03 (λ₁=52,33) —
   dùng bao hình sin "tối ưu tiệm cận" ở N nhỏ hơn độ dài tương quan
   là thua thật.
6. **Đỉnh narrowband thực**: r_k=ρ^k cos(kω₀), ρ=0,95, ω₀=1, N=64:
   λ=(14,21; 14,03; 7,08) — cặp trội cụm lại, tách xa phần còn lại;
   RQ của bao hình sin theo pha chỉ dao động 13,358–13,370 qua 8 pha
   (pha gần như tự do như abstract nói), nhưng chữ nhật vẫn cao hơn
   (13,76) ở N hữu hạn này vì độ dài tương quan 20 chưa đủ nhỏ so N.
7. **Nhiễu ước lượng covariance**: nhiễu xác định ε=0,2 trên AR(1)
   ρ=1/2, N=32 xoay vector riêng mẫu 0,051 rad và RQ thật của nó tụt
   2,9470, dưới bộ lọc sin cố định 2,9509 (λ₁=2,9524) — dạng đóng
   thắng vector riêng mẫu khi nhiễu đủ lớn, đúng hướng abstract khẳng
   định; ε nhỏ (0,01–0,05) vector mẫu vẫn nhỉnh hơn.
8. **Kiểm chứng exact phụ**: RQ ones AR(1) dạng đóng khớp liệt kê;
   trace=N, ||R||_F²=Σλ²; Gershgorin hụt cả hai phía so Smax vì hàng
   biên ngắn hơn — cùng hiệu ứng biên.

## Chạy

```bash
python3 -m unittest discover -s tests   # 25 test
python3 benchmarks/bench.py             # 12 bảng
```

Thư viện chuẩn thuần, không phụ thuộc ngoài. Phần float (Jacobi, bao
hình sin, góc, nhiễu) được ghi rõ trong docstring và tiêu đề bảng;
mọi bảng exact dùng Fraction.

## Hướng tiếp (v0.2)

Đọc toàn văn đối chiếu quy ước a_p/notch filter; hai đỉnh narrowband
thật với độ cong tỉ lệ 1:4 kiểm chứng cụm κ=4 bằng Jacobi; bao hình
sin tối ưu hoá pha + tần số lệch lưới; covariance mẫu Wishart thật
(seed cố định) thay nhiễu xác định; eigenfilter năng lượng ràng buộc
(probing signal) và độ nhạy theo gap cụm; phổ đỉnh phẳng bậc bốn
(hụt O(N⁻⁴)?) phá giả thiết bậc hai.
