# oddtree-lab

Cây khung **subcubic** với tập đỉnh bậc lẻ cho trước — phòng thí
nghiệm số nguyên **exact**, thư viện chuẩn Python thuần.

> English summary: exact-arithmetic laboratory on subcubic spanning
> trees with a prescribed set of odd-degree vertices (Wang--Wu,
> arXiv:2612.41223, abstract only). For minimum degree at least
> (n+1)/2 and every nonempty even S, the abstract claims a spanning
> tree where S vertices have degree 1 or 3 and all others degree
> exactly 2, with the degree threshold sharp for every even
> 0 < |S| < n. Degree bookkeeping forces exactly (|S|-2)/2 branch
> vertices and (|S|+2)/2 leaves, all inside S. Full censuses confirm
> the claim with room to spare: n=7 (15,796 labelled graphs with
> delta>=4) minimum count over S is 8, attained exactly by complements
> containing a C4 component; n=8 (152,219 graphs, delta>=5) minimum is
> 60. Sharpness is a parity obstruction in the balanced complete
> bipartite graph K_{floor(n/2),ceil(n/2)} (delta one below threshold):
> we derive its exact valid-tree count
> C(s_A,t_A) C(s_B,t_B) (a-1)! (b-1)! / 2^t with t_A forced by
> 2 t_A = n-1-2a+s_A, so bad S exist for every even 0<s<n, while s=n
> escapes exactly when n = 2 mod 4. At n=7 the weaker Ore condition
> deg(u)+deg(v)>=8 for nonadjacent pairs also holds in census
> (16,916 graphs, min count 8). Counts for complement-cycle families
> up to n=10 come from inclusion-exclusion with a Moon/Cayley-type
> forest formula; a local-search heuristic finds trees up to n=40,
> with s=2 (prescribed Hamiltonian path endpoints) clearly hardest.

## Nguồn cảm hứng và phạm vi

Bài báo: *Subcubic spanning trees with a prescribed set of odd-degree
vertices* (Tao Wang, Baoyindureng Wu, arXiv:2612.41223, nộp
24/12/2026). Lab này **chỉ đọc abstract**, không đọc toàn văn.
Abstract khẳng định: đồ thị `n` đỉnh bậc tối thiểu ít nhất `(n+1)/2`
thì với mọi tập `S` không rỗng, `|S|` chẵn, tồn tại cây khung mà đỉnh
trong `S` có bậc 1 hoặc 3, đỉnh còn lại bậc đúng 2 (`Delta <= 3`);
ngưỡng bậc tối thiểu là sharp với mọi `|S|` chẵn, `0 < |S| < n`; kèm
thuật toán `O(n^4)` dưới giả thiết tổng bậc yếu hơn.

Lab **không** tái lập chứng minh hay thuật toán `O(n^4)` của tác giả
(giả thiết tổng bậc yếu hơn cần toàn văn). Lab tính exact: census đầy
đủ đồ thị có nhãn `n <= 6`, census theo kiểu đẳng cấu của đồ thị bù
`n = 7, 8`, công thức đếm đóng cho `K_{a,b}`, inclusion–exclusion kiểu
Moon cho họ bù chu trình tới `n = 10`, điều kiện Ore yếu hơn tại
`n = 7`, trường hợp `S` rỗng (chu trình Hamilton) và heuristic tìm
kiếm cục bộ. Mọi số đều nguyên/`Fraction`, kiểm chứng bằng 17 test +
benchmark 10 bảng (~60 giây).

## Phát hiện chính (exact)

1. **Sổ sách bậc ép cấu trúc.** Với `s = |S|`, tổng bậc cho đúng
   `(s-2)/2` đỉnh bậc 3 và `(s+2)/2` lá, tất cả nằm trong `S`; đỉnh
   ngoài `S` bậc đúng 2. Nén các đỉnh bậc 2 lại được cây nhị phân đầy
   đủ trên `S`. Trường hợp `s = 2` là đường Hamilton với hai đầu mút
   cho trước. Số cây hợp lệ trong `K_n` cho một `S` cố định là
   `C(s,(s-2)/2) (n-2)! / 2^{(s-2)/2}` (Prüfer), khớp liệt kê tới
   `n = 8` (tổng 201.600 cây hợp lệ).

2. **Census tại ngưỡng: đúng và còn dư.** `n = 7`, `delta >= 4`:
   15.796 đồ thị có nhãn, 0 đồ thị có `S` xấu; số cây tối thiểu trên
   mọi `S` là **8** (theo `s`: 8/18/27 cho `s = 2/4/6`), đạt đúng bởi
   các kiểu bù chứa một thành phần `C4` (bù `C3+C4`, `C4+3P1`,
   `C4+P1+P2`, `C4+P3`). `n = 8`, `delta >= 5`: 152.219 đồ thị, 0 xấu,
   tối thiểu **60** (theo `s`: 60/120/208/352); cực trị `s = 2` là bù
   `C3+C5`, `C5+P3`, `C6+2P1`, `C6+P2`, còn `s >= 4` là bù `C4+C4`.
   Census `n <= 6` đầy đủ: tại ngưỡng tối thiểu 2 (`n = 5`) và 8
   (`n = 6`); dưới ngưỡng một bậc, tỉ lệ đồ thị có `S` xấu là
   227/227 (`n = 5`) và 240/1.782 (`n = 6`).

3. **Sharpness là cản trở parity trong `K_{⌊n/2⌋,⌈n/2⌉}`.**
   `delta = ⌊n/2⌋`, đúng một dưới ngưỡng `⌈(n+1)/2⌉`. Trong đồ thị
   hai phía, tổng bậc phía `A` bằng `n-1` nên `|S ∩ A|` phải cùng
   parity với `n-1`; chọn `S` sai parity là không có cây nào, ở **mọi**
   giới hạn bậc. Đếm exact (kiểu Pitman cho dãy bậc hai phía):
   số cây là `C(s_A,t_A) C(s_B,t_B) (a-1)! (b-1)! / 2^t` với
   `2 t_A = n-1-2a+s_A` bị ép duy nhất; `t_A` không nguyên/ngoài khoảng
   cho 0. Hệ quả: `S` xấu tồn tại cho mọi `s` chẵn `0 < s < n`
   (kiểm tới `n = 12`), khớp khẳng định sharp của abstract — và
   `s = n` thoát cản trở đúng khi `n ≡ 2 (mod 4)` (`K_{3,3}` có 9 cây,
   `K_{5,5}` có 3.600 cây; `K_{4,4}`, `K_{6,6}` có 0), đúng chỗ
   abstract loại `s = n` khỏi khẳng định sharp.

4. **Họ dưới ngưỡng khác chỉ hỏng ở `s` nhỏ.** Đồ thị split (clique
   nối đầy đủ với tập độc lập) và hai clique chung một đỉnh, cùng
   `delta` dưới ngưỡng một, chỉ có `S` xấu khi `s` nhỏ (`s = 6, 8`
   luôn có cây, tối thiểu 36–792 cây tuỳ họ). Thêm một cạnh vào
   `K_{3,4}` vẫn còn 3 `S` xấu ở `s = 2`; thêm matching vào `K_{4,4}`
   vẫn còn `S` xấu ở `s = 2, 4`. Tính hai phía cân bằng là họ chịu
   lực cho sharpness ở mọi `s`.

5. **Điều kiện tổng bậc yếu hơn vẫn đúng tại `n = 7`.** Điều kiện Ore
   `deg(u)+deg(v) >= 8` cho mọi cặp không kề (yếu hơn `delta >= 4`,
   chứa cả điều kiện hai bậc nhỏ nhất cộng lại `>= 8`) đúng trong
   census exact: 16.916 đồ thị có nhãn (bù có thành phần đường/chu
   trình/`K_{1,3}`), 0 xấu, tối thiểu vẫn 8. Đây là điều kiện lab tự
   đoán theo hướng "tổng bậc yếu hơn" của abstract, không phải giả
   thiết gốc; khe Ore tổng 7 chưa kết luận (`K_{3,4}` cộng một cạnh
   có tổng Ore tối thiểu 6 và vẫn xấu ở `s = 2`).

6. **Họ bù chu trình và cực trị.** Bù là một chu trình `C_n` cho số
   cây tối thiểu theo `s` tăng nhanh (`n = 10`: 4.174 ở `s = 2` tới
   46.070 ở `s = 10`), nhưng bù rời nhau thành chu trình nhỏ luôn ít
   cây hơn (`C3+C4`: 8 so `C7`: 10 ở `s = 2`; `C4+C4` thắng `C8` ở
   `s >= 4`; `C3+C6`/`C4+C5`: 480 so `C9`: 500). Công thức đếm cây
   chứa một rừng cho trước với tập bậc cho phép (kiểu Moon:
   `(k-2)! prod D_i / prod e_v!` trích hệ số theo thành phần) +
   inclusion–exclusion trên cạnh bù cho các số này exact và khớp
   liệt kê Prüfer tại `n <= 8`.

7. **`S` rỗng/lẻ và heuristic.** `S` lẻ không thể là tập bậc lẻ của
   bất kỳ đồ thị nào. `S` rỗng ép mọi bậc bằng 2, tức chu trình
   Hamilton: tại `n = 7`, `delta >= 4`, số chu trình Hamilton tối
   thiểu là **23** (bù `C7`), tối đa 360 (`K_7`). Heuristic hoán đổi
   cạnh trên cây khung (tự dựng, không phải thuật toán của tác giả)
   tìm được cây cho mọi ca thử tới `n = 30` và 37/40 ca tại `n = 40`;
   `s = 2` khó nhất rõ rệt (trung vị số hoán đổi tại `n = 30` là
   3.258 so 765 ở `s = 30`) — đầu mút đường Hamilton cho trước là
   phần cứng của bài toán ở quy mô này.

## Chạy thử

```bash
python3 -m unittest discover -s tests -v   # 17 test, ~20 giây
python3 benchmarks/bench.py                # 10 bảng, ~60 giây
```

## Cấu trúc

- `oddtreelab/core.py` — Prüfer/census/công thức `K_{a,b}`/Moon
  inclusion–exclusion/heuristic.
- `tests/test_oddtreelab.py` — kiểm chứng mọi số chính trong README.
- `benchmarks/bench.py` — 10 bảng số liệu exact.

## Giới hạn và hướng tiếp

Chưa đọc toàn văn: chứng minh, giả thiết tổng bậc yếu hơn và thuật
toán `O(n^4)` của tác giả chưa đối chiếu. Census exact dừng ở
`n = 8` (bù bậc tối đa 2); `n = 9, 10` bù bậc tối đa 3 cần phân loại
kiểu phức tạp hơn hoặc DP đếm cây ràng buộc bậc. Câu hỏi mở của lab:
cực trị tối thiểu theo `s` cho `n >= 9` có luôn là bù rời chu trình
nhỏ không, khe Ore tổng `n` (thay `n+1`) có phản ví dụ không, và
heuristic có bản xác định đa thức đơn giản nào đạt mọi `s` không.
