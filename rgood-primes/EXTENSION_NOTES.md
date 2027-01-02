# r-good primes 拡張計算メモ（2027-01-02）

対象: arXiv:2612.35186, Definition 2.3 / Conjecture 2.5 周辺。
作業ディレクトリ: `rgood-primes/`。

## 1. 定義の再確認

原論文 HTML 版（arXiv:2612.35186v1）の Definition 2.3：

- `m` は 6 と互いに素な整数（素数なら `m >= 5`）。
- `m` が **r-good** とは、任意の `v (mod m)` に対して、非負整数 `n_v` が存在して
  `m n_v ≡ -r (mod 24)` かつ
  `p_r((m n_v + r)/24) ≡ v (mod m)`。
- ここで `sum_{n>=0} p_r(n) q^n = prod_{n>=1} (1-q^n)^(-r)`。

`N = (m n_v + r)/24` と置くと、`n_v >= 0` は
`N >= ceil(r/24)` かつ `24 N ≡ r (mod m)` と同値である
（`m n_v = 24N - r`、`24N >= r` なので `n_v >= 0`）。
以前のコード（`nahatav/nontheorems` の r-good 調査で使われた実装）の sampling 条件
（`c0 = r*24^{-1} mod m`, `N >= ceil(r/24)`, `N ≡ c0 (mod m)`）と一致する。

## 2. 既存実装の確認と Windows での注意

以前のコード（`nahatav/nontheorems` の r-good 調査で使われた実装）は
`p_r = E^{-1}...E^{-1}`（`E(q)=prod(1-q^n)`、Euler の五角数定理）を
バッチ素数積 `M` で計算し、各 `m | M` について `p_r(N) mod m` を調べる。

- 既存コードは `r` ごとに `r` 回の割り算を独立に行うため、`r=2,3,4,5` で
  合計 `2+3+4+5=14` パス必要。
- バッチ条件が `1L << 31`。Linux の LP64 では `long` が 64-bit なので動くが、
  Windows MinGW では `long` が 32-bit のため `1L << 31` が負/未定義挙動になり、
  `M * ms[i] < (1L << 31)` が常に偽となってバッチ内ループが無限化する
  （スモークテスト時に確認）。新コードは固定幅 `uint64_t` を使用する。
- 常にグローバル `NMAX` まで全素数を計算するため、小さい素数や早く全剰余を
  踏破したバッチでも無駄が多い。

## 3. 新実装: `extend_rgood.cpp`

主な改善：

1. **r を共有**: `p_0=1` から `p_t = p_{t-1}/E` を順に計算し、
   `p_1,...,p_R`（`R=max(requested r)`）を 1 バッチで得る。
   `r=2,3,4,5` 同時要求なら 14 パス → **5 パス**（約 2.8 倍）。
2. **バッチ剰余積の拡大**: 五角数オフセット数を `Koff` として
   `|acc| <= (Koff+1) M`。`M <= INT64_MAX/(Koff+16)` を自動計算。
   `--mod-bits 32`: `M <= min(2^32-1, bound)`、`--mod-bits 64`: 上記 bound。
   既存の 31-bit 制限より大きなバッチ（例: 素数 1000 付近で 32-bit は 3 個、
   64-bit は 4〜5 個）が可能。
3. **チャンク分割・in-place 拡張・適応停止**:
   `p[1..R]` を長さ 1 から成長率 `--growth`（既定 1.25）で伸ばし、
   各 `(r,m)` の既出剰余を逐次追跡。バッチ内の全 `(r,m)` が全剰余を
   踏破した時点でそのバッチを停止する。グローバル `NMAX` は上限としてのみ使用。
   - 完了した `(r,m)` の `samples` は `completion_N` までの sample 数。
   - 未完了の `(r,m)` の `samples` はバッチが到達した `N` までの sample 数。
   - チャンク成長の平均オーバーシュートは約 1.18 倍（growth=1.25）。
4. **内側ループの最適化**:
   オフセットを昇順配列 `uint32_t` に格納（符号は `++--` の周期性）、
   4 個展開。係数配列は `uint32_t` または `uint64_t`。
   `std::vector` の容量倍増によるメモリ 2 倍化を避けるため、
   チャンク拡張時は必要長さちょうどの再確保＋コピーを行う
   （コピー総量は `O(N)` で `O(N^{3/2})` 計算に対して無視できる）。
5. **バッチ並列化**: `--threads T`。2 コア環境なら重いプロセスが無いときに
   `--threads 2` が有効。既定は安全側で 1。

出力は TSV（stdout）:

```
r  m  samples  missing  first_missing  completion_N
```

- `missing == 0`（かつ `first_missing == -1`）は全剰余を踏破した **r-good の証明**。
- `completion_N` は最後の未出剰余が初めて現れた `N`（未完了なら `-1`）。
- 有限範囲で `missing > 0` でも「r-good でない」証明にはならない
  （上限 `--max-n` を増やして再実行する）。既知の非 good ペアは剰余が
  構造的に出ないため、どの `NMAX` でも `missing > 0` のまま。

## 4. 使い方

コンパイル（Windows MinGW / g++）:

```powershell
cd rgood-primes
g++ -O3 -std=c++17 -pthread extend_rgood.cpp -o extend_rgood.exe
# 任意: -march=native も可
```

実行例:

```powershell
# 素数 61..1000 を r=2,3,4,5 で検証（上限 2e7、64-bit バッチ、2 スレッド）
.\extend_rgood.exe --r 2,3,4,5 --max-prime 1000 --max-n 20000000 `
    --mod-bits 64 --threads 2 > rgood_1000.tsv 2> rgood_1000.log

# 明示素数、単一 r、上限 2e6（既定値）
.\extend_rgood.exe --r 2 --primes 61,67,397 --max-n 2000000
```

`--max-prime P` は `5 <= p <= P` の全素数を篩で生成する
（`2,3` は 6 と互いに素でないので除外）。
`--primes` で明示指定も可（素数チェックあり）。
その他: `--growth G` (1<G<=2), `--no-progress`。
進捗は stderr にバッチ単位で出る。

独立検証スクリプト:

```powershell
python verify_rgood.py selftest --max-n 1000 --mod-bits 32
python verify_rgood.py selftest --max-n 1000 --mod-bits 64
python verify_rgood.py check rgood_1000.tsv
```

- `selftest`: 素数 5..59, r=2..5 を `extend_rgood` で計算し、独立な Python の
  Euler 五角数漸化式（`M=prod primes`, 69-bit）で全列を照合。
- `check`: 結果 TSV の構造検査（重複、`missing` と `first_missing` の整合、
  `completion_N` の合同条件 `24N≡r (mod m)` と `N>=ceil(r/24)`、
  `samples >= m-missing` など）と非 good 行の一覧。

## 4.5 見積もりに関する注意（2027-01-02 追記）

以下の時間・メモリ見積もり表は、**既知の非 good ペア（(2,5), (3,11), ...）を含むバッチが早期停止せず `--max-n` まで走る**ことを織り込んでいません。実際に `rgood_600.tsv` の最初のバッチ（既知の非 good ペアを含む）は `N=8,000,000` まで計算され、全体で約2736秒かかりました。したがって、下表の時間見積もりは過小です。また `P=2000, --max-n 1e8, 64-bit, 2 threads` の最悪メモリは下表の値を上回ります（`max_r * (N+1) * 8 * threads` で再計算してください）。実測の実行コマンドと時間は `RUN_LOG.md` を参照。

## 5. スモークテスト結果（長い計算は未実行）

別の CPU-heavy プロセスが動いている状態で、数秒以内のテストのみ実施。

- `selftest --max-n 1000`（32-bit / 64-bit とも）:
  `SELFTEST OK: 60 rows match independent Python at N=1000
  (mod product M=320460058359035439845, bits=69)`。
- `--r 2,3,4,5 --primes 5..59 --max-n 5000`:
  0.107 秒、60 行。既知の非 good ペアはすべて `missing > 0`:
  - `(2,5)`: missing=4, first_missing=1
  - `(3,11)`: missing=10, first_missing=1
  - `(3,17)`: missing=16, first_missing=1
  - `(4,7)`: missing=6, first_missing=1
  - `(5,11)`: missing=10, first_missing=1
  - `(5,23)`: missing=22, first_missing=1
- `--r 2,3,4,5 --max-prime 59 --max-n 2000 --threads 2`: 0.038 秒、
  `verify_rgood.py check` は `CHECK OK: 60 rows, 21 complete, 39 incomplete`。
- スループット実測（1 バッチ `primes=997,1009,1013`, `r=2..5`, `N=200000`）:
  32-bit 0.59 秒、64-bit 0.64 秒。
  この仕事量は 5 レベル × `1.088 N^{3/2}` ≈ `4.87e8` 項加算なので、
  約 **8e8 項加算/秒/コア**（背景 CPU 負荷あり、`-O3`, `-march=native` なし）。
  負荷やキャッシュで ±30% 程度変動する。

## 6. NMAX の目安と時間・メモリ見積り

### 必要な NMAX

- sampling 数は約 `N/m`。全 `m` 剰余を出すには最低 `m` sample 必要なので
  必要条件 `N >= m^2`。
- 値がほぼ一様ランダムなら全剰余踏破は coupon collector で
  `N ~ m^2 (ln m + gamma + Gumbel)` 程度。
  1 バッチには複数素数 × 4 つの r があるため最大値を取る。
- 経験的推奨: `--max-n` を
  **`m_max^2 ln(m_max)` の 2.5〜3.5 倍**。
  - `m_max = 397`: 2,000,000（既存計算と同程度。このコードなら通常もっと早く完了）
  - `m_max = 1000`: 20,000,000
  - `m_max = 2000`: 100,000,000
- 実際は adaptive stop のため、上の上限に達する前にバッチごとに停止する。
  上限に達して `missing > 0` の行があれば、そのバッチだけ上限を増やして再実行。

### 計算量モデル

1 バッチ（`r=2..5` 同時、5 レベル）で停止 `N_stop` まで進むときの項加算数:

```
work ≈ 1.18 * 5 * 1.088 * N_stop^(3/2) ≈ 6.4 * N_stop^(3/2)
```

（1.18 は chunk growth 1.25 の平均オーバーシュート）。
`N_stop ≈ 1.5 * m_batchmax^2 ln(m_batchmax)` と置いた見積り
（speed `R = 8e8 term-adds/s/core`）:

| 上限素数 P | 素数数 | バッチ数 32-bit / 64-bit | 推奨 --max-n | 停止 N 見積り最大 | 時間 1 コア 32-bit / 64-bit | 時間 2 コア目安 | メモリ/スレッド 32-bit / 64-bit |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 397 | 76 | 20 / 11 | 2,000,000 | ~1.4e6 | ~1.4 分 / ~0.8 分 | ~1 分以下 | ~35 MB / ~71 MB |
| 1000 | 166 | 50 / 30 | 20,000,000 | ~1.03e7 | ~56 分 / ~34 分 | ~20–35 分 | ~257 MB / ~515 MB |
| 2000 | 301 | 102 / 65 | 100,000,000 | ~4.56e7 | ~18.6 時間 / ~11.4 時間 | ~6–10 時間 | ~1.14 GB / ~2.28 GB |

注:
- メモリは `max_r * (N_processed+1) * (4 or 8)` バイト。
  追加の `vector` 倍増は避けてあるが、2 スレッドなら×2。
  `P=2000` を 64-bit・2 スレッド・`--max-n 1e8` で回すと最悪 4.5 GB 超になり得るので、
  8 GB 環境では `--mod-bits 32 --threads 1` か、上限を小さめにして段階実行が安全。
- `r=2..5` を全部ではなく `max_r` だけ要求する場合、
  レベル数は `max_r`（例: `r=2` のみなら 2/5）なので時間・メモリともほぼ
  `max_r/5` 倍になる（ただし `r=2` と `r=5` だけなら max_r=5 で 5 レベル必要）。
- 見積りは Gumbel 変動・バッチ内最大・背景負荷で ±50% 程度ぶれ得る。
- 32-bit は 1 バッチ当たりの項演算はやや速い（約 8%）が、64-bit の方が
  バッチ当たりの素数詰め込みが約 1.5–1.7 倍多いため、全体では 64-bit が有利。
  既定はメモリ安全側で 32-bit。1000 までなら 64-bit 推奨。

### さらに速くする余地

- 現行の律速は `O(r_max N^{3/2})` の五角数畳み込み。
  NTT による `E(q)^{-r}` の多点/Newton 逆元は理論上 `O(N log N)` だが、
  合成数 modulus `M` 上の厳密畳み込みには複数の NTT 素数での CRT が必要で、
  目標 `N~1e7` では定数が大きく、現行バッチ五角数法がまだ有利と見られる。
  `N` がさらに桁上がりする場合（数億以上）は検討価値がある。
- 小さい素数バッチは早期停止で既にほぼ無視できる。
  今後改善するなら、`--growth` を 1.1〜1.15 にして最終チャンクの
  オーバーシュートを 18% → 7〜11% に下げる程度の微改善。
- 2 コアを使う `--threads 2` は単純にほぼ 2 倍（メモリも 2 倍）。
