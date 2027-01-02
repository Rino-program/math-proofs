# Wenger グラフのサイクル長（arXiv:2612.38329）

- **証拠の種類**: 明示証明書＋独立検証器（種類1）。`n=1` のノートは短い数学的証明を含む部分結果（種類2）。区分は [`../REVIEW_GUIDE.md`](../REVIEW_GUIDE.md) を参照。

## 主張

素数冪 `q ≥ 3`、`1 ≤ n ≤ q−1` に対し、Wenger グラフ `W_n(q)` は

$$4 \le k \le q^{n+1},\qquad k \ne 5$$

を満たすすべての `k` について長さ `2k` のサイクルを持つ。

### 定義（原論文）

`W_n(q)` は2部グラフ。点側 `P = F_q^{n+1}`、直線側 `L = F_q^{n+1}` とし、点 `(p_1,...,p_{n+1})` と直線 `[l_1,...,l_{n+1}]` が

$$p_j + l_j = p_1 l_{j-1}\quad (2 \le j \le n+1)$$

を満たすとき隣接する。各部 `q^{n+1}` 頂点、`q`-正則。

## 出典・既知結果

- [arXiv:2612.38329v1](https://arxiv.org/abs/2612.38329) (Fuyuan Yang, Hongyan Cai, Chao Zhang, Qiang Sun, 2026-12-23) "On the cycle-length conjecture for Wenger graphs over sufficiently large finite fields"
- Wang–Lazebnik–Thomason のサイクル長予想。
- 原論文の証明範囲: `4 ≤ k ≤ (2q+1)q^{n-1}`（`k≠5`）、Hamilton 性（`k=q^{n+1}`）、各固定 `n` について十分大きい `q` での全範囲。Concluding remarks は十分大 `q` 制限の除去を main remaining problem としている。
- 関連調査: `nahatav/nontheorems` の `problems/arxiv-2612.38329-wenger.md`（2027-01-02 時点）。

## 状態（2027-01-02）

**部分結果**: 小さい14グラフの全範囲を明示サイクルで検証済み。特に `W_2(4)` の未決だった `k=62,63` を決着。一般の `q,n` の予想は未解決。

| グラフ | 頂点数 | 辺数 | 検証した k | ケース数 | 証明書 | 検証 |
|---|---:|---:|---|---:|---|---|
| `W_2(4)` | 128 | 256 | `4..64, k≠5` | 60 | `w2_4_cycles.json` | `verify_w2_4_cycles.py` |
| `W_2(5)` | 250 | 625 | `4..125, k≠5` | 121 | `w2_5_cycles.json` | `verify_wenger_prime.py` |
| `W_1(7)` | 98 | 343 | `4..49, k≠5` | 45 | `w1_7_cycles.json` | `verify_wenger_prime.py` |
| `W_1(8)` | 128 | 512 | `4..64, k≠5` | 60 | `w1_8_cycles.json` | `verify_wenger_field.py` |
| `W_1(9)` | 162 | 729 | `4..81, k≠5` | 77 | `w1_9_cycles.json` | `verify_wenger_field.py` |
| `W_1(11)` | 242 | 1331 | `4..121, k≠5` | 117 | `w1_11_cycles.json` | `verify_wenger_prime.py` |
| `W_3(4)` | 512 | 1024 | `4..256, k≠5` | 252 | `w3_4_cycles.json` | `verify_wenger_field.py` |
| `W_1(13)` | 338 | 2197 | `4..169, k≠5` | 165 | `w1_13_cycles.json` | `verify_wenger_prime.py` |
| `W_2(7)` | 686 | 2401 | `4..343, k≠5` | 339 | `w2_7_cycles.json` | `verify_wenger_prime.py` |
| `W_2(8)` | 1024 | 4096 | `4..512, k≠5` | 508 | `w2_8_cycles.json` | `verify_wenger_field.py` |
| `W_1(17)` | 578 | 4913 | `4..289, k≠5` | 285 | `w1_17_cycles.json` | `verify_wenger_prime.py` |
| `W_3(5)` | 1250 | 3125 | `4..625, k≠5` | 621 | `w3_5_cycles.json` | `verify_wenger_prime.py` |
| `W_1(19)` | 722 | 6859 | `4..361, k≠5` | 357 | `w1_19_cycles.json` | `verify_wenger_prime.py` |
| `W_2(9)` | 1458 | 6561 | `4..729, k≠5` | 725 | `w2_9_cycles.json` | `verify_wenger_field.py` |

- まとめ: [`RESULT_SMALL_GRAPHS.md`](RESULT_SMALL_GRAPHS.md)、`W_2(4)` 詳細: [`RESULT_W2_4.md`](RESULT_W2_4.md)
- `n=1` の文献調査・初等部分結果: [`N1_PROOF_NOTES.md`](N1_PROOF_NOTES.md)（`k=5` の全 q 構成、`3≤k≤q` の接線構成、残る gap は合成素数冪 `q=p^e` の `2q+2≤k≤q^2`）
- `W_2(4)` の `k=62,63` は Lean 4 カーネルでも機械検証（[`lean/`](lean/)）。

## 再現・検証コマンド

`wenger-cycle-lengths` ディレクトリで実行する。

```powershell
cd wenger-cycle-lengths
python check_field_tables.py
python verify_w2_4_cycles.py
python verify_wenger_field.py 1 8 4 64 w1_8_cycles.json
python verify_wenger_field.py 1 9 4 81 w1_9_cycles.json
python verify_wenger_field.py 2 8 4 512 w2_8_cycles.json
python verify_wenger_field.py 2 9 4 729 w2_9_cycles.json
python verify_wenger_field.py 3 4 4 256 w3_4_cycles.json
python verify_wenger_prime.py 1 7 4 49 w1_7_cycles.json
python verify_wenger_prime.py 1 11 4 121 w1_11_cycles.json
python verify_wenger_prime.py 1 13 4 169 w1_13_cycles.json
python verify_wenger_prime.py 1 17 4 289 w1_17_cycles.json
python verify_wenger_prime.py 1 19 4 361 w1_19_cycles.json
python verify_wenger_prime.py 2 5 4 125 w2_5_cycles.json
python verify_wenger_prime.py 2 7 4 343 w2_7_cycles.json
python verify_wenger_prime.py 3 5 4 625 w3_5_cycles.json
```

- 各検証は `result: ALL OK` を出力する（対象の `k` 範囲・除外 `k=5` も確認）。
- `check_field_tables.py` は `verify_wenger_field.py` の GF(4), GF(8), GF(9) 表と `verify_w2_4_cycles.py` の独立 F4 表について体公理を全有限チェックし、素数 `5,7,11,13,17,19` の素数性も確認する。
- Lean（任意、core Lean 4）: `lean/VerifyWengerW24.lean`。実行方法は [`lean/README.md`](lean/README.md)。

## ファイル構成（役割）

| ファイル | 役割 |
|---|---|
| `w*_cycles.json`（14個） | 各グラフの明示サイクル列（証明書） |
| `verify_w2_4_cycles.py` | `W_2(4)` 専用の独立検証器（F4 表を独自実装） |
| `verify_wenger_prime.py` | 素数体 `q=5,7,11,13,17,19` 用の独立検証器 |
| `verify_wenger_field.py` | GF(4), GF(8), GF(9) 用の独立検証器 |
| `check_field_tables.py` | 有限体表の体公理チェック |
| `RESULT_SMALL_GRAPHS.md` | 14グラフの結果まとめ・限界 |
| `RESULT_W2_4.md` | `W_2(4)` の詳細・方法 |
| `N1_PROOF_NOTES.md` | `n=1` の文献調査・部分証明・未解決範囲 |
| `w3_4_search.py` | ハミルトン＋コードショートカット法の汎用生成器（`--n --q`） |
| `cp_general.py`, `cp_wenger.py` | CP-SAT `AddCircuit` によるサイクル探索 |
| `gen_w2_4_all.py`, `gen_wenger_field.py`, `gen_wenger_prime_all.py` | 各証明書の生成スクリプト |
| `wenger.py`, `wenger_gf.py`, `wenger_prime_power.py` | グラフ構築・GF表 |
| `lean/VerifyWengerW24.lean`, `lean/gen_verify_w24.py`, `lean/README.md` | Lean 4 機械検証 |

生成スクリプト `gen_w2_4_all.py` と `lean/gen_verify_w24.py` は `__file__` 基準の相対パスで読み書きする（どのカレントディレクトリからでも実行可能）。他の生成スクリプトの出力先は `--out` 引数で指定する。

## 限界

- 一般の `q,n` の予想全体は未解決。
- より大きい未検証グラフ（例: `W_4(5)`, `W_3(7)`, `W_2(11)`, `W_1(23)` など）は未検証。
- `n=1` の完全証明は未完成（`N1_PROOF_NOTES.md` 参照）。
