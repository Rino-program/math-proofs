# 有限アーベル群の perfect restricted s-bases（arXiv:2211.13675）

- **証拠の種類**: 短い数学的証明（種類2）＋コード依存の有限列挙・全探索（種類3）。区分は [`../REVIEW_GUIDE.md`](../REVIEW_GUIDE.md) を参照。

## 定義

有限アーベル群 `G` と `A ⊆ G`、`|A| = m` が **perfect restricted s-basis** とは、`G` のすべての元が `A` の高々 `s` 個の相異なる元の和として一意に表せること。

このとき `|G| = Σ_{h=0}^{s} C(m,h)` が必要。

## 未解決の問い（原論文の Questions）

- **Q7**: `s+2 ≤ m ≤ 2s` の perfect restricted s-basis を持つ群はあるか。
- **Q10**: 位数 `2^{2s}` の群で、`m = 2s+1` のものは `Z_2^{2s}` と `Z_2^{2s-2} × Z_4` 以外にあるか。
- Q6（`m=s+1` の非巡回群）は no、Q11（`m≥2s+2`）は yes で既に他者により解決済み（2026年）。

## 出典・既知結果

- B. Bajnok, C. Berson, H. A. Just, *On Perfect Bases in Finite Abelian Groups*, Involve 15 (2022), 525–536, [arXiv:2211.13675](https://arxiv.org/abs/2211.13675)
- Q6/Q11 の他者による結果: `the-omega-institute/trureturing` の issue #19526 / PR #19754（Q6）、issue #30733 ほか（Q11）。
- 関連する調査一覧: `nahatav/nontheorems` の `problems/arxiv-2211.13675-perfect-bases.md`（2027-01-02 時点）。

## 状態（2027-01-02）

**部分結果**: 以前の調査リストにあった巡回群の未決ケースを複数決着し、Q10 の `s=4`（位数256）を全22群について決着した。詳細は [`RESULT_CYCLIC.md`](RESULT_CYCLIC.md)、[`Z382_OBSTRUCTION.md`](Z382_OBSTRUCTION.md)、[`ORDER256_Q10_COMPLETE.md`](ORDER256_Q10_COMPLETE.md)。

- 存在しない（Q7）: `Z_219`（mod3 二次モーメント）、`Z_247`（mod13 局所分布 0/125970）、`Z_466`（パリティ）、`Z_382, s=5, m=9`（パリティ分割＋mod 191 モーメント obstruction）
- 存在しない（Q11、Q11 自体は既に yes 解決済み）: `Z_386`, `Z_232`（線形合同）、`Z_176`（全探索 約1.35秒）、`Z_299`（全探索 約270秒）
- 位数256の全22アーベル群（Q10, s=4, m=9）: 正例は既知の `Z_2^8`, `Z_4×Z_2^6` のみ。残り20群（`Z_256` を含む）を商の多重集合緩和と射影マスク obstruction で排除。
- 一般の Q7/Q10（全 `s`）は未解決。

## 再現・検証コマンド

まず C++ ソースをビルドする（実行ファイル名は `RUN_LOG.md` と統一）。

```powershell
cd perfect-s-bases
g++ -O3 -std=c++17 cyclic_search.cpp -o cyclic_search.exe
g++ -O3 -std=c++17 mod_dist_check.cpp -o mod_dist_check.exe
g++ -O3 -std=c++17 abelian_search.cpp -o abelian_search.exe
g++ -O3 -std=c++17 order256_quotient_obstruction.cpp -o order256_quotient_obstruction.exe
g++ -O3 -std=c++17 order256_projection_obstruction.cpp -o order256_projection_obstruction.exe
```

Python 検証・C++ 検証の実行:

```powershell
python verify_obstructions.py
python verify_z382_obstruction.py
python z382_moment_analysis.py
.\mod_dist_check.exe 219 5 8 3
.\mod_dist_check.exe 247 6 8 13
.\order256_quotient_obstruction.exe
.\order256_projection_obstruction.exe
```

`mod_dist_check` の末尾2引数（省略可）は、探索打ち切り上限と表示例数（`0` は無制限）。期待出力は `RESULT_CYCLIC.md`, `ORDER256_Q10_COMPLETE.md`, `RUN_LOG.md` を参照。

- 明示的な数学的 obstruction（`Z_382`, `Z_219`, `Z_386`, `Z_232`, `Z_466`）は文章の証明が主で、スクリプトは有限算術の補助確認。
- `Z_247` の mod13 列挙、`Z_176`/`Z_299` の全探索 `NO_BASIS`、Q10 位数256の商・射影列挙は**コード依存**（独立再実装・形式証明は未実施）。
- 未検証・限界: 一般の Q7/Q10（全 `s`）は未解決。`Z_176`/`Z_299` は独自C++探索コード依存。

## ファイル構成（役割）

| ファイル | 役割 |
|---|---|
| `RESULT_CYCLIC.md` | 巡回群ケースの結果・根拠・実行ログ |
| `Z382_OBSTRUCTION.md` | `Z_382, s=5, m=9` の完全な obstruction 証明 |
| `ORDER256_Q10_COMPLETE.md` | Q10 位数256全22群の分類と obstruction の証明 |
| `ORDER256_NOTES.md` | 位数256調査の**履歴メモ**（結論は `ORDER256_Q10_COMPLETE.md` を参照） |
| `SEARCH_NOTES.md` | 巡回群探索の履歴メモ（現状は各結果ファイルを参照） |
| `RUN_LOG.md` | ビルド・実行コマンドと実測ログ |
| `verify_obstructions.py` | 線形合同・パリティ・mod3 二次モーメントの独立計算確認 |
| `verify_z382_obstruction.py`, `z382_moment_analysis.py` | `Z_382` obstruction の有限計算・独立確認 |
| `mod_dist_check.cpp` | mod p 局所分布の全列挙 |
| `cyclic_search.cpp` | 巡回群 `Z_n` の厳密全探索（`Z_176`, `Z_299` 等） |
| `abelian_search.cpp` | 有限アーベル2群の一般探索コード（Q10 調査用） |
| `order256_quotient_obstruction.cpp`, `order256_projection_obstruction.cpp` | Q10 位数256の商・射影 obstruction 検証器 |
| `order256_obstructions.py` | 位数256の安価な必要条件・既知基底の確認 |
| `verify_basis.py` | 巡回群の基底候補の独立検証器（正例用） |
| `verify_group_basis.py` | 一般有限アーベル2群の基底候補の独立検証器（正例用） |
| `cpsat_search.py` | 初期の CP-SAT 探索補助（最終結果では未使用） |

## アプローチ

1. 未決の群の自己同型・置換対称性を利用した正規化で探索空間を削減。
2. SAT / CP-SAT エンコーディング（部分和の一意性、群演算表）で存在/非存在を検討。
3. 局所分布・パリティ分割モーメント・商/射影 obstruction による数論的排除。

## 既知の限界

- 一般の Q7/Q10（すべての `s`）は未解決です。
- `Z_176`, `Z_299` の全探索、`Z_247` の mod13 列挙、Q10 位数256の列挙はコードの正しさに依存します。独立実装・形式証明はまだありません。
