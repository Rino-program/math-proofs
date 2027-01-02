# 超立方体のサイクル分解予想（OpenProblemBench `m047-b`）

- **証拠の種類**: 明示証明書＋独立検証器（種類1）と部分結果・条件付き解析。区分は [`../REVIEW_GUIDE.md`](../REVIEW_GUIDE.md) を参照。

## 主張（予想）

偶数 `n ≥ 2`、偶数 `k` に対し

$$4 \le k \le 2^n,\qquad k \mid n2^{n-1}$$

ならば、`Q_n` の辺集合は長さ `k` のサイクル `C_k` のコピーに辺分解できる。

## 出典

- OpenProblemBench `m047-b`（Hugging Face `ontovira/OpenProblemBench-Counterexample`）
- Mollard–Ramras, *Edge decompositions of hypercubes by paths and by cycles*, Graphs Combin. 31 (2015), [arXiv:1205.4161](https://arxiv.org/abs/1205.4161)
- Axenovich–Offner–Tompkins, *Long path and cycle decompositions of even hypercubes*, European J. Combin. 95 (2021), [arXiv:1905.10114](https://arxiv.org/abs/1905.10114)
- Tapadia–Waphare–Borse, [arXiv:1804.01243](https://arxiv.org/abs/1804.01243) (2018)
- Gibson–Offner, [arXiv:2107.07450](https://arxiv.org/abs/2107.07450) (2021)
- 関連: Martinez-Perez, [arXiv:2403.03885](https://arxiv.org/abs/2403.03885)（未査読プレプリント、未検証）

## 既知の範囲・ギャップ

- 電力長 `2^i`（`2≤i≤n`）: Gibson–Offner。
- `2^m n` 型（`2^m≤n`）: Tapadia–Waphare–Borse。
- 長いサイクル: Axenovich–Offner–Tompkins の Theorem 1 / Proposition 13 が `y 2^m` 型（`y` は `n` の奇数因子）の広い範囲をカバー。
- 上記定理を単純に組み合わせると小さい偶数 `n` では `(n,k)=(12,6)` が最初の隙間として現れるが、直積構成（`Q_m` が `C_k` 分解可能なら `Q_{m+r}` も `Q_r` が `C_k` 分解可能なとき分解可能）などでカバーできる。
- `n=20,k=10` は `Q_10 -> C_10` と直積構成で被覆済み。`n=14,k=14336` は下記の明示証明書で解決済み。

## 状態（2027-01-02）

**部分結果**: 詳細は [`FINDINGS.md`](FINDINGS.md)。

- `Q_6 -> C_6` の明示分解（32サイクル、全192辺）を生成・独立検証（`q6_C6_cycles.json`, `verify_q6_c6.py`）。※ カバレッジ上は `k=n` 族と積閉包で既に被覆済みで、独立確認用。
- 最小未カバー対 `(14, 14336)` を解決: `Q_14` を8本の `C_14336` に分解し、全114688辺の完全被覆を独立検証（`q14_C14336_cycles.json`, `verify_q14_c14336.py`）。
- Erde パス構成の pre-fork サイクルから `M_d = d·2^{n-⌈log2 d⌉}`（`d` は `n` の奇因子かつ `d≥3`）族が得られる**というパターン**を記録しているが、**明示的に物質化・独立検証したのは `(n,d)=(14,7)` のみ**。`Q22,Q26,Q28,Q30` などへの適用は条件付き・未検証。
- 既知定理＋積閉包＋pre-fork パターン（条件付き）での未カバー: `Q_18` の `k=3·2^a (a=5..10)` と `n=30` の18ケース。未査読の Martinez-Perez プレプリントを採用すると `n≤40` では `(30, 503316480=15·2^25)` のみが残る。
- 反例・パリティ/方向/次数障害は見つからず。一般予想は未解決。

## 再現・検証コマンド

```powershell
cd hypercube-cycle-decomposition
python verify_q6_c6.py
python verify_q14_c14336.py
python coverage_analysis.py 30
python coverage_analysis.py 30 --prefork   # pre-fork パターンを条件付きで仮定した場合
```

期待出力:

- `verify_q6_c6.py`: `VERIFIED: Q_6 decomposed into 32 copies of C_6; all 192 edges covered exactly once.`
- `verify_q14_c14336.py`: `VERIFIED: Q_14 decomposed into 8 copies of C_14336; all 114688 edges covered exactly once.`
- `coverage_analysis.py 30`: 標準的な既知定理範囲での未カバー一覧を表示（`--prefork` は条件付き）。
- `verify_*.py` は JSON 証明書のみで検証でき、生成コードに依存しない。
- `extract_q14_prefork_cycles.py` は証明書を再生成する場合のみ必要で、兄弟ディレクトリ `../erde-hypercube-paths/constructor` を相対参照する。
- 未検証・限界: `Q_18` の6ケース、`n=30` の18ケース、`(30,15·2^25)`、一般予想は未解決。Martinez-Perez プレプリントは未査読。`M_d` 族の明示検証は `(14,7)` のみ。

## ファイル構成（役割）

| ファイル | 役割 |
|---|---|
| `q6_C6_cycles.json`, `q14_C14336_cycles.json` | 明示的な辺分解証明書 |
| `verify_q6_c6.py`, `verify_q14_c14336.py` | 独立検証器（全辺の完全被覆を確認） |
| `FINDINGS.md` | カバレッジ解析・pre-fork 抽出・条件付き解析の詳細 |
| `coverage_analysis.py` | 既知定理＋積閉包＋条件付き pre-fork のカバレッジ計算 |
| `find_q6_c6.py` | `Q_6 -> C_6` 証明書の生成 |
| `extract_q14_prefork_cycles.py` | `Q_14` の pre-fork サイクル抽出（兄弟ディレクトリ依存） |
| `torus_cxcl_test.py` | 探索的なトーラス分解テスト（証明には未使用） |

## アプローチ

1. 既知定理のカバー範囲を厳密に整理し、最小の未カバー `(n,k)` を確定する。
2. 小さい `(n,k)` を SAT / CP-SAT / 構成法で分類する。
3. Erde パス版の fork exchange 直前の構成を参考に、サイクル版の一様構成を検討する。
4. 反例が出た場合は最小性と検証可能な証明書を残す。
