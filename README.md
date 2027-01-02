# math-proofs

小さな数学の結果・明示構成・計算機で検証可能な証明を置くためのリポジトリです。

- 各ディレクトリに、主張・証明または構成・証明書・独立検証スクリプトをまとめています。
- 内容は著者による自己検証であり、査読を受けたものではありません。
- 優先権や「世界初」を保証するものではなく、既知の定理との関係は各 README に注記しています。
- 全ディレクトリ共通の審査・再現方針、証拠の種類、審査チェックリストは [`REVIEW_GUIDE.md`](REVIEW_GUIDE.md) を参照してください。具体的な再現コマンドは各ディレクトリの `README.md` にあります。
- English overview: [`README.en.md`](README.en.md)（詳細な README は日本語が主で、既存の `erde-hypercube-paths/README.md` は英語です）。

## 収録している証明

### [`erde-hypercube-paths/`](erde-hypercube-paths/)

**Erde の超立方体パス分解予想（偶数 `n` の場合）を、`n=6`, `n=10`, `n=12` で解決。さらに任意の許容 `(n,k)` を構成する汎用スクリプトも収録。**

Erde 予想は、偶数 `n` と `k | n2^{n-1}`, `k < 2^n` に対し、`n` 次元超立方体 `Q_n` が長さ `k` のパス `P_k` に辺分解できるという予想です。

> 注: 一般の偶数 `n` については、[emzeay/erde-hypercube-paths](https://github.com/emzeay/erde-hypercube-paths) が Lean 4 による完全形式化（AI支援・査読前）を公開しています。本ディレクトリの `n=6`, `n=10`, `n=12` の結果は、それとは独立に検証可能な明示構成・計算機証明書として保存しています。

- **`n=6`**: `Q_6` を4本の `P_48` に辺分解する明示構成。`Q_6` の辺数192、許容される `k` は `1,2,3,4,6,8,12,16,24,32,48` で、残る `k=48` を構成して全ケースを解決。
- **`n=10`**: `Q_10` を8本の `P_640` に辺分解する明示構成。`Q_10` の辺数5120、許容される `k` は18個で、残る `k=640` を、座標置換を含む位数8の非平行移動対称群とSAT探索で構成して全ケースを解決。
- **`n=12`**: `Q_12` を8本の `P_3072` に辺分解する明示構成。`Q_12` の辺数24576、許容される `k` は23個で、残る `k=3072` を、同様の非平行移動対称群とSAT探索で構成して全ケースを解決。

証明書は JSON、検証は Python スクリプトで再現できます。

```bash
cd erde-hypercube-paths
python verify_q6.py
python verify_q10_p640.py q10_p640.json
python verify_q12_p3072.py q12_p3072.json
```

詳細・証明の流れ・参考文献: [`erde-hypercube-paths/README.md`](erde-hypercube-paths/README.md)  
日本語の解説記事: [`erde-hypercube-paths/article_ja.md`](erde-hypercube-paths/article_ja.md)

**汎用構築スクリプト**: [`erde-hypercube-paths/constructor/`](erde-hypercube-paths/constructor/) に、一様証明の構成法に基づく Python 実装を収録しています。`python construct.py n k` で `Q_n` の `P_k` 分解を構成・検証できます（JSONはパスごとに逐次出力、巨大入力にはメモリガードあり）。実際に端から端まで検証した範囲は `n≤14` の全許容ケース、`n=16` の全16通り（別実行で確認）、`n=18,20` の代表ケース、`n=22,d=11` の全46,137,344辺です。詳細と検証状況: [`erde-hypercube-paths/constructor/README.md`](erde-hypercube-paths/constructor/README.md)

### [`wenger-cycle-lengths/`](wenger-cycle-lengths/)

**Wenger グラフのサイクル長予想（arXiv:2612.38329）を、小さい14グラフで全範囲明示検証。`W_2(4)` の未決だった `k=62,63` を解決。**

- 検証済み: `W_2(4)`, `W_2(5)`, `W_1(7)`, `W_1(8)`, `W_1(9)`, `W_1(11)`, `W_3(4)`, `W_1(13)`, `W_2(7)`, `W_2(8)`, `W_1(17)`, `W_3(5)`, `W_1(19)`, `W_2(9)` の全 `k`（`4≤k≤q^{n+1}, k≠5`）。
- 各グラフの明示サイクル列を JSON 証明書として保存し、定義から独立実装した検証器で全件確認。
- `W_2(4)` の `k=62,63` は Lean 4 のカーネル `decide` でも機械検証（`wenger-cycle-lengths/lean/`）。
- `n=1` については文献調査と部分結果（`k=5` の全素数冪構成、`3≤k≤q` の接線構成）を `N1_PROOF_NOTES.md` に記録。一般予想は未解決。
- 再現コマンド・限界: [`wenger-cycle-lengths/README.md`](wenger-cycle-lengths/README.md)、[`RESULT_SMALL_GRAPHS.md`](wenger-cycle-lengths/RESULT_SMALL_GRAPHS.md)

### [`hypercube-cycle-decomposition/`](hypercube-cycle-decomposition/)

**超立方体のサイクル分解予想（OpenProblemBench `m047-b`）の部分結果。**

- `Q_6 -> C_6` と、最小未カバー対 `(14,14336)`（`Q_14` を8本の `C_14336` に分解）の明示証明書を独立検証。
- Erde パス構成の pre-fork サイクルから `M_d = d·2^{n-⌈log2 d⌉}` 族が得られるというパターンを記録（明示的に物質化・検証したのは `(14,7)` のみで、他は条件付き）。
- 一般予想は未解決。Martinez-Perez プレプリント（arXiv:2403.03885）は未査読。
- 再現コマンド・限界: [`hypercube-cycle-decomposition/README.md`](hypercube-cycle-decomposition/README.md)、[`FINDINGS.md`](hypercube-cycle-decomposition/FINDINGS.md)

### [`perfect-s-bases/`](perfect-s-bases/)

**有限アーベル群の perfect restricted s-bases（arXiv:2211.13675）の部分結果。**

- 巡回群の未決ケースを negative に決着: Q7 `Z_219`, `Z_247`, `Z_466`, `Z_382`; Q11 `Z_386`, `Z_232`, `Z_176`, `Z_299`。
- `Z_382` はパリティ分割＋mod 191 モーメント obstruction の短い証明。`Z_219`, `Z_386`, `Z_232`, `Z_466` も線形合同・パリティ・二次モーメントで証明。
- Q10 の `s=4`（位数256）は全22アーベル群を決着: 正例は既知の `Z_2^8`, `Z_4×Z_2^6` のみで、残り20群を商多重集合・projection-mask obstruction で排除。
- 注意: `Z_247` の列挙、`Z_176`/`Z_299` の全探索、Q10 位数256の列挙はコード依存（独立再実装・形式証明は未実施）。一般の Q7/Q10 は未解決。
- 再現コマンド・限界: [`perfect-s-bases/README.md`](perfect-s-bases/README.md)、[`RESULT_CYCLIC.md`](perfect-s-bases/RESULT_CYCLIC.md)、[`ORDER256_Q10_COMPLETE.md`](perfect-s-bases/ORDER256_Q10_COMPLETE.md)

### [`rgood-primes/`](rgood-primes/)

**r-good primes（arXiv:2612.35186）の計算範囲拡張。**

- `r=2,3,4,5` について素数61..1000がすべて r-good と計算（`rgood_1000.tsv`: 664行中658 complete、残り6行は既知の非 good ペアのみ）。
- 高速化版 `fast_rgood.cpp`（AVX2＋キャッシュブロック）を収録。
- 注意: `verify_rgood.py check` は構造検査のみで、独立照合は素数5..59の `selftest` に限る。結果は計算コード依存（`REVIEW_GUIDE.md` の種類3）。一般予想は未解決。
- 再現コマンド・実行ログ: [`rgood-primes/README.md`](rgood-primes/README.md)、[`RUN_LOG.md`](rgood-primes/RUN_LOG.md)
