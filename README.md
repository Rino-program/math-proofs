# math-proofs

小さな数学の結果・明示構成・計算機で検証可能な証明を置くためのリポジトリです。

- 各ディレクトリに、主張・証明または構成・証明書・独立検証スクリプトをまとめています。
- 内容は著者による自己検証であり、査読を受けたものではありません。
- 優先権や「世界初」を保証するものではなく、既知の定理との関係は各 README に注記しています。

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

**汎用構築スクリプト**: [`erde-hypercube-paths/constructor/`](erde-hypercube-paths/constructor/) に、一様証明の構成法に基づく Python 実装を収録しています。`python construct.py n k` で `Q_n` の `P_k` 分解を構成・検証できます（JSONはパスごとに逐次出力、巨大入力にはメモリガードあり）。実際に端から端まで検証した範囲は `n≤14` の全許容ケース、`n=16` の全16通り（独立レビュー時）、`n=18,20` の代表ケース、`n=22,d=11` の全46,137,344辺です。詳細と検証状況: [`erde-hypercube-paths/constructor/README.md`](erde-hypercube-paths/constructor/README.md)
