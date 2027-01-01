# math-proofs

小さな数学の結果・明示構成・計算機で検証可能な証明を置くためのリポジトリです。

- 各ディレクトリに、主張・証明または構成・証明書・独立検証スクリプトをまとめています。
- 内容は著者による自己検証であり、査読を受けたものではありません。
- 優先権や「世界初」を保証するものではなく、既知の定理との関係は各 README に注記しています。

## 収録している証明

### [`erde-hypercube-paths/`](erde-hypercube-paths/)

**Erde の超立方体パス分解予想（偶数 `n` の場合）を、`n=6` と `n=10` で解決。**

Erde 予想は、偶数 `n` と `k | n2^{n-1}`, `k < 2^n` に対し、`n` 次元超立方体 `Q_n` が長さ `k` のパス `P_k` に辺分解できるという予想です（一般の偶数 `n` では未解決）。

- **`n=6`**: `Q_6` を4本の `P_48` に辺分解する明示構成。`Q_6` の辺数192、許容される `k` は `1,2,3,4,6,8,12,16,24,32,48` で、残る `k=48` を構成して全ケースを解決。
- **`n=10`**: `Q_10` を8本の `P_640` に辺分解する明示構成。`Q_10` の辺数5120、許容される `k` は18個で、残る `k=640` を、座標置換を含む位数8の非平行移動対称群とSAT探索で構成して全ケースを解決。

証明書は JSON、検証は Python スクリプトで再現できます。

```bash
cd erde-hypercube-paths
python verify_q6.py
python verify_q10_p640.py q10_p640.json
```

詳細・証明の流れ・参考文献: [`erde-hypercube-paths/README.md`](erde-hypercube-paths/README.md)  
日本語の解説記事: [`erde-hypercube-paths/article_ja.md`](erde-hypercube-paths/article_ja.md)
