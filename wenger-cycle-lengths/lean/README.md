# Lean 形式化（2027-01-02）

## 環境

- Lean 4.20.0 を `elan` で導入済み（`%USERPROFILE%\.elan\bin\lean.exe`）
- Mathlib は未導入。今回は core Lean 4 のみで、明示サイクル証明書の機械検証を行った。

## 機械検証済み: Wenger `W_2(4)` の明示サイクル

`VerifyWengerW24.lean` は core Lean 4 のみで次を定義・検証する。

- `F_4` の加法・乗法演算（関数 `f4Add`, `f4Mul`）
- `W_2(4)` の隣接関係（`adj`）
- リストが単純サイクルであることの Bool 検証器 `checkCycle`
- `wenger-cycle-lengths/w2_4_cycles.json` の全60サイクル

検証した定理:

- `w24_k62_verified : checkCycle 124 w24_cycle_62 = true` — カーネル `decide` で証明
- `w24_k63_verified : checkCycle 126 w24_cycle_63 = true` — カーネル `decide` で証明
  - 従来未決だった `k=62,63` の明示サイクルを Lean カーネルで再確認
- `all_w24_verified : allW24Ok = true` — `native_decide`（コンパイラ評価）で全60サイクルを検証

コンパイル:

```powershell
$lean = Join-Path $env:USERPROFILE '.elan\bin\lean.exe'
# from the repository root:
& $lean wenger-cycle-lengths\lean\VerifyWengerW24.lean
```

（環境により実測20〜45秒程度、エラーなし）

## 注意

- `decide` はカーネル簡約による証明。`native_decide` はネイティブコンパイラ評価を使うため、完全にカーネル内の計算だけに依存させるなら `decide` 版が強い。
- これは「一般的な論理証明」ではなく、有限明示証明書の機械検証である。
- 方針: 既存の検証スクリプトがある証明書は、証明書ごとに Lean 化せず、検証スクリプトの soundness を数学的に示す（各課題の README と `REVIEW_GUIDE.md` を参照）。Lean は一般の論理証明や検証器ロジック自体の soundness theorem に使う。
- 一般証明を Lean 化するには `Finset`・`ZMod`・代数／組合せのライブラリが必要で、Mathlib 導入が次の課題になる。
