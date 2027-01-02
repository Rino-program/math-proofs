# r-good primes（arXiv:2612.35186）

- **証拠の種類**: コード依存の大規模計算（種類3）。区分は [`../REVIEW_GUIDE.md`](../REVIEW_GUIDE.md) を参照。

## 主張

素数 `m` が *r-good* とは、`N ≥ ceil(r/24)` かつ `24N ≡ r (mod m)` を満たす `N` を動くとき `p_r(N) mod m` がすべての剰余を取ること（`p_r` は r-colored partition function）。原論文の Conjecture 2.5 の周辺で、次が予想されている:

- 2-good でない素数は `5` のみ。
- 3-good でない素数は `11` と `17` のみ。
- その他 `m≤59` の非 good ペアは表の通り。

## 出典

- [arXiv:2612.35186v1](https://arxiv.org/abs/2612.35186) (Bittu Chahal, Bibekananda Maji, Arya Patel, 2026-12-21) "Ono-type congruences for r-colored partition function"
- `nahatav/nontheorems` の `problems/arxiv-2612.35186-rgood.md`（2027-01-02 時点）

## 既知の計算範囲（2027-01-02）

- 原論文の表（`m≤59`）を再現。
- `r=2,3,4,5` について素数 61..397 がすべて r-good（最初の `2·10^6` 項で全剰余を確認）。
- **2027-01-02 拡張**:
  - 素数 61..599: `r=2,3,4,5`、`N≤8,000,000`、`extend_rgood.cpp`。
    - 素数5..599の全107素数×4 = 428行のうち422行が complete、残り6行は既知の非 good ペア `(2,5),(3,11),(3,17),(4,7),(5,11),(5,23)` のみ。
    - 結果ファイル: `rgood_600.tsv`（計算時間 約2736秒、64-bit、2スレッド）
  - 素数601..700: `fast_rgood` で 93.35 秒。`rgood_700.tsv`: 64行すべて complete。
  - 素数701..1000: `fast_rgood` で 504.57 秒（43素数）。
    - 当初 `(r=4, m=971)` のみ `N=12,000,000` で1剰余未出現だったが、`N=20,000,000` で `completion_N=13,783,507` として完了（`rgood_971_fix.tsv`）。
  - 統合ファイル `rgood_1000.tsv`: `CHECK OK: 664 rows, 658 complete, 6 incomplete`
  - 残る6行は既知の非 good ペアのみ。**これにより素数61..1000がすべて r-good（`r=2,3,4,5`）**。
- **高速化版**: `fast_rgood.cpp`（キャッシュブロック＋AVX2、既存とCLI/出力互換）。小規模ベンチで2.6〜3.6倍、`N~10^7` で2.5〜4倍見込み。詳細 `OPTIMIZATION_NOTES.md`。NTT/CRT 法は `N<=2e7` ではこの環境では明らかな優位なし。

## 状態

**部分結果（2027-01-02）**: `r=2,3,4,5` について素数61..1000がすべて r-good（統合ファイル `rgood_1000.tsv`、664行中658行 complete、残り6行は既知の非 good ペアのみ）。一般予想は未解決。

## 検証の範囲と限界

- `verify_rgood.py check rgood_1000.tsv` が確認するのは行数・重複・合同条件 `24N≡r (mod m)`・`N≥ceil(r/24)`・`samples` の下限などの**構造検査**であり、`p_r(N)` を再計算して完全性を証明するものではない。
- 独立実装による照合（`verify_rgood.py selftest`）は素数5..59・`N≤5000` に限られる。
- 素数61..1000の結果は計算コード（`extend_rgood.cpp`, `fast_rgood.cpp`）の正しさに依存する（`REVIEW_GUIDE.md` の種類3）。全範囲の独立再計算は行っていない。
- 計算コマンド・実行時間・マージ手順は `RUN_LOG.md` を参照。

## 再現・検証コマンド

ビルド（実行ファイルはリポジトリに含まれない）:

```powershell
cd rgood-primes
g++ -O3 -std=c++17 extend_rgood.cpp -o extend_rgood.exe
g++ -O3 -std=c++17 -pthread -march=native fast_rgood.cpp -o fast_rgood.exe
```

構造検査・セルフテスト・統合:

```powershell
python verify_rgood.py check rgood_1000.tsv
python verify_rgood.py selftest --max-n 1000 --mod-bits 32
python merge_rgood.py
```

- `selftest` は既定で同ディレクトリの `extend_rgood.exe` を使う。ビルド後に実行すること。
- 全再計算（`RUN_LOG.md`）には4段階すべてのコマンドと実行時間を記載している。
- `check` は構造検査のみ、独立照合は `selftest`（素数5..59、`N≤5000`）に限る。
- 未検証・限界: 一般予想は未解決。素数61..1000の結果はコード依存（`REVIEW_GUIDE.md` の種類3）。

## ファイル構成（役割）

| ファイル | 役割 |
|---|---|
| `rgood_1000.tsv` | **主成果物**（素数5..1000、`r=2..5` の統合結果） |
| `rgood_600.tsv` | 中間結果（素数5..599） |
| `rgood_700.tsv` | 中間結果（素数601..700） |
| `rgood_1000_tail.tsv` | 中間結果（素数701..1000、`971` 修正前） |
| `rgood_971_fix.tsv` | `(r=4,m=971)` の再計算結果 |
| `extend_rgood.cpp` | 五角数漸化式による計算コード |
| `fast_rgood.cpp` | キャッシュブロック＋AVX2 高速版 |
| `verify_rgood.py` | 構造検査・セルフテスト |
| `merge_rgood.py` | 分割TSVの統合スクリプト |
| `RUN_LOG.md` | 実行コマンド・実測時間・注意 |
| `EXTENSION_NOTES.md`, `OPTIMIZATION_NOTES.md` | 設計・見積もり・最適化のメモ |

## アプローチ

- 計算範囲をさらに大きい素数へ拡張する（メモリ・時間の最適化）。
- 反例（全剰余を取らない素数）の探索、または一般証明の可能性を検討する。
