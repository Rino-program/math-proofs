# r-good primes 実行ログ・再現手順（2027-01-02）

## ビルド

リポジトリルートから:

```powershell
cd rgood-primes
g++ -O3 -std=c++17 extend_rgood.cpp -o extend_rgood.exe
g++ -O3 -std=c++17 -pthread -march=native fast_rgood.cpp -o fast_rgood.exe
```

（実行ファイルはリポジトリに含まれない。`selftest` は既定で `extend_rgood.exe` を使う。）

## 実行コマンド（実測）

1. 素数5..599（`extend_rgood.cpp`、64-bit、2スレッド、`--max-n 8,000,000`、`--growth 1.15`）
   ```powershell
   .\extend_rgood.exe --r 2,3,4,5 --max-prime 600 --max-n 8000000 `
       --mod-bits 64 --threads 2 --growth 1.15 > rgood_600.tsv
   ```
   - 実行時間: 2736.58 秒（18バッチ）
   - 出力: `rgood_600.tsv`
   - 注意: この実行時は別の古い Python プロセスが CPU を占有していたため、現在のクリーンな環境ではより速い可能性がある。
2. 素数601..700（`fast_rgood.cpp`、64-bit、2スレッド、`--max-n 8,000,000`）
   ```powershell
   .\fast_rgood.exe --r 2,3,4,5 `
       --primes 601,607,613,617,619,631,641,643,647,653,659,661,673,677,683,691 `
       --max-n 8000000 --mod-bits 64 --threads 2 --growth 1.15 > rgood_700.tsv
   ```
   - 実行時間: 93.35 秒（4バッチ）
   - 出力: `rgood_700.tsv`（64行すべて complete）
3. 素数701..1000（`fast_rgood.cpp`、64-bit、2スレッド、`--max-n 12,000,000`）
   ```powershell
   $primes = python -c "print(','.join(str(n) for n in range(701,1001) if all(n%d for d in range(2,int(n**0.5)+1))))"
   .\fast_rgood.exe --r 2,3,4,5 --primes $primes --max-n 12000000 `
       --mod-bits 64 --threads 2 --growth 1.15 > rgood_1000_tail.tsv
   ```
   - 実行時間: 504.57 秒（9バッチ）
   - 出力: `rgood_1000_tail.tsv`（171/172 complete、`(r=4,m=971)` のみ incomplete）
4. `(r=4,m=971)` 再計算（`fast_rgood.cpp`、`--max-n 20,000,000`、1スレッド）
   ```powershell
   .\fast_rgood.exe --r 4 --primes 971 --max-n 20000000 `
       --mod-bits 64 --threads 1 --growth 1.15 > rgood_971_fix.tsv
   ```
   - 実行時間: 167.14 秒、`completion_N=13,783,507`
   - 出力: `rgood_971_fix.tsv`

## 統合

`merge_rgood.py` で `rgood_600.tsv`, `rgood_700.tsv`, `rgood_1000_tail.tsv` を `rgood_971_fix.tsv` で上書き統合し、`rgood_1000.tsv` を作成する。

```powershell
python merge_rgood.py
python verify_rgood.py check rgood_1000.tsv
# CHECK OK: 664 rows, 658 complete, 6 incomplete
```

## 未完了6行について

`rgood_1000.tsv` の incomplete 6行は既知の非 good ペア:
`(2,5), (3,11), (3,17), (4,7), (5,11), (5,23)`。
これらの `samples` は `rgood_600.tsv` 時点（`--max-n 8,000,000`）の値であり、既知の非 good なので結論には影響しない。
