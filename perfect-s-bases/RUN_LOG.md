# perfect restricted s-bases 実行ログ（2027-01-02）

## ビルド

```powershell
g++ -O3 -std=c++17 cyclic_search.cpp -o cyclic_search.exe
g++ -O3 -std=c++17 mod_dist_check.cpp -o mod_dist_check.exe
g++ -O3 -std=c++17 abelian_search.cpp -o abelian_search.exe
g++ -O3 -std=c++17 order256_quotient_obstruction.cpp -o order256_quotient_obstruction.exe
g++ -O3 -std=c++17 order256_projection_obstruction.cpp -o order256_projection_obstruction.exe
```

## 主な実行と出力

- `Z_176, s=3, m=10`（quota prime 11, counts `0,1,1,1,1,1,1,1,1,1,1`）
  ```
  n=176 s=3 m=10 status=NO_BASIS time=1.3465s nodes=204160 edge_tests=61626389 clique_calls=199146
  ```
- `Z_299, s=3, m=12`（quota prime 13, counts `0,1,...,1`）
  ```
  n=299 s=3 m=12 status=NO_BASIS time=269.9556s nodes=25659414 edge_tests=14174539536 clique_calls=25650211
  ```
- `mod_dist_check`:
  ```
  n=219 s=5 m=8 p=3 leaves=45 solutions=0
  n=247 s=6 m=8 p=13 leaves=125970 solutions=0
  n=299 s=3 m=12 p=13 leaves=2704156 solutions=1  (counts: 0 1 1 1 1 1 1 1 1 1 1 1 1)
  n=176 s=3 m=10 p=11 leaves=184756 solutions=1   (counts: 0 1 1 1 1 1 1 1 1 1 1)
  ```
- `python verify_obstructions.py`, `python verify_z382_obstruction.py`, `python z382_moment_analysis.py`: すべて PASS
- Q10 位数256検証:
  ```
  order256_quotient_obstruction.exe:  ALL QUOTIENT OBSTRUCTIONS VERIFIED
  order256_projection_obstruction.exe: ALL PROJECTION OBSTRUCTIONS VERIFIED
  ```
- `verify_group_basis.py`（既知正例）:
  ```
  group 4,2,2,2,2,2,2  A = 1,2,5,9,17,33,65,129,255  -> VERIFIED
  ```

## 注意

`Z_176`, `Z_299` の全探索は `cyclic_search.cpp` の厳密性に依存する。古い `cyclic_search.exe`（奇数個数制約の修正前）と区別するため、修正版を `cyclic_search_v2.exe` としてビルドして `Z_176` を再確認した（同一 nodes=204160）。`Z_299` は奇数 n のため当該修正の影響を受けない。
