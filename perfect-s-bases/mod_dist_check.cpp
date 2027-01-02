// Necessary local condition modulo a prime p | n for a perfect restricted
// s-basis A of size m in Z_n.  Let c_r = #{a in A : a = r (mod p)}.
// In F_p[x]/(x^p-1), the coefficients of
//   sum_{h=0}^s e_h(x^{a_1},...,x^{a_m})
// count subsets of size <= s in each residue class mod p, reduced mod p.
// Every residue class mod p occurs n/p times among the subset sums, so this
// polynomial must equal (n/p) * (1+x+...+x^{p-1}) mod p.
//
// This program enumerates all count vectors (c_0,...,c_{p-1}) with sum m and
// reports how many satisfy that necessary condition (and prints examples).
//
// Compile: g++ -O3 -std=c++17 mod_dist_check.cpp -o mod_dist_check.exe
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

static int N, S, M, P;
static int target[64];
static int binom[32][32];
static int cur[64];
static long long leaves = 0, solutions = 0;
static int maxPrint = 10;
static std::vector<std::vector<int>> examples;
static long long limitLeaves = -1;
static bool stopped = false;

// dp[h*p + r]: coefficient of y^h x^r modulo p
static void dfs(int r, int rem, int* dp) {
    if (stopped) return;
    if (P > 64 || S > 15) {
        std::fprintf(stderr, "p or s too large\n");
        std::exit(2);
    }
    if (r == P - 1) {
        int c = rem;
        cur[r] = c;
        ++leaves;
        if (limitLeaves > 0 && leaves > limitLeaves) { stopped = true; return; }
        int ndp[16 * 64];
        std::memcpy(ndp, dp, sizeof(int) * (S + 1) * P);
        // multiply by (1 + y x^r)^c truncated at y^S
        int maxk = std::min(c, S);
        // ascending h would reuse same factor multiple times; do descending in h
        // or use a fresh result. Use fresh copy ndp from dp and update descending h.
        int pw[16];
        for (int k = 0; k <= maxk; ++k) pw[k] = binom[c][k] % P;
        for (int h = S; h >= 1; --h) {
            for (int k = 1; k <= maxk && k <= h; ++k) {
                int ck = pw[k];
                if (!ck) continue;
                int shift = (int)((long long)r * k % P);
                for (int res = 0; res < P; ++res) {
                    int v = dp[(h - k) * P + res];
                    if (!v) continue;
                    int nr = res + shift;
                    if (nr >= P) nr -= P;
                    ndp[h * P + nr] = (ndp[h * P + nr] + v * ck) % P;
                }
            }
        }
        // check sum_h dp[h][res] == target[res] for all res
        bool ok = true;
        for (int res = 0; res < P && ok; ++res) {
            int acc = 0;
            for (int h = 0; h <= S; ++h) acc += ndp[h * P + res];
            if (acc % P != target[res]) ok = false;
        }
        if (ok) {
            ++solutions;
            if ((int)examples.size() < maxPrint)
                examples.emplace_back(cur, cur + P);
        }
        return;
    }
    int ndp[16 * 64];
    for (int c = 0; c <= rem; ++c) {
        cur[r] = c;
        std::memcpy(ndp, dp, sizeof(int) * (S + 1) * P);
        int maxk = std::min(c, S);
        int pw[16];
        for (int k = 0; k <= maxk; ++k) pw[k] = binom[c][k] % P;
        for (int h = S; h >= 1; --h) {
            for (int k = 1; k <= maxk && k <= h; ++k) {
                int ck = pw[k];
                if (!ck) continue;
                int shift = (int)((long long)r * k % P);
                for (int res = 0; res < P; ++res) {
                    int v = dp[(h - k) * P + res];
                    if (!v) continue;
                    int nr = res + shift;
                    if (nr >= P) nr -= P;
                    ndp[h * P + nr] = (ndp[h * P + nr] + v * ck) % P;
                }
            }
        }
        dfs(r + 1, rem - c, ndp);
        if (stopped) return;
    }
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::fprintf(stderr, "Usage: %s n s m p [maxLeaves] [maxPrint]\n", argv[0]);
        return 2;
    }
    N = std::atoi(argv[1]);
    S = std::atoi(argv[2]);
    M = std::atoi(argv[3]);
    P = std::atoi(argv[4]);
    if (argc >= 6) limitLeaves = std::atoll(argv[5]);
    if (argc >= 7) maxPrint = std::atoi(argv[6]);
    if (N % P != 0) {
        std::fprintf(stderr, "p must divide n\n");
        return 2;
    }
    for (int i = 0; i < 32; ++i) {
        binom[i][0] = binom[i][i] = 1;
        for (int j = 1; j < i; ++j) binom[i][j] = binom[i - 1][j - 1] + binom[i - 1][j];
    }
    int c = (N / P) % P;
    for (int r = 0; r < P; ++r) target[r] = c;
    int dp[16 * 64] = {};
    dp[0] = 1; // y^0 x^0
    dfs(0, M, dp);
    std::printf("n=%d s=%d m=%d p=%d leaves=%lld solutions=%lld%s\n",
                N, S, M, P, leaves, solutions, stopped ? " (STOPPED)" : "");
    for (auto& ex : examples) {
        std::printf("counts:");
        for (int x : ex) std::printf(" %d", x);
        std::printf("\n");
    }
    return 0;
}
