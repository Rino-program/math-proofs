// Exact search for perfect restricted s-bases in cyclic groups Z_n.
//
// A subset A of Z_n, |A| = m, is a perfect restricted s-basis iff the
// sum_{h=0}^s C(m,h) subset sums of size at most s are all distinct mod n.
// Necessarily n = sum_{h=0}^s C(m,h).
//
// Symmetry: a basis generates Z_n, so it contains a unit u.  Multiplication
// by u^{-1} is an automorphism of Z_n, hence we may assume 1 in A.  Elements
// of A are then generated in increasing order.
//
// Main pruning / speedups:
//  * Incremental bitset layers B_h (h-subsets sums) and unions O, U, V.
//  * Exact necessary list L of all valid next elements (valid singletons).
//  * Sum congruence T * sum(A) = n(n-1)/2 (mod n), T = sum_{j<s} C(m-1,j).
//  * Pair compatibility theorem (see SEARCH_NOTES.md): for x,y already valid
//    singletons over a valid partial A,
//       A + {x,y} valid  <=>  x-y not in U-U  and  x+y not in O-V.
//    This gives an O(1) edge test and reduces completion to an r-clique
//    check in that graph.
//  * Bitset clique check (Tomita coloring bound) for candidate lists up to
//    128; child candidate lists are extracted directly from the graph.
//  * Final element is forced by the sum congruence (mod n/gcd(T,n)).
//
// Compile: g++ -O3 -std=c++17 cyclic_search.cpp -o cyclic_search.exe

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

namespace {

constexpr int MAXS = 10;
constexpr int MAXW = 16;          // supports n <= 1024
constexpr int MAXDEPTH = 32;      // supports m <= 31
constexpr int MAXN = 1024;
constexpr int MAXLCLIQUE = 128;

struct State {
    uint64_t B[MAXS + 1][MAXW];
    uint64_t O[MAXW];
    uint64_t U[MAXW]; // union of B_0 .. B_{s-1}
    uint64_t V[MAXW]; // union of B_0 .. B_{s-2} (empty if s == 1)
};

struct Bits128 {
    uint64_t lo = 0, hi = 0;
};

inline bool empty128(Bits128 p) { return (p.lo | p.hi) == 0; }
inline int popc128(Bits128 p) {
    return __builtin_popcountll(p.lo) + __builtin_popcountll(p.hi);
}
inline int ctz128(Bits128 p) {
    if (p.lo) return __builtin_ctzll(p.lo);
    return 64 + __builtin_ctzll(p.hi);
}
inline void clearbit128(Bits128& p, int v) {
    if (v < 64) p.lo &= ~(1ULL << v);
    else p.hi &= ~(1ULL << (v - 64));
}
inline bool testbit128(Bits128 p, int v) {
    if (v < 64) return (p.lo >> v) & 1ULL;
    return (p.hi >> (v - 64)) & 1ULL;
}
inline void setbit128(Bits128& p, int v) {
    if (v < 64) p.lo |= 1ULL << v;
    else p.hi |= 1ULL << (v - 64);
}

long long comb_ll(int n, int k) {
    if (k < 0 || k > n) return 0;
    k = std::min(k, n - k);
    long long r = 1;
    for (int i = 1; i <= k; ++i) {
        r = r * (n - k + i) / i;
    }
    return r;
}

long long ext_gcd(long long a, long long b, long long& x, long long& y) {
    if (b == 0) { x = 1; y = 0; return a; }
    long long x1, y1;
    long long g = ext_gcd(b, a % b, x1, y1);
    x = y1;
    y = x1 - (a / b) * y1;
    return g;
}

long long mod_inv(long long a, long long mod) {
    if (mod == 1) return 0;
    a %= mod;
    if (a < 0) a += mod;
    long long x, y;
    long long g = ext_gcd(a, mod, x, y);
    (void)g; // caller ensures gcd == 1
    x %= mod;
    if (x < 0) x += mod;
    return x;
}

class Solver {
public:
    int n = 0, s = 0, m = 0;
    int W = 0;
    uint64_t lastMask = ~0ULL;

    long long M = 1;          // modulus n / gcd(T,n)
    long long targetSum = 0;  // required sum(A) mod M

    // Optional necessary residue-count quota modulo a prime p | n.
    bool useQuota = false;
    int quotaP = 0;
    int quota[64] = {};
    int used[64] = {};

    // For even n, the exact number of odd subset sums is n/2.  If o is the
    // number of odd elements of A, this depends only on o, m, s.
    bool useOddConstraint = false;
    bool allowedOdd[64] = {};

    State st[MAXDEPTH];
    uint64_t Dset[MAXDEPTH][MAXW];
    uint64_t Fset[MAXDEPTH][MAXW];

    int L[MAXDEPTH][MAXN];
    int Llen[MAXDEPTH] = {};
    int chosen[MAXDEPTH] = {};

    Bits128 adj[MAXDEPTH][MAXLCLIQUE];

    long long nodes = 0;
    long long edgeTests = 0;
    long long cliqueCalls = 0;
    long long timeLimitMs = 0;
    std::chrono::steady_clock::time_point startTime;
    bool timedOut = false;
    bool found = false;

    void copy_active_state(const State& src, State& dst) {
        for (int h = 0; h <= s; ++h)
            std::memcpy(dst.B[h], src.B[h], sizeof(uint64_t) * W);
        std::memcpy(dst.O, src.O, sizeof(uint64_t) * W);
        std::memcpy(dst.U, src.U, sizeof(uint64_t) * W);
        std::memcpy(dst.V, src.V, sizeof(uint64_t) * W);
    }

    // dst = cyclic left rotation of src by x bits, on n bits.
    inline void rot_left(const uint64_t* src, int x, uint64_t* dst) const {
        if (x == 0) {
            for (int w = 0; w < W; ++w) dst[w] = src[w];
            return;
        }
        int ws = x >> 6, bs = x & 63;
        for (int w = 0; w < W; ++w) {
            int sw = w - ws;
            uint64_t v = 0;
            if (sw >= 0) {
                v = src[sw] << bs;
                if (bs && sw - 1 >= 0) v |= src[sw - 1] >> (64 - bs);
            }
            dst[w] = v;
        }
        int y = n - x;
        int ws2 = y >> 6, bs2 = y & 63;
        for (int w = 0; w < W; ++w) {
            int sw = w + ws2;
            uint64_t v = 0;
            if (sw < W) {
                v = src[sw] >> bs2;
                if (bs2 && sw + 1 < W) v |= src[sw + 1] << (64 - bs2);
            }
            dst[w] |= v;
        }
        dst[W - 1] &= lastMask;
    }

    // Test whether x can be added to the partial state (collision check).
    bool can_add(const State& cur, int x) const {
        uint64_t R[MAXW];
        rot_left(cur.O, n - x, R); // bit y of R = O[y+x]
        for (int w = 0; w < W; ++w) {
            if (R[w] & cur.U[w]) return false;
        }
        return true;
    }

    // Apply addition of x (assumed valid) to src, writing result to dst.
    void apply_add(const State& src, State& dst, int x) {
        copy_active_state(src, dst);
        uint64_t tmp[MAXW];
        for (int h = 1; h <= s; ++h) {
            rot_left(src.B[h - 1], x, tmp);
            for (int w = 0; w < W; ++w) dst.B[h][w] |= tmp[w];
            for (int w = 0; w < W; ++w) dst.O[w] |= tmp[w];
            if (h <= s - 1)
                for (int w = 0; w < W; ++w) dst.U[w] |= tmp[w];
            if (h <= s - 2)
                for (int w = 0; w < W; ++w) dst.V[w] |= tmp[w];
        }
    }

    // out = A - B = {a - b mod n : a in A, b in B}, for bitsets A, B.
    void build_diff(const uint64_t* A, const uint64_t* B, uint64_t* out) {
        for (int w = 0; w < W; ++w) out[w] = 0;
        uint64_t tmp[MAXW];
        for (int wb = 0; wb < W; ++wb) {
            uint64_t bits = B[wb];
            while (bits) {
                int b = (wb << 6) + __builtin_ctzll(bits);
                bits &= bits - 1;
                if (b >= n) continue;
                int shift = (n - b) % n;
                if (shift == 0) {
                    for (int w = 0; w < W; ++w) out[w] |= A[w];
                } else {
                    rot_left(A, shift, tmp);
                    for (int w = 0; w < W; ++w) out[w] |= tmp[w];
                }
            }
        }
        out[W - 1] &= lastMask;
    }

    inline bool edge_ok(int x, int y, const uint64_t* D, const uint64_t* F) {
        ++edgeTests;
        int diff = x - y;
        if (diff < 0) diff += n;
        if ((D[diff >> 6] >> (diff & 63)) & 1ULL) return false;
        int sum = x + y;
        if (sum >= n) sum -= n;
        if ((F[sum >> 6] >> (sum & 63)) & 1ULL) return false;
        return true;
    }

    bool range_feasible(const int* list, int l, int r, long long need) const {
        if (r > l) return false;
        if (M == 1) return true;
        long long minSum = 0, maxSum = 0;
        for (int i = 0; i < r; ++i) minSum += list[i];
        for (int i = l - r; i < l; ++i) maxSum += list[i];
        long long off = (need - (minSum % M)) % M;
        if (off < 0) off += M;
        return minSum + off <= maxSum;
    }

    // Necessary condition that r elements can be selected from list and still
    // meet the residue quotas (used[] already includes the current prefix).
    bool quota_feasible(const int* list, int l, int r) const {
        if (!useQuota) return true;
        int avail[64] = {};
        for (int i = 0; i < l; ++i) ++avail[list[i] % quotaP];
        for (int q = 0; q < quotaP; ++q) {
            int rem = quota[q] - used[q];
            if (rem < 0) return false;
            if (avail[q] < rem) return false;
        }
        return true;
    }

    // Parity of the sum is the parity of the number of odd chosen elements.
    bool parity_feasible(const int* list, int l, int r, long long need) const {
        if ((M & 1LL) != 0) return true;
        int neededParity = (int)(need & 1LL);
        int odd = 0;
        for (int i = 0; i < l; ++i) odd += (list[i] & 1);
        int even = l - odd;
        int lo = std::max(0, r - even);
        int hi = std::min(r, odd);
        if (lo > hi) return false;
        if (lo == hi) return (lo & 1) == neededParity;
        return true; // at least two consecutive integers contain both parities
    }

    bool clique_rec(Bits128 P, int depth, const Bits128* adjRow, int target) {
        if (depth + popc128(P) < target) return false;
        if (depth == target) return true;
        // Greedy coloring of P, ordered by increasing color.
        int order[MAXLCLIQUE];
        int colors[MAXLCLIQUE];
        int cnt = 0;
        int color = 0;
        Bits128 rem = P;
        while (!empty128(rem)) {
            ++color;
            Bits128 q = rem;
            while (!empty128(q)) {
                int v = ctz128(q);
                clearbit128(q, v);
                clearbit128(rem, v);
                q.lo &= ~adjRow[v].lo;
                q.hi &= ~adjRow[v].hi;
                order[cnt] = v;
                colors[cnt] = color;
                ++cnt;
            }
        }
        for (int idx = cnt - 1; idx >= 0; --idx) {
            if (depth + colors[idx] < target) return false;
            int v = order[idx];
            Bits128 np;
            np.lo = P.lo & adjRow[v].lo;
            np.hi = P.hi & adjRow[v].hi;
            if (depth + 1 >= target) return true;
            if (popc128(np) >= target - depth - 1) {
                if (clique_rec(np, depth + 1, adjRow, target)) return true;
            }
            clearbit128(P, v);
        }
        return false;
    }

    bool clique_exists(int k, int l, int target) {
        ++cliqueCalls;
        Bits128 P;
        if (l <= 64) {
            P.lo = (l == 64) ? ~0ULL : ((1ULL << l) - 1);
            P.hi = 0;
        } else {
            P.lo = ~0ULL;
            int rem = l - 64;
            P.hi = (rem == 64) ? ~0ULL : ((1ULL << rem) - 1);
        }
        return clique_rec(P, 0, adj[k], target);
    }

    void build_graph(int k, int l) {
        for (int i = 0; i < l; ++i) adj[k][i] = Bits128{};
        for (int i = 0; i < l; ++i) {
            int xi = L[k][i];
            for (int j = i + 1; j < l; ++j) {
                if (edge_ok(xi, L[k][j], Dset[k], Fset[k])) {
                    setbit128(adj[k][i], j);
                    setbit128(adj[k][j], i);
                }
            }
        }
    }

    bool dfs(int k, long long sumA, int oddUsed) {
        ++nodes;
        if (timedOut) return false;
        if (timeLimitMs > 0 && (nodes & 0xFFFFFLL) == 0) {
            auto now = std::chrono::steady_clock::now();
            long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(now - startTime).count();
            if (ms > timeLimitMs) { timedOut = true; return false; }
        }

        int r = m - k;
        if (r == 0) {
            found = true;
            return true;
        }
        int l = Llen[k];
        if (l < r) return false;

        if (useOddConstraint) {
            int oddAvail = 0;
            for (int i = 0; i < l; ++i) oddAvail += (L[k][i] & 1);
            int evenAvail = l - oddAvail;
            int lo = std::max(0, r - evenAvail);
            int hi = std::min(r, oddAvail);
            bool possible = false;
            for (int o = 0; o <= m; ++o) {
                if (!allowedOdd[o]) continue;
                int needOdd = o - oddUsed;
                if (needOdd >= lo && needOdd <= hi) { possible = true; break; }
            }
            if (!possible) return false;
        }

        long long need = (targetSum - (sumA % M)) % M;
        if (need < 0) need += M;

        if (r == 1) {
            for (int i = 0; i < l; ++i) {
                int x = L[k][i];
                if (useQuota && used[x % quotaP] >= quota[x % quotaP]) continue;
                if (useOddConstraint && !allowedOdd[oddUsed + (x & 1)]) continue;
                if (M == 1 || (x % M) == need) {
                    chosen[k] = x;
                    found = true;
                    return true;
                }
            }
            return false;
        }

        if (!range_feasible(L[k], l, r, need)) return false;
        if (!parity_feasible(L[k], l, r, need)) return false;
        if (!quota_feasible(L[k], l, r)) return false;

        // Difference sets for the pair-compatibility graph.
        build_diff(st[k].U, st[k].U, Dset[k]);
        build_diff(st[k].O, st[k].V, Fset[k]);

        bool haveGraph = false;
        if (l <= MAXLCLIQUE) {
            build_graph(k, l);
            haveGraph = true;
            if (!clique_exists(k, l, r)) return false;
        }

        int lastI = l - r; // need r-1 further elements after x
        for (int i = 0; i <= lastI; ++i) {
            int x = L[k][i];
            int resx = useQuota ? (x % quotaP) : 0;
            if (useQuota && used[resx] >= quota[resx]) continue;
            if (useQuota) ++used[resx];
            bool skip = false;

            int clen = 0;
            if (haveGraph) {
                Bits128 b = adj[k][i];
                // keep only indices > i
                if (i < 63) {
                    b.lo &= (~0ULL) << (i + 1);
                } else if (i == 63) {
                    b.lo = 0;
                    // all hi bits remain
                } else {
                    b.lo = 0;
                    int sh = i - 63; // keep hi bits >= i+1-64 = i-63
                    if (sh >= 64) b.hi = 0;
                    else b.hi &= (~0ULL) << sh;
                }
                while (!empty128(b)) {
                    int j = ctz128(b);
                    clearbit128(b, j);
                    int y = L[k][j];
                    if (useQuota && used[y % quotaP] >= quota[y % quotaP]) continue;
                    L[k + 1][clen++] = y;
                }
            } else {
                for (int j = i + 1; j < l; ++j) {
                    int y = L[k][j];
                    if (useQuota && used[y % quotaP] >= quota[y % quotaP]) continue;
                    if (edge_ok(x, y, Dset[k], Fset[k])) {
                        L[k + 1][clen++] = y;
                    }
                }
            }
            if (clen < r - 1) skip = true;

            long long sum2 = sumA + x;
            long long need2 = 0;
            if (!skip) {
                need2 = (targetSum - (sum2 % M)) % M;
                if (need2 < 0) need2 += M;
                if (!range_feasible(L[k + 1], clen, r - 1, need2)) skip = true;
                else if (!parity_feasible(L[k + 1], clen, r - 1, need2)) skip = true;
                else if (!quota_feasible(L[k + 1], clen, r - 1)) skip = true;
            }

            bool got = false;
            if (!skip) {
                apply_add(st[k], st[k + 1], x);
                Llen[k + 1] = clen;
                chosen[k] = x;
                got = dfs(k + 1, sum2, oddUsed + (x & 1));
            }
            if (useQuota) --used[resx];
            if (got) return true;
            if (timedOut) return false;
        }
        return false;
    }

    void configure_quota(int p, const std::vector<int>& counts) {
        useQuota = (p > 0);
        quotaP = p;
        std::memset(quota, 0, sizeof(quota));
        for (int i = 0; i < (int)counts.size() && i < 64; ++i) quota[i] = counts[i];
    }

    // Returns 0 = no basis, 1 = basis found, 2 = timeout, 3 = linear obstruction.
    int solve(int n_, int s_, int m_, long long limitMs) {
        n = n_; s = s_; m = m_;
        W = (n + 63) / 64;
        lastMask = (n % 64 == 0) ? ~0ULL : ((1ULL << (n % 64)) - 1);
        timeLimitMs = limitMs;
        startTime = std::chrono::steady_clock::now();
        nodes = edgeTests = cliqueCalls = 0;
        timedOut = false;
        found = false;
        std::memset(st, 0, sizeof(st));
        std::memset(Llen, 0, sizeof(Llen));
        std::memset(chosen, 0, sizeof(chosen));
        std::memset(used, 0, sizeof(used));
        if (useQuota) {
            if (quotaP <= 0 || quotaP > 64 || n % quotaP != 0) {
                std::fprintf(stderr, "ERROR: invalid quota prime\n");
                return -1;
            }
            int qsum = 0;
            for (int q = 0; q < quotaP; ++q) qsum += quota[q];
            if (qsum != m) {
                std::fprintf(stderr, "ERROR: quota counts sum %d != m=%d\n", qsum, m);
                return -1;
            }
            if (quota[1 % quotaP] <= 0) return 0; // 1 is forced and quota is 0
            used[1 % quotaP] = 1;
        }

        // Verify cardinality condition.
        long long total = 0;
        for (int h = 0; h <= s; ++h) total += comb_ll(m, h);
        if (total != n) {
            std::fprintf(stderr, "ERROR: sum C(%d,h) h<=%d = %lld != n=%d\n",
                         m, s, total, n);
            return -1;
        }
        if (n > MAXN || W > MAXW || s > MAXS || m >= MAXDEPTH) {
            std::fprintf(stderr, "ERROR: parameters exceed compiled limits\n");
            return -1;
        }

        // Sum congruence precheck and target.
        long long T = 0;
        for (int j = 0; j <= s - 1; ++j) T += comb_ll(m - 1, j);
        long long R = (long long)n * (n - 1) / 2;
        long long g = std::gcd(T, (long long)n);
        if (R % g != 0) {
            std::fprintf(stderr,
                "LINEAR_OBSTRUCTION: gcd(T,n)=%lld with T=%lld does not divide n(n-1)/2=%lld\n",
                g, T, R);
            return 3;
        }
        M = n / g;
        if (M == 1) {
            targetSum = 0;
        } else {
            long long inv = mod_inv((T / g) % M, M);
            targetSum = ((R / g) % M) * inv % M;
        }

        // Exact parity-count obstruction for even n.
        useOddConstraint = false;
        std::memset(allowedOdd, 0, sizeof(allowedOdd));
        if (n % 2 == 0) {
            bool any = false;
            for (int o = 0; o <= m; ++o) {
                int e = m - o;
                long long oddCnt = 0;
                for (int h = 0; h <= s; ++h) {
                    for (int i = (h - e > 0 ? h - e : 0); i <= (h < o ? h : o); ++i) {
                        if (i & 1) oddCnt += comb_ll(o, i) * comb_ll(e, h - i);
                    }
                }
                if (oddCnt == n / 2) { allowedOdd[o] = true; any = true; }
            }
            if (!any) {
                std::fprintf(stderr,
                    "PARITY_OBSTRUCTION: no odd-element count o gives n/2=%d odd subset sums\n",
                    n / 2);
                return 4;
            }
            useOddConstraint = true;
        }

        // Empty partial state (k=0), then add 1 (normalization).
        State& init = st[0];
        init.B[0][0] = 1ULL;
        init.O[0] = 1ULL;
        init.U[0] = 1ULL;             // s >= 1, so B_0 is in U
        if (s >= 2) init.V[0] = 1ULL; // B_0 is in V iff s >= 2
        apply_add(st[0], st[1], 1);
        chosen[0] = 1;

        // Root candidate list: all x in [2, n-1] valid against {1}.
        if (useQuota && used[1 % quotaP] > quota[1 % quotaP]) return 0;
        int l1 = 0;
        for (int x = 2; x < n; ++x) {
            if (useQuota && used[x % quotaP] >= quota[x % quotaP]) continue;
            if (can_add(st[1], x)) L[1][l1++] = x;
        }
        Llen[1] = l1;

        bool ok = dfs(1, 1, 1); // 1 is odd
        if (timedOut) return 2;
        return ok ? 1 : 0;
    }
};

Solver solver;

} // namespace

int main(int argc, char** argv) {
    int n = 0, s = 0, m = 0;
    double timeLimit = 0.0;
    int quotaPrime = 0;
    std::string quotaCountsStr;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto nextVal = [&](const char* name) -> std::string {
            if (i + 1 >= argc) {
                std::fprintf(stderr, "missing value for %s\n", name);
                std::exit(2);
            }
            return argv[++i];
        };
        if (arg == "--n") n = std::stoi(nextVal("--n"));
        else if (arg == "--s") s = std::stoi(nextVal("--s"));
        else if (arg == "--m") m = std::stoi(nextVal("--m"));
        else if (arg == "--time") timeLimit = std::stod(nextVal("--time"));
        else if (arg == "--quota-prime") quotaPrime = std::stoi(nextVal("--quota-prime"));
        else if (arg == "--quota-counts") quotaCountsStr = nextVal("--quota-counts");
        else {
            std::fprintf(stderr,
                "Usage: %s --n N --s S --m M [--time seconds]\n"
                "          [--quota-prime P --quota-counts c0,c1,...]\n", argv[0]);
            return 2;
        }
    }
    if (n <= 0 || s <= 0 || m <= 0) {
        std::fprintf(stderr,
            "Usage: %s --n N --s S --m M [--time seconds]\n"
            "          [--quota-prime P --quota-counts c0,c1,...]\n", argv[0]);
        return 2;
    }
    if (quotaPrime > 0) {
        if (quotaCountsStr.empty()) {
            std::fprintf(stderr, "ERROR: --quota-prime requires --quota-counts\n");
            return 2;
        }
        std::vector<int> counts;
        std::string token;
        for (char ch : quotaCountsStr) {
            if (ch == ',') {
                if (!token.empty()) { counts.push_back(std::stoi(token)); token.clear(); }
            } else if (ch != ' ') {
                token.push_back(ch);
            }
        }
        if (!token.empty()) counts.push_back(std::stoi(token));
        solver.configure_quota(quotaPrime, counts);
    }

    auto t0 = std::chrono::steady_clock::now();
    long long limitMs = (timeLimit > 0.0) ? (long long)(timeLimit * 1000.0) : 0;
    int status = solver.solve(n, s, m, limitMs);
    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();

    const char* statusName = "UNKNOWN";
    if (status == 0) statusName = "NO_BASIS";
    else if (status == 1) statusName = "FOUND";
    else if (status == 2) statusName = "TIMEOUT";
    else if (status == 3) statusName = "LINEAR_OBSTRUCTION";
    else if (status == 4) statusName = "PARITY_OBSTRUCTION";
    else statusName = "ERROR";

    std::printf("n=%d s=%d m=%d status=%s time=%.4fs nodes=%lld edge_tests=%lld clique_calls=%lld\n",
                n, s, m, statusName, sec, solver.nodes, solver.edgeTests, solver.cliqueCalls);
    if (status == 1) {
        std::printf("A");
        for (int i = 0; i < m; ++i) std::printf(" %d", solver.chosen[i]);
        std::printf("\n");
    }
    // Exit code only reflects whether a basis exists / obstruction, not timeout.
    if (status == 0 || status == 3 || status == 4) return 0;
    if (status == 1) return 0;
    if (status == 2) return 3;
    return 1;
}
