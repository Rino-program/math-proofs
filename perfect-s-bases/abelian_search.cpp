// Exact search for perfect restricted s-bases in finite abelian 2-groups.
//
// Group input: --group o0,o1,... where the group is Z_{o0} x Z_{o1} x ...
// (each oi a power of two, product N <= 256).  Elements are encoded by mixed-radix
// coordinates with coordinate 0 varying fastest:
//    idx = x0 + o0*x1 + o0*o1*x2 + ...
// For example --group 4,2,2,2,2,2,2 is Z_4 x Z_2^6 (order 256).
//
// Necessary condition: N = sum_{h=0}^s C(m,h).
// A subset A of size m is a perfect restricted s-basis iff the subset sums of
// size <= s are all distinct (then they cover G).
//
// Symmetry reduction:
//  * A must generate G, so it contains an element of maximal order.  Aut(G)
//    acts transitively on elements of maximal order in a finite abelian
//    p-group; hence we may fix the first chosen element to the standard
//    generator (1,0,...,0) of a largest cyclic factor.  (Option --no-normalize
//    disables this and searches all sets in increasing element order.)
//  * If G is elementary abelian (all factor orders 2), A spans G/2G, so A
//    contains an ordered basis of size r=#factors.  GL(r,2) is transitive on
//    ordered bases, so we fix a basis to e_0,...,e_{r-1}; only the remaining
//    m-r elements are enumerated.  This is exact.
//  * The remaining elements are enumerated in increasing encoded index.
//
// Exact pruning / necessary conditions:
//  * Incremental layers B_h of h-subset sums (h<=s) and O,U,V (unions up to
//    s, s-1, s-2).
//  * Exact candidate list L of all valid next elements.  x is valid iff
//    x is not in O-U, computed as a difference bitset once per node.
//  * Pair compatibility theorem in any abelian group: for x,y already valid
//    singletons, A+{x,y} is valid iff x-y not in U-U and x+y not in O-V.
//    Completion with r elements is an r-clique in this graph; bitset Tomita
//    coloring check plus adjacency extraction of child lists.
//  * Linear sum congruence: T * sum(A) = sum_{g in G} g, where
//    T = sum_{j=0}^{s-1} C(m-1,j).  Since T is odd (m=2s+1 here), the total
//    sum of A is fixed, and the last element is forced.
//  * Full-subset / character cover condition.  In a valid basis the 2^m
//    subset sums (all sizes) cover every group element exactly twice, because
//    sizes >= s+1 are complements of sizes <= s.  Hence in the group ring
//       prod_{a in A} (1 + x^a) = 2 * sum_{g in G} x^g.
//    Evaluating at every nontrivial character chi gives
//       prod_{a in A} (1 + chi(a)) = 0,
//    i.e. for every nontrivial chi there is a in A with chi(a) = -1.
//    The solver tracks the uncovered characters of the dual group and prunes
//    whenever the remaining candidate list cannot cover them in the remaining
//    slots (availability and a counting bound; exact at the leaf).
//  * Optional --fullcap enforces that no sum appears more than twice among
//    all subset sums of the current prefix (necessary by the same identity).
//
// Compile: g++ -O3 -std=c++17 abelian_search.cpp -o abelian_search.exe

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <string>
#include <vector>

namespace {

constexpr int MAXN = 256;
constexpr int MAXW = 4; // 256 bits
constexpr int MAXS = 8;
constexpr int MAXM = 32;
constexpr int MAXDEPTH = MAXM + 2;
constexpr int MAXL = MAXN;
constexpr int MAXFACT = 8;

struct Bits {
    uint64_t w[MAXW];
};

inline void bitsClear(Bits& a) {
    for (int i = 0; i < MAXW; ++i) a.w[i] = 0;
}
inline bool bitsEmpty(const Bits& a) {
    return (a.w[0] | a.w[1] | a.w[2] | a.w[3]) == 0;
}
inline int bitsPop(const Bits& a) {
    return __builtin_popcountll(a.w[0]) + __builtin_popcountll(a.w[1]) +
           __builtin_popcountll(a.w[2]) + __builtin_popcountll(a.w[3]);
}
inline int bitsCtz(const Bits& a) {
    for (int i = 0; i < MAXW; ++i)
        if (a.w[i]) return i * 64 + __builtin_ctzll(a.w[i]);
    return -1;
}
inline void bitsSet(Bits& a, int v) { a.w[v >> 6] |= (1ULL << (v & 63)); }
inline void bitsClearBit(Bits& a, int v) { a.w[v >> 6] &= ~(1ULL << (v & 63)); }
inline bool bitsTest(const Bits& a, int v) {
    return (a.w[v >> 6] >> (v & 63)) & 1ULL;
}
inline void bitsOr(Bits& a, const Bits& b) {
    for (int i = 0; i < MAXW; ++i) a.w[i] |= b.w[i];
}
inline void bitsAnd(Bits& a, const Bits& b) {
    for (int i = 0; i < MAXW; ++i) a.w[i] &= b.w[i];
}
inline void bitsAndNot(Bits& a, const Bits& b) { // a = a & ~b
    for (int i = 0; i < MAXW; ++i) a.w[i] &= ~b.w[i];
}
inline bool bitsDisjoint(const Bits& a, const Bits& b) {
    return ((a.w[0] & b.w[0]) | (a.w[1] & b.w[1]) |
            (a.w[2] & b.w[2]) | (a.w[3] & b.w[3])) == 0;
}

long long comb_ll(int n, int k) {
    if (k < 0 || k > n) return 0;
    k = std::min(k, n - k);
    long long r = 1;
    for (int i = 1; i <= k; ++i) r = r * (n - k + i) / i;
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
    (void)g;
    x %= mod;
    if (x < 0) x += mod;
    return x;
}

struct State {
    Bits B[MAXS + 1];
    Bits O, U, V;
    Bits all1, all2; // all subset sums: count>=1, count>=2 (optional tracking)
};

class Solver {
public:
    int n = 0, s = 0, m = 0;
    int rfac = 0;
    int ord[MAXFACT] = {};
    int stride[MAXFACT] = {};
    int coord[MAXN][MAXFACT] = {};
    int addT[MAXN][MAXN] = {};
    int negT[MAXN] = {};
    int orderEl[MAXN] = {};
    bool elementary = false;

    int Tcoef = 0;
    int targetSum = 0;
    int sumGVal = 0;
    int Teq = 0;
    bool linearUnique = false;

    Bits Hmask[MAXN];
    Bits allNonzero;

    bool useFullCap = false;

    // CLI-controlled normalization
    bool normalize = true;

    State st[MAXDEPTH];
    Bits Dset[MAXDEPTH]; // U-U
    Bits Eset[MAXDEPTH]; // O-V
    Bits uncov[MAXDEPTH];
    int L[MAXDEPTH][MAXL];
    int Llen[MAXDEPTH] = {};
    int chosen[MAXM] = {};
    int startDepth = 0;

    std::vector<std::vector<int>> stabGens; // permutations of 0..n-1 fixing max generator
    std::vector<int> orbitReps;

    // clique graph per search depth (recursive calls overwrite deeper levels)
    Bits adj[MAXDEPTH][MAXL];

    long long nodes = 0;
    long long edges = 0;
    long long cliqueCalls = 0;
    long long coverPrunes = 0;
    long long fullcapPrunes = 0;
    long long timeLimitMs = 0;
    std::chrono::steady_clock::time_point startTime;
    bool timedOut = false;
    bool found = false;

    void buildGroup(const std::vector<int>& orders) {
        // Sort cyclic factors by decreasing order (invariant factor exponents).
        std::vector<int> o = orders;
        std::sort(o.begin(), o.end(), std::greater<int>());
        rfac = (int)o.size();
        n = 1;
        for (int i = 0; i < rfac; ++i) {
            ord[i] = o[i];
            stride[i] = n;
            n *= o[i];
        }
        for (int x = 0; x < n; ++x) {
            int t = x;
            for (int i = 0; i < rfac; ++i) {
                coord[x][i] = t % ord[i];
                t /= ord[i];
            }
        }
        for (int a = 0; a < n; ++a) {
            for (int b = 0; b < n; ++b) {
                int idx = 0;
                for (int i = 0; i < rfac; ++i) {
                    int c = coord[a][i] + coord[b][i];
                    if (c >= ord[i]) c -= ord[i];
                    idx += c * stride[i];
                }
                addT[a][b] = idx;
            }
        }
        for (int a = 0; a < n; ++a) {
            for (int b = 0; b < n; ++b) {
                if (addT[a][b] == 0) { negT[a] = b; break; }
            }
        }
        for (int a = 0; a < n; ++a) {
            if (a == 0) { orderEl[a] = 1; continue; }
            int x = 0, k = 0;
            do { x = addT[x][a]; ++k; } while (x != 0);
            orderEl[a] = k;
        }
        elementary = true;
        for (int i = 0; i < rfac; ++i) if (ord[i] != 2) elementary = false;
    }

    int addEl(int a, int b) const { return addT[a][b]; }
    int subEl(int a, int b) const { return addT[a][negT[b]]; }
    int mulEl(int k, int a) const {
        int idx = 0;
        for (int i = 0; i < rfac; ++i) {
            int c = (int)(((long long)k * coord[a][i]) % ord[i]);
            idx += c * stride[i];
        }
        return idx;
    }

    void buildCharacterMasks() {
        int Lexp = 1;
        for (int i = 0; i < rfac; ++i) Lexp = std::max(Lexp, ord[i]);
        int scale[MAXFACT];
        for (int i = 0; i < rfac; ++i) scale[i] = Lexp / ord[i];
        for (int x = 0; x < n; ++x) bitsClear(Hmask[x]);
        int half = Lexp / 2;
        for (int x = 0; x < n; ++x) {
            for (int u = 1; u < n; ++u) {
                long long acc = 0;
                for (int i = 0; i < rfac; ++i) {
                    acc += (long long)coord[u][i] * coord[x][i] * scale[i];
                }
                int val = (int)(acc % Lexp);
                if (val == half) bitsSet(Hmask[x], u);
            }
        }
        bitsClear(allNonzero);
        for (int u = 1; u < n; ++u) bitsSet(allNonzero, u);
    }

    void addGeneratorPerm(const int* perm) {
        std::vector<int> p(n);
        for (int x = 0; x < n; ++x) p[x] = perm[x];
        stabGens.push_back(std::move(p));
    }

    // Generators of a subgroup of Aut(G) fixing the standard maximal-order
    // generator e_0 = (1,0,...,0).
    void buildStabilizerOrbits() {
        stabGens.clear();
        orbitReps.clear();
        int tmp[MAXN];
        // Sign and unit-5 scalings on coordinates i >= 1.
        for (int i = 1; i < rfac; ++i) {
            if (ord[i] > 2) {
                for (int x = 0; x < n; ++x) {
                    int idx = 0;
                    for (int j = 0; j < rfac; ++j) {
                        int c = coord[x][j];
                        if (j == i) c = (ord[i] - c) % ord[i];
                        idx += c * stride[j];
                    }
                    tmp[x] = idx;
                }
                addGeneratorPerm(tmp);
            }
            if (ord[i] >= 8) {
                for (int x = 0; x < n; ++x) {
                    int idx = 0;
                    for (int j = 0; j < rfac; ++j) {
                        int c = coord[x][j];
                        if (j == i) c = (5 * c) % ord[i];
                        idx += c * stride[j];
                    }
                    tmp[x] = idx;
                }
                addGeneratorPerm(tmp);
            }
        }
        // Elementary transvections e_j -> e_j + c e_i, source j >= 1.
        for (int i = 0; i < rfac; ++i) {
            for (int j = 1; j < rfac; ++j) {
                if (i == j) continue;
                int gi = std::gcd(ord[i], ord[j]);
                int c = ord[i] / gi; // minimal valid coefficient
                if (c >= ord[i]) continue;
                for (int x = 0; x < n; ++x) {
                    int idx = 0;
                    for (int k = 0; k < rfac; ++k) {
                        int v = coord[x][k];
                        if (k == i) {
                            v = (v + (long long)c * coord[x][j]) % ord[i];
                        }
                        idx += v * stride[k];
                    }
                    tmp[x] = idx;
                }
                addGeneratorPerm(tmp);
            }
        }
        // Permutations of equal-order coordinates i,j >= 1.
        for (int i = 1; i < rfac; ++i) {
            for (int j = i + 1; j < rfac; ++j) {
                if (ord[i] != ord[j]) continue;
                for (int x = 0; x < n; ++x) {
                    int idx = 0;
                    for (int k = 0; k < rfac; ++k) {
                        int v = coord[x][k];
                        if (k == i) v = coord[x][j];
                        else if (k == j) v = coord[x][i];
                        idx += v * stride[k];
                    }
                    tmp[x] = idx;
                }
                addGeneratorPerm(tmp);
            }
        }
        // Orbit decomposition under the generated group.
        std::vector<char> vis(n, 0);
        for (int s0 = 0; s0 < n; ++s0) {
            if (vis[s0]) continue;
            orbitReps.push_back(s0);
            std::vector<int> q;
            q.push_back(s0);
            vis[s0] = 1;
            for (size_t qi = 0; qi < q.size(); ++qi) {
                int x = q[qi];
                for (const auto& g : stabGens) {
                    int y = g[x];
                    if (!vis[y]) { vis[y] = 1; q.push_back(y); }
                }
            }
        }
    }

    void translateBits(const Bits& src, int g, Bits& dst) {
        bitsClear(dst);
        for (int w = 0; w < MAXW; ++w) {
            uint64_t bits = src.w[w];
            while (bits) {
                int b = __builtin_ctzll(bits);
                bits &= bits - 1;
                int idx = w * 64 + b;
                if (idx >= n) continue;
                bitsSet(dst, addT[g][idx]);
            }
        }
    }

    // out = A - B
    void buildDiff(const Bits& A, const Bits& B, Bits& out) {
        bitsClear(out);
        for (int wa = 0; wa < MAXW; ++wa) {
            uint64_t ba = A.w[wa];
            while (ba) {
                int a0 = __builtin_ctzll(ba);
                ba &= ba - 1;
                int a = wa * 64 + a0;
                if (a >= n) continue;
                // add -b for each b in B
                for (int wb = 0; wb < MAXW; ++wb) {
                    uint64_t bb = B.w[wb];
                    while (bb) {
                        int b0 = __builtin_ctzll(bb);
                        bb &= bb - 1;
                        int b = wb * 64 + b0;
                        if (b >= n) continue;
                        bitsSet(out, addT[a][negT[b]]);
                    }
                }
            }
        }
    }

    bool canAddFullCap(const State& cur, int x, Bits& t1, Bits& t2) {
        translateBits(cur.all1, x, t1);
        translateBits(cur.all2, x, t2);
        // old count>=2 and new count>=1 -> total>=3; symmetric.
        if (!bitsDisjoint(cur.all2, t1)) return false;
        if (!bitsDisjoint(cur.all1, t2)) return false;
        return true;
    }

    void applyAdd(const State& src, State& dst, int x,
                  const Bits* t1p, const Bits* t2p) {
        for (int h = 0; h <= s; ++h) dst.B[h] = src.B[h];
        dst.O = src.O; dst.U = src.U; dst.V = src.V;
        dst.all1 = src.all1; dst.all2 = src.all2;
        for (int h = 1; h <= s; ++h) {
            Bits sh;
            translateBits(src.B[h - 1], x, sh);
            bitsOr(dst.B[h], sh);
            bitsOr(dst.O, sh);
            if (h <= s - 1) bitsOr(dst.U, sh);
            if (h <= s - 2) bitsOr(dst.V, sh);
        }
        // Full subset-sum multiplicity update (all sizes).
        Bits t1, t2;
        if (t1p) t1 = *t1p; else translateBits(src.all1, x, t1);
        if (t2p) t2 = *t2p; else translateBits(src.all2, x, t2);
        Bits overlap;
        for (int i = 0; i < MAXW; ++i) overlap.w[i] = src.all1.w[i] & t1.w[i];
        dst.all2 = src.all2;
        bitsOr(dst.all2, t2);
        bitsOr(dst.all2, overlap);
        dst.all1 = src.all1;
        bitsOr(dst.all1, t1);
    }

    bool edgeOk(int x, int y, const Bits& D, const Bits& E) {
        ++edges;
        int diff = subEl(x, y);
        if (bitsTest(D, diff)) return false;
        int sum = addEl(x, y);
        if (bitsTest(E, sum)) return false;
        return true;
    }

    bool cliqueRec(Bits P, int depth, int target, const Bits* adjRow) {
        if (depth + bitsPop(P) < target) return false;
        if (depth == target) return true;
        int order[MAXL];
        int colors[MAXL];
        int cnt = 0;
        int color = 0;
        Bits rem = P;
        while (!bitsEmpty(rem)) {
            ++color;
            Bits q = rem;
            while (!bitsEmpty(q)) {
                int v = bitsCtz(q);
                bitsClearBit(q, v);
                bitsClearBit(rem, v);
                bitsAndNot(q, adjRow[v]);
                order[cnt] = v;
                colors[cnt] = color;
                ++cnt;
            }
        }
        for (int idx = cnt - 1; idx >= 0; --idx) {
            if (depth + colors[idx] < target) return false;
            int v = order[idx];
            Bits np = P;
            bitsAnd(np, adjRow[v]);
            if (depth + 1 >= target) return true;
            if (bitsPop(np) >= target - depth - 1) {
                if (cliqueRec(np, depth + 1, target, adjRow)) return true;
            }
            bitsClearBit(P, v);
        }
        return false;
    }

    void buildGraph(int k, int l) {
        for (int i = 0; i < l; ++i) bitsClear(adj[k][i]);
        for (int i = 0; i < l; ++i) {
            int xi = L[k][i];
            for (int j = i + 1; j < l; ++j) {
                if (edgeOk(xi, L[k][j], Dset[k], Eset[k])) {
                    bitsSet(adj[k][i], j);
                    bitsSet(adj[k][j], i);
                }
            }
        }
    }

    bool cliqueExists(int k, int l, int target) {
        ++cliqueCalls;
        if (target <= 0) return true;
        if (l < target) return false;
        Bits P;
        bitsClear(P);
        for (int i = 0; i < l; ++i) bitsSet(P, i);
        return cliqueRec(P, 0, target, adj[k]);
    }

    // Necessary condition: uncovered characters can still be hit by r elements
    // chosen from list L[0..l-1].
    bool coverFeasible(const Bits& unc, const int* list, int l, int r) {
        if (bitsEmpty(unc)) return true;
        if (r <= 0) return false;
        Bits coverable;
        bitsClear(coverable);
        int top[MAXM + 1];
        for (int i = 0; i <= m; ++i) top[i] = 0;
        int need = bitsPop(unc);
        for (int i = 0; i < l; ++i) {
            Bits h;
            for (int w = 0; w < MAXW; ++w) h.w[w] = Hmask[list[i]].w[w] & unc.w[w];
            bitsOr(coverable, h);
            int c = bitsPop(h);
            // insert into descending top[r]
            int lim = std::min(r, i + 1);
            if (c > top[lim - 1]) {
                int pos = lim - 1;
                while (pos > 0 && top[pos - 1] < c) {
                    top[pos] = top[pos - 1];
                    --pos;
                }
                top[pos] = c;
            }
        }
        Bits miss = unc;
        bitsAndNot(miss, coverable);
        if (!bitsEmpty(miss)) return false;
        int sum = 0;
        for (int i = 0; i < std::min(r, l); ++i) sum += top[i];
        return sum >= need;
    }

    // Build candidate list for a state and previous index cutoff.
    void buildCandidates(const State& cur, int last, Bits& F, int* out, int& len) {
        buildDiff(cur.O, cur.U, F);
        len = 0;
        for (int x = last + 1; x < n; ++x) {
            if (!bitsTest(F, x)) out[len++] = x;
        }
    }

    bool dfs(int k, int sumA, int lastIdx) {
        ++nodes;
        if (timedOut) return false;
        if (timeLimitMs > 0 && (nodes & 0x3FFLL) == 0) {
            auto now = std::chrono::steady_clock::now();
            long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(now - startTime).count();
            if (ms > timeLimitMs) { timedOut = true; return false; }
        }

        int r = m - k;
        if (r == 0) {
            if (mulEl(Teq, sumA) != sumGVal) return false;
            if (!bitsEmpty(uncov[k])) return false;
            found = true;
            return true;
        }
        int l = Llen[k];
        if (l < r) return false;

        // Character cover necessary condition.
        if (!coverFeasible(uncov[k], L[k], l, r)) { ++coverPrunes; return false; }

        if (r == 1) {
            if (linearUnique) {
                int needX = addEl(targetSum, negT[sumA]);
                bool inList = false;
                for (int i = 0; i < l; ++i) {
                    if (L[k][i] == needX) { inList = true; break; }
                }
                if (!inList) return false;
                if (needX <= lastIdx) return false;
                Bits nUnc = uncov[k];
                bitsAndNot(nUnc, Hmask[needX]);
                if (!bitsEmpty(nUnc)) return false;
                State& ns = st[k + 1];
                if (useFullCap) {
                    Bits t1, t2;
                    if (!canAddFullCap(st[k], needX, t1, t2)) { ++fullcapPrunes; return false; }
                    applyAdd(st[k], ns, needX, &t1, &t2);
                } else {
                    applyAdd(st[k], ns, needX, nullptr, nullptr);
                }
                chosen[k] = needX;
                uncov[k + 1] = nUnc;
                found = true;
                return true;
            }
            for (int i = 0; i < l; ++i) {
                int x = L[k][i];
                if (x <= lastIdx) continue;
                if (mulEl(Teq, addEl(sumA, x)) != sumGVal) continue;
                Bits nUnc = uncov[k];
                bitsAndNot(nUnc, Hmask[x]);
                if (!bitsEmpty(nUnc)) continue;
                State& ns = st[k + 1];
                if (useFullCap) {
                    Bits t1, t2;
                    if (!canAddFullCap(st[k], x, t1, t2)) { ++fullcapPrunes; continue; }
                    applyAdd(st[k], ns, x, &t1, &t2);
                } else {
                    applyAdd(st[k], ns, x, nullptr, nullptr);
                }
                chosen[k] = x;
                uncov[k + 1] = nUnc;
                found = true;
                return true;
            }
            return false;
        }

        // Pair-compatibility graph for r elements from L[k].
        buildDiff(st[k].U, st[k].U, Dset[k]); // U-U
        buildDiff(st[k].O, st[k].V, Eset[k]); // O-V
        buildGraph(k, l);
        if (!cliqueExists(k, l, r)) return false;

        int lastI = l - r;
        for (int i = 0; i <= lastI; ++i) {
            int x = L[k][i];
            // Build child candidate list from adjacency row i, indices > i.
            int clen = 0;
            Bits row = adj[k][i];
            // clear bits <= i
            for (int b = 0; b <= i; ++b) bitsClearBit(row, b);
            while (!bitsEmpty(row)) {
                int j = bitsCtz(row);
                bitsClearBit(row, j);
                L[k + 1][clen++] = L[k][j];
            }
            if (clen < r - 1) continue;

            Bits nUnc = uncov[k];
            bitsAndNot(nUnc, Hmask[x]);
            if (!coverFeasible(nUnc, L[k + 1], clen, r - 1)) {
                ++coverPrunes;
                continue;
            }

            State& ns = st[k + 1];
            if (useFullCap) {
                Bits t1, t2;
                if (!canAddFullCap(st[k], x, t1, t2)) { ++fullcapPrunes; continue; }
                applyAdd(st[k], ns, x, &t1, &t2);
            } else {
                applyAdd(st[k], ns, x, nullptr, nullptr);
            }
            Llen[k + 1] = clen;
            uncov[k + 1] = nUnc;
            chosen[k] = x;
            int sum2 = addEl(sumA, x);
            if (dfs(k + 1, sum2, x)) return true;
            if (timedOut) return false;
        }
        return false;
    }

    // Returns 0 no basis, 1 found, 2 timeout, 3 parameter/obstruction error,
    // 4 linear obstruction.
    int solve(const std::vector<int>& orders, int s_, int m_, long long limitMs) {
        buildGroup(orders);
        s = s_; m = m_;
        if (n > MAXN || s > MAXS || m > MAXM) {
            std::fprintf(stderr, "ERROR: parameters exceed compiled limits\n");
            return 3;
        }
        long long total = 0;
        for (int h = 0; h <= s; ++h) total += comb_ll(m, h);
        if (total != n) {
            std::fprintf(stderr, "ERROR: sum C(%d,h) h<=%d = %lld != N=%d\n", m, s, total, n);
            return 3;
        }
        if (rfac > m) {
            std::fprintf(stderr, "NO_BASIS: minimal generator count %d > m=%d\n", rfac, m);
            return 0;
        }

        // Linear sum congruence: T * sum(A) = sum(G).
        long long T = 0;
        for (int j = 0; j <= s - 1; ++j) T += comb_ll(m - 1, j);
        Teq = (int)(T % n == 0 ? T : (T % n));
        // Use the true T for scalar multiplication; reduce modulo each ord inside mulEl.
        if (T > 2000000000LL) { std::fprintf(stderr, "ERROR: T too large\n"); return 3; }
        Teq = (int)T;
        int sumG = 0;
        for (int g = 0; g < n; ++g) sumG = addEl(sumG, g);
        sumGVal = sumG;

        // Existence of S in G with T*S = sumG: in each cyclic factor
        // Z_{ord_i}, gcd(T, ord_i) must divide the i-th coordinate of sumG.
        for (int i = 0; i < rfac; ++i) {
            long long gdiv = std::gcd(T, (long long)ord[i]);
            if (coord[sumG][i] % gdiv != 0) {
                std::fprintf(stderr,
                    "LINEAR_OBSTRUCTION: factor ord=%d, gcd(T,ord)=%lld does not divide sum(G)_%d=%d\n",
                    ord[i], gdiv, i, coord[sumG][i]);
                return 4;
            }
        }
        linearUnique = (T & 1LL) != 0;
        if (linearUnique) {
            long long invT = mod_inv(T % n, n);
            targetSum = mulEl((int)invT, sumG);
        } else {
            targetSum = 0;
        }

        buildCharacterMasks();
        std::memset(st, 0, sizeof(st));
        std::memset(coord[0], 0, 0);
        bitsClear(st[0].B[0]);
        st[0].B[0].w[0] = 1ULL; // 0 sum
        st[0].O = st[0].B[0];
        if (s >= 1) st[0].U = st[0].B[0]; else bitsClear(st[0].U);
        if (s >= 2) st[0].V = st[0].B[0]; else bitsClear(st[0].V);
        st[0].all1 = st[0].B[0];
        bitsClear(st[0].all2);
        bitsClear(uncov[0]);
        uncov[0] = allNonzero;

        nodes = 0; edges = 0; cliqueCalls = 0; coverPrunes = 0; fullcapPrunes = 0;
        timeLimitMs = limitMs;
        startTime = std::chrono::steady_clock::now();
        timedOut = false;
        found = false;

        int k = 0;
        int sumA = 0;
        int lastFixed = -1;
        if (elementary && normalize) {
            // Fix ordered basis e_0,...,e_{r-1}.
            for (int i = 0; i < rfac; ++i) {
                int x = stride[i]; // coordinate i = 1, others 0
                State& ns = st[k + 1];
                applyAdd(st[k], ns, x, nullptr, nullptr);
                chosen[k] = x;
                sumA = addEl(sumA, x);
                Bits nUnc = uncov[k];
                bitsAndNot(nUnc, Hmask[x]);
                uncov[k + 1] = nUnc;
                ++k;
            }
            lastFixed = -1;
            int len = 0;
            buildCandidates(st[k], lastFixed, Dset[0], L[k], len);
            Llen[k] = len;
            startDepth = k;
            bool ok = dfs(k, sumA, lastFixed);
            if (timedOut) return 2;
            return ok ? 1 : 0;
        } else if (normalize) {
            // Fix standard generator e_0 of a largest cyclic factor, then fix
            // one orbit representative of a second element under a subgroup of
            // Aut(G) that fixes e_0.
            int a0 = stride[0]; // = 1
            State base;
            applyAdd(st[0], base, a0, nullptr, nullptr);
            Bits baseUnc = uncov[0];
            bitsAndNot(baseUnc, Hmask[a0]);
            buildStabilizerOrbits();
            Bits Fbase;
            buildDiff(base.O, base.U, Fbase);
            bool any = false;
            for (int rep : orbitReps) {
                if (rep == 0 || rep == a0) continue;
                if (bitsTest(Fbase, rep)) continue; // cannot be a valid singleton
                st[1] = base;
                chosen[0] = a0;
                State& s2 = st[2];
                applyAdd(st[1], s2, rep, nullptr, nullptr);
                chosen[1] = rep;
                Bits u2 = baseUnc;
                bitsAndNot(u2, Hmask[rep]);
                uncov[2] = u2;
                int len = 0;
                Bits F2;
                buildCandidates(s2, -1, F2, L[2], len);
                Llen[2] = len;
                startDepth = 2;
                int sum2 = addEl(a0, rep);
                bool ok = dfs(2, sum2, -1);
                if (ok) { found = true; any = true; break; }
                if (timedOut) break;
            }
            (void)any;
            if (timedOut) return 2;
            return found ? 1 : 0;
        } else {
            // No normalization: L[0] all elements, sorted; 0 is excluded by F.
            int len = 0;
            buildCandidates(st[0], -1, Dset[0], L[0], len);
            Llen[0] = len;
            startDepth = 0;
            bool ok = dfs(0, 0, -1);
            if (timedOut) return 2;
            return ok ? 1 : 0;
        }
    }

    void printSolution() const {
        std::printf("A indices:");
        for (int i = 0; i < m; ++i) std::printf(" %d", chosen[i]);
        std::printf("\nA tuples:");
        for (int i = 0; i < m; ++i) {
            std::printf(" (");
            for (int j = 0; j < rfac; ++j) {
                if (j) std::printf(",");
                std::printf("%d", coord[chosen[i]][j]);
            }
            std::printf(")");
        }
        std::printf("\n");
    }
};

Solver solver;

} // namespace

int main(int argc, char** argv) {
    std::string groupStr;
    int s = 0, m = 0;
    double timeLimit = 0.0;
    bool normalize = true;
    bool fullcap = false;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto nextVal = [&](const char* name) -> std::string {
            if (i + 1 >= argc) {
                std::fprintf(stderr, "missing value for %s\n", name);
                std::exit(2);
            }
            return argv[++i];
        };
        if (arg == "--group") groupStr = nextVal("--group");
        else if (arg == "--s") s = std::stoi(nextVal("--s"));
        else if (arg == "--m") m = std::stoi(nextVal("--m"));
        else if (arg == "--time") timeLimit = std::stod(nextVal("--time"));
        else if (arg == "--fullcap") fullcap = true;
        else if (arg == "--no-normalize") normalize = false;
        else {
            std::fprintf(stderr,
                "Usage: %s --group o0,o1,... --s S --m M [--time seconds]\n"
                "          [--fullcap] [--no-normalize]\n", argv[0]);
            return 2;
        }
    }
    if (groupStr.empty() || s <= 0 || m <= 0) {
        std::fprintf(stderr,
            "Usage: %s --group o0,o1,... --s S --m M [--time seconds]\n"
            "          [--fullcap] [--no-normalize]\n", argv[0]);
        return 2;
    }
    std::vector<int> orders;
    std::string token;
    for (size_t i = 0; i <= groupStr.size(); ++i) {
        char ch = (i < groupStr.size()) ? groupStr[i] : ',';
        if (ch == ',') {
            if (!token.empty()) {
                int v = std::stoi(token);
                if (v <= 0 || (v & (v - 1)) != 0 || v > MAXN) {
                    std::fprintf(stderr, "ERROR: factor order %d is not a power of two <= %d\n", v, MAXN);
                    return 2;
                }
                orders.push_back(v);
                token.clear();
            }
        } else if (ch != ' ') {
            token.push_back(ch);
        }
    }
    solver.normalize = normalize;
    solver.useFullCap = fullcap;
    auto t0 = std::chrono::steady_clock::now();
    long long limitMs = (timeLimit > 0.0) ? (long long)(timeLimit * 1000.0) : 0;
    int status = solver.solve(orders, s, m, limitMs);
    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    const char* statusName = "UNKNOWN";
    if (status == 0) statusName = "NO_BASIS";
    else if (status == 1) statusName = "FOUND";
    else if (status == 2) statusName = "TIMEOUT";
    else if (status == 3) statusName = "ERROR";
    else if (status == 4) statusName = "LINEAR_OBSTRUCTION";
    std::printf("group=");
    for (size_t i = 0; i < orders.size(); ++i) std::printf("%s%d", i ? "x" : "", orders[i]);
    std::printf(" N=%d s=%d m=%d status=%s time=%.4fs nodes=%lld edges=%lld clique_calls=%lld cover_prunes=%lld fullcap_prunes=%lld\n",
                solver.n, s, m, statusName, sec, solver.nodes, solver.edges,
                solver.cliqueCalls, solver.coverPrunes, solver.fullcapPrunes);
    if (status == 1) solver.printSolution();
    if (status == 1 || status == 0) return 0;
    if (status == 2) return 3;
    return 1;
}
