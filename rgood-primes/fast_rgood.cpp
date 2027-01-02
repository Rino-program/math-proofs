// fast_rgood.cpp
//
// Drop-in faster variant of extend_rgood.cpp (same CLI and TSV output).
// The pentagonal division recurrence is cache-blocked and vectorized with
// AVX2: offsets >= BLOCK are accumulated into a small block-local int64
// buffer by contiguous vector add/sub, while offsets < BLOCK are applied
// sequentially inside the block.  This removes the per-term random-access
// dependency and the int64->uint32 narrowing path of the naive loop.
//
// Build (recommended): g++ -O3 -std=c++17 -pthread -march=native fast_rgood.cpp -o fast_rgood.exe
// A portable scalar fallback is compiled when __AVX2__ is not defined.
//
// Computes r-good certificates for r-colored partitions
//   sum_{n>=0} p_r(n) q^n = prod_{n>=1} (1-q^n)^(-r)
// modulo a batch of primes m coprime to 6, following Definition 2.3 of
// arXiv:2612.35186:
//
// m is r-good iff, for every v mod m, there is N >= ceil(r/24) with
//   24 N == r (mod m)  and  p_r(N) == v (mod m).
//
// Key improvements over extend_rgood.cpp:
//   1. One batch computes p_1,p_2,...,p_R sequentially (p_t = p_{t-1}/E),
//      so requesting r=2,3,4,5 costs max(r)=5 pentagonal divisions per batch
//      instead of 2+3+4+5=14.
//   2. The batch modulus can use the full 32-bit (or 64-bit) range with an
//      overflow-safe bound, hence more primes per batch.
//   3. Chunked in-place extension of all p_t arrays: each batch stops at its
//      own empirical completion point instead of a global NMAX; a final
//      partial chunk is the only overshoot.
//   4. Sparse pentagonal offsets are stored sorted with a ++-- sign pattern and
//      unrolled by 4; coefficients use uint32_t (or uint64_t) storage.
//   5. Optional multi-threading over batches.
//
// Usage:
//   extend_rgood --r 2,3,4,5 --max-prime 1000 --max-n 20000000
//   extend_rgood --r 2 --primes 5,11,61,397 --max-n 2000000 --mod-bits 32
//
// Output (TSV, stdout):
//   r  m  samples  missing  first_missing  completion_N
// missing == 0 (and first_missing == -1) proves m is r-good for the requested
// range; completion_N is the largest first-occurrence index among residues.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

using std::size_t;
using std::vector;

struct Batch {
    vector<int> primes;
    uint64_t M;
};

struct Result {
    int r;
    int m;
    long long samples;
    int missing;
    int first_missing;
    long long completion_N;
};

struct Options {
    vector<int> rs;
    int max_prime = -1;
    vector<int> explicit_primes;
    long long maxN = 2000000;
    int mod_bits = 32;
    int threads = 1;
    double growth = 1.25;
    bool progress = true;
};

static void usage() {
    std::fprintf(stderr,
        "Usage: fast_rgood --r R1[,R2,...] [--max-prime P | --primes p1,p2,...]\n"
        "                    [--max-n N] [--mod-bits 32|64] [--threads T]\n"
        "                    [--growth G] [--no-progress]\n"
        "\n"
        "Defaults: --max-n 2000000 --mod-bits 32 --threads 1 --growth 1.25\n"
        "Primes must be >= 5 (coprime to 6). --max-prime sieves all such primes.\n"
        "Output columns: r m samples missing first_missing completion_N\n");
}

static vector<int> parse_int_list(const char* s, const char* what) {
    vector<int> out;
    std::string str(s);
    size_t pos = 0;
    while (pos <= str.size()) {
        size_t comma = str.find(',', pos);
        std::string tok = (comma == std::string::npos) ? str.substr(pos)
                                                       : str.substr(pos, comma - pos);
        if (!tok.empty()) {
            char* end = nullptr;
            long v = std::strtol(tok.c_str(), &end, 10);
            if (!end || *end != '\0' || v <= 0 || v > 2000000000L)
                throw std::runtime_error(std::string("bad ") + what + ": " + tok);
            out.push_back((int)v);
        }
        if (comma == std::string::npos) break;
        pos = comma + 1;
    }
    if (out.empty()) throw std::runtime_error(std::string("empty ") + what);
    return out;
}

static bool is_prime_trial(int n) {
    if (n < 2) return false;
    if (n % 2 == 0) return n == 2;
    for (int d = 3; (long long)d * d <= n; d += 2)
        if (n % d == 0) return false;
    return true;
}

static vector<int> sieve_primes_ge5(int limit) {
    if (limit < 5) return {};
    vector<uint8_t> isp((size_t)limit + 1, 1);
    isp[0] = isp[1] = 0;
    for (long long i = 2; i * i <= limit; ++i)
        if (isp[(size_t)i])
            for (long long j = i * i; j <= limit; j += i) isp[(size_t)j] = 0;
    vector<int> ps;
    for (int i = 5; i <= limit; ++i)
        if (isp[(size_t)i]) ps.push_back(i);
    return ps;
}

static long long mod_inverse(long long a, long long m) {
    // Extended Euclidean algorithm; gcd(a,m)=1.
    long long b = m, u = 1, v = 0;
    while (b) {
        long long t = a / b;
        a -= t * b; std::swap(a, b);
        u -= t * v; std::swap(u, v);
    }
    u %= m;
    if (u < 0) u += m;
    return u;
}

// Sorted generalized pentagonal offsets g_k <= maxN.
static vector<uint32_t> pentagonal_offsets(long long maxN) {
    if (maxN >= (long long)std::numeric_limits<uint32_t>::max())
        throw std::runtime_error("max-n too large for 32-bit offsets (must be < 2^32-1)");
    vector<uint32_t> off;
    for (long long k = 1;; ++k) {
        long long g1 = k * (3 * k - 1) / 2;
        if (g1 > maxN) break;
        off.push_back((uint32_t)g1);
        long long g2 = k * (3 * k + 1) / 2;
        if (g2 <= maxN) off.push_back((uint32_t)g2);
    }
    return off;
}

struct State {
    int r;
    int m;
    long long startN;     // first sampled N (>= ceil(r/24), N == c0 mod m)
    long long nextN;      // next N to inspect
    int missing;
    long long completionN; // N where missing last became 0, or -1
    vector<uint8_t> seen;
};

// One division by E(q)=prod(1-q^n), extending p[t] from [0,oldLen) to [0,newLen).
// Recurrence:
//   c[n] = a[n] + sum_{k>=1} (-1)^{k+1} (c[n-g1(k)] + c[n-g2(k)])
// where a = p_{t-1} (or p_0[n]=delta_{n,0} for t=1), c = p_t.
// The sorted offsets have sign pattern +,+,-,-,+ ,+,-,-,...
template <typename Coef>
static void ensure_size_exact(vector<Coef>& v, size_t newLen) {
    if (v.size() == newLen) return;
    if (v.capacity() >= newLen) {
        v.resize(newLen);
        return;
    }
    // Allocate exactly newLen and copy old entries, avoiding std::vector's
    // geometric capacity doubling (which could nearly double peak memory).
    vector<Coef> tmp(newLen);
    std::memcpy(tmp.data(), v.data(), v.size() * sizeof(Coef));
    v.swap(tmp);
}

// acc[t] += +/- src[t] for t in [0,cnt).
template <typename Coef>
static inline void add_acc_range(int64_t* acc, const Coef* src,
                                 size_t cnt, bool plus) {
    size_t i = 0;
#if defined(__AVX2__)
    if constexpr (std::is_same<Coef, uint32_t>::value) {
        for (; i + 8 <= cnt; i += 8) {
            __m128i v0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i));
            __m128i v1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i + 4));
            __m256i w0 = _mm256_cvtepu32_epi64(v0);
            __m256i w1 = _mm256_cvtepu32_epi64(v1);
            __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + i));
            __m256i a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + i + 4));
            if (plus) {
                a0 = _mm256_add_epi64(a0, w0);
                a1 = _mm256_add_epi64(a1, w1);
            } else {
                a0 = _mm256_sub_epi64(a0, w0);
                a1 = _mm256_sub_epi64(a1, w1);
            }
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + i), a0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + i + 4), a1);
        }
        for (; i + 4 <= cnt; i += 4) {
            __m128i v0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + i));
            __m256i w0 = _mm256_cvtepu32_epi64(v0);
            __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + i));
            a0 = plus ? _mm256_add_epi64(a0, w0) : _mm256_sub_epi64(a0, w0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + i), a0);
        }
    } else if constexpr (std::is_same<Coef, uint64_t>::value) {
        for (; i + 8 <= cnt; i += 8) {
            __m256i w0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
            __m256i w1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i + 4));
            __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + i));
            __m256i a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + i + 4));
            if (plus) {
                a0 = _mm256_add_epi64(a0, w0);
                a1 = _mm256_add_epi64(a1, w1);
            } else {
                a0 = _mm256_sub_epi64(a0, w0);
                a1 = _mm256_sub_epi64(a1, w1);
            }
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + i), a0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + i + 4), a1);
        }
        for (; i + 4 <= cnt; i += 4) {
            __m256i w0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
            __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + i));
            a0 = plus ? _mm256_add_epi64(a0, w0) : _mm256_sub_epi64(a0, w0);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + i), a0);
        }
    }
#endif
    const int64_t s = plus ? 1 : -1;
    for (; i < cnt; ++i) acc[i] += s * (int64_t)src[i];
}

#ifndef RG_BLOCK
#define RG_BLOCK 1024
#endif

template <typename Coef>
static inline void extend_level(vector<Coef>& c, const Coef* prev,
                                const vector<uint32_t>& off,
                                size_t oldLen, size_t newLen, uint64_t M) {
    constexpr size_t BLOCK = RG_BLOCK;
    const size_t nOff = off.size();
    const uint32_t* op = off.data();
    // Caller already ensured c.size() == newLen.
    Coef* cd = c.data();
    const int64_t mod = (int64_t)M;

    // Offsets < BLOCK may refer to coefficients inside the current block;
    // offsets >= BLOCK only refer to already finalized earlier blocks.
    size_t smallCount = 0;
    while (smallCount < nOff && (size_t)op[smallCount] < BLOCK) ++smallCount;
    vector<int64_t> acc(BLOCK);
    size_t largeEnd = smallCount; // offsets in [BLOCK, R) processed as large

    for (size_t L = oldLen; L < newLen; L += BLOCK) {
        const size_t R = std::min(newLen, L + BLOCK);
        const size_t len = R - L;

        if (prev) {
            for (size_t i = 0; i < len; ++i) acc[i] = (int64_t)prev[L + i];
        } else {
            for (size_t i = 0; i < len; ++i) acc[i] = (L + i == 0) ? 1 : 0;
        }

        while (largeEnd < nOff && (size_t)op[largeEnd] <= R - 1) ++largeEnd;
        for (size_t j = smallCount; j < largeEnd; ++j) {
            const size_t g = (size_t)op[j];
            const size_t mStart = (L > g) ? (L - g) : 0;
            if (R <= g) continue;
            const size_t mEnd = R - g; // exclusive
            if (mStart >= mEnd) continue;
            const size_t tStart = mStart + g - L;
            const size_t cnt = mEnd - mStart;
            const bool plus = (((j >> 1) & 1) == 0);
            add_acc_range<Coef>(acc.data() + tStart, cd + mStart, cnt, plus);
        }

        size_t lim = 0;
        if (L >= BLOCK) lim = smallCount;
        for (size_t n = L; n < R; ++n) {
            if (L < BLOCK) {
                while (lim < smallCount && (size_t)op[lim] <= n) ++lim;
            }
            int64_t v = acc[n - L];
            size_t j = 0;
            for (; j + 4 <= lim; j += 4) {
                v += (int64_t)cd[n - op[j]] + (int64_t)cd[n - op[j + 1]]
                   - (int64_t)cd[n - op[j + 2]] - (int64_t)cd[n - op[j + 3]];
            }
            switch (lim & 3) {
                case 1:
                    v += (int64_t)cd[n - op[j]];
                    break;
                case 2:
                    v += (int64_t)cd[n - op[j]] + (int64_t)cd[n - op[j + 1]];
                    break;
                case 3:
                    v += (int64_t)cd[n - op[j]] + (int64_t)cd[n - op[j + 1]]
                       - (int64_t)cd[n - op[j + 2]];
                    break;
                default:
                    break;
            }
            v %= mod;
            if (v < 0) v += mod;
            cd[n] = (Coef)v;
        }
    }
}

template <typename Coef>
static vector<Result> process_batch(const Batch& batch, const vector<int>& reqRs,
                                    long long maxN, double growth,
                                    const vector<uint32_t>& off) {
    const int maxR = reqRs.back(); // reqRs sorted ascending
    const size_t arrLimit = (size_t)maxN + 1;
    const uint64_t M = batch.M;

    vector<State> states;
    states.reserve(batch.primes.size() * reqRs.size());
    for (int r : reqRs) {
        const long long startN = (r + 23) / 24; // ceil(r/24), r >= 1
        for (int m : batch.primes) {
            const long long inv24 = mod_inverse(24 % m, m);
            const long long c0 = ((long long)(r % m) * inv24) % m;
            long long first = c0;
            if (first < startN) {
                long long diff = startN - first;
                first += ((diff + m - 1) / m) * m;
            }
            State st;
            st.r = r;
            st.m = m;
            st.startN = first;
            st.nextN = first;
            st.missing = m;
            st.completionN = -1;
            st.seen.assign((size_t)m, 0);
            states.push_back(std::move(st));
        }
    }

    // p[t] holds coefficients of E(q)^(-t), t=1..maxR, mod M.
    vector<vector<Coef>> p((size_t)maxR + 1);
    for (int t = 1; t <= maxR; ++t) {
        p[(size_t)t].resize(1);
        p[(size_t)t][0] = 1;
    }

    size_t cap = 1; // number of coefficients known: indices [0,cap)
    while (cap < arrLimit) {
        size_t target;
        if (cap < 32) {
            target = std::min<size_t>(arrLimit, 32);
        } else {
            double g = (double)cap * growth;
            if (!(g > (double)cap)) g = (double)cap + 1.0;
            if (g > (double)arrLimit) g = (double)arrLimit;
            target = (size_t)std::ceil(g);
            if (target <= cap) target = cap + 1;
            if (target > arrLimit) target = arrLimit;
        }
        const size_t oldLen = cap, newLen = target;

        for (int t = 1; t <= maxR; ++t) {
            ensure_size_exact<Coef>(p[(size_t)t], newLen);
            const Coef* prev = (t == 1) ? nullptr : p[(size_t)t - 1].data();
            extend_level<Coef>(p[(size_t)t], prev, off, oldLen, newLen, M);
        }

        for (State& st : states) {
            if (st.missing == 0) continue;
            const vector<Coef>& vec = p[(size_t)st.r];
            while (st.nextN < (long long)newLen) {
                const long long N = st.nextN;
                const int v = (int)(vec[(size_t)N] % (uint64_t)st.m);
                if (!st.seen[(size_t)v]) {
                    st.seen[(size_t)v] = 1;
                    if (--st.missing == 0) {
                        st.completionN = N;
                        break;
                    }
                }
                st.nextN += st.m;
            }
        }
        cap = newLen;
        bool allDone = true;
        for (const State& st : states)
            if (st.missing != 0) { allDone = false; break; }
        if (allDone || newLen >= arrLimit) break;
    }

    const long long processedN = (long long)cap - 1;
    vector<Result> out;
    out.reserve(states.size());
    for (State& st : states) {
        int firstMissing = -1;
        for (int v = 0; v < st.m; ++v) {
            if (!st.seen[(size_t)v]) { firstMissing = v; break; }
        }
        long long samples = 0;
        if (st.missing == 0) {
            // Samples examined through the completion index.
            if (st.completionN >= st.startN)
                samples = (st.completionN - st.startN) / st.m + 1;
        } else if (processedN >= st.startN) {
            samples = (processedN - st.startN) / st.m + 1;
        }
        Result res;
        res.r = st.r;
        res.m = st.m;
        res.samples = samples;
        res.missing = st.missing;
        res.first_missing = firstMissing;
        res.completion_N = (st.missing == 0) ? st.completionN : -1;
        out.push_back(res);
    }
    return out;
}

static vector<Batch> make_batches(const vector<int>& primes, uint64_t limit) {
    vector<Batch> batches;
    Batch cur;
    cur.M = 1;
    bool has = false;
    for (int p : primes) {
        if ((uint64_t)p > limit)
            throw std::runtime_error("prime exceeds batch modulus limit; lower --max-n or use --mod-bits 64");
        if (has && (unsigned __int128)cur.M * (uint64_t)p > limit) {
            batches.push_back(std::move(cur));
            cur = Batch();
            cur.M = 1;
            has = false;
        }
        cur.primes.push_back(p);
        cur.M *= (uint64_t)p;
        has = true;
    }
    if (has) batches.push_back(std::move(cur));
    return batches;
}

int main(int argc, char** argv) {
    Options opt;
    try {
        for (int i = 1; i < argc; ++i) {
            std::string a = argv[i];
            auto need = [&](const char* name) -> const char* {
                if (i + 1 >= argc)
                    throw std::runtime_error(std::string("missing value for ") + name);
                return argv[++i];
            };
            if (a == "--help" || a == "-h") { usage(); return 0; }
            else if (a == "--r") opt.rs = parse_int_list(need("--r"), "r list");
            else if (a == "--primes") opt.explicit_primes = parse_int_list(need("--primes"), "prime list");
            else if (a == "--max-prime") opt.max_prime = std::atoi(need("--max-prime"));
            else if (a == "--max-n") opt.maxN = std::atoll(need("--max-n"));
            else if (a == "--mod-bits") opt.mod_bits = std::atoi(need("--mod-bits"));
            else if (a == "--threads") opt.threads = std::atoi(need("--threads"));
            else if (a == "--growth") opt.growth = std::atof(need("--growth"));
            else if (a == "--no-progress") opt.progress = false;
            else throw std::runtime_error("unknown argument: " + a);
        }
        if (opt.rs.empty()) throw std::runtime_error("--r is required");
        if (opt.maxN < 1) throw std::runtime_error("--max-n must be >= 1");
        if (opt.mod_bits != 32 && opt.mod_bits != 64)
            throw std::runtime_error("--mod-bits must be 32 or 64");
        if (opt.threads < 1) throw std::runtime_error("--threads must be >= 1");
        if (!(opt.growth > 1.0 && opt.growth <= 2.0))
            throw std::runtime_error("--growth must be in (1,2]");
        if (opt.explicit_primes.empty() && opt.max_prime < 0)
            throw std::runtime_error("give --max-prime or --primes");

        std::sort(opt.rs.begin(), opt.rs.end());
        opt.rs.erase(std::unique(opt.rs.begin(), opt.rs.end()), opt.rs.end());
        if (opt.rs.back() > 64) throw std::runtime_error("--r > 64 is not supported");

        vector<int> primes = opt.explicit_primes;
        if (opt.max_prime >= 0) {
            vector<int> sp = sieve_primes_ge5(opt.max_prime);
            primes.insert(primes.end(), sp.begin(), sp.end());
        }
        if (primes.empty()) throw std::runtime_error("no primes >= 5 selected");
        for (int p : primes) {
            if (p < 5 || !is_prime_trial(p))
                throw std::runtime_error("not a prime >= 5: " + std::to_string(p));
        }
        std::sort(primes.begin(), primes.end());
        primes.erase(std::unique(primes.begin(), primes.end()), primes.end());

        const vector<uint32_t> off = pentagonal_offsets(opt.maxN);
        // Safe bound: |acc| <= (off.size()+1)*(M-1), plus margin for unrolled
        // intermediate expressions. Keep strict int64 range.
        const uint64_t denom = (uint64_t)off.size() + 16;
        const uint64_t overflowLim = (uint64_t)std::numeric_limits<int64_t>::max() / denom;
        uint64_t modLimit;
        if (opt.mod_bits == 32)
            modLimit = std::min<uint64_t>(std::numeric_limits<uint32_t>::max(), overflowLim);
        else
            modLimit = overflowLim;

        vector<Batch> batches = make_batches(primes, modLimit);
        const size_t nb = batches.size();
        vector<vector<Result>> allRes(nb);
        std::atomic<size_t> nextBatch{0};
        std::mutex mu;
        auto t0 = std::chrono::steady_clock::now();

        auto worker = [&]() {
            for (;;) {
                size_t bi = nextBatch.fetch_add(1);
                if (bi >= nb) break;
                if (opt.progress) {
                    std::lock_guard<std::mutex> lk(mu);
                    std::fprintf(stderr, "[batch %zu/%zu] primes:", bi + 1, nb);
                    for (int p : batches[bi].primes) std::fprintf(stderr, " %d", p);
                    std::fprintf(stderr, " M=%llu\n", (unsigned long long)batches[bi].M);
                    std::fflush(stderr);
                }
                if (opt.mod_bits == 32)
                    allRes[bi] = process_batch<uint32_t>(batches[bi], opt.rs, opt.maxN,
                                                         opt.growth, off);
                else
                    allRes[bi] = process_batch<uint64_t>(batches[bi], opt.rs, opt.maxN,
                                                         opt.growth, off);
                if (opt.progress) {
                    auto t1 = std::chrono::steady_clock::now();
                    double sec = std::chrono::duration<double>(t1 - t0).count();
                    std::lock_guard<std::mutex> lk(mu);
                    std::fprintf(stderr, "[batch %zu/%zu] done (elapsed %.2fs)\n",
                                 bi + 1, nb, sec);
                    std::fflush(stderr);
                }
            }
        };

        int nt = std::min<int>(opt.threads, (int)nb);
        if (nt <= 1) {
            worker();
        } else {
            vector<std::thread> th;
            for (int i = 0; i < nt; ++i) th.emplace_back(worker);
            for (auto& x : th) x.join();
        }

        vector<Result> results;
        for (auto& v : allRes)
            for (auto& r : v) results.push_back(r);
        std::sort(results.begin(), results.end(), [](const Result& a, const Result& b) {
            if (a.r != b.r) return a.r < b.r;
            return a.m < b.m;
        });

        std::puts("r\tm\tsamples\tmissing\tfirst_missing\tcompletion_N");
        for (const Result& r : results) {
            std::printf("%d\t%d\t%lld\t%d\t%d\t%lld\n",
                        r.r, r.m, r.samples, r.missing,
                        r.first_missing, r.completion_N);
        }
        double total = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
        if (opt.progress)
            std::fprintf(stderr, "total elapsed %.2fs, %zu batch(es), mod-bits=%d\n",
                         total, nb, opt.mod_bits);
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        usage();
        return 1;
    }
}
