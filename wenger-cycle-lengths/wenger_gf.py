"""Generic Wenger graph builder for prime fields (and optional GF(4) re-export)."""
from itertools import product


def wenger_prime(n, q):
    """W_n(q) for prime q. Points 0..q^{n+1}-1, lines offset q^{n+1}."""
    k = n + 1
    verts = list(product(range(q), repeat=k))
    idx = {v: i for i, v in enumerate(verts)}
    N = len(verts)
    adj = [[] for _ in range(2 * N)]
    for pi, p in enumerate(verts):
        # Given point p, choose l1 in F_q; then l_j determined successively:
        # p_j + l_j = p_1 l_{j-1} for j=2..n+1.
        for l1 in range(q):
            l = [0] * k
            l[0] = l1
            for j in range(1, k):
                l[j] = (p[0] * l[j - 1] - p[j]) % q
            li = N + idx[tuple(l)]
            adj[pi].append(li)
            adj[li].append(pi)
    return adj, idx


def verify_cycle(adj, cyc):
    L = len(cyc)
    if L < 3 or len(set(cyc)) != L:
        return False
    S = [set(x) for x in adj]
    return all(cyc[(i + 1) % L] in S[cyc[i]] for i in range(L))
