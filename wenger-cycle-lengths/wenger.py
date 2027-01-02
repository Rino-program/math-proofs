"""Wenger graph W_n(q) for small prime-power fields.

Elements of F_4 are encoded as 0..3 with bit representation a + b*w, w^2 = w + 1.
"""
from itertools import product

# F4 addition = xor; multiplication table
# elements: 0=0, 1=1, 2=w, 3=w+1
MUL4 = [[0]*4 for _ in range(4)]
_add = lambda x, y: x ^ y
for x in range(4):
    for y in range(4):
        # multiply polynomials mod w^2+w+1 (bit poly 0b111)
        res = 0
        a, b = x, y
        while b:
            if b & 1:
                res ^= a
            b >>= 1
            a <<= 1
            if a & 4:
                a ^= 0b111
        MUL4[x][y] = res & 3


class F4:
    q = 4
    @staticmethod
    def add(x, y): return x ^ y
    @staticmethod
    def sub(x, y): return x ^ y
    @staticmethod
    def mul(x, y): return MUL4[x][y]


def wenger_W2_4():
    """Return adjacency list of W_2(4); points 0..63, lines 64..127."""
    q = 4
    verts = list(product(range(q), repeat=3))
    idx = {v: i for i, v in enumerate(verts)}
    adj = [[] for _ in range(2 * len(verts))]
    for pi, p in enumerate(verts):
        p1, p2, p3 = p
        for x in range(q):
            # choose l1 = x; l2 = p1*l1 - p2; l3 = p1*l2 - p3
            l1 = x
            l2 = F4.sub(F4.mul(p1, l1), p2)
            l3 = F4.sub(F4.mul(p1, l2), p3)
            li = 64 + idx[(l1, l2, l3)]
            adj[pi].append(li)
            adj[li].append(pi)
    return adj, idx


def verify_cycle(adj, cycle):
    """cycle is list of vertices; check simple cycle of len>=3."""
    n = len(cycle)
    if n < 3 or len(set(cycle)) != n:
        return False
    for i in range(n):
        if cycle[(i+1) % n] not in adj[cycle[i]]:
            return False
    return True


if __name__ == "__main__":
    adj, idx = wenger_W2_4()
    print("vertices", len(adj), "edges", sum(map(len, adj)) // 2,
          "degrees", sorted(set(map(len, adj))))
