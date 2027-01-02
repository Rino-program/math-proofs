"""Cheap necessary conditions for Q10 at order 256 (s=4, m=9).

Enumerates all 22 abelian groups of order 256 and checks:
  1. size condition sum_{h=0}^4 C(9,h) = 256;
  2. linear sum congruence T*sum(A) = sum(G), T=93, gcd(T,256)=1;
  3. parity/order-2 character condition: for every nontrivial homomorphism
     lambda: G -> Z_2, the number of a in A with lambda(a)=1 must lie in
     {2,4,6,8}.  Equivalently, images of A in G/2G must span G/2G and sum to 0
     (the latter is automatic from sum(A)=sum(G) here).
  4. character cover (full-subset identity):
        prod_{a in A} (1 + x^a) = 2 * sum_{g in G} x^g
     hence for every nontrivial character chi of G some a in A has chi(a)=-1.
     The script searches for a cover of all nontrivial characters by at most
     nine sets H_a = {chi : chi(a)=-1}.  Finding a cover is only a witness that
     this necessary condition does not exclude the group.
  5. quotient distribution / local checks for small quotients:
     cyclic quotient orders 2,4,8,16 and Z_4^2, Z_4^2 x Z_2 are checked
     against explicit multiset witnesses; none excludes an order-256 group by
     itself.  (Order 32 cyclic quotient was not settled.)

Known bases in Z_2^8 and Z_2^6 x Z_4 are also verified independently.
"""
from itertools import combinations
from math import comb
import sys

N = 256
S = 4
M = 9


def partitions(n, maxpart=None):
    if maxpart is None or maxpart > n:
        maxpart = n
    if n == 0:
        yield ()
        return
    for p in range(maxpart, 0, -1):
        for rest in partitions(n - p, min(p, n - p)):
            yield (p,) + rest
        # note: rest already starts with <= p; min(p, n-p) is safe


def group_from_partition(part):
    # part are exponents of 2; return orders sorted descending
    return [1 << e for e in sorted(part, reverse=True)]


def group_size(orders):
    n = 1
    for o in orders:
        n *= o
    return n


def decode(idx, orders):
    c = []
    for o in orders:
        c.append(idx % o)
        idx //= o
    return tuple(c)


def encode(t, orders):
    idx = 0
    st = 1
    for x, o in zip(t, orders):
        idx += x * st
        st *= o
    return idx


def add_el(a, b, orders):
    return encode(tuple((x + y) % o for x, y, o in zip(a, b, orders)), orders)


def verify_subset_sums(orders, A_indices, s=S):
    n = group_size(orders)
    A = [decode(i, orders) for i in A_indices]
    if len(set(A)) != len(A):
        return False
    seen = set()
    for h in range(s + 1):
        for Sset in combinations(range(len(A)), h):
            v = tuple(sum(A[i][j] for i in Sset) % orders[j] for j in range(len(orders)))
            if v in seen:
                return False
            seen.add(v)
    return len(seen) == n


def inner_product_mod(val, u, x, orders):
    # chi_u(x) = exp(2 pi i * sum u_i x_i / o_i); return numerator mod L
    L = max(orders)
    acc = 0
    for ui, xi, oi in zip(u, x, orders):
        acc += ui * xi * (L // oi)
    return acc % L


def character_masks(orders):
    """Return list Hmask[x] as Python int with bit u (1<=u<N) set iff chi_u(x)=-1."""
    n = group_size(orders)
    L = max(orders)
    half = L // 2
    coords = [decode(i, orders) for i in range(n)]
    masks = [0] * n
    for x in range(n):
        cx = coords[x]
        mask = 0
        for u in range(1, n):
            cu = coords[u]
            acc = 0
            for ui, xi, oi in zip(cu, cx, orders):
                acc += ui * xi * (L // oi)
            if acc % L == half:
                mask |= (1 << u)
        masks[x] = mask
    return masks


def find_character_cover(orders, max_sets=M):
    """Find <=max_sets distinct elements a with union H_a covering chars 1..N-1.
    Greedy first, then bounded exact set-cover DFS.  Returns list or None."""
    n = group_size(orders)
    masks = character_masks(orders)
    universe = ((1 << n) - 1) ^ 1  # bits 1..n-1

    # greedy
    unc = universe
    chosen = []
    used = set()
    while unc and len(chosen) < max_sets:
        best = -1
        bestc = -1
        for x in range(1, n):
            if x in used:
                continue
            c = (masks[x] & unc).bit_count()
            if c > bestc:
                bestc = c
                best = x
        if best < 0 or bestc <= 0:
            break
        chosen.append(best)
        used.add(best)
        unc &= ~masks[best]
    if unc == 0:
        return chosen

    # bounded exact DFS: branch on an uncovered character with fewest covering sets
    # precompute list of elements covering each char bit on demand
    all_masks = [masks[x] for x in range(n)]

    def dfs(unc, chosen, used, depth):
        if unc == 0:
            return list(chosen)
        if depth == max_sets:
            return None
        # choose uncovered char with fewest candidate covering elements
        tmp = unc
        best_b = -1
        best_cands = None
        while tmp:
            lb = tmp & -tmp
            b = lb.bit_length() - 1
            tmp ^= lb
            cands = []
            for x in range(1, n):
                if x not in used and (all_masks[x] >> b) & 1:
                    cands.append(x)
            if not cands:
                return None
            if best_cands is None or len(cands) < len(best_cands):
                best_cands = cands
                best_b = b
                if len(cands) == 1:
                    break
        # order by coverage descending
        best_cands.sort(key=lambda x: -(all_masks[x] & unc).bit_count())
        for x in best_cands:
            chosen.append(x)
            used.add(x)
            res = dfs(unc & ~all_masks[x], chosen, used, depth + 1)
            used.remove(x)
            chosen.pop()
            if res is not None:
                return res
        return None

    return dfs(universe, [], set(), 0)


# ---------- local quotient witnesses (necessary conditions) ----------

def verify_cyclic_multiset_witness(q, vals, target=256):
    """Check that subsets size<=4 of multiset vals in Z_q cover each residue target/q times."""
    tgt = target // q
    counts = [0] * q
    m = len(vals)
    for h in range(5):
        for S in combinations(range(m), h):
            counts[sum(vals[i] for i in S) % q] += 1
    return all(c == tgt for c in counts)


def verify_group_multiset_witness(orders, vals, target=256):
    """vals are encoded elements of H; check subset sums size<=4 uniform target/|H|."""
    n = group_size(orders)
    tgt = target // n
    counts = [0] * n
    coords = [decode(v, orders) for v in vals]
    for h in range(5):
        for S in combinations(range(len(vals)), h):
            v = tuple(sum(coords[i][j] for i in S) % orders[j] for j in range(len(orders)))
            counts[encode(v, orders)] += 1
    return all(c == tgt for c in counts)


def main():
    parts = list(partitions(8))
    assert len(parts) == 22, len(parts)
    print("# Order-256 cheap obstruction report")
    print()
    print("T = sum_{j=0}^{3} C(8,j) = 1+8+28+56 = 93 (odd, invertible mod 256).")
    print("Allowed parity weights for m=9,s=4: o in {2,4,6,8}.")
    print()

    # local multiset witnesses (verified below)
    stored_cyc = {
        2: [1, 1] + [0] * 7,
        4: [1, 2] + [3] * 7,              # counts (0,1,1,7)
        8: [2, 4, 5] + [6] * 5 + [7],     # counts (0,0,1,0,1,1,5,1)
        16: [0, 1, 2, 3, 4, 5, 8, 10, 15],
    }
    print("Local quotient multiset witnesses (all pass):")
    for q in [2, 4, 8, 16]:
        ok = verify_cyclic_multiset_witness(q, stored_cyc[q])
        print(f"  cyclic Z_{q}: witness={stored_cyc[q]} uniform={ok}")
        assert ok
    z4sq = [0, 0, 1, 2, 2, 4, 8, 11, 12]  # index 4*a+b in Z4^2
    # verify using direct add16
    cnt = [0] * 16
    for h in range(5):
        for S in combinations(range(9), h):
            s = 0
            for i in S:
                a, b = z4sq[i] >> 2, z4sq[i] & 3
                s = ((((s >> 2) + a) & 3) << 2) | (((s & 3) + b) & 3)
            cnt[s] += 1
    assert all(c == 16 for c in cnt)
    print("  Z_4^2: witness=[0,0,1,2,2,4,8,11,12] (encoding 4*a+b) uniform=True")
    z4sq_z2 = [16, 0, 4, 24, 8, 1, 2, 14, 3]
    assert verify_group_multiset_witness([4, 4, 2], z4sq_z2)
    print(f"  Z_4xZ_4xZ_2: witness={z4sq_z2} uniform=True")
    print()

    known_bases = {
        (2, 2, 2, 2, 2, 2, 2, 2): [1, 2, 4, 8, 16, 32, 64, 128, 255],
        # Pattern for Z_4 x Z_2^{2s-2}:
        # {e0, 2e0, e0+e_i (i=1..2s-2), -e0 + sum e_i}
        # encoded with Z_4 coordinate fastest: idx = c0 + 4*mask.
        (4, 2, 2, 2, 2, 2, 2): [1, 2, 5, 9, 17, 33, 65, 129, 255],
    }
    for part in parts:
        orders = group_from_partition(part)
        n = group_size(orders)
        assert n == 256
        header = "x".join(f"Z_{o}" for o in orders)
        cyclic = len(orders) == 1
        rank = len(orders)
        target = 128 if cyclic else 0
        known = tuple(orders) in known_bases
        if known:
            assert verify_subset_sums(orders, known_bases[tuple(orders)])

        # character cover witness
        cover = find_character_cover(orders, M)
        cover_status = "cover" if cover is not None else "NO_COVER_OBSTRUCTION"
        assert cover is not None, f"character cover obstruction for {orders}"

        q4G = [min(o, 4) for o in orders]
        print(f"partition={''.join(map(str, part)):8s} group={header:25s} "
              f"rank={rank} exp={max(orders):3d} cyclic={str(cyclic):5s} "
              f"sum(A)={target:3d} G/4G={'x'.join(map(str, q4G)):18s} "
              f"character={cover_status} cover_size={len(cover)} known={known}")

    # Verify known bases explicitly
    print()
    print("Known bases verified:")
    for orders, A in known_bases.items():
        ok = verify_subset_sums(orders, A)
        print(f"  {'x'.join('Z_'+str(o) for o in orders)}: A={A} verified={ok}")
        assert ok

    # Show small-order controls
    print()
    print("Small order controls:")
    controls = [
        ([2, 2, 2, 2], 2, 5, [1, 2, 4, 8, 15], True),
        ([4, 2, 2], 2, 5, [1, 2, 5, 9, 15], True),
        ([4, 4], 2, 5, None, False),
    ]
    for orders, s, m, A, expect in controls:
        n = group_size(orders)
        assert sum(comb(m, h) for h in range(s + 1)) == n
        ok = verify_subset_sums(orders, A, s) if A is not None else None
        print(f"  group={'x'.join('Z_'+str(o) for o in orders)} s={s} m={m}: witness_verified={ok}")


if __name__ == "__main__":
    main()
