"""Finite sanity proof that the field tables used by verify_wenger_field.py are fields.

Exhaustively checks the field axioms on the finite tables for GF(4), GF(8), GF(9).
Also trial-checks primality for q used in the prime-field verifier.
"""
from verify_wenger_field import field_ops


def check_field(q):
    add, mul = field_ops(q)
    # identities: check element 1 exists such that mul(1,a)=a (find unit)
    units = [u for u in range(q) if all(mul[u][a] == a for a in range(q))]
    assert len(units) == 1, (q, units)
    one = units[0]
    # additive identity
    zeros = [z for z in range(q) if all(add[z][a] == a for a in range(q))]
    assert len(zeros) == 1, (q, zeros)
    zero = zeros[0]
    for a in range(q):
        for b in range(q):
            assert add[a][b] == add[b][a]
            assert mul[a][b] == mul[b][a]
            for c in range(q):
                assert add[add[a][b]][c] == add[a][add[b][c]]
                assert mul[mul[a][b]][c] == mul[a][mul[b][c]]
                assert mul[a][add[b][c]] == add[mul[a][b]][mul[a][c]]
        # additive inverse
        assert any(add[a][b] == zero for b in range(q))
        # multiplicative inverse for nonzero
        if a != zero:
            assert any(mul[a][b] == one for b in range(q))
    print(f"GF({q}): field axioms OK (add/mul tables validated)")


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def check_f4_from_w2_4_verifier():
    """Also validate the independent F_4 table used by verify_w2_4_cycles.py."""
    from verify_w2_4_cycles import f4_add, f4_mul
    add = [[f4_add(a, b) for b in range(4)] for a in range(4)]
    mul = [[f4_mul(a, b) for b in range(4)] for a in range(4)]
    for a in range(4):
        for b in range(4):
            assert add[a][b] == add[b][a] and mul[a][b] == mul[b][a]
            for c in range(4):
                assert add[add[a][b]][c] == add[a][add[b][c]]
                assert mul[mul[a][b]][c] == mul[a][mul[b][c]]
                assert mul[a][add[b][c]] == add[mul[a][b]][mul[a][c]]
        assert any(add[a][b] == 0 for b in range(4))
        if a != 0:
            assert any(mul[a][b] == 1 for b in range(4))
    print("verify_w2_4_cycles.py independent F_4 table: field axioms OK")


if __name__ == "__main__":
    for q in (4, 8, 9):
        check_field(q)
    check_f4_from_w2_4_verifier()
    for q in (5, 7, 11, 13, 17, 19):
        assert is_prime(q), q
    print("prime fields used (5,7,11,13,17,19): primality OK")
