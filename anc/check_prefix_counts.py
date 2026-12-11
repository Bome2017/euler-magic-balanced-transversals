"""Brute-force check of the prefix-shift counts and the difference-space dimension
(Section 'Additional balanced permutations') on small factor sizes.

Each factor of size d=2^b carries its d XOR translations x -> x^c as a full local
partition. A prefix-shift permutation chooses the shift of factor j as a function of
the earlier input digits. Claims checked:
  count     = prod_j d_j ** (prod_{i<j} d_i)
  dim span{ 1_pi - 1_pi' } = N^2 - prod_j (d_j^2 - (d_j - 1))
Rank is computed exactly over Q (fraction-free Gaussian elimination on integers).
"""
from itertools import product
import sys

def perms(ds, order=None):
    """All prefix-shift permutations for one factor processing order (default 0,1,..).
    Digits stay in mixed radix (digit 0 least significant); the shift of the factor
    processed at step t may depend on the input digits of the factors processed earlier."""
    order = list(range(len(ds))) if order is None else list(order)
    N = 1
    for d in ds: N *= d
    # shift choices: for factor j, a function from prefixes (prod_{i<j} d_i values) to Z_d
    sizes = []
    p = 1
    for j in order:
        sizes.append(p); p *= ds[j]
    choice_spaces = [list(product(range(ds[j]), repeat=s)) for j, s in zip(order, sizes)]
    strides = [1]
    for d in ds[:-1]: strides.append(strides[-1] * d)
    out = set()
    for funcs in product(*choice_spaces):
        sig = []
        for x in range(N):
            digits = [(x // strides[j]) % ds[j] for j in range(len(ds))]
            prefix, pstride, col = 0, 1, 0
            for t, j in enumerate(order):
                col += (digits[j] ^ funcs[t][prefix]) * strides[j]
                prefix += digits[j] * pstride; pstride *= ds[j]
            sig.append(col)
        assert sorted(sig) == list(range(N))
        out.add(tuple(sig))
    return N, out

def rank_int(rows):
    rows = [r[:] for r in rows if any(r)]
    rk, ncol = 0, len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c]), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        pr = rows[rk]
        for i in range(len(rows)):
            if i != rk and rows[i][c]:
                a, b = pr[c], rows[i][c]
                rows[i] = [a * u - b * v for u, v in zip(rows[i], pr)]
                g = 0
                for t in rows[i]:
                    if t: g = t if g == 0 else __import__('math').gcd(g, t)
                if g > 1: rows[i] = [t // g for t in rows[i]]
        rk += 1
    return rk

ok = True
from itertools import permutations as orderings
for ds in [(2, 2), (2, 4), (4, 2), (4, 4), (2, 2, 2), (2, 2, 4)]:
    N, P0 = perms(ds)
    want_count = 1; p = 1
    for d in ds: want_count *= d ** p; p *= d
    assert len(P0) == want_count, (ds, len(P0), want_count)
    P = set()
    for o in orderings(range(len(ds))): P |= perms(ds, o)[1]
    vecs = []
    base = None
    for sig in sorted(P):
        v = [0] * (N * N)
        for x, y in enumerate(sig): v[x * N + y] = 1
        if base is None: base = v; continue
        vecs.append([a - b for a, b in zip(v, base)])
    r = rank_int(vecs)
    want_dim = N * N
    prod = 1
    for d in ds: prod *= d * d - (d - 1)
    want_dim -= prod
    good = (r == want_dim)
    ok &= good
    print(f"factors={ds} N={N}: one-order count {len(P0)} = formula {want_count}; all orders {len(P)} perms, "
          f"difference rank {r} (formula {want_dim}) {'PASS' if good else 'FAIL'}")
print("ALL PASS" if ok else "FAILURE"); sys.exit(0 if ok else 1)
