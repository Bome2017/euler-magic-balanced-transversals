"""Exact check of the order-four XOR obstruction.

(a) For Q = L(a)R(b) and B = Q o Q: (W B W)_{ss} = 4 D_s(a) D_s(b), s = 1, 2, 3, as polynomial identities.
(b) L(a) and R(b) commute and are orthogonal for unit a, b (so L(a)R(b) covers SO(4)).
(c) If two of D_1, D_2, D_3 vanish at a (resp. at b), then rows (resp. columns) of B match in pairs as
    multisets, identically in the remaining variables; hence at most 8 distinct squared entries.
(d) The rational witness: Q Q^T = I, all four XOR sums equal 1, exactly 8 distinct squared entries.
"""
import itertools, sys
import sympy as sp

a = sp.symbols('a0:4'); b = sp.symbols('b0:4')
def L(a):
    a0, a1, a2, a3 = a
    return sp.Matrix([[a0, -a1, -a2, -a3], [a1, a0, -a3, a2], [a2, a3, a0, -a1], [a3, -a2, a1, a0]])
def R(a):
    a0, a1, a2, a3 = a
    return sp.Matrix([[a0, -a1, -a2, -a3], [a1, a0, a3, -a2], [a2, -a3, a0, a1], [a3, a2, -a1, a0]])
W = sp.Matrix(4, 4, lambda s, i: (-1) ** bin(s & i).count('1'))
def D(s, v):
    # D_s(v) = sum_i (-1)^{s.i} v_i^2 with the quaternion coordinate index i in F_2^2 (LSB first)
    return sum((-1) ** bin(s & i).count('1') * v[i] ** 2 for i in range(4))

ok = True
def check(cond, msg):
    global ok
    ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + msg)

Q = L(a) * R(b)
B = Q.applyfunc(lambda x: x ** 2)
WBW = (W * B * W).applyfunc(sp.expand)
for s in (1, 2, 3):
    check(sp.expand(WBW[s, s] - 4 * D(s, a) * D(s, b)) == 0, f"(WBW)_{s}{s} = 4 D_{s}(a) D_{s}(b)")
na = sum(x * x for x in a); nb = sum(x * x for x in b)
check((L(a) * R(b) - R(b) * L(a)).applyfunc(sp.expand) == sp.zeros(4), "L(a) R(b) = R(b) L(a)")
check((L(a) * L(a).T - na * sp.eye(4)).applyfunc(sp.expand) == sp.zeros(4) and
      (R(b) * R(b).T - nb * sp.eye(4)).applyfunc(sp.expand) == sp.zeros(4), "L, R orthogonal up to the norm")
# XOR sums are the Walsh diagonal: sum_x B[x, x^c] = (1/4) sum_s (WBW)_{ss} (-1)^{s.c}
for c in range(4):
    lhs = sum(B[x, x ^ c] for x in range(4))
    rhs = sp.Rational(1, 4) * sum(WBW[s, s] * (-1) ** bin(s & c).count('1') for s in range(4))
    check(sp.expand(lhs - rhs) == 0, f"XOR sum c={c} equals Walsh diagonal expansion")

def multiset_pairs(rows):
    """Partition indices 0..3 into classes with identical squared-entry multisets (polynomial identity)."""
    def same(r1, r2):
        for perm in itertools.permutations(range(4)):
            if all(sp.expand(r1[perm[k]] - r2[k]) == 0 for k in range(4)):
                return True
        return False
    classes = []
    for i in range(4):
        for cl in classes:
            if same(rows[i], rows[cl[0]]): cl.append(i); break
        else: classes.append([i])
    return classes

p, q = sp.symbols('p q')
# solutions of D_s = D_t = 0 for each pair {s,t}: which coordinates have equal squares
pair_solutions = {(2, 3): lambda e, z: (p, q, e * p, z * q),   # a0^2=a2^2, a1^2=a3^2
                  (1, 2): lambda e, z: (p, q, z * q, e * p),   # a0^2=a3^2, a1^2=a2^2
                  (1, 3): lambda e, z: (p, e * p, q, z * q)}   # a0^2=a1^2, a2^2=a3^2
for (s, t), make in pair_solutions.items():
    for e, z in itertools.product((1, -1), repeat=2):
        v = make(e, z)
        check(sp.expand(D(s, v)) == 0 and sp.expand(D(t, v)) == 0, f"D_{s}=D_{t}=0 at {v}")
        # conditions on the left factor a: rows pair up
        Bq = (L(v) * R(b)).applyfunc(lambda x: sp.expand(x ** 2))
        cls = multiset_pairs([list(Bq.row(i)) for i in range(4)])
        check(len(cls) <= 2, f"a={v}: row classes {cls}")
        # conditions on the right factor b: columns pair up
        Bq = (L(a) * R(v)).applyfunc(lambda x: sp.expand(x ** 2))
        cls = multiset_pairs([list(Bq.col(j)) for j in range(4)])
        check(len(cls) <= 2, f"b={v}: column classes {cls}")

M = sp.Matrix([[216, -106, -258, -237], [237, 258, -106, 216], [218, -288, 141, 174], [-174, -141, -288, 218]])
check(M * M.T == 425 ** 2 * sp.eye(4), "witness: M M^T = 425^2 I")
check(all(sum(M[x, x ^ c] ** 2 for x in range(4)) == 425 ** 2 for c in range(4)), "witness: all four XOR sums equal 425^2")
nd = len({x * x for x in M})
check(nd == 8, f"witness: {nd} distinct squared entries")
print("ALL PASS" if ok else "FAILURE"); sys.exit(0 if ok else 1)
