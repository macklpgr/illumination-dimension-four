"""Exact finite check for the seven-pair rigidity lemma (Lemma 3.3 of the paper).

Run python3 rigidity.py with SymPy, assertions enabled.
The loops use only integer or rational arithmetic.
"""

from itertools import combinations, product
from collections import Counter
import sympy as sp

n = 7
pts = range(n)
tri = list(combinations(pts, 3))
subtri = list(combinations(range(1, n), 3))
quad = [
    [subtri.index(T) for T in combinations(Q, 3)] for Q in combinations(range(1, n), 4)
]
quadlist = [[q for q in quad if q[-1] == t] for t in range(len(subtri))]


def chiro(s=()):
    # Enumerate sign lists in the prescribed ordering, allowing at most
    # one sign change in the restriction to each increasing quadruple.
    if len(s) == len(subtri):
        yield (1,) * 15 + s
        return
    for a in [1, -1]:
        t = s + (a,)
        if all(
            sum(t[i] != t[j] for i, j in zip(q, q[1:])) <= 1 for q in quadlist[len(s)]
        ):
            yield from chiro(t)


def row(i, j, k):
    if i == j or j == k or i == k:
        return 0, 0
    return tri.index(tuple(sorted((i, j, k)))), (-1) ** ((i > j) + (j > k) + (i > k))


def mat(s):
    # Write both alternating projected vector identities for each center
    # as signed minor equations by wedging with each projected vector.
    def f(i, j, k):
        idx, pm = row(i, j, k)
        return s[idx] * pm

    A = []
    for i in pts:
        j = 0 if i != 0 else 1
        eps = {k: f(i, j, k) if k != j else 1 for k in pts}
        seq = sorted(
            [k for k in pts if k != i],
            key=lambda k: sum(eps[h] * eps[k] * f(i, h, k) for h in pts),
        )
        assert all(eps[h] * eps[k] * f(i, h, k) > 0 for h, k in combinations(seq, 2))
        for t in [0, 1]:
            for h in seq:
                a = [0] * len(tri)
                for k, m in zip(seq[t::2], (1, -1, 1)):
                    idx, pm = row(i, h, k)
                    a[idx] += eps[k] * m * pm * s[idx]
                A.append(a)
    return sp.Matrix(A)


def integer_ray(x):
    u = x / min(t for t in x if t > 0)
    assert all(t.is_integer for t in u)
    return tuple(map(int, u))


def rays(A):
    # In nullity two, every extremal ray has a nontrivial zero coordinate.
    B = A.nullspace()
    if len(B) == 0:
        return ()
    if len(B) == 1:
        x = B[0]
        if sum(x) < 0:
            x = -x
        assert min(x) == 0
        return (integer_ray(x),)
    assert len(B) == 2
    x, y = B
    rays = set()
    for a, b in set(zip(x, y)):
        z = b * x - a * y
        if sum(z) < 0:
            z = -z
        if min(z) == 0 and max(z) > 0:
            rays.add(integer_ray(z))
    assert len(rays) == 2
    return tuple(sorted(rays))


def check(s):
    # Find three fixed sign rows giving projection multiplicities 1,2,2,2.
    # A fourth row can vary on the single remaining fiber. Endpoint and
    # midpoint verification suffices because the equations are quadratic.
    A = mat(s)
    R = rays(A)
    if len(R) == 0:
        return 0

    def coeffs(r):
        result = []
        for i, j in combinations(pts, 2):
            eq = []
            for h in pts:
                idx, pm = row(i, j, h)
                eq.append(pm * s[idx] * r[idx])
            result.append(tuple(eq))
        return result

    def ok(v, M):
        return all(not sum(a * b for a, b in zip(v, eq)) for eq in M)

    def signs(r):
        M = coeffs(r)
        return {v for v in product((-1, 1), repeat=7) if ok(v, M)}

    L, Rt = R[0], R[-1]
    S, T = signs(L), signs(Rt)
    com = [v for v in S & T if v[0] == 1]
    assert len(com) == (4 if L == Rt else 3)
    for rows in combinations(com, 3):

        def key(x):
            return tuple(a * x[0] for a in x)

        P = list(zip(*rows))
        count = Counter(map(key, P))
        if sorted(count.values()) != [1, 2, 2, 2]:
            continue
        (h,) = [i for i, x in enumerate(P) if count[key(x)] == 1]
        for v in S:
            if len(set(key((*x, b)) for x, b in zip(P, v))) != 7:
                continue
            w = tuple(-b if i == h and L != Rt else b for i, b in enumerate(v))
            if w not in T:
                continue
            if not ok(
                tuple(a + b for a, b in zip(v, w)),
                coeffs([a + b for a, b in zip(L, Rt)]),
            ):
                continue
            return len(R)
    raise ValueError((s, R, com))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    counts = Counter(map(check, chiro()))
    assert counts == {0: 572, 1: 224, 2: 112}
    print(counts)
