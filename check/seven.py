"""Second check of the calculation for seven antipodal pairs (Lemma 3.3 of the paper).
Python 3, standard library, integers and fractions only. Independent of rigidity.py:
other enumeration of sign lists, other elimination, other test of the conclusion."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from collections import Counter

T = list(combinations(range(7), 3))
pos = {t: k for k, t in enumerate(T)}


def parity(t):
    return (-1) ** sum(a > b for a, b in combinations(t, 2))


def sign_lists():
    """All signs of [ijk], 1<=i<j<k<=6, with at most one change on each 4-set."""
    sub = list(combinations(range(1, 7), 3))
    quads = [[sub.index(t) for t in combinations(q, 3)] for q in combinations(range(1, 7), 4)]
    for bits in range(1 << 20):
        s = [1 if bits >> k & 1 else -1 for k in range(20)]
        if all((s[a] != s[b]) + (s[b] != s[c]) + (s[c] != s[d]) <= 1 for a, b, c, d in quads):
            yield {**{(0, i, j): 1 for i, j in combinations(range(1, 7), 2)}, **dict(zip(sub, s))}


def kernel(rows, n):
    """Basis of the rational kernel."""
    piv = {}
    for r in rows:
        r = [Q(x) for x in r]
        for c, p in piv.items():
            if r[c]:
                f = r[c]
                r = [x - f * y for x, y in zip(r, p)]
        c = next((k for k in range(n) if r[k]), None)
        if c is None:
            continue
        r = [x / r[c] for x in r]
        for d in piv:
            f = piv[d][c]
            if f:
                piv[d] = [x - f * y for x, y in zip(piv[d], r)]
        piv[c] = r
    out = []
    for f in (k for k in range(n) if k not in piv):
        v = [Q(0)] * n
        v[f] = Q(1)
        for c, p in piv.items():
            v[c] = -p[f]
        out.append(v)
    return out


def equations(s):
    sg = lambda i, j, k: parity((i, j, k)) * s[tuple(sorted((i, j, k)))]
    rows = []
    for i in range(7):
        rest = [k for k in range(7) if k != i]
        # signs e and an order z_0,...,z_5 with [i, e_a a, e_b b] > 0 for a before b
        found = [(z, e) for z in permutations(rest) if z[0] == rest[0]
                 for e in [{k: 1 if k == z[0] else sg(i, z[0], k) for k in rest}]
                 if all(e[a] * e[b] * sg(i, a, b) > 0 for a, b in combinations(z, 2))]
        assert len(found) == 1
        z, e = found[0]
        for a, b, c in (z[::2], z[1::2]):
            for h in rest:
                r = [0] * 35
                for k, m in ((a, 1), (b, -1), (c, 1)):
                    if k != h:
                        t = tuple(sorted((i, h, k)))
                        r[pos[t]] += m * e[k] * sg(i, h, k)   # [i,h,k] = sg * |[t]|
                if any(r):
                    rows.append(r)
    return rows


def nonnegative_rays(basis):
    if not basis:
        return []
    if len(basis) == 1:
        cand = [basis[0], [-x for x in basis[0]]]
    else:
        assert len(basis) == 2
        u, v = basis
        cand = []
        for a, b in set(zip(u, v)):
            w = [b * x - a * y for x, y in zip(u, v)]
            cand += [w, [-x for x in w]]
    out = set()
    for w in cand:
        if min(w) >= 0 and max(w) > 0:
            m = sum(w)
            out.add(tuple(x / m for x in w))
    return sorted(out)


def sign_rows(s, r):
    """All v in {1,-1}^7, v_0 = 1, with sum_h v_h [i,j,h] = 0 for all i, j."""
    M = []
    for i, j in combinations(range(7), 2):
        row = [0] * 7
        for h in range(7):
            if h not in (i, j):
                t = tuple(sorted((i, j, h)))
                row[h] = parity((i, j, h)) * s[t] * r[pos[t]]
        M.append(row)
    return [v for v in product((1, -1), repeat=7) if v[0] == 1
            and all(sum(a * b for a, b in zip(v, row)) == 0 for row in M)], M


def conclusion(s, rays):
    L, R = rays[0], rays[-1]
    (SL, ML), (SR, MR) = sign_rows(s, L), sign_rows(s, R)
    for tri in combinations([v for v in SL if v in SR], 3):
        cols = [tuple(v[h] * tri[0][h] for v in tri) for h in range(7)]
        if sorted(Counter(cols).values()) != [1, 2, 2, 2]:
            continue
        single = next(h for h in range(7) if cols.count(cols[h]) == 1)
        for v in SL:
            al = [v[h] * tri[0][h] for h in range(7)]
            if any(cols[a] == cols[b] and al[a] == al[b] for a, b in combinations(range(7), 2)):
                continue
            for w in SR:
                for g in (1, -1):
                    w1 = [g * x for x in w]
                    if any(w1[h] != v[h] for h in range(7) if h != single):
                        continue
                    # (1-t)v+tw against (1-t)ML+tMR: the mixed term must vanish
                    if all(sum(a * b for a, b in zip(v, y)) + sum(a * b for a, b in zip(w1, x)) == 0
                           for x, y in zip(ML, MR)):
                        return True
    return False


count = Counter()
for s in sign_lists():
    basis = kernel(equations(s), 35)
    rays = nonnegative_rays(basis)
    assert len(rays) == len(basis) <= 2
    count[len(rays)] += 1
    if rays:
        assert conclusion(s, rays), s
assert count == {0: 572, 1: 224, 2: 112}
print("seven pairs, second check:", sum(count.values()), "sign lists, rays", dict(sorted(count.items())))
