"""Test of Theorem 1 on examples, in exact arithmetic (Python 3 standard library).
Usage: python3 bodies.py PATH_TO_ORDERS [NUMBER]
Takes bodies K = Q cut by up to six half-spaces f.x <= 1 with |f|_1 = 2, computes the
sets S and D, gets the sixteen orders from the program `orders', and tests that the
sixteen perturbed diagonals illuminate every vertex of K, hence all of K."""
import random
import subprocess
import sys
from itertools import combinations, product

N = 6                                      # all functionals are multiplied by N
BASE = [(6, 6, 0, 0), (3, 3, 3, 3), (6, 3, 3, 0), (6, 2, 2, 2), (4, 4, 2, 2), (5, 4, 2, 1), (4, 4, 4, 0), (5, 5, 1, 1)]
UNIT = [tuple(N * e if i == k else 0 for i in range(4)) for k in range(4) for e in (1, -1)]


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def vertices(F):
    """Homogeneous vertices (x, w), w > 0, of {f.x <= N for f in F}."""
    out = {}
    for sub in combinations(F, 4):
        # solve f.x = N w: signed minors of the 4 x 5 matrix (f, -N)
        M = [f + (-N,) for f in sub]
        X = []
        for k in range(5):
            m = [r[:k] + r[k + 1:] for r in M]
            d = sum((-1) ** j * m[0][j] * det3(*[r[:j] + r[j + 1:] for r in m[1:]]) for j in range(4))
            X.append((-1) ** k * d)
        if X[4] == 0:
            continue
        if X[4] < 0:
            X = [-t for t in X]
        if all(sum(a * b for a, b in zip(f, X)) <= N * X[4] for f in F):
            out[tuple(t / X[4] for t in X[:4])] = X
    return list(out.values())


def signed_pairs():
    for i, j in combinations(range(4), 2):
        for si, sj in product((1, -1), repeat=2):
            w = [0] * 4
            w[i], w[j] = si, sj
            yield w


def main():
    random.seed(4)
    number = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    bodies, lines = [], []
    for _ in range(number):
        F = set(UNIT)
        for _ in range(random.randint(1, 6)):
            f = random.sample(random.choice(BASE), 4)
            F.add(tuple(random.choice((1, -1)) * a for a in f))
        F = sorted(F)
        V = vertices(F)
        S = D = 0
        for k, w in enumerate(signed_pairs()):
            if all(sum(a * b for a, b in zip(f, w)) <= N for f in F):
                S |= 1 << k
            if all(sum(a * b for a, b in zip(w, x)) <= x[4] for x in V):
                D |= 1 << k
        assert not S & D
        bodies.append((F, V, S, D))
        lines.append(f"{D} {S}\n")
    res = subprocess.run([sys.argv[1], "one"], input="".join(lines), capture_output=True, text=True, check=True).stdout.split("\n")
    d, E = 100, 100000                     # delta = 1/d, epsilon = 1/E
    ties = total = plain = 0
    for (F, V, S, D), line in zip(bodies, res):
        labels = []
        for u, p in enumerate(line.split()):
            p = [int(t) for t in p.split(",")]
            v = [0] * 4
            v[p[0]], v[p[1]], v[p[2]] = d + 1, d, 1
            labels.append([(-1 if u >> i & 1 else 1) * (E * d + v[i]) for i in range(4)])
        ok = True
        for x in V:
            tight = [f for f in F if sum(a * b for a, b in zip(f, x)) == N * x[4]]
            assert any(all(sum(a * b for a, b in zip(f, y)) > 0 for f in tight) for y in labels), (F, x)
            total += 1
            ok &= any(all(sum(a * b for a, b in zip(f, s)) > 0 for f in tight) for s in product((1, -1), repeat=4))
        plain += ok
        ties += bool(S and D)
    print(f"bodies tested: {number}, vertices: {total}, S and D both nonempty: {ties}, unperturbed diagonals suffice: {plain}")


main()
