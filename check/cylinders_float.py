"""Floating-point second computation for the eight-cylinder certificate. Needs NumPy.
It finds the vertices of all cells again by batched linear solves, without using the
formulas of cylinders.cpp, and prints the two maxima that Lemma 5.2 bounds by 0.99 and 3."""
from itertools import combinations, product
from pathlib import Path
import numpy as np

U, N = 5, 13
rec = np.loadtxt(Path(__file__).with_name("cylinders.txt"))[:, 5:].reshape(-1, N, 4) / 1e4
subs = np.array([c for c in combinations(range(N), 5) if c[0] < U <= c[-1]])
signs = np.array([(1,) + p for p in product((1, -1), repeat=4)], float)[None]
strip = (subs < U)[:, None]
radius = ratio = 0
for A in rec:
    # unknowns x and y = f(x):  z.x = s  for a strip row,  d.x = s y  for a line
    M = np.zeros((len(subs), 16, 5, 5))
    M[..., :4] = A[subs][:, None]
    M[..., 4] = np.where(strip, 0, -signs)
    rhs = np.where(strip, signs, 0.0)
    ok = abs(np.linalg.det(M)) > 1e-11
    X = np.linalg.solve(M[ok], rhs[ok][..., None])[..., 0]
    x, y = X[:, :4], X[:, 4]
    P = abs(x @ A.T)
    f = (P[:, :U].max(1) <= 1 + 1e-7) & (P[:, U:].max(1) <= y + 1e-7) & (y > 1e-9)
    n = (x[f] ** 2).sum(1)
    radius = max(radius, (n - y[f] ** 2).max())
    ratio = max(ratio, (np.sqrt(n) / y[f]).max())
print(f"{len(rec)} records, max |x|^2 - f^2 = {radius:.5f}, max |x|/f = {ratio:.4f}")
