"""Count vertices of centrally symmetric 4-bodies with four independent
pairs taking values +-1 on every facet. Uses integers and fractions only.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from functools import lru_cache

signs = [(1, *v) for v in product((-1, 1), repeat=3)]


def determinant(A):
    if len(A) == 1:
        return A[0][0]
    return sum(
        (-1) ** j * v * determinant([r[:j] + r[j + 1 :] for r in A[1:]])
        for j, v in enumerate(A[0])
    )


def dot(f, x):
    return sum(a * b for a, b in zip(f, x))


@lru_cache(None)
def corners(B):
    den = determinant(B)
    if not den:
        return ()
    return [
        tuple(
            Fraction(
                determinant(
                    [row[:j] + (rhs,) + row[j + 1 :] for row, rhs in zip(B, b)]
                ),
                den,
            )
            for j in range(4)
        )
        for b in product((-1, 1), repeat=4)
    ]


def count(S):
    return len(
        {
            x
            for B in combinations(S, 4)
            for x in corners(B)
            if all(abs(dot(f, x)) <= 1 for f in S)
        }
    )


for n in range(5, 9):
    counts = Counter(count(S) for S in combinations(signs, n))
    assert max(counts) <= 14
    print(n, sorted(counts.items()))
