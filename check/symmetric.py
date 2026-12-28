"""Exact combinatorial lemma for symmetric colourings (Lemma 2.2 of the paper). Python 3 standard library."""
from itertools import permutations, combinations, product
from collections import Counter

I = range(4)
# Corner modulo overall reversal, with coordinate 3 positive.
corners = range(8)
pairs = list(combinations(I, 2))
orders = list(permutations(I))
ALL = (1 << len(orders)) - 1


def flip(s, i):
    return s ^ (1 << i if i < 3 else 7)


def pair(s, i, j, reverse=False):
    """Class of sigma_i e_i + (-1)^reverse sigma_j e_j modulo sign."""
    t = ((s >> i) ^ (s >> j) ^ int(reverse)) & 1
    return 2 * pairs.index(tuple(sorted((i, j)))) + t


def constraints(S, D):
    # Each clause lists the allowed (corner, permutation) witnesses.
    for z in I:
        for s in corners:
            t = flip(s, z)
            if s > t:
                continue
            F = {i for i in I if i != z and
                 all(pair(s, i, j) not in D for j in I if j not in (z, i))}
            if not F:
                continue

            def good_z(u, p):
                if len(F) == 1:
                    i, = F
                    return pair(u, i, z, True) not in D or p.index(i) < p.index(z)
                return (z == p[3] or
                        (z == p[2] and (p[3] not in F or pair(u, p[3], z, True) not in D)))
            yield {u: [p for p in orders if good_z(u, p)] for u in (s, t)}

    for i in I:
        for size in (2, 3):
            for Z in combinations([j for j in I if j != i], size):
                for s in corners:
                    middle = set(I) - {i} - set(Z)
                    if any(pair(s, i, j) in D for j in middle):
                        continue
                    completions = [u for u in corners if all(
                        pair(s, i, j) == pair(u, i, j) for j in middle)]
                    if s != min(completions):
                        continue
                    yield {u: [p for p in orders if
                               i == p[0] or (i == p[1] and
                               (p[0] not in Z or pair(u, i, p[0], True) not in D))]
                           for u in completions}

    for e in sorted(S):
        i, j = pairs[e // 2]
        yield {s: [p for p in orders if
                   {p[0], p[1]} == {i, j} or
                   ({p[0], p[2]} == {i, j} and pair(s, p[2], p[1], True) in S)]
               for s in corners if pair(s, i, j) == e}


def find(clauses, masks):
    best = None
    for clause in clauses:
        if any(masks[s] & m == masks[s] for s, m in clause):
            continue
        choices = [(s, masks[s] & m) for s, m in clause if masks[s] & m]
        if not choices:
            return None
        if best is None or len(choices) < len(best):
            best = choices
    if best is None:
        return [orders[m.bit_length() - 1] for m in masks]
    for s, m in best:
        result = find(clauses, masks[:s] + [m] + masks[s+1:])
        if result is not None:
            return result
    return None


def check(S, D):
    rules = list(constraints(S, D))
    clauses = [[(s, sum(1 << orders.index(p) for p in ps))
                for s, ps in rule.items()] for rule in rules]
    witness = find(clauses, [ALL] * 8)
    if witness is None or not all(any(witness[s] in ps for s, ps in rule.items())
                                  for rule in rules):
        raise ValueError((S, D))


def main():
    maps = {tuple(pair(s, p[i], p[j], t) for i, j in pairs for t in (0, 1))
            for p in orders for s in corners}
    if len(maps) != 192 or any(sorted(m) != list(range(12)) for m in maps):
        raise ValueError("Invalid symmetry action")
    seen = set()
    counts = Counter()
    for colors in product(range(3), repeat=12):
        if bytes(colors) in seen:
            continue
        S = {i for i, c in enumerate(colors) if c == 1}
        D = {i for i, c in enumerate(colors) if c == 2}
        check(S, D)
        counts[len(D)] += 1
        seen.update(bytes(colors[i] for i in m) for m in maps)
    print("Representatives by size of D:", sorted(counts.items()))
    print("Checked", sum(counts.values()), "orbits covering", len(seen), "colorings")


if __name__ == '__main__':
    main()
