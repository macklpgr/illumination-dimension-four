# Partial results on Hadwiger's covering conjecture in dimension four

[Hexagon 2612.10827](https://hexagonmath.org/2612.10827) · [interactive page](https://onlytheorems.com/paper/illumination-dimension-four)

A direction *illuminates* a boundary point of a convex body if a small step in that direction leads into the interior. Hadwiger's covering conjecture says that 2ᵈ directions are enough for the whole boundary of every d-dimensional convex body.

**The conjecture stays open in dimension four, also for centrally symmetric bodies.** The smallest general bound for centrally symmetric four-dimensional bodies that we found is 22, in a [computer-generated note curated by Andriy Prymak](https://hexagonmath.org/2612.03105). This paper proves 16 or fewer for some classes of bodies in dimension four:

- **Between a cube and its half.** There is η > 0 such that 16 directions suffice for every convex body K with Q/(2+η) ⊆ K ⊆ Q, where Q is a parallelotope centred at the origin. K need not be symmetric. In particular this holds for every centrally symmetric body at Banach–Mazur distance at most 2+η from the cube, and then the directions form opposite pairs. The proof gives no value of η.
- **Seven antipodal pairs.** If a centrally symmetric body that is not a parallelotope has seven opposite pairs of boundary points and all 14 points are mutually antipodal, it needs exactly 14 directions.
- **Few vertices.** A centrally symmetric polytope with at most 20 vertices that is not a parallelotope needs at most 14 directions, and this is sharp. With at most 26 vertices 16 suffice.
- **Few contact points.** If a John decomposition of the identity uses at most five pairs of contact points, 16 directions suffice. This includes all centrally symmetric polytopes with at most ten facets.

Files: [PDF](paper/main.pdf), [source](paper/main.tex), [programs](check).

## Check it yourself

The proofs reduce to finite statements, which programs check in exact arithmetic. You need Python 3.8 or later and a C++17 compiler (GCC or Clang). This runs the checks and compares the result with `check/output.txt`. It takes a few minutes:

```sh
sh check/all.sh
```

| Program | What it checks |
|---|---|
| `orders.cpp` | the lemma on orders for all 3²⁴ = 282,429,536,481 ways to colour the 24 vectors ±eᵢ±eⱼ, without use of symmetry, and the symmetric version |
| `families.cpp`, `audit.cpp`, `symmetric.py` | the same with a separate implementation, up to symmetry |
| `bodies.py` | tests the first theorem on 400 polytopes |
| `seven.py` | the position of seven antipodal pairs |
| `slabs.py` | the vertex numbers of 93 polytopes |
| `cylinders.py`, `cylinders.cpp` | the certificate `cylinders.txt` for five contact pairs |

Two more checks need extra packages: `rigidity.py` (SymPy) repeats the work of `seven.py` with another implementation, and `cylinders_float.py` (NumPy) recomputes the certificate in floating-point arithmetic, which is not rigorous.

The arguments that lead from convex bodies to these finite statements are in the paper. There is no formal proof.

## Who did what

AI systems run by Mack Grenfell did the mathematics and the writing. GPT-6.3 Astra in Codex found the theorems and proofs and wrote the first drafts and most programs. Claude Opus 5.6 merged the drafts, re-derived the proofs, wrote the paper and wrote `orders.cpp`, `bodies.py`, `seven.py` and `cylinders_float.py`.

No person has checked the proofs, and the paper has not been peer reviewed. If you find a mistake, please open an issue.

Code is under the MIT licence, and the paper is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
