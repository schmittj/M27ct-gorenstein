# The tautological ring of M_{2,7}^ct in codimension 4

This repository contains the code, the logs and the documentation of a computer calculation showing that

- dim R^4(M_{2,7}^ct) = 52330, and
- the pairing R^4(M_{2,7}^ct) × R^4(M_{2,7}^ct) → Q, (α, β) ↦ ∫_{M̄_{2,7}} ᾱ β̄ λ_2, is perfect.

This settles the last open case in the classification of the pairs (g,n) for which the tautological ring of the moduli space M_{g,n}^ct of curves of compact type is Gorenstein, see S. Canning, H. Larson, J. Schmitt, *The Gorenstein property and Pixton's conjecture for compact type moduli*, [arXiv:2607.02249](https://arxiv.org/abs/2607.02249).

## Where to start

- `docs/M27ct_codim4_report.pdf`: a five-page report (one-page summary, method, results, verification).
- `docs/MATH.md`: the seven mathematical claims the proof rests on, with all hypotheses, and a map from claims to code.
- `results/final3/`: manifest (hashes of code and inputs, software versions) and logs of the final run.

## Method in brief

Let S^4 be the vector space spanned by the 1,036,115 decorated strata classes of degree 4 on M_{2,7}^ct (stable trees with ψ and κ decorations).

1. **Lower bound.** The rank of the pairing on R^4 equals the rank of the pairing matrix G on the generators of S^4, so no basis of R^4 is needed. `ctpair.py` computes G directly for decorated tree strata: the Graber–Pandharipande product formula is organised from the side of one factor, only trees contribute after multiplication with λ_g, and all vertex integrals are given by the λ_g-formula. The matrix G is S_7-invariant, so modulo a prime p > 7 its rank is the sum over the 15 irreducible representations V_λ of S_7 of dim(V_λ) times the rank of a block of size at most 11486 (`iso.py`). Only the 4570 rows of G belonging to orbit representatives are needed.
2. **Upper bound.** The interior 3-spin relations on single moduli spaces are computed with [admcycles](https://gitlab.com/modulispaces/admcycles) and converted to the monomial κ basis; they are glued into boundary strata with `fz.py` and projected to the same 15 blocks. This gives a lower bound for the dimension of the space of relations.
3. Both bounds give 52330, for p = 65521 and p = 65519. In each block the two ranks add up to the multiplicity of V_λ in S^4.

| λ | dim V_λ | multiplicity in S^4 | pairing rank | relation rank |
|---|---|---|---|---|
| (7) | 1 | 4570 | 292 | 4278 |
| (6,1) | 6 | 9614 | 551 | 9063 |
| (5,2) | 14 | 11486 | 647 | 10839 |
| (5,1,1) | 15 | 6781 | 331 | 6450 |
| (4,3) | 14 | 7807 | 438 | 7369 |
| (4,2,1) | 35 | 9305 | 468 | 8837 |
| (4,1,1,1) | 20 | 1839 | 71 | 1768 |
| (3,3,1) | 21 | 4211 | 203 | 4008 |
| (3,2,2) | 21 | 2957 | 146 | 2811 |
| (3,2,1,1) | 35 | 2199 | 86 | 2113 |
| (3,1,1,1,1) | 15 | 154 | 4 | 150 |
| (2,2,2,1) | 14 | 584 | 25 | 559 |
| (2,2,1,1,1) | 14 | 115 | 2 | 113 |
| (2,1,1,1,1,1) | 6 | 0 | 0 | 0 |
| (1,1,1,1,1,1,1) | 1 | 0 | 0 | 0 |

The column "pairing rank" is the decomposition of R^4(M_{2,7}^ct) as a representation of S_7.

## Contents

| Path | Content |
|---|---|
| `ctpair.py` | enumeration of trees and generators, vertex integrals, rows of the pairing matrix |
| `iso.py` | S_n-orbits, Specht modules mod p, isotypic blocks of the pairing, projection of relations, independent rank computation |
| `fz.py` | conversion of admcycles strata to κ-monomial generators, interior relations, gluing |
| `jobs/` | the pipeline of the final run; `jobs/final_run.sh` is the driver |
| `tests/` | validation on small cases against admcycles and against known dimensions |
| `results/final3/` | manifest and logs of the final run (26 November 2026) |
| `docs/` | report and mathematical write-up |
| `reviews/` | briefs and material of the review process, see `REVIEW.md` |

The files `ctpair.py`, `iso.py`, `fz.py` and `jobs/*` are byte-identical to the ones used in the final run; their sha256 hashes are listed in `results/final3/final3/manifest.txt`. For this reason some known cosmetic issues (an overstated docstring in `jobs/stage5_orthogonality.py`, paths of the machine the run was done on in `jobs/final_run.sh`) have not been edited; they are documented in `docs/MATH.md`.

## Reproducing

Requirements: SageMath 10.10 (with NumPy and SciPy), and admcycles at commit `1e4b71c` installed in the same environment (needed for the upper bound only). The final run used one machine with 72 cores and 503 GB of memory and took about ten hours; the pairing rows alone take about 8 minutes on 56 cores.

`jobs/final_run.sh CODEDIR OUTDIR` runs everything from the enumeration of generators to the two bounds; the paths of the environment and of the admcycles checkout at the top of the script have to be adapted. The script requires a fresh output directory and only reports completion if both bounds are certified as 52330 at both primes.

The tests in `tests/` run on a laptop, for example `sage -python tests/val_decorated.py 25` and `sage -python tests/val_iso.py 7` (admcycles must be importable).

## Verification and review

See `REVIEW.md` for the checks inside the final run, the tests on small cases, and the review of mathematics and code by four independent AI models.

## Use of AI

The computation was designed, implemented and run by the AI system Claude (Anthropic; model Claude Fable 5.2, used through Claude Code) under the supervision of Johannes Schmitt. Mathematics and code were reviewed by further AI models as described in `REVIEW.md`.
