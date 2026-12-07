# Verification and review

## What the result depends on

- Pixton's 3-spin relations hold (Pandharipande–Pixton–Zvonkine; Janda in Chow).
- admcycles (commit `1e4b71c`) computes the interior 3-spin relations on a single moduli space M_{h,m}^ct correctly. The lower bound does not use admcycles.
- Decorated strata span the tautological ring and satisfy the product formula of Graber–Pandharipande; R^{>2h−3+m}(M_{h,m}^ct) = 0 (Graber–Vakil, Faber–Pandharipande); the λ_g-formula (Faber–Pandharipande); the κ pushforward formula (Arbarello–Cornalba).
- SageMath 10.10 (Specht matrices, whose defining properties are checked in the run; ranks, which are double-checked), NumPy, SciPy.
- The code in this repository.

## Tests on small cases (`tests/`)

- Generator counts agree with `admcycles.DR.all_strata` (compact type).
- 950 sampled pairings in genus 1 to 3 agree with products of decorated strata in admcycles, evaluated against λ_g.
- The sum of the block ranks equals the rank of the full pairing matrix and the known dimension of R^r(M_{g,n}^ct) in seven cases.
- The relations have rank (number of generators − dim R^r) in ten cases and are orthogonal to the pairing.
- For each irreducible representation separately, relation rank + pairing rank = multiplicity.

## Checks inside the final run (hard failures if violated)

- For both primes, the 15 Specht modules satisfy the Coxeter relations, have End = F_p and no homomorphisms between different ones.
- All 56,088,608 nonzero stored entries satisfy G(x_i, σx_j) = G(x_j, σ⁻¹x_i). A row is computed from the side of its first argument, so the two sides are computed along different code paths. Every row is invariant under the stabiliser of its representative.
- Every block rank, for the pairing and for the relations, is computed by Sage and by a separate plain elimination.
- The multiplicities add up to 1,036,115, which is asserted to agree with the count of admcycles.
- Every relation vector used is orthogonal to all 4570 stored pairing rows at both primes. This is a necessary condition for a relation only; it is corroboration and not part of the proof.
- The run records hashes of all code and of the admcycles commit, starts from an empty directory and only reports completion if both bounds are 52330 at both primes.

## Review by AI models

Four models reviewed the mathematical write-up and the code independently, with the instruction to look for errors: Claude Fable and Claude Opus (Anthropic), and gpt-6-astra and gpt-6.2-astra (OpenAI, through the codex CLI). The briefs are `reviews/prompt_round1.txt` (pairing and isotypic decomposition), `reviews/prompt_round2.txt` (relations and pipeline) and `reviews/prompt_round3.txt` (confirmation pass on the final commit and the run record).

- Rounds 1 and 2: none of the four found an error in the mathematics or in the code computing the bounds. Their findings concerned the rigor chain and the robustness of the pipeline (irreducibility checks to be run in production, independent certification of ranks, reuse of old files, disabled assertions, unchecked exit codes, missing explicit targets, provenance of the library used). All were implemented before the final run.
- Round 3: all four confirmed the final commit and the run record, by inspection of code and logs (not by recomputation of the large matrices). Remaining notes are of low severity and are recorded in `docs/MATH.md`.
- Independent work by the reviewers includes: a separate implementation of the product formula, which agrees with `ctpair.py` on 801 entries of the (2,7) matrix, including pairs of strata with four edges each; comparison of the relation spans with `list_all_FZ` of admcycles after conversion to the monomial basis in nine small cases; brute-force isotypic decompositions compared with `iso.py`.

The reports of the two codex reviewers are included verbatim in `reviews/astra/` and `reviews/gpt62/`. The reports of the two Claude reviewers were returned inside the working session and are not available as files; the test scripts they wrote are in `reviews/fable/` and `reviews/opus/`. Paths in these files have been shortened.
