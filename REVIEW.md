# Verification and review

## What the result depends on

- Pixton's 3-spin relations hold (Pandharipande–Pixton–Zvonkine; Janda in Chow).
- admcycles (commit `1e4b71c`) computes the interior 3-spin relations on a single moduli space M_{h,m}^ct correctly. The lower bound does not use admcycles.
- Decorated strata span the tautological ring and satisfy the product formula of Graber–Pandharipande; R^{>2h−3+m}(M_{h,m}^ct) = 0 (Graber–Vakil, Faber–Pandharipande); the λ_g-formula (Faber–Pandharipande); the κ pushforward formula (Arbarello–Cornalba).
- SageMath 10.10 (Specht matrices, whose defining properties are checked in the run; ranks, which are double-checked), NumPy, SciPy.
- The code in this repository.

## Tests on small cases (`tests/`)

The following are the outcomes of our own runs of these scripts; transcripts of these runs are not included.

- `val_decorated.py 25`: generator counts agree with `admcycles.DR.all_strata` (compact type) in all cases of the script, and 950 sampled pairings in genus 1 to 3 (25 per choice of degrees) agree with products of decorated strata in admcycles, evaluated against λ_g.
- `val_iso.py 7`: the sum of the block ranks equals the rank of the full pairing matrix in seven cases; in five of them the script also compares with the tabulated dimension of R^r(M_{g,n}^ct).
- `val_fz.py 10`: in ten cases the relations have rank (number of generators − dim R^r), and every relation is orthogonal to the generators of complementary degree (all of them, or a seeded sample of 400 if there are more).
- `val_projector.py`: in three cases, for each irreducible representation separately, relation rank + pairing rank = multiplicity.

## Checks inside the final run (hard failures if violated)

- For both primes, the 15 Specht modules satisfy the Coxeter relations, have End = F_p and no homomorphisms between different ones.
- All 56,088,608 nonzero stored entries satisfy G(x_i, σx_j) = G(x_j, σ⁻¹x_i). The algorithm treats its two arguments asymmetrically (a row is computed from the side of its first argument), so for entries off the diagonal the two sides are computed from different inputs; this is a consistency check of one algorithm, not an independent implementation. Every row is invariant under the stabiliser of its representative.
- Every block rank, for the pairing and for the relations, is computed by Sage and by a separate plain elimination.
- The multiplicities add up to 1,036,115, which is asserted to agree with the count of admcycles.
- Every relation vector used is orthogonal to all 4570 stored pairing rows at both primes. This is a necessary condition for a relation only; it is corroboration and not part of the proof.
- The run records hashes of all code and of the admcycles commit, starts from an empty directory and only reports completion if both bounds are 52330 at both primes.

## Review by AI models

Four models reviewed the mathematical write-up and the code independently, with the instruction to look for errors: Claude Fable and Claude Opus (Anthropic), and gpt-6-astra and gpt-6.2-astra (OpenAI, through the codex CLI). The briefs are `reviews/prompt_round1.txt` (pairing and isotypic decomposition), `reviews/prompt_round2.txt` (relations and pipeline) and `reviews/prompt_round3.txt` (confirmation pass on the final commit and the run record).

- Rounds 1 and 2: none of the four found an error in the mathematics, or in the code computing the bounds at the parameters of the production run (n = 7, p = 65521 and 65519). One reviewer found an integer overflow giving a wrong rank for much larger primes (`reviews/astra/round1_REPORT.md`, finding 1); guards against this were added. The other findings concerned the rigor chain and the robustness of the pipeline. Implemented before the final run: irreducibility checks inside the run, a second rank computation for every block, a fresh output directory without reuse of old files, refusal to run with assertions disabled, checked exit codes, explicit targets, a check that the library used is the pinned checkout, checks of the orbit list between stages.
- Round 3: all four confirmed the final commit and the run record, by inspection of code and logs (not by recomputation of the large matrices). Not fixed, because the files of the final run are kept unchanged: the driver accepts a relative output path (`reviews/gpt62/round3_REPORT.md`, finding 1; the final run used absolute paths), and the notes listed in the round 3 section of `docs/MATH.md`.
- Independent work by the reviewers includes: a separate implementation of the product formula (`reviews/fable/gp_ref.py`), reported to agree with `ctpair.py` on 801 entries of the (2,7) matrix, including pairs of strata with four edges each; comparisons of the relation spans with `list_all_FZ` of admcycles after conversion to the monomial basis in small cases (`reviews/astra/round2_REPORT.md`, and `reviews/opus/fz_vs_adm.py`, reported for nine cases); brute-force isotypic decompositions compared with `iso.py`.

The six reports of the two codex reviewers are included in `reviews/astra/` and `reviews/gpt62/`, unchanged except that local paths have been shortened. They refer to scripts, logs and a working log (`STATUS.md`) of the working directory that are not part of this repository. The reports of the two Claude reviewers were returned inside the working session and are not available as files, so their verdicts and the numbers quoted from them above are reported by us; the test scripts they wrote are in `reviews/fable/` and `reviews/opus/`. The models used, the supervision and the independence of the review sessions are likewise as reported by us.
