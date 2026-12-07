**astra — independent referee report, round 2 — 2026-11-25**

I found no mathematical error in Claims 5–6, no error in the conversion or gluing used in the target computation, and no int64 overflow at either production prime. Claim 7 is a correct conditional deduction. However, `jobs/final_run.sh`, as written, is not sufficient on its own to certify a frozen computation of the stated number: the provenance of reused relation files is not enforced, and some failure paths can leave or produce a success marker. I reproduced a stale-orbit failure that turns valid relations into invalid vectors and increases their computed rank.

This is a review of the inputs recorded in `input_sha256.txt`, with copies in `reviewed/`. All reviewed original files still matched those hashes at completion. The trusted reference package was extracted with `git archive origin/master admcycles` into `production/`; `origin/master` resolved to **1e4b71c4d5611508370c86ab0c3ce0bd33999cfe**. Thus the numerical reference used the requested production commit, not the other branch in the working tree. Scripts, logs, fixtures, and this report are under `reviews/astra/round2/`. Existing source and data were not modified.

**Findings, in decreasing severity**

1. **High: checkpoint files are reused without binding their coordinates or mathematical meaning to the current run.** Locations: `jobs/final_run.sh:6–9,17`; `jobs/stage2.py:15–18`; `jobs/stage3a.py:70–73,86–98`; `jobs/stage3b.py:16–26`; `jobs/stage3c.py:45–49`; `jobs/manifest.py:4–12`.

   Stage 1 regenerates the ordered orbit list, but stage 3a reuses `int274.pkl`, stage 3b reuses existing glued shards, and stage 3c reads every `glued/*.pkl`. These files store `(orbit index, position)` rather than generator keys and carry no hash of the ordered orbit list. A change in orbit order, choice of representative, or BFS point order can therefore reinterpret a valid relation as a different vector. Old shards outside the current job list are also included. Old `types/*.pkl` files can survive a change in relation code or basis convention. Merely omitting valid relations is safe; reinterpreting their coordinates is not.

   **Concrete reproduction:** in the genuine `(g,n,r)=(2,3,2)` example, I saved the sparse coordinates of all 58 relations, then re-rooted one size-three orbit and rebuilt its valid BFS/Schreier data. The generator set and representation remained unchanged. Feeding the old coordinates to `Projector` increased the weighted relation rank from **49 to 51**, changing the apparent upper bound from **24 to 22**. Independently, the full 73-by-73 `admcycles` pairing has rank **24**, and the reinterpreted vectors have **476 nonzero relation/pairing products**. Both orbit descriptions are legitimate; the missing binding is the failure. See `check_pipeline.py` and `check_pipeline.log`. This demonstrates the failure mechanism, not that the actual production files were stale.

   The pairing-row representative tag in `stage4_verify.py:21` is an improvement, but does not bind all column orbit indices and point positions. Likewise, hashing selected artifacts *after* consumption records their bytes without establishing their provenance. The final manifest omits the individual pairing rows, vertex-type files, and glued shards.

   The manifest is descriptive rather than enforcing a freeze: it hashes live code once, does not check that it remains unchanged, does not verify the expected admcycles commit or reject a dirty tree, and does not record the actual imported package path. Its Git subprocess failures are ignored. I ran it with a nonexistent library path; it exited successfully and printed `admcycles commit  | dirty: False` (`check_misc.log`).

   **Needed before relying on the wrapper:** require a new output directory, or validate checkpoint metadata against hashes of the code, library, ordered orbit list, and relevant parent inputs; consume a declared shard list. Bind the final result to those inputs. Refuse library/version/provenance failures rather than only printing them.

2. **Medium: the claimed hard mathematical checks disappear under Python optimization.** Locations: `jobs/final_run.sh:4,8–15`; `jobs/stage3c.py:51,57,70,72`; `jobs/stage4_verify.py:119–122,131,139,141`; the `assert` checks in `iso.py` and the two validation files.

   The wrapper neither clears/rejects `PYTHONOPTIMIZE` nor otherwise guarantees that assertions execute. With `PYTHONOPTIMIZE=1`, the rank-agreement check in stage 3c is removed, including the call to `plain_rank` inside it; the Hom computations inside stage 4's assertions are removed too. Rank-target and multiplicity checks disappear.

   **Concrete reproduction:** I executed the unmodified archived stage3c source on a one-dimensional S7 fixture, using an in-process serial replacement for `Pool`. With no relations, normal compilation raises `AssertionError: (1, False)`. Compiling that same source with `optimize=1` prints `SHORT by 1`, `all targets met: False`, and then `DONE`, without an exception. See `short_normal.log` and `short_optimized.log`. This is the assertion-stripping behavior of an optimized Python process; I did not launch the production computation.

   Enforce a non-optimized interpreter at entry, or make certification checks explicit conditional exceptions. The completion marker must depend on checks that cannot silently be compiled away.

3. **Medium: background exit statuses are discarded, and an old completion marker survives a failed rerun.** Locations: `jobs/final_run.sh:3,6,14–18`.

   Bare `wait` waits for all background children but returns zero rather than propagating each child's failure. The final test is only whether each log contains `DONE`. A child that emits that token and subsequently exits nonzero can therefore be accepted. Also, `final.log` is not removed or invalidated when a new attempt begins; failure in any earlier stage leaves an old `FINAL RUN COMPLETE` in place.

   **Concrete reproduction:** `check_shell.sh` runs a copy of the wrapper with only its hard-coded environment-file path redirected to local shell stubs. No Python, Sage, worker pool, or remote connection is involved. A stub for the second relation job prints `DONE` and exits 23; the wrapper exits **0** and writes `FINAL RUN COMPLETE`. A subsequent stage-1 failure exits **17** while the same final marker remains. See `check_shell.log`.

   Ordinary assertion failures *before* `DONE` are caught by the final grep on a fresh directory; this finding does not claim otherwise. Capture both child PIDs and check both statuses, use an exact completion record, and invalidate prior success at the start of a new attempt.

4. **Medium for the stated certification task: no stage requires the resulting number to be 52330.** Locations: `jobs/stage4_verify.py:132–143`; `jobs/stage3c.py:64–73`; `jobs/final_run.sh:18`; compare `MATH.md:64–66`.

   Stage 4 accepts any agreeing totals at the two primes. Stage 3c checks agreement with the supplied pairing-rank file, not with 52330. The script contains no check for either the stated total or the expected generator count 1036115. A consistent pair of bounds at another number can still reach `FINAL RUN COMPLETE`.

   **Verification:** source inspection, plus `complete_wrong_target.log`: normal, non-optimized stage3c on the tiny synthetic fixture accepts a complete matching upper-bound calculation with value **0** and prints `DONE`. This fixture is not a computation of the moduli-space ring; it isolates the absent target check. Add an explicit final check of both bounds against 52330 and emit the two bounds, primes, and input hashes in the completion record. If actual valid inputs gave equality at another number, that would be a mathematical result, but would not verify the numerical claim requested here.

5. **Low, outside the target: `Projector` still fails for n=1, which the mathematical setup permits.** Location: `iso.py:235–236`; `MATH.md:45`.

   `specht_matrices((1,), p)` returns an empty list of Coxeter matrices; `Projector` then reads `mats[0]`. The one-point trivial module raises `IndexError: list index out of range` (`check_misc.py`, `check_misc.log`). The analogous issue in the older isotypic functions was already identified in round 1. Use dimension 1 for the empty Coxeter list, or explicitly restrict this API to n≥2. This does not affect n=7.

**Mathematical and implementation checks found correct**

For Claim 5, the required vanishing is a Chow-ring statement, not just numerical vanishing against λg. Graber–Vakil's compact-type socle argument gives the needed degree cutoff; see section 5.6 of [Relative virtual localization and vanishing of tautological classes on moduli spaces of curves](https://arxiv.org/pdf/math/0309227). The fact that Pixton's relations vanish in Chow is supplied by [Janda's theorem](https://arxiv.org/abs/1509.08421). These justify restriction and deletion of vanishing terms without assuming a Gorenstein property.

At production commit 1e4b71c, `DR/graph.py:33–48` specifies the matrix format used in `fz.py:35–78`: the constant term of column 0 is genus; the coefficient of X^j in that column is the multiplicity of j in the pushforward κ index list. Positive top-row entries label legs. A non-loop incidence is `1 + e X`, where e is the ψ exponent, not a power of X. Internal edge columns have top entry zero and two incidences. The parser uses these conventions correctly, preserving the two edge-end exponents separately. Its tree assertions are appropriate for compact type with distinct markings.

The recurrence in `pushforward_to_monomials` agrees with `DR/algebra.py:271–287,310–339` and with

\[
R(b_1,\ldots,b_k)=\sum_{\mathcal P}\prod_{B\in\mathcal P}(|B|-1)!\,\kappa_{\sum_{j\in B}b_j}.
\]

Repeated indices have the correct multiplicities. The conversion preserves the degree at each vertex. The coefficients supplied by `FZ_coeff` already include its graph-automorphism normalization (`DR/relations.py:661–678`); no additional division by an automorphism order should be inserted when using the unnormalized ξ-pushforward generators in `ctpair`.

`all_strata(..., MODULI_CT)` excludes graphs with nonzero first Betti number (`DR/graph.py:743–745`) and decorations exceeding a vertex's CT cap (`:523–539`). These omissions are justified: cyclic strata miss the open compact-type locus, and an over-cap vertex decoration vanishes on the CT factor. The code does **not** claim to discard every zero class; it discards these justified classes. I independently compared surviving coefficients of stable-curve and CT interior relations in four cases; they agree exactly.

For gluing, `FT.halfedges_at` sorts the actual half-edge IDs, so `fz.glue` identifies leg j of the inserted relation with the prescribed j-th half-edge. All those inserted legs are 1..d. Production base trees use small internal IDs starting at 1000, and the inserted tree uses IDs starting at 500000, safely disjoint in this computation. The ψ dictionary starts as a copy of the base dictionary and adds the inserted exponents. Thus a ψ on the *other* half-edge of an old edge is retained. The precondition forbidding decorations at the replaced vertex is checked.

There is no hidden cap problem: other vertices retain genus, valence, and decorations; new vertices have exactly the valences and decorations they had in the capped local relation. Hence every glued term remains a capped generator of the required degree. Moreover, `stage3b.py:39` uses `where[k]`, not a default lookup: a key outside the generator dictionary raises a hard error instead of silently dropping part of a relation.

Geometrically, the preimage of compact type under gluing along a tree is the product of the compact-type vertex spaces. Restriction commutes with this proper gluing pushforward. Replacing a vertex by a local relation therefore gives a global relation; no excess intersection term is needed for this operation. Sorting the marked parameters in stage 3a merely selects a subset of valid relations. Omitting type **1_8_3**, omitting other missing type files, using only base-stratum orbit representatives, or omitting entire glued rows can only weaken the upper bound, provided the rows actually read are valid and correctly indexed. On a fresh output directory, the postponed type does exactly that. On a reused directory, existing files for that type can still be used, since existence is tested before the skip flag; valid extra relations are harmless, but the skip flag is not a strict exclusion.

Claim 6 is rigorous over the stated primes. For clarity, write E for the generator permutation module, Uλ for the irreducible representation, and H for an orbit stabilizer. Since p>n, p does not divide n!, and the group algebra is semisimple. The checked irreducibles and their duals account for the decomposition. In the fixed-space computation, `W` starts with independent columns, and multiplying by a kernel basis preserves independence; the subsequent verification enforces every Schreier constraint. Therefore the columns supplied for each orbit are independent genuine invariant vectors. The sum-of-dimensions test then certifies completeness, rather than relying on a dimension count without independence.

For a Coxeter generator s, s²=1, so the contragredient matrix is ρ(s)^{-T}=ρ(s)^T. Transposing each generator and then multiplying in the transporter word order, as `Projector` does, is correct. It is not necessary to transpose the whole transporter matrix in the same word order.

The pairing between E⊗Uλ and E⊗Uλ* is invariant, because E has its permutation-basis dot product. If v* is invariant, then

\[
\langle \sum_{\sigma\in S_n}\sigma(\rho\otimes e_i),v^*\rangle
=n!\langle\rho\otimes e_i,v^*\rangle
=n!\sum_{b\in o}\rho[b]\,(\rho^*(\sigma_b)f)(e_i).
\]

This gives exactly the matrix formed by `Projector.project`, apart from the invertible factor n!. Its rank is bounded above by the multiplicity in the actual relation-orbit span. Random compression takes linear combinations of these rows, so it cannot manufacture rank. Bad randomness can only make the result insufficient, and no probabilistic confidence assertion is needed.

To pass back to characteristic zero, take the rational matrix whose rows are all translates of the selected genuine relations. Its entries are p-integral. A nonzero minor after reduction is a nonzero rational minor, so rank over Q is at least rank over Fp. Consequently

\[
\dim R^r\leq \dim E-\dim W_{\mathbf Q}
\leq \dim E-\sum_\lambda d_\lambda\operatorname{rank}_\lambda
=\sum_\lambda d_\lambda(m_\lambda-\operatorname{rank}_\lambda).
\]

No comparison with the dimension of a hypothetical mod-p tautological ring is required. `stage3c.py:57,70` checks the partition set and Σdλmλ=NGEN; stage 4 separately checks the irreducible modules and the corresponding primal dimensions. These are appropriate checks when assertions execute and inputs have valid provenance. Claim 7 follows by squeezing the rational pairing rank and rational dimension between equal bounds.

There is **no wrong-prime reuse** in the written fresh pipeline. Stage 2 stores exact numerators and denominators; stage 4 rebuilds blocks separately at 65521 and 65519. It requires equality of the complete `(dimension, multiplicity, rank)` tuples before writing the first-prime dictionary as `pair_ranks.pkl`. Stage 3c reduces the exact relation files afresh at its own prime. `PAIR_RANK` supplies only the comparison target; it does not enter projection or row compression. Using that same dictionary at the second prime is therefore justified after stage 4. Running stage3c alone with an unrelated dictionary would not have this provenance guarantee.

The seed `hash(lam) % 2**32` hashes a tuple of integers, so ordinary string-hash randomization is not an issue. It is not promised to be portable across all Python versions, but reproducibility of the random coefficients is unnecessary for validity of the bound. Exact Fraction addition makes stage3a's unordered chunk completion harmless mathematically; stage3c feeds sorted shard paths. The Pool-based production code assumes fork-style inherited state, especially `STATE` in stage3a and `ROWS` in stage4. Under spawn/forkserver those globals are not initialized in children by the main-only setup; worker exceptions or a stalled run are possible. Pinning the multiprocessing context would improve reproducibility. I did not test any real worker pool.

**Explicit integer bounds**

For S7, the largest irreducible dimension is 35 and every orbit has at most 5040 points. Producers aggregate a relation in a dictionary before serializing it, so coordinates in a fresh row are unique. Let q=p−1. The following are upper bounds on unreduced nonnegative dot products:

| Operation | Bound | p=65521 | p=65519 |
|---|---:|---:|---:|
| Dense representation/fixed-space products | 35q² | 150250464000 | 150241291340 |
| Projector / isotypic sparse product within one orbit | 5040q² | 21636066816000 | 21634745952960 |
| stage3c compression product R@X | 3·200·35q² | 90150278400000 | 90144774804000 |
| One elimination product in plain_rank | q² | 4292870400 | 4292608324 |

All are below 2^63−1=9223372036854775807. For stage3c, at most 200·35=7000 projected rows occur in a batch. There are exactly three random entries per such row before CSR duplicate summation. Even if all 21000 entries land in one accumulator, the stated bound holds, including duplicated sparse coordinates. The product is reduced modulo p before adding A; the subsequent addition is at most 2q. I also executed this worst-collision sparse product and checked its exact integer value.

The new guards at `iso.py:120,189,247` are sufficient for the target products. They are not a universal arithmetic contract for all functions: `specht_matrices` performs products before those guards, and `plain_rank` has no large-prime guard. `plain_rank`'s normalization and subtraction are safe at both target primes and implement ordinary forward elimination. The reported target computation is not affected by the generic large-prime overflow issue from round 1.

**What I actually ran**

Every Sage/Python computation was serial and used `run_sage.sh`: conda `sage-10.5`, `ulimit -v 4000000`, `timeout 900`, and BLAS/OpenMP thread counts set to 1. I ran at most one such computation at a time. Sage/cache/bytecode settings confined review-generated artifacts to this directory. No remote connection, production run, or multiprocessing computation was made. The maximum moduli-space generator set used in the independent checks had **548** elements.

`check_fz.py` uses independent DR-matrix and nested-key adapters with exhaustive vertex-renumbering canonicalization. It does not use `fz.dr_graph_terms`, `ctpair.key`, or `ctpair.flat_from_key` on the reference side. It compares every stratum conversion with production `convert_to_monomial_basis`, and compares the resulting relation row spaces over **Q**, not merely their ranks or a known dimension table. Its exact span results were:

| (g,n,r) | Generators | fz relation rows | Reference relation rows | Common rank | Independent pairing columns checked |
|---|---:|---:|---:|---:|---:|
| (0,5,1) | 16 | 17 | 17 | 11 | 16/16 |
| (1,2,1) | 4 | 3 | 3 | 3 | 1/1 |
| (1,3,2) | 28 | 54 | 54 | 27 | 1/1 |
| (2,1,2) | 8 | 9 | 9 | 7 | 1/1 |
| (2,2,2) | 23 | 21 | 21 | 18 | 6/6 |
| (2,3,2) | 73 | 58 | 58 | 49 | 8/73 |
| (1,4,2) | 103 | 155 | 155 | 92 | 8/16 |
| (2,3,3) | 270 | 521 | 517 | 259 | 8/12 |
| (2,3,4) | 548 | 2092 | 2033 | 547 | 1/1 |
| (3,2,3) | 166 | 206 | 205 | 142 | 8/43 |

Every relation was orthogonal to every selected complementary column, using only admcycles multiplication and CT socle evaluation on the reference side: 5878 pairing entries and 10076 relation/pairing products in this script. The DR multiplication/evaluation code uses monomial κ decorations, whereas `FZ_coeff` uses the pushforward basis; the test respects this distinction. The differing row counts in the last three cases are redundant relations, not a span discrepancy.

Additional checks in that script: all 67 κ-index partitions of weights 0–8; four stable-to-CT restriction cases; and four explicit vertex replacements against `Graph.replace_vertex_with_graph`, including ψ on both ends of the reattached edge. All passed. Two initial attempts stopped on errors in my reference adapter (`.list()` on the one-variable multivariate polynomial object, and treating the library's `Graph.h1()` as a topological Betti number without subtracting marking columns). They are recorded in the two `check_fz_initial_*_error.log` files; neither was a failure of the reviewed implementation. The final adapter computes the Betti number directly from internal-edge and vertex counts.

`check_projector.py` independently enumerates S4 and forms its central isotypic idempotents from an explicit character table on a 39-dimensional permutation module: two natural modules, the regular module, unordered pairs, and a trivial module. It compares their ranks on seven different generated submodules with `Projector`, for p=5,65521,65519: **105 per-partition comparisons**, all passed. The reference uses no `iso` orbit, fixed-space, or representation-matrix routine. It also checks `plain_rank` against Sage on **168** additional matrices, including empty/rectangular matrices, repeated rows, negative entries, and pivot swaps, and checks the integer bounds above. See `check_projector.log`.

`check_pipeline.py` produced the stale-orbit and stage3c control-flow reproductions described above. Its full independent admcycles pairing for the stale-orbit example supplies the rank-24 contradiction. The stage3c fixtures execute archived source with an in-process serial iterator in place of `Pool`; they do not validate production parallel execution. `check_shell.sh` and `check_misc.py` produced the shell-status, manifest, and n=1 probes.

`run_supplied_tests.py` ran the **first eight** cases of the supplied `tests/val_fz.py`, and **all three** cases of `tests/val_projector.py`, using the archived reviewed source and the production library. All passed (`supplied_tests.log`). I also inspected both complete test files: the assertions are present, but their reference pairing is ctpair itself, so these are complementary to, not replacements for, the independent checks above. `val_fz.py:27` samples 400 complementary generators when there are more than 400; the documentation's blanket statement about all generators is stronger than that test in larger cases. The `assert r == s or True` in `val_projector.py:17` is vacuous, but harmless here because the subsequent block construction supports complementary, unequal degrees.

**What remains unverified**

I did not recompute `(2,7,4)`, inspect the million-generator pickles or every production shard, independently rerun the full S7 Hom checks, exercise the production worker pools, or inspect the remote environment file. I read the local copied result logs, but they are not a substitute for the frozen artifacts and their provenance; in particular the copied stage3c log is the older single-prime relation run. I have therefore **not independently certified the number 52330 or the final frozen run**. The findings above do not disprove that number. They identify conditions the final run must enforce, or evidence that must be supplied, before its success marker can serve as the claimed certificate.
