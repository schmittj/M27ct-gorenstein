**CONFIRMED — final commit `9c3c2c49e27c73779a055959486fb495e1b57cf4` and the supplied `results/final3/` run record.**

astra, independent referee, confirmation pass, 26 November 2026.

The reviewed changes introduce no error that invalidates either bound for this computation. The archived source hashes match the requested commit, the logs satisfy the final driver's success conditions, and their per-partition arithmetic agrees at both primes. Claims 1–7, read with their remarks and the external inputs stated below, establish

\[
52330\leq\operatorname{rank}_{\mathbb Q}(G)
\leq\dim_{\mathbb Q}R^4(M_{2,7}^{\rm ct})
\leq1036115-983785=52330.
\]

Consequently the dimension is 52330 and the stated degree-four pairing is perfect. I found no remaining mathematical gap for these target inputs. This confirms the supplied execution record by source and log inspection; it is not an independent recomputation of the million-generator matrices.

For a fresh invocation using the reviewed sources, the pinned library and stable inputs, I found no remaining ordinary failure path that writes `FINAL RUN COMPLETE` without establishing both bounds. In particular, the earlier checkpoint, disabled-assertion, discarded-background-status and missing-numerical-target problems are addressed. This statement has the usual execution/provenance assumptions: the wrapper is not protection against arbitrary replacement of inputs or executable code during a run. Its specific limitations are recorded below.

**Findings, in decreasing significance. None invalidates this final run.**

1. **Evidence/provenance qualification: the local archive is a run record, not a replayable matrix certificate.** Locations: `results/final3/`; `jobs/manifest.py:7–18`; `jobs/final_run.sh:18–43,50` at the reviewed commit.

   The supplied archive contains the manifests, stage logs, final marker and commit identifier, but not `gens274.pkl`, `orbits274.pkl`, `pair_ranks.pkl`, the relation pickles or the individual row/type/glued files. I therefore cannot independently recompute their recorded digests, ranks or 56,088,608 pairing entries from this copy. In contrast, I **did** independently recompute every recorded source hash and the digest of `manifest.txt`.

   The source freeze checks compare the beginning and end, with orbit checks between stages. They cannot detect an external change that is made and restored between those checks. Also, `git status --untracked-files=no` does not authenticate untracked/ignored import artifacts, and the manifest does not authenticate the interpreter, compiled dependencies, bytecode caches or `/userdata/schmittj/g27/env.sh`. For example, an ignored bytecode cache incorrectly accepted as current can execute code other than the source whose hash is recorded; a temporarily replaced relation file can be consumed and then restored before the final digest. These are residual trust boundaries, not an observed failure or a path taken by the reviewed pipeline itself. The copied logs contain no evidence of such interference. An unconditional claim that the success string proves correctness in *any* environment would be too strong.

2. **Low: stage 5's introductory explanation overstates what its orthogonality check establishes independently.** Location: `jobs/stage5_orthogonality.py:1–4,18–22,33–44`.

   It checks every selected relation vector against every **stored orbit-representative row**, at both primes. It does not explicitly test all translates of each relation against those rows. Invariance of the pairing alone does not bridge that difference. For a concrete mathematical counterexample, take the natural seven-point permutation module, the invariant identity pairing, representative `e_1`, and selected vector `e_2`. The stored row pairs to zero with `e_2`, but `e_2` is not in the radical and its translates span the whole module.

   Thus the docstring's inference that this is the statement that the relations lie in the full pairing kernel is not justified by this check alone. The final log message, “ALL RELATIONS ORTHOGONAL TO ALL PAIRING ROWS,” accurately describes the stored-row check. `MATH.md:71` correctly treats stage 5 as corroboration. The upper bound instead uses the theorem that the constructed vectors are genuine relations, so this overstatement creates no gap in the proof.

3. **Low: stage 5's overflow assertion uses 1,000,000 instead of the actual number of generators.** Location: `jobs/stage5_orthogonality.py:34`.

   The comment allows up to `N` terms, but the assertion tests `1000000*(p-1)^2`; here `N=1036115`. The assertion is not the stated general bound. For this run, the correct larger bound is still safe:

   | Prime | `1036115*(p-1)^2` |
   | --- | ---: |
   | 65521 | 4,447,907,414,496,000 |
   | 65519 | 4,447,635,873,621,260 |

   Both are below `2^62 = 4,611,686,018,427,387,904`. The producers consolidate each relation's coordinates in dictionaries, and stage 4 checks pairing-coordinate uniqueness, so duplicate terms do not invalidate this bound. Using `N` in the assertion would express the actual condition. No overflow occurs here.

4. **Low: the absolute-path guard tests concatenated arguments, not each argument.** Location: `jobs/final_run.sh:10,14–15,23–38`.

   `case "$CODE$OUT" in /*)` accepts, for example, `CODE=/srv/code` and `OUT=relative`. After `cd $OUT`, later uses of `$OUT/s1` can resolve incorrectly. Unquoted path expansions also do not support paths containing whitespace reliably. The documented server invocation uses ordinary absolute paths; these defects normally cause failure and do not manufacture the required numerical certificates. They do not affect the supplied run.

5. **Informational: a relation type really is skipped, deliberately and harmlessly.** Locations: `jobs/final_run.sh:27`; `jobs/stage3a.py:96–98`; `jobs/stage3b.py:35–37`; `results/final3/final3/s3/stage3a.log:45`.

   The log says `SKIPPING type (1, 8, 3)`, exactly as the driver's `1_8_3` argument requests. This omits entire valid relations and can only weaken the upper bound. The remaining 154 interior and 46,363 glued vectors still attain every required relation-rank target. There is no skipped mandatory verification or failed check in the logs. The two zero-multiplicity partitions also legitimately report `relations used 0`; they contribute zero and require no projection.

The earlier generic-interface limitations remain outside the frozen target: the isotypic routines/`Projector` still assume a nonempty Coxeter-generator list (`n>=2`), and fixed half-edge namespaces are not a universal API for arbitrary input labels or arbitrarily large trees. They do not affect `n=7`, the small graph degrees here, or the internally generated labels. I have not reclassified these as target-proof defects.

**Review of the changes and of the success path.**

I read both requested complete diffs:

```text
git diff f714d94 9c3c2c4 -- ctpair.py iso.py
git diff 0cbaca7 9c3c2c4 -- fz.py jobs/
```

I also read the complete `git show 9c3c2c4:jobs/<file>` text for `final_run.sh`, `manifest.py`, `stage1.py`, `stage2.py`, `stage3a.py`, `stage3b.py`, `stage3c.py`, `stage4_verify.py`, and `stage5_orthogonality.py`, plus the complete final `iso.py` and `fz.py`. Existing geometric code outside the requested differences retains the coverage of the earlier rounds; I did not represent that work as newly rerun tests.

- The new half-edge assertions in `ctpair.py` reject the collision cases in their intended input ranges. They do not change valid target coefficients. The new undecorated-vertex assertion in `fz.glue` enforces the hypothesis actually used by stage 3b's `good_vertices` selection.
- `isotypic_block` groups coefficients by the correct column orbit, uses the transporter arrays in the correct order, and reshapes `(representative, representation coordinate, fixed-space coordinate)` consistently. Retaining pivot rows of the target fixed space is an injective coordinate restriction on that space. Even an insufficient row selection could only lower the rank used for the lower bound.
- `Projector` correctly transposes each involutive Coxeter generator to obtain the contragredient representation and then constructs transporters in that representation. Its entries are the invariant-tensor pairings of Claim 6 divided by the invertible scalar `7!`; neither an orbit-size factor nor orthogonality of the Specht basis is required. `plain_rank` performs valid forward elimination over the prime field, including row exchanges, normalization, zero columns and empty matrices.
- The stabilizer generators added in stage 4 have the correct Schreier form `sigma_i2^-1 s_t sigma_k`. Closing the selected generators under left multiplication computes their finite subgroup. The orbit–stabilizer assertion and the checks that the generators fix the representative support the exhaustive row-invariance check. Checking every stored nonzero entry suffices for invariance of its support and coefficients; mirror checks also detect a missing nonzero counterpart.
- The driver refuses an existing output directory, and stages 2/3a/3b create new producer directories and do not reuse checkpoints. Stage 3b declares all 954 shard filenames; stage 3c checks that the files it reads equal that list. The ordered orbit file is made read-only and its digest is checked between stages. These changes address the previously reproduced coordinate-reinterpretation problem for an ordinary isolated invocation.
- Every Python entry point refuses `not __debug__`; the shell also unsets `PYTHONOPTIMIZE`. The assertions therefore execute, including the Hom calculations and the second relation-rank calculation that occur inside assertions. Both relation jobs have their own saved PID and successful `wait` requirement. A failed first wait can leave the second job running, but cannot reach the final marker.
- Stage 4 rebuilds the pairing blocks from exact rational rows separately at each prime. It checks all 225 Hom dimensions at each prime, Coxeter relations, the dimension-square sum, row tags and uniqueness, symmetry and stabilizer invariance, Sage/plain rank agreement, the generator multiplicity sum, and equality of the per-partition tuples across primes. Its rank file is written only after these checks.
- Stage 3a's added count assertion matches `DR.all_strata` and the local key dictionary at 1,036,115. This is an additional count check, not by itself a substitute for the previously reviewed generator-enumeration argument. Its library-path checks execute in the interpreter that computes the relations and close the earlier `CODEDIR/admcycles` shadowing example; the driver also rejects that package path.
- Stage 3c projects genuine rational relation vectors reduced at its own prime. Its random sparse combinations are actual linear combinations and cannot increase the relation-space rank. `PAIR_RANK` supplies comparison targets only; it does not supply or alter the relation matrix. The reported upper bound is independently computed as `NGEN - weighted relation rank`. Both primes require every partition, the multiplicity sum, exact target agreement and Sage/plain rank agreement. A denominator not invertible modulo the prime would raise an exception rather than yield a certificate.
- The last shell gates require precisely the lower-bound certificate, both upper-bound certificates, stage 5's success line and the expected DR import path. The final marker is written after those gates and the manifest comparison. A generic `DONE`, a short rank, a failed worker, or a certificate for a different total cannot satisfy this path.

All fixed-width arithmetic in these target stages is safe. With `q=p-1`, the dense representation products are bounded by `35q^2`; the orbit products by `5040q^2`; stage 3c compression by `3*200*35q^2`; and each elimination multiplication by `q^2`. At 65521 these are respectively 150,250,464,000; 21,636,066,816,000; 90,150,278,400,000; and 4,292,870,400. The second prime gives smaller bounds. The compression bound includes coincident random sparse entries. Reduction precedes addition to the accumulator. These are all well below signed int64 capacity, as is the corrected stage 5 bound above.

**Run-record verification.**

The working tree's HEAD was `0f217c824095b7c7a558f8fd88791ced4ba1aac5`, so I explicitly reviewed the requested Git objects rather than assuming HEAD was the production revision. `code_final3/GIT_COMMIT.txt` contains the full requested commit ID. The working-tree `MATH.md` is byte-for-byte identical to the file at that commit; its SHA-256 is `4f7fb9e160b733a0d0bcc641cfc5667ec12a8320094b96f7cee905c550c32b99`.

For **all 13** `.py`/`.sh` entries in `manifest.txt`, including the unused `jobs/fz_timing.py`, I executed the equivalent of `git show 9c3c2c4:<file> | sha256sum` and compared it to the manifest entry. All matched. The 16-line `manifest_end.txt` is exactly equal to the first 16 lines of `manifest.txt`, including the host line. The manifest's recorded orbit digest agrees with its later orbit-file digest. The independently computed manifest digest is

```text
47ff48517445e19a6ade8eeb72cbef6fe092164076390b6754875ed4b9ef072c
```

which exactly matches `final.log`. The record identifies Python 3.12.16, Sage 10.10, NumPy 2.5.5, SciPy 1.18.1, and admcycles commit `1e4b71c4d5611508370c86ab0c3ce0bd33999cfe`. The manifest import directory and stage 3a's DR directory are consistent under `/scratch/userdata/schmittj/g27/admcycles-master/admcycles`. I did not resolve the server's `/userdata` symlink locally; the archived successful driver and printed resolved path supply that part of the record.

I read every stage log in full. Stage 1's orbit-size distribution sums to 4,570 orbits and 1,036,115 generators; its edge distribution also sums to 4,570. Stage 2 reports all rows completed and representative symmetry passed. Stage 4 reports 56,088,608 entries checked, zero symmetry/stabilizer mismatches, both Hom sweeps, and both rank calculations for every block at both primes. Stage 3b's 954 jobs agree with `12+116+826`; its 46,363 vectors plus 154 interior vectors give 46,517. Every nonzero relation block reports that same number. Stage 5 reports 46,517 relations against 4,570 rows, 21,596,770 products with nonempty common support at each prime, and zero nonzero residues.

The following values agree **entry by entry at both primes**, including each pairing block's Sage and plain ranks:

| Partition | Dimension | Multiplicity | Pairing rank | Relation rank |
| --- | ---: | ---: | ---: | ---: |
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

For each partition, relation rank equals multiplicity minus pairing rank. Independently parsing the logs with AWK gave, separately for each prime:

```text
partitions                         15
sum dimension^2                  5040
sum dimension*multiplicity    1036115
sum dimension*pairing rank      52330
sum dimension*relation rank    983785
generators - relation rank      52330
```

All seven stage logs that should end in `DONE` do so. Stage 5 ends in its required success line. Exact-string checks for all driver certificate lines passed. Searches for tracebacks, exceptions, failed/short checks, nonzero mismatches and nonzero orthogonality residues found none. The sole skip is the intentional type discussed above. `final3_driver.log` is empty, which is consistent with the driver redirecting each stage's output and with a silent successful manifest comparison; it is not an additional independent exit-status certificate.

**Mathematical conclusion and external inputs.**

Claims 1–4 correctly supply a rational lower bound. The localization and Hodge-class argument makes the pairing independent of compactification lifts. The decorated-tree product, automorphism factors and vertex integrals give its rational entries. Reduction modulo either prime can only lower rational matrix rank. The actual checked modules are absolutely irreducible and distinct by semisimplicity and their Hom dimensions; transporter/fixed-space construction and row compression then give the stated weighted lower bound. Symmetry alone would not establish the correctness of the geometric entries; that remains the role of the formulas and their reviewed implementation.

Claims 5–6 correctly supply the upper bound. Compact-type restriction and vertex-degree vanishing justify the omitted terms of the 3-spin relations. Insertion into an undecorated vertex, multiplication by the other decorations and proper gluing preserve vanishing. The pushforward-kappa conversion uses the correct set-partition coefficients and normalization. The projected and compressed rows bound the dimension of the span of the translates of these genuine relations. A nonzero modular minor in that span is nonzero rationally. No completeness conjecture for 3-spin relations, no numerical-versus-rational-equivalence assumption, and no Gorenstein conjecture is used. Claim 6's remarks correctly make `#generators - weighted relation rank` the sufficient bound; completeness of the computed fixed spaces is also supported by their construction and checked dimension sums. Claim 7 is then the displayed squeeze, with socle degree `2*2-3+7=8`.

The external mathematical inputs are:

- Additive generation of the tautological ring by decorated stable-stratum pushforwards, the Arbarello–Cornalba kappa convention and its forgetful/gluing identities, and the compact-type vanishing theorem above degree `2h-3+m` (Graber–Vakil/Faber–Pandharipande; ordinary dimension vanishing for genus zero).
- Chow localization, the projection formula and proper gluing/restriction compatibility; Hodge-bundle splitting on trees and vanishing of its top Chern class along the nonseparating normalization.
- The Graber–Pandharipande decorated-stratum product/excess formula and the Faber–Pandharipande lambda-g integral formula. Only genera 0, 1 and 2 are needed for this target.
- Validity of Pixton's 3-spin relations, including their validity in the rational **Chow ring** as supplied by Janda, with the Pandharipande–Pixton–Zvonkine construction. Mere numerical orthogonality would not suffice for the upper bound.
- Standard finite-group representation theory in characteristic prime to `7!`, and the elementary nonzero-minor comparison of modular and rational ranks. Both 65521 and 65519 are prime and exceed 7.

The computational external inputs are the correctness of `admcycles.DR`'s implementation of those relation coefficients, parameters, graph conventions and compact-type strata at the pinned commit; the previously reviewed unchanged portions of this repository; and the recorded Python/Sage/NumPy/SciPy arithmetic and runtime. The two elimination implementations corroborate the block ranks but share the matrix construction and do not remove those dependencies. The run's authenticity and absence of external mutation are also assumptions of accepting its execution record. No published dimension table is required as an input to this final squeeze.

**What I actually ran in this pass.**

I used local Git inspection (`diff`, `show`, `rev-parse`, `status`, `log`), file reads/searches (`cat`, `nl`, `sed`, `rg`, `head`, `tail`, `wc`), `sha256sum`, `diff`, exact `grep` gates, AWK for the small log tables, Bash integer arithmetic for the explicit overflow bounds and trial-division primality checks, and `bash -n` on the final driver. The log arithmetic did not load or execute any production Python. I ran **no Sage or Python computation, no production stage, no multiprocessing and no remote connection**. Existing files were not edited; all review-created files are under `reviews/astra/round3/`.

The retained evidence is [hash_checks.txt](hash_checks.txt), [audit_logs.awk](audit_logs.awk), [log_arithmetic.txt](log_arithmetic.txt), [log_checks.txt](log_checks.txt), and [integer_bounds.txt](integer_bounds.txt). These record this confirmation pass, not recycled numerical tests from the earlier reviews.
