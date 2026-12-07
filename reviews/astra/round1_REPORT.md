# Referee report — astra

Reviewed on 2026-11-25. I read `MATH.md`, all of `ctpair.py` and `iso.py`, the two requested validation scripts, `tests/val_iso_fast.py`, and the production drivers `jobs/stage1.py` and `jobs/stage2.py`. The reviewed source hashes are in `input_sha256_rerun.txt`; they agree with the hashes saved by the interrupted review.

At final verification, `iso.py` had acquired an appended `Projector` class from concurrent work. Its original first 216 lines remain byte-for-byte identical to the reviewed file, verified by SHA-256. That exact version is preserved as `iso_reviewed_snapshot.py`; the appended class is outside this review. The other four hashed inputs remained unchanged. Completion hashes are in `input_sha256_at_completion.txt`.

I found a reproducible **false rank lower bound caused by overflow for an allowed large prime**, several smaller implementation defects, and weaknesses in how a completed production run is certified. The overflow does **not** occur for the stated target $S_7,p=65521$, for which an explicit bound is given below. I found no erroneous automorphism factor, excess sign, or kappa convention in the target calculation. The mathematical mod-$p$ lower-bound principle is sound. I have not independently certified the reported rank 52330: the full production matrices are remote, and I did not run the million-generator computation.

All computations in this resumed review ran sequentially, without multiprocessing, under `ulimit -v 4000000` and a timeout of at most 300 seconds. Sage/BLAS thread counts were limited to one. All files written are under `reviews/astra/`. I inspected and reused scripts from the interrupted attempt, but distinguish rerun results from old logs below.

Findings, in descending severity:

1. **High: `isotypic_block` can silently overestimate rank through `int64` overflow.** Location: `iso.py:203–205`; more generally the fixed-width products at lines 78–84, 124–135 and 159. The stated conditions on $p$ impose no upper bound.

   Concrete reproduction: take the 24 smooth one-vertex genus-three, four-leg decorated trees whose leg exponents are the permutations of $(0,1,2,3)$. Their $S_4$-orbit is regular. Give this permutation module the equivariant matrix with every entry $p-1$, where $p=1000000007$. Its exact rank over $\mathbf F_p$ is 1. `isotypic_rank` gives total rank 1; `isotypic_block`, with either compression setting, gives total rank **2**. The extra contribution is the sign representation, whose block should be zero. This is a synthetic equivariant matrix testing the representation machinery, not a claimed geometric pairing.

   The failure has an exact explanation. The sign block is accumulated as
   \[
   12(p-1)+12(p-1)^2=12p(p-1)=12000000156000000504.
   \]
   It exceeds $2^{63}-1$. Signed 64-bit wraparound subtracts $2^{64}$ before reduction modulo $p$, giving **417655999** instead of zero. Coxeter checks and stabilizer checks do not detect this: the trivial and sign matrices are correct and the stabilizer is trivial. See `fast_block_audit.py`, `fast_block_audit.log`, and `arithmetic_audit.log`.

   **Target impact:** for $n=7,p=65521$, every orbit has at most $5040$ elements and every irreducible dimension is at most 35. With distinct sparse entries and residues in $[0,p-1]$, the largest sparse dot product is bounded by
   \[
   5040(65520)^2=21636066816000<2^{63}-1.
   \]
   Dense representation products are bounded by $35(65520)^2=150250464000$; the subtractions and scalar accumulation are safe as well. These assumptions hold for rows built from the current dictionaries. Thus this is an actual generic bug, but **not evidence that the reported 65521 calculation overflowed**. Add enforced arithmetic bounds or use arithmetic that reduces before overflow. A second prime cannot be chosen solely by requiring $p>7$.

2. **Medium, relevant to certification of the target run: saved rows have no binding to their generating code or orbit ordering.** Location: `jobs/stage2.py:11–24,29–34,52–59`, and the certification assertion in `MATH.md:41`.

   `do_row(i)` accepts any existing `rows/%05d.pkl` without checking its representative, code hash, parameters, or the hash/order of `orbits274.pkl`. The file stores numerical orbit/position indices, not generator keys. A run restarted after changing enumeration order or repairing a pairing bug can silently reuse incompatible rows. A complete symmetric stale matrix passes the representative symmetry test. More concretely, if all expected row files contain four empty lists, the driver skips every recomputation and its symmetry check passes vacuously. That example understates rank; it demonstrates that this check does not establish correctness of the loaded data.

   Also, the production driver never invokes `hom_dim` or an equivalent irreducibility/distinctness verification. It prints, rather than checks, the multiplicity sum. The requested `val_iso.py` covers at most $S_5$, not $S_7$. I independently checked all 225 $S_7$ Hom dimensions at 65521 by the character-projector method described below, so there is no observed representation failure here. This is a provenance/checking gap, not a counterexample to the mathematical theorem.

   For a final certificate, freeze the input/code versions, associate each saved row with its representative and orbit manifest, and verify the actual block construction and ranks against those inputs. Exact modular elimination can be trusted as part of the software stack, or accompanied by nonzero minors/elimination certificates. Repeating a run at another prime alone does not fix stale input provenance. I verified this finding by source inspection; I did not alter or load any remote production cache.

3. **Medium: the principal validation tests can report failure and still exit successfully.** Locations: `tests/val_iso.py:37–40`; `tests/val_decorated.py:31–34,58–64`.

   The comparison of full rank, isotypic rank, and known dimension only selects the printed word `OK`/`FAIL`; it is not asserted. Pairing/count mismatches in `val_decorated.py` increment `bad`, without a final assertion or nonzero exit. Consequently, process success is not evidence that these checks passed.

   I reran the existing review copy `val_iso_fault_probe.py`, which differs from the production test only by a comment and changing the expected first-case rank to $-1$. It printed `full rank 11 isotypic rank 11 known -1 FAIL` and **exited 0**. See `val_iso_fault_probe_rerun.log`. The other test defect was verified by inspection. Make the comparisons assert or exit nonzero; retain the detailed diagnostics.

4. **Medium outside the target's internally generated labels: hard-coded half-edge IDs silently corrupt valid inputs.** Locations: `ctpair.py:127–146,187–212,414–424`; related assumption at `iso.py:19`.

   `flat_from_nested((1,(1,1000),((1,(),()),)))` creates its new edge at IDs 1000/1001, colliding with a legitimate leg. Its resulting legs are `[1]`, not `[1,1000]`. The documented tree interface permits arbitrary distinct integer leg labels.

   Similarly, start with the valid `FT([1,1], {1:0,2:0,100000:0,100001:1}, [(100000,100001)])`. `blowups(A,1)` contains a refinement with only four half-edge/leg dictionary entries where six are required, and two copies of edge `(100000,100001)`. A newly created edge overwrote the old one. Both failures were rerun by `edge_cases.main()` through `rerun_small.py`; see `rerun_small.log`.

   Allocate fresh IDs from the complement of the existing labels, or explicitly restrict and check the label namespace. For the actual $n=7,r=s=4$ pipeline, initial internal IDs near 1000 and new IDs near 100000 are disjoint from the seven legs, and refinements are reconstituted from keys before subsequent use. I found no such collision on that path.

5. **Low for the target, concrete failures in the stated general domain:** `isotypic_rank` and `isotypic_block` assume $n\ge2$, while the mathematical setup allows $n=1$. Locations: `iso.py:91,144,186`. For $n=1$, `specht_matrices((1,),p)` correctly returns no Coxeter generators, but these callers access `mats[0]`. The genus-one, one-marking degree-zero example raises `IndexError`. `hom_dim` has the same empty-list issue.

   `vertex_integral(4,1,(6,),())` raises `KeyError: 4`, since `_BG` is defined only for genera 0–3 (`ctpair.py:287,302`). The mathematical discussion begins with unrestricted $g\ge0$. Either document the implemented genus range or compute $b_g$ generally. Both failures were rerun in `iso_checks.py`; see `iso_checks_rerun.log`. Neither affects genus 2 and seven markings.

6. **Low: several mathematical hypotheses and justifications should be explicit.** Locations: `MATH.md:3,9,30–31,41`.

   Require global stability $2g-2+n>0$; the current $g\ge0,n\ge1$ includes unstable $(0,1),(0,2)$. Restrict the definition $b_g=\int_{\overline M_{g,1}}\psi^{2g-2}\lambda_g$ to $g\ge1$; $b_0=1$ is a separate convention, not that integral on an unstable space. Require nonnegative exponents and $b_j\ge0$ in the pushforward identity (the code uses positive kappa indices). State that $n(v)$ counts **all incident flags**, including both the external legs and the appropriate branch of each node. Specify that generator monomials use $\kappa_a$ with $a\ge1$: $\kappa_0=(2g-2+N)\cdot1$ is a scalar, not an additional degree-zero polynomial variable.

   The vertex degree cap uses the compact-type tautological vanishing theorem, not ordinary dimension of the compactification. The factorization in Claim 1 uses Chow localization and vanishing of the pullback of $\lambda_g$ on nonseparating gluing loci; it does not assume that every compact-type relation comes from a tautological relation upstairs. These missing explanations are supplied below. They are repairable omissions, not wrong target formulas.

What I checked and found correct follows. The arguments here distinguish mathematical derivations from finite computational checks.

**Claim 1 and the degree cap.** On the normalization of the nonseparating boundary, the Hodge bundle has a trivial quotient line, so its top Chern class pulls back to zero. A class restricting to zero on compact type is, by Chow localization, supported on that complement. Rationally, supported cycles can be lifted along the proper nonseparating gluing cover; projection formula then kills their product with $\lambda_g$. This proves independence of lifts and factorization without a conjecture about tautological relations. Additive generation by decorated strata and the compact-type vertex vanishing give surjectivity of the capped generator spaces onto the tautological rings. Thus their pairing ranks agree; an arbitrary subset would still give a lower bound. The evaluation construction is also described by [Faber–Pandharipande, §0.4](https://arxiv.org/pdf/math/9908052).

The cap $2g(v)-3+n(v)$ follows from [Graber–Vakil, Theorem ⋆ and §5.6](https://arxiv.org/pdf/math/0309227). For genus zero it is the ordinary dimension bound. Even without using the vanishing theorem, selecting capped classes would remain legitimate for a lower bound; the theorem is needed for the assertion that this selection spans all of $R$.

**Claim 2.** The underlying product and excess term agree with [Graber–Pandharipande, Appendix A.3–A.5, especially (11)](https://arxiv.org/pdf/math/0104057). The normal line is the tensor product of tangent lines, giving $-\psi_h-\psi_{h'}$. Genericity requires every refinement edge to survive in at least one of the two contractions. Accordingly `E_B = E_new ∪ C` is correct.

Here is my independent counting check of the reorganization. For a fixed $A$-structure, the remaining automorphisms fix each inherited flag of $A$, including the two flags of every edge separately. Its automorphism group is exactly the product of the automorphism groups of the vertex replacements. No division by $\operatorname{Aut}(A)$ remains. For a given concrete contraction $B'$, isomorphisms to $B$ inducing a particular transported decoration form a torsor under its **decorated** automorphism group. This gives exactly `weight * key_aut(kb)` at `ctpair.py:480`. Distinct concrete placements of a decoration must still be enumerated; the code does that before combining equal canonical keys.

Two unmarked elliptic tails are therefore treated correctly: interchange contributes a graph automorphism, but distinguishing one incident half-edge by a psi decoration removes it. These are graph automorphisms, separate from the stack stabilizers already reflected in $b_1=1/24$. The explicit admcycles checks gave:

| Configuration | Pairing, including $\lambda_g$ |
|---|---:|
| Genus-two, one-marking rational center with two unmarked elliptic tails, paired with 1 | $1/576$ |
| Same type with three markings on the center, self-pairing | $1/144$ |
| Four central markings; psi on one central node branch, paired with the undecorated tree | $1/96$, in either order |
| Four central markings; psi on an external leg, paired with the undecorated tree | $1/48$ |
| Genus-one, three-marking divisor with two marks on a rational tail, self-pairing | $-1/24$ |

The first value is $1/24^2$, not $1/(2\cdot24^2)$, precisely because the generators are unnormalized pushforwards. For the genus-two, one-marking elliptic separating divisor, its self-pairing is zero: the $-1/576$ common-edge contribution cancels a $+1/576$ distinct-edge refinement. My first hand prediction omitted this refinement; the initial failed *review-script* assertion is retained in `adm_small_initial_handcheck.log`. Production and admcycles agreed on zero throughout. This was corrected in my script, not in production.

**Claim 3.** The multinomial formula and the listed $b_1,b_2,b_3$ agree with [Faber–Pandharipande, Theorem 1 and equations (4)–(5)](https://arxiv.org/pdf/math/9908052). For a tree, normalization gives the direct sum of the vertex Hodge bundles, hence the product of their top Chern classes. For a graph with a cycle, a trivial quotient from graph cohomology kills the top Chern class. Tree restrictions are therefore sufficient for this pairing, although they would not be the full product on $\overline M_{g,n}$.

For the Arbarello–Cornalba convention, kappa pullback is additive without extra node psi terms. Their [equations (1.7), (1.8), (1.10), (1.12), (1.13)](https://arxiv.org/pdf/alg-geom/9406008) give the relevant gluing and forgetful identities. The use of unpulled old psi classes on the forgetting space needs explanation: each correction divisor has a rational tail containing an old mark and $t\ge1$ forgotten marks. The forgotten psi factors have total degree at least $t$ on a tail of dimension $t-1$, so that correction vanishes.

Independently, write $R(b)$ as a sum over permutations, with a kappa factor for each cycle and index the sum of the $b_j$'s in that cycle. Inserting the additional label $k$ either creates a singleton or inserts it after one of the existing labels. The latter choices give exactly the sum over $j$ in Claim 3, with repetitions retained. Thus the recursion and its minus signs are correct. For example,

\[
\kappa_a\kappa_b\kappa_c
=R(a,b,c)-R(a+b,c)-R(a+c,b)-R(b+c,a)+R(a+b+c).
\]

My reference integrals use the resulting closed sum over **set partitions** with coefficient $(-1)^{m-|P|}$; they do not call `_F` or reuse its recursion. All 184 possible mixed psi/kappa exponent-multiset cases of total degree 8 on $\overline M_{2,7}$ agreed. One example is $\int\lambda_2\kappa_1^8=130439938013/5760$.

A vertex with no *external* markings still has node flags. In a connected tree with a global marking, every vertex has at least one incident flag, so the production routine never needs an unmarked, zero-valence vertex. An unmarked elliptic tail uses $\overline M_{1,1}$, not $\overline M_{1,0}$. Stable global $N=0,g\ge2$ integrals are a separate valid situation: the recursion correctly gives $\int_{\overline M_2}\lambda_2\kappa_1=7/5760$. Global zero-leg tree enumeration is explicitly outside the stated setup.

**Combinatorial implementation.** A labeled leg fixes a root. At each vertex `key` records its genus, external leg labels and exponents, kappa multiset, and a sorted multiset of children with both edge-branch exponents. Induction on rooted subtrees proves this is a complete invariant for valid trees with sorted kappa tuples. The same induction proves the factorial multiplicities in `aut`/`key_aut`.

For enumeration, contracting any edge of a stable tree preserves stability: the new stability quantity is the sum of the two old quantities. Conversely `_degenerations` can undo that contraction by assigning genera, markings, and child branches between its two endpoints, retaining the root anchor on the proper side. Induction on the number of edges proves exhaustivity. Canonicalization and the set remove duplicates. `generators` similarly removes precisely decorated automorphism duplicates after enumerating all nonnegative psi compositions and positive kappa partitions.

`blowups` retains the half-edge identities required for pullback and separates old/new edges in the promised order, subject to finding 4. The contraction uses connected components of contracted edges; genus is the sum of vertex genera because the graphs are trees. The surviving flag set correctly consists of legs and uncontracted edge branches. In `pairing_row`, $j+|C|$ is the number of edges of $B'$, so the required decoration degree is `s-j-c`. For `tree_integral`, every kappa factor is independently distributed, every excess factor chooses one branch, and repeated choices retain their multiplicities. It multiplies by $(-1)^{|C|}$, restores recursive state, and integrates only when every vertex has exactly its required degree. The two pairing decorations on the same flag are added. These observations were checked against the independent global graph sum, not merely symmetry.

**Claim 4 and what “everything mod $p$” means.** The theoretical argument is valid under its stated prime and denominator assumptions and with correctly constructed blocks. Let $A=\mathbf Z_{(p)}$. The rational matrix lies in $\operatorname{Mat}(A)$. A nonzero minor of its reduction modulo $p$ has a determinant that is nonzero in $A$, hence nonzero over $\mathbf Q$. Thus $\operatorname{rank}_{\mathbf F_p}G\le\operatorname{rank}_{\mathbf Q}G$. This does not require a mod-$p$ interpretation of the Chow ring or any lifting of mod-$p$ relations.

Because $p>n$, $p\nmid n!$, averaging makes invariants exact. Decompose the image of the equivariant map into absolutely irreducible modules. The dimension of $(\operatorname{im}\varphi\otimes W)^ {S_n}$ is the multiplicity of $W^*$, proving the dimension-weighted rank formula. The Specht modules here are self-dual; orthogonal representation matrices are **not** required. Even an arbitrary list of distinct absolute irreducibles would give a lower bound by counting their dual isotypic components.

For an orbit representative $x$, the invariant vector's coefficient at $x$ must be fixed by its stabilizer. Its other coefficients are uniquely $\rho(\sigma_b)w$. The code multiplies on the correct side: `R[i] = mats[t] @ R[j]`. The relations `(mats[t] @ R[i] - R[i2]) W = 0` are equivalent to fixation by the Schreier elements $\sigma_{i2}^{-1}s_t\sigma_i$. All non-tree directed edges are retained; tree edges impose identities automatically. Successive right-kernel intersections compute the full fixed space. The block sum in lines 155–160 consequently has the correct transport direction, with **no averaging or orbit-size factor**.

For semisimple modules, Hom dimensions $\dim\operatorname{Hom}(W_i,W_j)=\delta_{ij}$ prove simplicity, absolute simplicity, and distinctness: a nontrivial direct decomposition would give multiple independent projections, and a nontrivial finite-field endomorphism extension would have dimension greater than one. I checked the actual $S_7$ matrices, including that their Sage entries are integral before `int()` conversion. The [Sage Specht implementation documentation](https://doc.sagemath.org/html/en/reference/combinat/sage/combinat/symmetric_group_representations.html) describes the integer-ring representation used here.

The answer about checks (i)–(iii) is therefore precise:

- **As mathematical sufficient conditions for the displayed correctly formed blocks: yes.** Full generator enumeration, completeness of the list of irreducibles, and completeness or independence of the supplied fixed vectors are unnecessary for a lower bound. Missing valid directions can only decrease that bound. For equality with the full rank, completeness matters.
- **As a self-contained executable certificate checklist: no.** The orbit action and transport words must actually encode the stated permutations; the purported Schreier generators must come from that action; block summation and modular rank arithmetic must be correct. Correct input entries do not establish correct assembled entries, as finding 1 demonstrates. The current large-job runner does not itself establish all of (i)–(iii), as finding 2 explains.
- Row compression only deletes coordinates. It cannot increase rank and hence cannot endanger a lower bound. To claim it preserves the exact block rank, its retained rows must be injective on the target fixed space. `pivot_rows_mod(W)` supplies this when `W` spans that space, which the kernel-intersection construction does. No additional inversion of `W` is needed.

For this genus-two target, a fully modular implementation of the geometry would also be legitimate: vertex integral denominators have only primes 2, 3, 5, and a leg-fixing automorphism of a genus-two stable tree has order at most 2. Indeed, a nontrivial interchange requires two identical unmarked positive-genus subtrees, exhausting the genus budget in two elliptic tails. Thus the intermediate divisions in these formulas are units at 65521. More generally, integrality of final $G$ does not alone authorize dividing by a nonunit in an intermediate modular formula. The current pairing engine avoids that issue by using exact `Fraction` arithmetic before reduction.

What I actually ran in this resumed review:

| Script | Reference method and result | Largest relevant size |
|---|---|---:|
| `rerun_small.py` | Prüfer-word tree generation, all vertex bijections, independent monomial enumeration, and a global common-refinement product sum | 292 undecorated trees checked; 192 generators in its largest enumeration case |
| same | Exhaustive pairings for $(g,n;r,s)=(0,5;1,1),(1,3;1,1),(2,1;1,1),(2,2;1,2),(2,3;2,2)$: **5796 entries**, all equal | $73\times73$ largest full matrix |
| same, calling `edge_cases.py` | 184 degree-eight target vertex integrals by closed set-partition inversion; stable $N=0$; both ID collision reproductions | Individual vertex integrals |
| `iso_checks.py` | All 15 $S_7$ modules: Coxeter checks; all 225 Hom dimensions; explicit actions of all 5040 permutations; fixed-space dimensions by averaging over whole stabilizers; synthetic full-rank equivariant matrix | 376 generators, 20 orbits; full rank = weighted block rank = 376 |
| `fast_block_audit.py` | Independent equivariant kernel $G(a,b)=1+\sum_i e_i(a)e_i(b)$; full, slow, fast, and compressed ranks all **8** at 65521 | $376\times376$ |
| same | Large-prime constant-matrix counterexample: full/slow rank 1, fast rank **2** | $24\times24$ |
| `adm_small_audit.py` | Six generator counts against `DR.all_strata`; nine explicit products evaluated with `lambdaclass`, all pass after correcting my hand expectation | 1302 generators; no full matrix at that size |
| `val_iso_fault_probe.py 1` | Deliberately wrong expected rank prints `FAIL` with exit 0 | $16\times103$ |
| `arithmetic_audit.py` | Trial-division primality of 65521; overflow bounds; arithmetic sum of the ranks/multiplicities transcribed in `STATUS.md` | Sums give 52330 and 1036115, respectively |

For the Hom check I used the trace of the Reynolds projector on \(\operatorname{Hom}(W_i,W_j)\), summed over conjugacy classes. The trace gives its rank modulo $p$; the rank is at most $35^2=1225<65521$, so the congruence determines the actual integer dimension. Every diagonal value was 1 and every off-diagonal value 0. The dimensions squared sum to $7!=5040$. This is a bounded independent alternative to constructing 225 large linear systems; I did not claim to have run `hom_dim` 225 times for $S_7$.

The logs are `rerun_small.log`, `iso_checks_rerun.log`, `fast_block_audit.log`, `adm_small_audit.log`, `val_iso_fault_probe_rerun.log`, and `arithmetic_audit.log`. The pure-Python comparison took under a second; the explicit $S_7$ test reported about 25 seconds. All commands completed within their timeouts. The old `burnside_count.log`, `independent.log`, and target pairing scripts are retained but their larger computations were **not rerun or treated as fresh certification**.

The command pattern was:

```bash
ulimit -v 4000000
source ~/miniforge3/etc/profile.d/conda.sh
conda activate sage-10.5
timeout 300 env PYTHONDONTWRITEBYTECODE=1 \
  DOT_SAGE="$PWD/reviews/astra/sage_home" \
  TMPDIR="$PWD/reviews/astra/tmp" \
  XDG_CACHE_HOME="$PWD/reviews/astra/cache" \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  sage -python reviews/astra/adm_small_audit.py
```

The other Sage runs used the same environment and 120- or 180-second timeouts; pure-Python runs used the same memory limit and 30- or 120-second timeouts.

What I could not check: I did not fetch the remote 4570 production rows or their blocks, reproduce their individual ranks, check their source/environment manifests, or run the complete $(2,7,4)$ generator/orbit enumeration. I did not check the 3-spin upper-bound computation. The cited [Canning–Larson–Schmitt paper, Table 1](https://arxiv.org/html/2607.02249v2) does display the upper bound 52330 and the small-case dimensions used in `val_iso.py`; consulting that table is not an independent audit of its computational proof. The finite comparisons above support the reviewed implementation and expose concrete defects, but do not by themselves verify every target entry or certify the final numerical lower bound.
