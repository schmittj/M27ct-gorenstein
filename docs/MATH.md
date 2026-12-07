# Mathematical basis of the computation

Notation: g ≥ 0, n ≥ 1, M = M_{g,n}^ct, d = 2g − 3 + n its socle degree. S^r = Q-vector space with basis the decorated strata [Γ, γ] of degree r: Γ a stable tree of genus g with legs 1..n, γ a monomial in κ classes at vertices and ψ classes at half-edges and legs, deg = |E(Γ)| + deg γ. The class of [Γ, γ] is ξ_{Γ*}(γ) (no division by |Aut Γ|), κ_a = π_*(ψ^{a+1}) (Arbarello–Cornalba; the admcycles convention). Generators with deg γ_v > 2g(v) − 3 + n(v) at some vertex v are omitted (they vanish on M).

Target: for (g, n, r) = (2, 7, 4) show that the pairing R^4(M) × R^4(M) → Q, (α, β) ↦ ∫_{M̄_{2,7}} ᾱ β̄ λ_2, has rank ≥ 52330. Together with dim R^4(M) ≤ 52330 (from 3-spin relations) this gives dim R^4 = 52330 and perfectness of the pairing.

## Claim 1 (lower bound principle)

Let G be the matrix G(a, b) = ∫_{M̄_{g,n}} a·b·λ_g over generators a of S^r and b of S^s (r + s = d). The pairing S^r × S^s → Q factors through R^r(M) × R^s(M), so rank(pairing on R^r × R^s) = rank_Q(G). Any lower bound for rank_Q(G) (e.g. the rank mod a prime p not dividing denominators) is a lower bound for the rank of the pairing; no information about relations is needed.

## Claim 2 (product formula, organised from the A side)

For decorated strata [A, α], [B, β] on M̄_{g,n}:

[A, α]·[B, β] = Σ_{(Γ_u)_u} Π_u 1/|Aut Γ_u| · Σ_{C ⊆ E(A)} Σ_{β'} |Aut(B', β')| · ξ_{Γ*}( α|_Γ · β'|_Γ · Π_{e=(h,h') ∈ C} (−ψ_h − ψ_{h'}) )

where
- (Γ_u)_u runs over tuples, one for each vertex u of A, of isomorphism classes of stable graphs Γ_u of genus g(u) whose legs are the half-edges and legs of A at u (isomorphisms fix all legs); Γ is A with each u replaced by Γ_u; E(Γ) = E(A) ⊔ E_new;
- C is the set of common edges; E_B = E_new ⊔ C; B' = Γ/(E(A) ∖ C) (concrete graph, half-edges inherited from Γ);
- β' runs over all decorations of B' such that (B', β') ≅ (B, β) as decorated graphs;
- restriction to Γ: ψ_h ↦ ψ_h; κ_a at a vertex u ↦ Σ_{v over u} κ_a(v).

This is the Graber–Pandharipande formula Σ_Γ 1/|Aut Γ| Σ_{(f_A, f_B) generic} ξ_{Γ*}(f_A^*α · f_B^*β · excess), where an A-structure f_A consists of a subset of edges and an isomorphism of the contraction with A: isomorphism classes of pairs (Γ, f_A) are the tuples (Γ_u)_u with automorphism group Π Aut(Γ_u), and for a fixed contraction B' the sum over isomorphisms B' → B of the pulled back decoration equals the sum over β' with weight |Aut(B', β')|.

For the λ_g-pairing only trees Γ contribute (λ_g vanishes on strata with non-separating nodes), and A, B are trees, so all Γ_u range over trees.

## Claim 3 (integrals)

On a tree Γ, ∫_{M̄_Γ} λ_g · Π_v c_v = Π_v ∫_{M̄_{g(v),n(v)}} λ_{g(v)} c_v. Vertex integrals:
- ∫_{M̄_{g,N}} λ_g ψ_1^{e_1}⋯ψ_N^{e_N} = (2g−3+N)!/Π e_i! · b_g for Σ e_i = 2g − 3 + N, with b_0 = 1, b_1 = 1/24, b_2 = 7/5760, b_3 = 31/967680 (b_g = ∫_{M̄_{g,1}} ψ^{2g−2} λ_g).
- κ classes: with R(b_1..b_m) := π_*(ψ_{N+1}^{b_1+1}⋯ψ_{N+m}^{b_m+1}) (π forgets the last m points), ∫ λ_g ψ^e R(b) over M̄_{g,N} equals ∫ λ_g ψ^e Πψ_{N+j}^{b_j+1} over M̄_{g,N+m}, and κ_k · R(b_1..b_m) = R(b_1..b_m, k) − Σ_j R(b_1..b_j + k..b_m). This recursion removes all κ's.

## Claim 4 (isotypic decomposition)

S_n permutes the generators of S^r and S^s and G(σa, σb) = G(a, b). Let p > n be a prime not dividing any denominator of G, V_r, V_s the permutation modules over F_p, φ: V_s → V_r, φ(e_b) = Σ_a G(a, b) e_a. F_p[S_n] is semisimple and the Specht modules V_λ ⊗ F_p (λ ⊢ n) are the absolutely irreducible modules, pairwise non-isomorphic. Hence

rank_{F_p}(φ) = Σ_λ dim(V_λ) · rank( (φ ⊗ 1) : (V_s ⊗ V_λ)^{S_n} → (V_r ⊗ V_λ)^{S_n} ).

A basis of (V_s ⊗ V_λ)^{S_n}: v_{o,w} = Σ_{b ∈ o} e_b ⊗ ρ_λ(σ_b) w, for o an orbit with representative x_o, σ_b x_o = b, and w in a basis of V_λ^{Stab(x_o)}. The e_{x'}-coordinate (x' an orbit representative in V_r) of (φ ⊗ 1) v_{o,w} is Σ_{b∈o} G(x', b) ρ_λ(σ_b) w ∈ V_λ; an invariant vector of V_r ⊗ V_λ is determined by these coordinates. So only the rows G(x', ·) for orbit representatives x' are needed.

For a rigorous lower bound it suffices that: (i) the matrices used for the Coxeter generators satisfy the Coxeter relations mod p, and the resulting modules are irreducible and pairwise non-isomorphic (checked by computing Hom dimensions); (ii) each w used is fixed by the stabiliser (checked on all Schreier generators); (iii) the entries G(x', b) are correct. Then rank_Q(G) ≥ rank_{F_p}(G) ≥ Σ_λ dim(V_λ)·rank(block_λ).

## Hypotheses and remarks on Claims 1–4 (from review round 1)

- Throughout 2g − 2 + n > 0 and n ≥ 1 (the code roots trees at the vertex carrying the smallest leg; every vertex of a tree then has at least one half-edge). n(v) always denotes the full valence of v (legs and half-edges). Generators use κ_a with a ≥ 1 only.
- Claim 1: the pairing factors through R(M) because λ_g · ν_*(c) = ν_*(ν^*λ_g · c) = 0 for the normalisation ν of the boundary divisor of non-separating nodes, and a class vanishing on M is supported there (localisation; ν_* is surjective on Chow with Q-coefficients). The omitted generators (degree at v above 2g(v) − 3 + n(v)) vanish on M by the vanishing R^{>2h−3+m}(M_{h,m}^ct) = 0 (Graber–Vakil, Faber–Pandharipande); this is needed for the equality rank(pairing) = rank(G) and for the upper bound, where the relations are expressed in the same capped generator set. For the lower bound only rank(pairing) ≥ rank(G) restricted to any set of generators is used.
- Claim 3: b_g is defined for g ≥ 1 and b_0 = 1 is the convention ∫_{M̄_{0,N}} ψ^e = multinomial. The identity ∫ λ_g ψ^e R(b) = ∫ λ_g ψ^e Π ψ_{N+j}^{b_j+1} is the Arbarello–Cornalba pushforward formula (the corrections between ψ_i and π^*ψ_i are killed by the factors ψ_{N+j}^{≥1}; π^*λ_g = λ_g).
- Claim 4, precise form of what must hold for the lower bound: (i) the matrices assigned to the Coxeter generators satisfy the Coxeter relations mod p, p > n, and dim Hom(V_λ, V_μ) = δ_{λμ} over F_p (so, by Maschke, the V_λ are absolutely irreducible and pairwise non-isomorphic); (ii) each w is fixed by all Schreier generators of the stabiliser; (iii) every entry G(x', b), including the zero entries, is correct for the representatives x'; (iv) the maps used to move generators (relabelling of legs followed by `key`) are the true relabelling action, under which G is invariant; (v) all entries are p-integral (enforced: the modular inverse of a denominator divisible by p raises an error); (vi) the F_p-ranks are correct and no fixed-width integer overflow occurs (guards in the code; ranks are computed by Sage and by an independent elimination). It is not needed that the v_{o,w} form a basis, that the list of λ is complete, or that rows are not dropped: each of these can only lower the computed bound.

## Claim 5 (relations)

Let FZ(h, m, ρ) ⊆ S^ρ(M_{h,m}^ct) be the span of the interior 3-spin relations of Pixton's formula on M̄_{h,m} (distinct markings), restricted to compact type, as computed by `admcycles.DR.relations.FZ_coeff(·, param, h, ρ, markings, MODULI_CT)` for the parameters of `FZ_param_list(3ρ − h − 1, markings)`. These are relations in R^ρ(M_{h,m}^ct) (Pandharipande–Pixton–Zvonkine, Janda). The DR module expresses them in strata whose κ-decorations are in the pushforward basis R(b) = π_*(Π ψ^{b_j+1}) = Σ over set partitions P of b of Π_{B∈P} (|B|−1)! κ_{ΣB}; we convert to κ-monomials (`fz.pushforward_to_monomials`).

For a decorated stratum [Γ_0, γ_0] of M of degree r_0 < r, a vertex v of Γ_0 carrying no κ and no ψ at its half-edges, and a relation ρ ∈ FZ(g(v), n(v), r − r_0), the class obtained by inserting ρ at v (legs 1..n(v) of ρ identified in increasing order with the sorted half-edges at v) is a relation in R^r(M): it is ξ_{Γ_0 *} of a class that vanishes on the compact type locus of the vertex moduli space, times the other decorations. Any set of such relations spans a subspace W ⊆ ker(S^r → R^r(M)), hence dim R^r(M) ≤ dim S^r − dim W. The S_n-translates of relations are relations, so W may be replaced by the span of all S_n-translates.

## Claim 6 (isotypic rank of the relation space)

Let p > n be a prime not dividing any denominator of the relation vectors used, W_p ⊆ V_r ⊗ F_p the span of the S_n-orbits of their reductions. Then dim_Q W ≥ dim W_p = Σ_λ dim(V_λ)·mult_λ(W_p), and mult_λ(W_p) = dim (W_p ⊗ V_λ)^{S_n} (the V_λ are self-dual). For a relation vector ρ and a basis vector e_i of V_λ, z_i = Σ_σ σ(ρ ⊗ e_i) lies in (W_p ⊗ V_λ)^{S_n}. The natural pairing between V_r ⊗ V_λ and V_r ⊗ V_λ^* (⟨e_a ⊗ u, e_b ⊗ f⟩ = δ_{ab} f(u)) is S_n-invariant, and v*_{o,f} = Σ_{b∈o} e_b ⊗ ρ*_λ(σ_b) f (f fixed by Stab(x_o) under the contragredient ρ*, which on Coxeter generators is the transpose) is S_n-invariant, so

⟨z_i, v*_{o,f}⟩ = n! · Σ_{b∈o} ρ[b] · (ρ*_λ(σ_b) f)(e_i).

The rank of the matrix of these numbers (rows (ρ, i), columns (o, f); `iso.Projector`) is at most dim (W_p ⊗ V_λ)^{S_n}. Replacing rows by arbitrary linear combinations of rows (the random compression in `stage3c.py`) can only lower the rank. Hence dim R^r(M) ≤ Σ_λ dim(V_λ)·(m_λ − rank_λ), where m_λ is the multiplicity of V_λ in V_r, i.e. the number of columns (o, f) when f runs through a basis of the fixed space; that the fixed spaces are computed completely (so that the number of columns is m_λ) is checked by Σ_λ dim(V_λ)·m_λ = number of generators.

## Claim 7 (conclusion for (2,7,4))

If Σ_λ dim(V_λ)·rank(pairing block_λ) ≥ N and Σ_λ dim(V_λ)·(m_λ − rank(relation block_λ)) ≤ N, then dim R^4(M_{2,7}^ct) = N and the pairing R^4 × R^4 → Q is perfect. The computation gives N = 52330.

## Remarks on Claims 5–7 (from review round 2)

- Claim 5, what is dropped for compact type: the DR module with MODULI_CT omits from Pixton's relation exactly the strata with a non-separating edge and the strata with a vertex of degree above 2g(v) − 3 + n(v). The truncated vector ρ may therefore be nonzero on M̄_{h,m} (for h = 0 nothing is dropped); it equals minus the dropped terms, which are supported on the complement of M_{h,m}^ct (the first kind) or vanish on M_{h,m}^ct (the second kind, by the vanishing theorem). Hence ρ vanishes on M_{h,m}^ct, and ξ_{Γ_0 *}(ρ ⊗ γ_others) vanishes on M_{g,n}^ct, because the preimage of the compact type locus under ξ_{Γ_0} is the product of the compact type loci of the vertices. Gluing does not change valences, so all glued terms lie in the capped generator set; a violation would raise a KeyError in the lookup of generator indices.
- Soundness of the upper bound rests on (a) the theorem that Pixton's 3-spin relations hold (Pandharipande–Pixton–Zvonkine, Janda), (b) the implementation of `FZ_coeff` in admcycles, (c) `fz.py` and the stage3 scripts. The equality "relation rank = multiplicity − pairing rank" for every λ is corroboration (as is `stage5_orthogonality.py`, which checks that every relation vector used is orthogonal to every stored pairing row), not part of the proof.
- Claim 6, what is actually used: (W_p ⊗ V_λ)^{S_n} = Hom_{S_n}(V_λ^*, W_p), and the V_λ^* are pairwise non-isomorphic with End = F_p (this follows from the Hom check for the V_λ, since Hom(V_λ^*, V_μ^*) ≅ Hom(V_μ, V_λ)); self-duality is not needed. So dim W_p ≥ Σ_λ dim(V_λ)·rank_λ, and the bound used is dim R^r(M) ≤ #generators − Σ_λ dim(V_λ)·rank_λ, which needs no statement about m_λ. That the number of columns equals m_λ (the v*_{o,f} are linearly independent, and Σ_λ dim(V_λ)·#columns = #generators is asserted) is a consistency check: `iso.orbit_data` intersects the exact kernels of all Schreier equations and verifies fixedness at the end, so the columns are a basis of the fixed space, and the asserted sum over all 15 partitions confirms the count. The relation stage relies on the Hom check of the verification stage, which runs earlier in the same pipeline on the same deterministic Specht matrices. The generator count 1036115 is asserted to agree with `admcycles.DR.all_strata(2, 4, (1..7), MODULI_CT)`.
- Pipeline: the frozen run requires a fresh output directory (no checkpoint is reused), refuses to run with Python assertions disabled, records and re-verifies hashes of all code and the admcycles commit, and requires the exact lines "CERTIFIED LOWER BOUND 52330 ..." and "CERTIFIED UPPER BOUND 52330 ..." (both primes) before declaring completion.

## Remarks from the confirmation pass on the final commit (round 3)

- R^* denotes the tautological ring in Chow with Q-coefficients; the inputs hold there (3-spin relations: Janda; vanishing: Graber–Vakil), and the lower bound is numerical, so the result also holds for RH^*.
- Spanning, used in Claim 1 (equality) and Claim 5: decorated strata classes span the tautological ring of M̄_{g,n} (Graber–Pandharipande); strata with a non-separating edge restrict to zero on M^ct, and decorations above the cap vanish there, so S^r → R^r(M^ct) is surjective.
- Sources for Claims 2–3: product formula for strata (Graber–Pandharipande, Appendix A); λ_g-formula ∫ λ_g ψ^e = multinomial · b_g (Faber–Pandharipande, Getzler–Pandharipande); splitting of λ_g on compact type strata; κ pushforward formula (Arbarello–Cornalba, Faber).
- In the final run the relations of the vertex type (genus 1, 8 half-edges, degree 3) are deliberately not used (memory); this only removes relations and the bound is sharp without them.
- `stage5_orthogonality.py` checks G(x_i, ρ) = 0 for the 4570 orbit representatives x_i and the 46517 stored relation vectors ρ. This is a necessary condition for ρ to lie in the kernel of the pairing, not the full statement (its docstring overstates this; the script is unchanged because it is part of the hashed final run). Its overflow assertion uses 10^6 instead of N = 1036115 terms; the correct bound 1036115·(p−1)^2 ≈ 4.4·10^15 is far below 2^62.
- Production uses `iso.isotypic_block` (vectorised, rows compressed to pivot coordinates of the stabiliser-fixed space), not `iso.isotypic_rank`; the two are compared in `tests/val_iso_fast.py`.

## Implementation map

- `ctpair.py`: tree enumeration (`trees`), canonical forms (`key`), generators (`generators`), vertex integrals (`vertex_integral`), `tree_integral`, `pairing_row` (Claims 2, 3).
- `iso.py`: orbits with Schreier data (`orbits`), Specht matrices with Coxeter check, `orbit_data` (fixed spaces), `isotypic_rank` (Claim 4).
- `tests/val_decorated.py`: generator counts vs `admcycles.DR.all_strata` (compact type), sampled pairings vs admcycles products evaluated against λ_g.
- `tests/val_iso.py`: Σ dim·rank of blocks vs rank of the full matrix vs known dim R^r(M^ct) from Table 1 of arXiv:2607.02249.
- `fz.py`: conversion of DR strata to κ-monomial generators (`dr_graph_terms`), interior relations (`interior_relations`), gluing (`glue`, `all_relations`) (Claim 5).
- `iso.Projector`, `iso.plain_rank`: Claim 6 and the independent rank computation.
- `tests/val_fz.py`: relation rank = #generators − dim R^r, and orthogonality of all relations to the generators of complementary degree under `ctpair` (all of them, or a random sample of 400 when there are more), on the cases selected on the command line (10 were run); `tests/val_projector.py`: per λ, rank(relations) + rank(pairing) = multiplicity.
- `jobs/final_run.sh`: frozen pipeline for (2,7,4): manifest (hashes, versions), stage1 (generators, orbits), stage2 (pairing rows of representatives), stage4_verify (Hom checks, exhaustive mirror-symmetry check, pairing blocks at p = 65521 and 65519 with two rank computations), stage3a/b/c (relations, both primes, two rank computations).
