# TRANSFERS13: literature hits for alternating-subset operator inequalities

Scope: literature extraction only. No proofs or calculations. Target shape: H_k(ψ) = I + Σ_{∅≠J⊆[k]} 2(−½)^{|J|} ρ_{JQ} ⊗ I_{J^c} ⪰ 0, for unit ψ on (ℂ^d)^{⊗k} ⊗ Q with ρ_Q = I/2.

Verification levels used below:
- **[fetched]**: statement read from fetched arXiv HTML/abstract text via WebFetch (a model-rendered reading, not a character-level check against the PDF).
- **[snippet]**: seen only in a search result, not opened.
- **[unverified]**: fetch failed or content was not readable.

Reference point, [fetched] from arXiv:2607.24479 (Bharti–Gajjala–Haug), Thm 3.3 and Eq. (23): the equivalence of conditions 1 and 2 is stated as "For fixed U_1,…,U_k, the following are equivalent:", with condition 1 "q_k(−1/2, C) ≥ 0 for every C ∈ L(U_1⊗⋯⊗U_k) with rank C ≤ 2", and condition 2 "H_k(ψ) ⪰ 0 for every unit vector ψ satisfying" the maximally mixed qubit-marginal condition. Eq. (28): ⟨δ, H_k(ψ) δ⟩ = q_k(−½, C).

Note on the "open for k ≥ 4" premise: Song–Chen (2607.23416) state the rank-two endpoint is open for n ≥ 3 and a 2026 snippet (2608.02647) calls the three-copy endpoint the first unresolved layer. The brief says k ≥ 4. Worth reconciling before relying on either.

---

## Top 5 hits

### 1. Song & Chen, "A partial-trace matrix inequality and Werner-state distillability", arXiv:2607.23416 (26 Jul 2026) [fetched]

- Statement (Thm 5, Eq. 29): for C ∈ L(ℂ^m⊗ℂ^n) with rank C ≤ 2,
  ‖Tr_A C‖²_F + ‖Tr_B C‖²_F ≤ 2‖C‖²_F + ½|Tr C|².
  Equivalently q^{(2)}_{−1/2}(C) ≥ 0, with q^{(2)}_{−1/2}(C) = ‖C‖²_F − ½(‖Tr_A C‖²_F + ‖Tr_B C‖²_F) + ¼|Tr C|².
- General form (from their cited Refs. [45, 46]): q^{(n)}_α(C) = Σ_J α^{|J|} ‖Tr_J C‖²_F, and their Eq. (37) is the endpoint Σ_J (−½)^{|J|} ‖Tr_J C‖²_F ≥ 0.
- Comparison with H_k: this is the same endpoint condition as Thm 3.3 condition 1 of 2607.24479, with the sign and weight (−½)^{|J|} identical. The H_k ⪰ 0 operator form is the vector-level (ψ-level) version of q_k(−½, C) ≥ 0 via Eq. (28). So it is not a new inequality, but it is an independent statement of the same target, in Hilbert–Schmidt form with the Q-marginal replaced by the rank constraint.
- Status they report: rank-one C proved with bound 2^{−n}‖C‖²_F; rank-two C for n ≥ 3 open. This is exactly the open piece.
- What it would give: a proof of the rank-two endpoint for all k would give condition 1 and hence H_k ⪰ 0 (via Thm 3.3), i.e. the k-copy endpoint.

### 2. Hall, "Multipartite reduction criteria for separability", quant-ph/0504154 (2005; PRA 72, 022311) [fetched via ar5iv render, unverified verbatim]

- Abstract [fetched]: new necessary conditions from "a set of positive but not completely positive maps", described as "generalisations of the reduction criterion to multipartite systems".
- Definition as rendered [fetched]: Λ^{(n)}(ρ) = Σ_{B⊆N} (−1)^{|B|} ρ_B, N = {1,…,n}, ρ_B the reduced state on B padded with identities. Separability necessary condition (Eq. 9): I_{N∖A} ⊗ Λ_A^{(k)}(ρ) ≥ 0 for |A| = k. Eq. (8) for odd n: Λ^{(n)}(ρ) + ρ = Σ_{B⊂N} (−1)^{|B|} ρ_B must be positive. Eq. (10), three parties: ρ_1 − ρ_{12} − ρ_{13} + ρ ≥ 0, described as a necessary condition for semi-separable form. Theorem 1 as rendered: Λ^{(n)} is positive and 2n-decomposable. Distillability remark: any state violating the bipartite reduction criterion ρ_A⊗I − ρ ≥ 0 is 1-distillable.
- Comparison with H_k(ψ): same alternating-subset shape, Σ_B (−1)^{|B|} ρ_B, which is Σ_J α^{|J|} with α = −1. H_k uses α = −½, a factor 2, and always attaches the Q marginal (ρ_{JQ}) to a nonempty J with identity on J^c. Hall's sum contains terms without the extra party and has the empty-set term I, so the two are not the same operator even if Q is treated as the n-th party. The shape is the same family, the weights differ.
- What it would give: a template for the α-family Σ_J α^{|J|} ρ_J as a positive-map family. Not a direct bound on H_k. Hall's paper also notes Λ^{(2)} and Λ^{(1)} detect different Werner-family states (quoted summary), so the α = −1 member is not the α = −½ member.

### 3. Fraser, Huber, Pozsgay & Vona, "On the two-copy distillability of Werner states and a new partial trace inequality", arXiv:2607.24309 (submitted 27 Jul 2026) [fetched]

- Theorem A: for C ∈ M_{d1 d2}(ℂ) with rank C ≤ r (1 ≤ r ≤ d1 d2):
  ‖tr_1 C‖²_F + ‖tr_2 C‖²_F ≤ r‖C‖²_F + (1/r)|tr C|². All terms have positive signs. No positivity or Hermiticity of C is assumed.
- Corollary C: "For every d≥2, the Werner state ϱ(d,α) is two-copy undistillable if and only if α≥−1/2." Derived from Thm A at r = 2 plus Costa Rico's criterion.
- Comparison: at r = 2 the inequality rearranges to the same condition as Song–Chen Thm 5 (Eq. 29), i.e. q^{(2)}_{−½}(C) ≥ 0. Theorem A itself is not alternating-sign; the alternation appears only after expanding the square norms into subset form.
- What it would give: a rank-r bound with positive signs. Extending it to k copies would need the k-copy subset form; the paper does not do this.

### 4. Clivaz, Huber, Lami & Murta, "Genuine-multipartite entanglement criteria based on positive maps", arXiv:1609.08126 (2016; J. Math. Phys. 58, 082201, 2017) [fetched, HTML render]

- Lifting template (Sec. III, Eq. 7) as rendered: Φ = Σ_A (Λ_A ⊗ I_Ā) ∘ U^{(A)} + M.
- Reduction lift (Eqs. 19–20) as rendered: R(ρ) = (Tr ρ · 𝟙 − ρ)/(d−1); Φ_R = R_A⊗I_BC + I_A⊗R_B⊗I_C + I_AB⊗R_C + c·𝟙·Tr, with c = 2/d.
- Breuer–Hall lift (Eqs. 25–26) as rendered: B = (𝟙·Tr − I − 𝒱T)/(d−2), with 𝒱 a skew-symmetric unitary (d even ≥ 4); Φ_B = B_A⊗I_BC + I_A⊗B_B⊗I_C + I_AB⊗B_C + c·𝟙·Tr, c = 2/d.
- Comparison: the lifts are sums over single parties A (|A| = 1) with a compensating 𝟙·Tr term. No alternating sum over all subsets J, and no (−½)^{|J|} weights. The n-party lift coefficient (2^{n−1} − 2)/2 on the 𝟙·Tr term is a different bookkeeping from H_k's factor 2(−½)^{|J|}.
- What it would give: a source for Breuer–Hall-type maps as multipartite positive maps. Not a direct H_k input.

### 5. Aniello & Lupo, "A class of inequalities inducing new separability criteria for bipartite quantum systems", arXiv:0711.3390 (Nov 2007; J. Phys. A 41, 355303, 2008) [fetched abstract only; body unverified]

- Abstract [fetched]: "an interesting class of inequalities satisfied by all separable states of a bipartite quantum system is derived", inducing criteria that "generalize the realignment criterion".
- Comparison: bipartite only. Whether the operator inequalities have an alternating-subset form was not verified (PDF body unreadable via WebFetch).
- What it would give: low expected value for H_k. Included because it was on the brief. Needs a PDF read to confirm or drop.

---

## Other hits (not in top 5)

- **Operator Shearer / operator monogamy for marginals.** No "operator Shearer inequality for quantum marginals" was found [snippet]. Only entropic quantum Shearer inequalities turned up: arXiv:1508.07021 (depolarizing channels, entropic), arXiv:1909.02383 (quantum Brascamp–Lieb, entropic Shearer and analytic counterpart, Prop. III.2 conditional version) [snippet]. Operator-level strong subadditivity: Lin, arXiv:2211.13372 (operator SSA from marginal operator inequalities, ln is operator monotone) [snippet]; Berta & Tomamichel, arXiv:2304.14878 (multivariate trace inequalities, monogamy) [snippet]. None has the H_k subset-weight form.
- **Wu & Chen, quant-ph/0006058.** Necessary and sufficient multipartite separability criterion, not reduction-type [snippet].
- **Ou.** No "Ou" multipartite reduction paper was found; the match is Hall (item 2) [snippet].
- **Fu, Gao & Park, arXiv:2607.21367** ("A solution to 2-copy distillability of Werner states"; abstract [fetched]): "Werner states in arbitrary dimension are 2-copy distillable if and only if they are 1-copy distillable." This does not obviously reconcile with Vona's "two-copy undistillable iff α ≥ −½" (2607.24309). Both are two-copy claims. Check the threshold conventions before using either.
- **Haug, arXiv:2607.24479** (the reference paper) [fetched]: the abstract-level claims (γ_k > 0, α ≥ −γ_k implies k-copy undistillability) are from a search snippet [snippet]. Its Thm 3.3 is quoted above [fetched].
- **Tabia, Chen & Hsieh, arXiv:2608.08836** (v1 9 Aug 2026, v2 5 Oct 2026) [fetched]: two-copy only, NPT states in every dimension d ≥ 3. No k ≥ 3 content.

---

## New competitor (since 25 Nov 2026)

**Faisal, "Bound Entanglement with Negative Partial Transpose Exists", arXiv:2611.34921, submitted 25 Nov 2026 (v1, 18:58 UTC), single author** [fetched abstract and HTML].

- Claim (Thm 1 as quoted): "Then ρ is an NPT state, and its distillable entanglement under two-way LOCC is zero." State: ρ = (23I − 3·SWAP)/1448 on ℂ^8 ⊗ ℂ^8. Also claims no LOCC protocol distills from any number of copies, and a separable-operation fidelity bound (1+√2)/4 on two-qubit outputs.
- Convention check (my arithmetic on the given formula, not a published claim): with ρ ∝ I − αF, α = 3/23 ≈ 0.130 > 1/8 = 1/d, so NPT. In the Fraser–Vona sign convention (NPT iff α < −1/d), this is α = −3/23, which lies in [−½, −1/d). The Song–Chen paper calls that window open for arbitrary k [fetched, 2607.23416].
- Proof structure as rendered [fetched]: a single-copy matrix Q is found "by a computer search", with conditions asserted "exactly" but not written out. Appendix A only sketches the block-reduction method. The author says "Another version of this paper will be posted soon, with further edits and verification code." Lemma 4 is the operator inequality Ω_{v,w} ⪰ 0 for all n, relying on Lemma 3. Sign structure: alternating signs Q^{⊗n} = Σ_c (−1)^{m(c)} J_{c_1}⊗⋯⊗J_{c_n}. No Q-marginal maximally mixed condition and no (−½)^{|J|} weights.
- Status: unverified, a major claim (NPT bound entanglement in a Werner-type family, for all k), with a disclosed missing verification. Do not use it as an input until the verification code appears and the Q matrix is written out.
- Relevance to H_k: not a proof route to H_k at α = −½ (its parameter is different). It is a competitor for the open window if it holds.

---

## Summary for the H_k target

- Exact shape match: none found. Hall's Σ_B (−1)^{|B|} ρ_B is the nearest alternating-subset form (α = −1), but without the Q marginal and without the factor 2 or the −½ weights.
- The rank-two endpoint q_k(−½, C) ≥ 0 is the open core. Song–Chen (2607.23416) and Haug (2607.24479) state it in the same form, with rank-one solved and rank-two open for n ≥ 3.
- Next step if pursued: read the Hall PDF (quant-ph/0504154) directly for the exact Eq. (8)–(10) statements, and check the Faisal Q-matrix and verification code when posted. Neither was readable through WebFetch.
