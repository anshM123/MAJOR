# TRANSFERS2: literature search and theorem transfer (2026-11-29)

Scope: literature search and theorem transfer only. No proofs or calculations here.

Notation: q_k(t,C) = Σ_J (−t)^{|J|} ‖Tr_J C‖²_F. EP_k(d) is q_k(1/2,C) ≥ 0 for rank C ≤ 2. Bharti et al. write α = −t, so the endpoint is α = −1/2.

**Verification caveat.** arXiv abstract pages were checked directly. Theorem statements were read from HTML or PDF text by a summarizing fetch. The quotes below are the fetched wording and have NOT been checked character by character against the PDFs. Any quote used in a write-up must be re-checked against the source. Items marked SNIPPET came only from search-result text.

---

## Ranked hits (most direct transfer first)

### 1. Bharti, Gajjala, Haug — "Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions"
- arXiv:2607.24479 (v1, 2026-07-27), quant-ph. Checked: HTML v1 and abstract page.
- **Thm 1.1 (= Thm 6.1), §1 and §6.** Fetched wording: "Let U and V be finite-dimensional complex Hilbert spaces. If C ∈ ℒ(U⊗V) and rank C ≤ 2, then ‖Tr_U C‖₂² + ‖Tr_V C‖₂² ≤ 2‖C‖₂² + ½|Tr C|²." Constants reported as jointly sharp for dim U, dim V ≥ 2.
- **Cor 6.3, §6.** Traceless version with coefficient (½ − 1/m − 1/n) on |Tr C|², m = dim U, n = dim V, jointly sharp for m, n ≥ 2.
- **Thm 3.1, §3.1 (map formulation).** For fixed d ≥ 2, k ≥ 1, α ∈ [−1,1] the following are equivalent: (1) ρ_α is k-copy undistillable; (2) Φ_{α,d}^{⊗k} is 2-positive; (3) q_k(α,C) ≥ 0 for every rank-at-most-two C.
- **Thm 3.3, §3.2 (qubit-marginal formulation).** For fixed U₁,…,U_k: (1) q_k(−1/2,C) ≥ 0 for every rank-at-most-two C; (2) H_k(ψ) ⪰ 0 for every unit ψ with maximally mixed qubit marginal. Stated identity: ⟨δ,H_k(ψ)δ⟩ = q_k(−1/2,C).
- **Conjecture (eq. 4), §1.** q_k(−1/2,C) ≥ 0 for every k ≥ 1 and rank C ≤ 2. Paper says k = 2 is Thm 1.1 and k ≥ 3 is not a formal consequence.
- **Cor 9.3, §9.** For k ≥ 2, α ≥ −γ_k implies k-copy undistillable, with γ₂ = 1/2, γ₃ = 1/6, γ₄ ≈ 0.1241, γ₅ ≈ 0.0981, and k·γ_k → arsinh(1/2). Gives nothing at α = −1/2 for k ≥ 3.
- **Transfer to EP_k / Conj 7.1.** Thm 3.1 and Thm 3.3 are exact reformulations of EP_k at the endpoint. They give an equivalent 2-positivity formulation and an operator-inequality formulation, useful for a different handle on k = 3. Thm 1.1 is the EP_2 inequality with sharp constants, which the local-support lemma reduction uses. No direct bound on m_k(V) or on ν₃.
- **Hypotheses to check.** (i) Map α = −t: t = 1/2 corresponds to α = −1/2. (ii) Rank ≤ 2 with dim ≥ 2. (iii) The Frobenius norm and the q_k sign convention (−t)^{|J|} vs α^{|J|}. (iv) Thm 3.3 uses fixed unitaries U_i. Check whether this covers the full co-range form in Conj 7.1.
- **Paper's own partial results.** Sec 10 / Cor 10.1, 10.2 (Kronecker sum): Cor 10.2 reads "s₁(A⊗I₄+I₄⊗B)² + s₂(A⊗I₄+I₄⊗B)² ≤ 2(‖A‖₂² + ‖B‖₂²)" for traceless A, B ∈ M₄(ℂ), constant attained. These are the TWO LARGEST singular values, not the smallest. Cor 10.1 gives κ_{m,n} = 2 if 1/m+1/n ≥ 1/2 and 3 − 2/m − 2/n otherwise. Low transfer to ν₃.
- The paper says, in the Discussion, "The central unresolved question is still the endpoint q_k(−1/2,C)≥0 for unrestricted rank-two C and k≥3."

### 2. Fu, Gao, Park — "A solution to 2-copy distillability of Werner states"
- arXiv:2607.21367 (v3, 2026-07-23). Checked: HTML v3.
- **Thm 1.1.** Fetched wording: "For every d≥2, the Werner state ρα is 2-copy undistillable if and only if" −1/2 ≤ α ≤ 1.
- **Lemma 3.1, §3.** Reduction to block operator form for every Hilbert–Schmidt orthonormal pair V = (V₁,V₂), W arbitrary. Key operator inequality Eq. (10): S V*SV ≤ 2I_𝒦 + P_V. Equivalent block conditions in Eq. (11).
- **Transfer to Conj 7.1.** Strong candidate. Conj 7.1 is about the co-range PLANE V and the projector P_V. Lemma 3.1 is stated for a two-dimensional orthonormal V. Its operator inequality involves P_V directly, so it may be the natural two-copy analogue for m_k(V). The k ≥ 3 extension is explicitly stated as open by the authors ("This problem still remains open").
- **Hypotheses to check.** (i) Whether the HS-orthonormal pair V matches the co-range plane of Conj 7.1 (same normalization). (ii) The operator S and the Schmidt-rank-two test vectors. (iii) The mapping from Lemma 3.1 to the minimum over C with co-range V.

### 3. Song, Chen — "A partial-trace matrix inequality and Werner-state distillability"
- arXiv:2607.23416 (v1, 2026-07-26). Checked: HTML v1.
- **Thm 5, eq. (29).** Rank-two inequality for two copies: for C ∈ ℒ(ℂ^m⊗ℂ^n) with rank C ≤ 2, q^{(2)}_{−1/2}(C) ≥ 0.
- **Prop 8, §IV (quoted).** "the rank-one case of (37) is valid for every n." For rank-one C: q^{(n)}_{−1/2}(C) ≥ 2^{−n}‖C‖²_F > 0.
- **§IV, eq. (37).** Stated as: for every n ≥ 3, n-copy undistillability of the endpoint Werner state follows if q^{(n)}_{−1/2}(C) ≥ 0 for every C with rank C ≤ 2. Hypothesis: C ∈ ℒ(ℋ₁⊗⋯⊗ℋₙ), rank C ≤ 2. Authors say the two-copy proof "does not extend directly" to n ≥ 3.
- **Transfer to Conj 7.1.** The rank-one bound 2^{−n}‖C‖²_F has the same 2^{−k} prefactor as Conj 7.1 (m_k(V) ≥ 2^{−k} min_l ν₃^{(l)}(V)). This may be a coincidence of normalization, or it may be the same mechanism for the rank-one part. Worth checking whether the proof of Prop 8 yields a rank-one case of Conj 7.1 with co-range V of rank one.
- **Hypotheses to check.** (i) The normalization of ‖C‖²_F and q^{(n)} (the paper's q uses α^{|J|} with α = −1/2). (ii) Whether 2^{−n} is sharp.

### 4. Wu, Zou — "Sharp Plücker Geometry for Three-Copy Werner Distillation"
- arXiv:2608.02647 (v1, 2026-07-31), quant-ph. Checked: HTML v1. NOTE: a search missed this paper, but a second search and the arXiv API found it.
- Authors: Tianhao Wu (Univ. Illinois, Urbana), Qiran Zou (NUS).
- **Thm 1.2 (exterior-square inequality), intermediate.** Sharp for three-qubit anti-states (Prop 8.2).
- **Thm 1.3, §6.** Fetched wording: "If C⪰0 and rank⁡C≤2, then" 𝒮(C) ≥ 0, with q₃(C) ≥ (2Tr C² − (Tr C)²)/8 ≥ 0. PSD rank-two case for k = 3. No local support or Plücker condition.
- **Cor 6.1, §6.** "Every normal tripartite operator C of rank at most two obeys q₃(C) ≥ 0." Uses the opposite-sign result (Costa Rico, cited as [24, Prop 3]).
- **Cor 6.2, §6.** If dim(ran C + ran C†) ≤ 2 then q₃(C) ≥ 0. This is a common initial–final two-plane condition.
- **Thm 7.2, §7.2 (local support closure).** Hypothesis: rank C ≤ 2, site-wise factorization of the vectorized operator, and τ_i = Tr(P_i Q_i) ≤ 2. Conclusion: q₃(C) ≥ 0. Proof uses Gurvits–Barnum separability and the two-copy endpoint theorem (cited, not reproved). This is the same mechanism as Tomar Lemma 6.1 (k=3 case).
- **Thm 7.3, §7.2 (product-ray closure).** If ran C or ran C† contains a nonzero fully product vector, then q₃(C) ≥ 0.
- **Prop 7.1, §7.1 (exact nonnormal reduction).** Equivalence: nonnegativity on all rank-two operators holds iff the crossed-Gram matrix G is PSD for every pair of orthonormal pairs.
- **Abstract, as fetched.** The endpoint is proved for PSD rank-two and for the complete normal rank-two sector. "For nonnormal operators it gives only partial closures (Section 7)."
- **Transfer to EP_k / Conj 7.1.** Thm 7.2 and Prop 7.1 are the most direct transfer for the nonnormal hard case at k = 3. Prop 7.1 turns the nonnormal case into a PSD condition on G, which is a concrete target.
- **Hypotheses to check.** (i) Thm 7.2 requires τ_i ≤ 2, which is the same as Tomar Lemma 6.1's hypothesis. Check whether it adds anything beyond Lemma 6.1 (the proof reuses it). (ii) Thm 7.3 requires a product vector in ran C or ran C†; the hard case need not have one. (iii) Prop 7.1's G must be computed for the operator in question.
- **CONFLICT TO RESOLVE.** The premise says EP_3 is known. The Wu–Zou abstract says nonnormal k = 3 is only partially closed. Check whether Tomar's k = 3 proof is independent of Wu–Zou, or whether it depends on the same partial closures. Do not assume k = 3 is fully settled until this is resolved.

### 5. Fraser, Huber, Pozsgay, Vona — "On the two-copy distillability of Werner states and a new partial trace inequality"
- arXiv:2607.24309 (v1, 2026-07-27). Checked: HTML v1 (PDF was not readable).
- **Thm A, rank-r partial-trace inequality.** Hypotheses: "Let d1,d2,r be positive integers with 1≤r≤d1d2"; C of rank at most r. Inequality: ‖tr₁C‖²_F + ‖tr₂C‖²_F ≤ r‖C‖²_F + (1/r)|tr C|². "No assumption on positive-semidefiniteness, hermiticity, or normality is made on C." With r = 2 this coincides with Bharti et al. Thm 1.1, which cross-checks it.
- **Cor B.** ϱ(4, −1/2) (two ququarts) is NOT two-copy distillable. Via Thm A with d1 = d2 = 4, r = 2, and the Costa Rico criterion (Thm 2.1).
- **Cor C.** For every d ≥ 2, ϱ(d,α) is two-copy undistillable iff α ≥ −1/2.
- **Transfer to EP_k / Conj 7.1.** Rank-r generalization with general d1, d2. For k copies, grouping the copies into two systems gives a bipartite cut with the other copies on one side, which may yield a rank-r bound on partial traces of rank-two operators. This is SPECULATIVE; the full q_k needs all subsets J, not one cut.
- **Hypotheses to check.** (i) Whether a k-copy grouping produces a rank-≤2 operator on the cut (the grouping may raise the rank, which the paper itself says is the obstacle). (ii) The Costa Rico criterion Thm 2.1.

### 6. Costa Rico, Wolf — "Partial trace relations beyond normal matrices"
- arXiv:2507.18278 (v1, 2025-07-24). Checked: abstract only (per the abstract, it extends Audenaert's subadditivity to general matrices, multiple tensor factors, and different norms, via a new majorization relation for Kronecker sums).
- Abstract also says it extends the range of Werner states provably 2-undistillable in d ≥ 4.
- **Transfer.** The subadditivity extension to multiple tensor factors for general (non-normal) matrices could apply to Lemma 6.1-type reductions. The OPPOSITE-SIGN theorem (cited as Prop 3 in Wu–Zou) is probably in this line of work, but I did not confirm it. The full statement must be pulled from the PDF.
- **Hypotheses to check.** Read the PDF for the main partial-trace inequality for non-normal operators, its rank hypothesis, and Prop 3. HIGH PRIORITY for the nonnormal case; I did not get the statement.

### 7. Gurvits, Barnum — "Separable balls around the maximally mixed multipartite quantum states"
- arXiv:quant-ph/0302102 (2003), Phys. Rev. A 68, 042312. Checked: abstract.
- Abstract (quoted): ball of radius "2^{-(m/2-1)}" in Frobenius norm, centred at the identity, all separable (PSD) matrices. Multipartite, m parties; hypotheses on local dimensions not shown on the page.
- **Transfer.** Used in Lemma 6.1 and Wu–Zou Thm 7.2 (separability reduces to k−1 copies). The radius 2^{−(m/2−1)} is a different constant from Conj 7.1's 2^{−k}; do not conflate them.
- SNIPPET (not checked): bipartite purity threshold tr ρ² < 1/(d−1) for separability, from quant-ph/0204159. Not verified.

### 8. Kronecker-sum singular values (Pankowski–Piani–Horodecki–Horodecki; Qian; Bharti Cor 10.1/10.2)
- PPHH, "A few steps more towards NPT bound entanglement," IEEE Trans. Inf. Theory 56(8), 2010 (arXiv 0711.2613). Checked: abstract only. Abstract (search snippet, garbled) describes bounding s₁²+s₂² of A⊗I+I⊗B for traceless 4×4 A, B with a norm constraint, and a "half-property" of Schmidt-rank-two overlaps (≤ c < 3/4). Exact bound NOT verified.
- Qian, arXiv:1908.02428, "A matrix inequality related to the entanglement distillation problem" (2019). SNIPPET: Lemma 20 bounds s₁²+s₂² of A⊗I+I⊗B by (3d−4)/d² for traceless A, B under a Frobenius constraint, when the two come from different blocks. Normalization differs from Bharti Cor 10.2 (which gives constant 2 at d = 4 without the 1/d² factor). NOT reconciled.
- Liu, Chen 2026 on the third singular value: NOT FOUND in search.
- **Transfer to Conj 7.1.** Low. These bound the two LARGEST singular values. Conj 7.1 needs the third eigenvalue of P_V's copy-l reduction. Possibly useful for an upper or lower control on ν₃ via s₁²+s₂² bounds, but the direction is wrong for a lower bound on ν₃.

### 9. Müller-Hermes, Reeb, Wolf — "Positivity of linear maps under tensor powers"
- arXiv:1502.05630; J. Math. Phys. 57, 015202 (2016). Checked: search snippets and the QIP poster only.
- Framework: tensor-stable positive maps (all tensor powers positive). Poster: no non-trivial tensor-stable positive qubit maps. Non-trivial tensor-stable positive map would imply NPT bound entangled states in M_{d1}⊗M_{d1} and M_{d2}⊗M_{d2}.
- **Transfer.** Conceptual match: Bharti Thm 3.1 says EP_k ⇔ Φ^{⊗k} 2-positive. But EP_k needs only 2-positivity of tensor powers, which is weaker than positivity or decomposability of all powers. Hypotheses differ; do not transfer the no-go directly.
- Müller-Hermes 2018 (decomposable maps under tensor powers): SNIPPET only.
- Halos (arXiv:2110.02113): not fetched.

### 10. Cubitt, Montanaro, Winter — "On the dimension of subspaces with bounded Schmidt rank"
- arXiv:0706.0705; J. Math. Phys. 49, 022107 (2008). Checked: search snippets only (did not fetch the full paper).
- Snippet (secondary source, not verified): maximal dimension of a d_A×d_B subspace with all states of Schmidt rank ≥ r is (d_A−r+1)(d_B−r+1). Chua et al. report the complementary upper-bound case as (d₁−r)(d₂−r).
- **Transfer.** Low. Relevant only if the co-range plane V's local supports must avoid low Schmidt rank. Not directly about partial traces.

### 11. Tabia, Chen, Hsieh — "Two-copy distillability of one-copy-undistillable negative-partial-transpose states in every dimension"
- arXiv:2608.08836 (v1 2026-08-09, v2 2026-10-05). Checked: abstract.
- Claim (quoted): "the one-copy-undistillable region was conjectured to remain undistillable at all copy numbers." For d ≥ 3, one vertex of this region is two-copy distillable. The separation persists on an open set. Twirling the counterexample into Werner form gives a two-copy undistillable state.
- **Transfer.** Low for the endpoint. A WARNING: a naive "remains undistillable at all copy numbers" heuristic has already failed for a different NPT family. It is not a Werner endpoint result.

---

## Competitor and new preprints (checked after 2026-10-01)

### A. Faisal — "Bound Entanglement with Negative Partial Transpose Exists" (NEW, 2026-11-25)
- arXiv:2611.34921 (v1, 2026-11-25), quant-ph. Checked: abstract page.
- Abstract (quoted, split for length): "We show that the Werner state ρ = (23 I − 3 SWAP)/1448 on ℂ⁸⊗ℂ⁸ has a negative partial transpose and is bound entangled: no LOCC protocol can distill entanglement from any number of copies of ρ, and even with separable operations the fidelity of a two-qubit output with a Bell state never exceeds (1+√2)/4 ≈ 0.604. It follows that distillable entanglement is neither additive nor convex."
- **Checked arithmetic (mine, from the abstract only).** Trace = (23·64 − 3·8)/1448 = 1. PT(SWAP) = 8|Φ⁺⟩⟨Φ⁺|, so PT(ρ) has eigenvalue (23−24)/1448 = −1/1448 on Φ⁺. The NPT claim is consistent.
- **Transfer.** Different dimension (d = 8) and a single parameter, not the d = 3 endpoint α = −1/2. It does not directly settle EP_k(3). If correct, it is a major claim about NPT bound entanglement existence and must be treated as a competitor. Its method (k-copy undistillability for all k) is the thing to read. The abstract-level claim is NOT verified. Do not rely on it until the paper is read.
- **Hypotheses to check.** Whether its k-copy argument uses 2-positivity of Φ^{⊗k} at a parameter that lies in the d = 8 analogue of the EP_k inequality, and whether it covers d = 3.

### B. Other 2026 preprints seen (abstracts not read)
- Lami, "On PPT entanglement distillation," arXiv:2610.12454 (2026-10-08). Not read.
- Brinster, "Multinegativity and single-letter formulas for asymptotic entanglement," arXiv:2609.20698 (2026-09-17). Not read.
- Krohn-Grimberghe, "The entanglement of purification is not additive," arXiv:2609.29539 (2026-08-25). Not read.
- Caban, Mohsin, "Two-qutrit Werner state is always local," arXiv:2610.02997 (2026-10-02). Read (abstract). Bell locality (CGLMP), not NPT or endpoint. Not relevant to EP_k.
- Faraji, "Rényi-2 entanglement of purification of the symmetric Werner state," arXiv:2611.00144 (2026-10-29). Not read; not EP.
- Baghali Khanian, "Entanglement of purification for Werner states," arXiv:2610.03630 (2026-10-02). Not read.

---

## Searches with no hit
- Tomar 2026 paper (Lemma 6.1, Thm 6.3, Conj 7.1): not found on the web. A local copy exists at /home/user/MAJOR/lemma/transfers/TOMAR26A.md (not read for this task).
- Liu–Chen 2026 on the third singular value of A⊗I+I⊗B: not found.
- Zenodo: no results.
- Müller-Hermes/Reeb/Wolf full text, halos 2110.02113, Cubitt–Montanaro–Winter full text: not fetched.

## Open items to read (priority order)
1. Costa Rico–Wolf 2507.18278: non-normal partial-trace statement and Prop 3 (opposite sign).
2. Faisal 2611.34921: full text; check for k-copy method and whether it touches d = 3.
3. Fu–Gao–Park 2607.21367 Lemma 3.1: compare to Conj 7.1 co-range plane.
4. Wu–Zou 2608.02647 Thm 7.2: check whether it adds to Tomar Lemma 6.1 and resolve the k = 3 conflict.
5. Song–Chen 2607.23416 Prop 8: check the 2^{−n} sharpness and rank-one normalization.
