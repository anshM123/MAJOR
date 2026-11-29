# TRANSFERS9: literature extraction (positivity of tensor-power maps, shadow-type inequalities with parameters)

Scope: literature extraction only. No proofs or calculations are given here beyond quoting the papers. Quotes were checked against text extracted by pdftotext from the PDFs fetched this round, in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit9/` (files `1807.09165.pdf`, `1905.06928.pdf`, `2604.09766.pdf`, `quant-ph_9704042.pdf`, `1502.05630.pdf`, `1512.08278.pdf`). pdftotext dropped some symbols (binomial coefficients, some superscripts); those spots are flagged.

## 1. Eltschka, Huber, Gühne, Siewert, arXiv:1807.09165

**Context of eq. (22)** (main text, p. 5, verbatim): "In the spirit of Ref. [46] we may even further generalize the T-inversion map by introducing real numbers 0 ≦ α_j, β_k ≦ 1, I_T^{α,β} = ∏_{j∈T}(Tr_j(·)1_j − α_j id) ∏_{k∉T}(Tr_k(·)1_k + β_k id) (22) which again is a positive, but not completely positive map. The strength of the corresponding entanglement criteria (in analogy with the bipartite case investigated in Ref. [46]) and the question how to choose the optimal α_j, β_k will be discussed in future work."

- **Positivity of eq. (22): asserted only.** The paper gives no proof for the α, β-deformed map. The only proof is for the undeformed I_T (eqs. (7)-(8)). The paper says: "IT = Λ ◦ K where Λ is the Kraus map and K is the complex conjugation. The existence of this representation proves the positivity of the generalized T-inversion map, Eqs. (7) and (8)." Appendix A gives the Kraus form (A8): "IT(ρ) = (2^N / ∏_j d_j) Σ_{kl} h_{l²+2k+t} ρ* h_{l²+2k+t}".
- **Inputs stated:** "for two semidefinite positive operators M1, M2, we have Tr[M1 I_T(M2)] ≥ 0 (13)". Eq. (13) is the only general positivity statement in the paper. The paper does not restrict to low-rank inputs anywhere: a search of the extracted text for "rank" found no hit in the main text.
- **Low-rank states:** not considered. **α up to 1 on every site at once:** not considered. The stated range 0 ≦ α_j, β_k ≦ 1 includes α_j = 1 for all j, but the paper says nothing specific about that case beyond the sentence quoted above.
- **Inequalities derived from positivity of I_T (for general states, M1 = M2 = ρ):** eq. (17): "0 ≦ Σ_{S⊆{1..N}} (−1)^{|S∩T|} Tr ρ_S² = (1/2) Σ_{∅≠S} (−1)^{|S∩T|+1} τ_S", with τ_S = 2[1 − Tr ρ_S²] (linear entropy). For pure states, eq. (21): "0 ≦ Σ_{∅≠S⊂{1..N}} (−1)^{|S∩T|+1} C²_{S|S^c}(ψ)" (monogamy). Also eq. (23): "|τ1 − τ2| ≦ τ12 ≦ τ1 + τ2"; eq. (24): "τ1 + τ3 ≦ τ12 + τ23 + 2τ123"; eq. (27): "1 − ρ1 + ρ2 + ρ3 − ρ12 − ρ13 + ρ23 ≧ 0". No α-deformed inequality is derived.
- **Connection to Rains:** "That is, as a by-product of the definition of generalized T-inversion we have derived Rains's shadow inequalities, Eq. (14) [27, 28]." Footnote [38]: "the left-hand side of Eq. (13) leads to the coefficients of Rains' shadow enumerator S_j(M1, M2) if all expressions of equal |T| = N − j are added".
- **Ref. [46]** (cited for the α, β family) is Lewenstein, Augusiak, Chruściński, Rana, Samsonowicz, PRA 93, 042335 (2016), arXiv:1512.08278 (fetched; see section 5).

## 2. Wyderka and Gühne, arXiv:1905.06928 (and arXiv:2604.09766)

**1905.06928 (qubit sector lengths).**
- Shadow inequality for PSD inputs, no parameter (eq. (11), citing [26, 27]): "Let M and N be two positive semidefinite hermitian operators acting on an n-particle space. Then for all T ⊂ {1, ..., n}: Σ_{S⊂{1..n}} (−1)^{|S∩T̄|} Tr[Tr_S̄(M) Tr_S̄(N)] ≥ 0."
- Sum over |T| = k (eqs. (12)-(14)): "B_k := Σ_{T,S ⊂{1..n}, |T|=k} (−1)^{|S∩T̄|} Tr[Tr_S̄(M) Tr_S̄(N)] ≥ 0", and with M = N = ρ, "B_k = (1/2^n) Σ_{r=0}^n (−1)^r K_k(r;n) A_r ≥ 0" with Kravchuk polynomials K_k(r;n) = Σ_j (−1)^j 3^{k−j} C(n−r, j) C(r, k−j). (The binomial symbols in the extraction are rendered as stacked pairs; the formula is as printed.)
- Shadow bounds are "one-parameter" only in the sense of the index k; there is no mixed or α-parameter version.
- Sector lengths: A_k(ρ) = (1/2^n) Tr[P_k(ρ)²]. Pure-state MacWilliams identities, eq. (4): "M_m := 2^m Σ_{j=0}^{n−m} C(n−j, m) A_j − 2^{n−m} Σ_{j=0}^{m} C(n−j, n−m) A_j = 0".
- Lemma 1 (induction on the number of qubits, binomial coefficients dropped in extraction): "If for all quantum states ρ of n0 qubits it holds that A_k(ρ) ≤ (bound)_k, then for all states ρ' of n ≥ n0 qubits, it holds that A_k(ρ') ≤ (bound)_k."
- Proposition 5 (A_3 bound for n ≥ 5), Conjecture 6: "For all k there exists an n0, such that for all n ≥ n0, A_k ≤ (bound) holds for states of n-qubits." The paper says "numerically, a similar statement seems to hold for A_4 for states of at least 8 qubits, but using a linear program, one can show that shadow inequalities are insufficient to show it."
- Theorem 7: "For n-qubit states with n ≤ 10, n even, it holds that A_n ≤ 2^{n−1} + 1."
- Theorem 8: "For 3-qubit states, it holds that A_1 + A_2 ≤ 3(1 + A_3)." Corollary 9: "For n-qubit states with n ≥ 3 ... IL ≤ ((n−2)/3) IL(3)" (linear entropy form); "Using a linear program, it is evident that this equation is stronger than the shadow inequalities (13)."
- Rank-r states: **not treated.** Qubit only, no rank condition.

**2604.09766 (Vallée, Goodenough, Gunnells, Coopmans, Tura, Apr 2026).**
- Sector-length distributions (SLD) of graph states via generating functions. Cites "quantum shadow enumerators (2024), arXiv:2408.16914" and "Multiqubit monogamy relations beyond shadow inequalities (2025), arXiv:2507.12680" in its references, but these are not fetched.
- No shadow-type inequality with parameters, no PSD-parametric family, and no result for rank-r states. Nothing directly usable for item 2 beyond the pointers above.

## 3. Rains, quant-ph/9704042, "Polynomial invariants of quantum codes"

**Theorem 2 (verbatim):** "For any π ∈ S_{2n}, and any Hermitian operators M and N, Tr(T(π)(M ⊗ N)) = A'_{S(π)}(M, N)." Here "A'_S(M, N) = Tr(Tr_{S^c}(M) Tr_{S^c}(N))".

**Generalized shadow setup (verbatim):** "κ_T(M, N) = Σ_{π∈S_{2}^n} (−1)^{|S(π)∩T|} A'_π(M, N) = Σ_π λ_T(π) A'_π(M, N) ≥ 0, where λ_T(π) = (−1)^{|S(π)∩T|}. Note that λ_T(π) is a Hermitian idempotent in the group algebra of S_{2}^n."

**Theorem 3 (verbatim statement):** "Let V = V_1 ⊗ V_2 ⊗ ··· ⊗ V_n, where V_1 through V_n are Hilbert spaces. Let T be any subset of {1, 2, ..., n}, and let M_1, M_2, ..., M_k be positive semi-definite Hermitian operators on V. Then for any Hermitian idempotent λ in the group algebra of S_k^n, Σ_{π∈S_k^n} λ(π) A'_π(M_1, M_2, ..., M_k) ≥ 0."

**Proof (verbatim, key steps):** "The given expression is multilinear in the M_i; consequently, it suffices to consider the case in which each M_i has rank one. Thus, let v_i for each i be a vector in V such that M_i = v_i v_i†." After rewriting, the proof uses λ(π_1)λ(π_2) with T(π_1)T(π_2) and concludes: "=(Σ_{π1} λ(π1)T(π1)v1 ⊗ v2 ⊗ ... vk)† (Σ_{π2} λ(π2)T(π2) v1 ⊗ v2 ⊗ ... vk). But this is the norm of a vector, so must be nonnegative."

**Does it extend to M1 ≠ M2 non-PSD, or C⊗C†?** Not in this paper. The proof depends on (i) reduction to rank-one PSD M_i by multilinearity, and (ii) the factorization of the expression as a squared norm, which uses the Hermitian-idempotent property of λ. Theorem 2 is stated for Hermitian M, N only. So a non-PSD or non-Hermitian C⊗C† version is not covered by the text.

## 4. Müller-Hermes, Reeb, Wolf, arXiv:1502.05630 (J. Math. Phys. 57, 015202 (2016))

Search for "reduction map tensor power positivity on PSD" and "Tr(X)1 − αX tensor power": this paper is the closest match fetched. It does not treat the family Tr(X)1 − αX directly.

- **Definition 1 (tensor-stable positivity):** "(ii) A linear map P: M_{d1} → M_{d2} is called tensor-stable positive if the map P is n-tensor-stable positive for all n ∈ N." Attribution: "tensor-stable positive maps have been introduced by M. Hayashi under the name 'tensor product positive maps' in [13, chapter 5]" (Hayashi, Quantum Information, Springer 2006). Use Hayashi's book as the search keyword.
- **Theorem 2 (verbatim):** "There are no non-trivial tensor-stable positive maps P: M_2 → M_d or P: M_d → M_2 for any d ∈ N."
- **Theorem 3 (verbatim, family):** for p ∈ [−1, 1], "P_p := W_p ⊗ ϑ_d ∘ W_p, where W_p(X) := (1/(d²−1)) [ (d − p) tr(X) 1_d − (1 − dp) X^T ]." (i) "If there exists a non-trivial tensor-stable positive map P: M_{d1} → M_{d2}, then there exists p ∈ [−1, 0) such that the map (1) is tensor-stable positive." Note: this family has a transpose on the second factor, so Tr(X)1 − αX without transpose is not what is studied.
- **Lemma 8 (reduction criterion, verbatim lead):** "Let P: M_{d1} → M_{d2} be a positive map. Let Γ_d: M_d → M_d denote the reduction map Γ(X) := tr(X) 1_d − X. Then ... 1. If Γ_{d2} ∘ P is not completely positive there exists a separable completely positive map S ... such that S(C_P) is an entangled isotropic state." Used with the recurrence protocol for bounds (Theorem 8).
- **Open question (verbatim):** "Does the existence of NPPT bound entanglement imply the existence of non-trivial tensor-stable positive maps?" and "Our Lemma 3 however appears to be too weak to show the existence of a map that is n-tensor stable positive for all n ∈ N."
- Not established here: whether the bare reduction map Γ (α = 1) is tensor-stable positive on PSD. The paper does not state it.

## 5. Lewenstein, Augusiak, Chruściński, Rana, Samsonowicz, arXiv:1512.08278 (PRA 93, 042335 (2016))

Reduction-type family (verbatim): "Let us consider the simple reduction-type map Λ_α(ρ) := Tr(ρ)1 + αρ."

**Theorem 2 (verbatim, attributed to [21, 24]):** "Let Λ_α(ρ) = Tr(ρ)1 + αρ be the family of maps, and −1 ≤ α ≤ 2. Then ρ ≥ 0 ⇒ Λ_α(ρ) =: σ ∈ Σ, i.e. σ is separable."

Proof idea (verbatim): "It is enough to prove the theorem for pure states... For M ≥ 3 ... the (unnormalized) mixture of |ψ⟩ and the maximally mixed state, 1 + α|ψ⟩⟨ψ|, is separable iff α ≤ 1/(λ_0 λ_1) (4). This implies that 1 + α|ψ⟩⟨ψ| is separable for any |ψ⟩ if α ≤ 2."

- Sign translation (identification, not a computation): their Λ_α with α = −t is the map Tr(X)1 − tX, so the range −1 ≤ α ≤ 2 corresponds to −2 ≤ t ≤ 1. Their Theorem 2 concerns separability of the output, not positivity of tensor powers.
- **Theorem 6 (verbatim, Breuer–Hall-type family):** "Let Λ_{α,β}(ρ) = Tr(ρ)1 + αρ + βρ̃_A be a family of maps. Let α ≥ max[−1, β/2 − 1] and β ≥ max[−1, α/2 − 1]. Then ρ ≥ 0 ⇒ Λ_{α,β}(ρ) =: σ ∈ Σ, i.e., σ is separable."

## 6. Items not fetched this round

- Breuer, PRL 97, 080501 (2006); Hall, multipartite reduction criteria (cited in 1807.09165 as [33]): not downloaded. Breuer and Hall are cited by the fetched papers for the reduction family; their statements were not checked.
- Chruściński–Kossakowski: not searched. A search for "reduction map tensor power positivity" beyond the fetched items was not run.

## Summary of gaps (for the proof program)

1. No fetched paper proves positivity of Tr(X)1 − αX (or its α, β deformations) for all tensor powers on PSD inputs. Eltschka et al. state positivity of their α, β family without proof.
2. No fetched paper treats rank-r or low-rank inputs for shadow-type inequalities.
3. Rains's Theorem 3 needs PSD (rank-one reduction) and Hermitian λ. Non-PSD or C⊗C† is not covered.
4. Müller-Hermes et al. give the tensor-stable framework (Hayashi's "tensor product positive maps") but only for the transposed Werner-type family in Theorem 3, not Tr(X)1 − αX.
