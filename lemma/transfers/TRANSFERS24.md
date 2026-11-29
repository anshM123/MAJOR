# TRANSFERS24: k-copy undistillability criteria (Costa Rico, DiVincenzo et al., Horodecki 1998) and Faisal Lemmas 4 to 6 with Appendix B

Scope: literature extraction only. No proofs or calculations were done here. Quotations come from fetched text. Glyphs were normalised by the extraction (pdftotext, LaTeXML HTML), so spacing in formulas may differ from the typeset original.

Sources and where they are:
- Costa Rico, arXiv:2310.05726 (arXiv HTML, LaTeXML). HTML: `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit24/costa_html.html`; text: `.../scratchpad/lit24/costa.txt`.
- DiVincenzo, Shor, Smolin, Terhal, Thapliyal, quant-ph/9910026 (no HTML version; arXiv PDF, v3). PDF: `.../scratchpad/lit24/dvs.pdf`; text: `.../scratchpad/lit24/dvs.txt`.
- Horodecki, Horodecki, Horodecki, quant-ph/9801069 (PRL 80, 5239 (1998); arXiv PDF, v1). PDF: `.../scratchpad/lit24/hor.pdf`; text: `.../scratchpad/lit24/hor.txt`.
- Faisal, arXiv:2611.34921 (v1). The path given in the task, `scratchpad/lit/2611.34921.pdf`, does not exist. The same file is at `.../scratchpad/srch/2611.34921.pdf` and was copied to `.../scratchpad/lit24/faisal.pdf`. Reading-order text (pdftotext without -layout): `.../scratchpad/lit24/faisal_raw.txt`.

Conventions:
- Costa Rico writes Werner states as ρ_α = (1 + αF)/(d² + αd), α ∈ [−1, 1].
- Faisal's state is ρ = (23 I − 3 SWAP)/1448 on C⁸ ⊗ C⁸. Reading (not checked by calculation): this is ρ_α with d = 8 and α = −3/23, since Tr(1 + αF) = 64 + 8α = 1448/23. This agrees with the sign note in TRANSFERS23.md.
- Costa Rico and DVS/Horodecki use the words "undistillable" and "not distillable" for the same property.

Citation status: the journal and volume details in the task (LMP 115:47 (2025); PRA 61, 062312 (2000)) were not checked against the fetched text.

---

## 1. Costa Rico, arXiv:2310.05726

### 1.1 Definitions (as written)

Eq. (1): ρ′ = (A ⊗ B) ρ^{⊗n} (A ⊗ B)* / tr[(A ⊗ B) ρ^{⊗n} (A ⊗ B)*], "with A, B: (C^d)^{⊗n} → C²". "If it is possible to find a pair of operations (A, B) such that the resulting state ρ′ is entangled, it is said that ρ is n-distillable … If, on the other hand, for any pair of operations (A, B) the state ρ′ is always separable, we say that ρ is n-undistillable."

Alternative definition (as written, eq. (2)): "ρ is n-undistillable if, for every Schmidt rank 2 vector v ∈ (C^d ⊗ C^d)^{⊗n}, ⟨v, (ρ^{T₁})^{⊗n} v⟩ ≥ 0."

### 1.2 Theorem 1 (exact statement)

"Let H be a finite-dimensional Hilbert space that can be decomposed as H = H₁ ⊗ … ⊗ H_n, with dim(H_i) = d_i, and define for α ∈ ℝ the quadratic form

q^{(n)}(α, C) = Σ_{J ∈ P({1, 2, …, n})} α^{|J|} ‖tr_J C‖₂²,   (17)

where P(X) is the power set of X and we denote tr_∅ = 𝟙. Then, ρ_α is n-distillable if and only if there exists a matrix C ∈ L((C^d)^{⊗n}) with rank C ≤ 2 such that q^{(n)}(α, C) < 0, with α ∈ [−1, 1]."

Negated form, for the undistillability criterion: ρ_α is n-undistillable iff q^{(n)}(α, C) ≥ 0 for every C of rank ≤ 2.

Scope note: Theorem 1 is stated for Werner states ρ_α. The reduction to Werner states is by twirling (Costa Rico Sec. 2, eq. (4)), which is LOCC.

### 1.3 Proof steps (as written, condensed)

- (a) Suppose ρ_α is n-distillable. Then (ρ′)^{T₁} ≱ 0, so some ψ ∈ C² ⊗ C² has ⟨ψ, (ρ′)^{T₁} ψ⟩ < 0 (eq. (18)).
- (b) Write ψ = (𝟙 ⊗ V*) Ω with Ω maximally entangled. Use P_Ω^{T₁} = ½ F^{C²}, giving tr[F^{C²}(𝟙 ⊗ V)(ρ′)(𝟙 ⊗ V)*] < 0, then (20): tr[(ρ_{A₁B₁} ⊗ … ⊗ ρ_{A_nB_n})(A ⊗ D)* F^{C²}(A ⊗ D)] < 0 with D = VB.
- (c) Eq. (21): (A ⊗ D)* F^{C²} (A ⊗ D) = (A*D ⊗ D*A) F̃, where F̃ is the swap of the two n-copy blocks. Set C = A*D. Then rk(C) = rk(A*BV) ≤ min{rk V, rk A, rk B} ≤ 2.
- (d) Eq. (22a)–(22f): expand ⊗_j (𝟙 + α F_{A_jB_j}) against C ⊗ C*, sum over J, and use the "swap trick" tr_{A_JC B_JC}[(X ⊗ Y) F] = tr[XY]. This gives Σ_J α^{|J|} ‖tr_J C‖₂².
- (e) Converse: for rank-2 C = |v₁⟩⟨w₁| + |v₂⟩⟨w₂|, put ψ_C = v₁ ⊗ w₁ + v₂ ⊗ w₂. Then q^{(n)}(α, C) = ⟨ψ_C, (𝟙 + αF_{A₁B₁})^{T₁} ⊗ … ⊗ (𝟙 + αF_{A_nB_n})^{T₁} ψ_C⟩ (eq. (25)). A negative value gives n-distillability through eq. (2).

### 1.4 Related statements (exact)

Corollary 1: "If α ≥ −1/(2r), then q^{(2)}(α, C) ≥ 0, for every C ∈ L(H₁ ⊗ H₂) with rank r. As a consequence, ρ_α is not 2-distillable for α ≥ −1/4."

Reading (flagged, not checked by calculation): Faisal's α = −3/23 ≈ −0.130 satisfies α ≥ −1/4, so Costa Rico's Corollary 1 would already give 2-undistillability of Faisal's state. The open content is then n ≥ 3.

Conjecture 1 (exact): "Let α ∈ [−1, 1], d ≥ 2. A Werner state ρ_α ∈ L(C^d ⊗ C^d), is n-undistillable for every n ∈ ℕ if, and only if α ≥ −1/2."

Conjecture 2 (exact): "Let C ∈ L((C^d)^{⊗n}) be a matrix with rank C = r. Then q^{(n)}(α, C) ≥ 0, for every α ≥ −1/r." Costa Rico notes that proving Conjecture 2 for r = 1 and r = 2 proves Conjecture 1.

Remark on Werner states (as written): "ρ_α is separable ⇔ ρ_α has positive partial transpose ⇔ α ≥ −1/d."

---

## 2. DiVincenzo, Shor, Smolin, Terhal, Thapliyal, quant-ph/9910026

### 2.1 Setup (as written)

Eq. (5.5): ρ = (1_d ⊗ S)(|Φ⁺⟩⟨Φ⁺|), with S completely positive. Eq. (5.8): Λ = T ∘ S, where T is transposition in the basis {|i⟩}. Eq. (5.9): Λ^{⊗n} = Λ ⊗ … ⊗ Λ.

Definition (as written): "A linear map Λ : B(H_n) → B(H_m) is called k-positive when the map 1_k ⊗ Λ : B(H_k ⊗ H_n) → B(H_k ⊗ H_m) is positive."

### 2.2 Lemma 1 (as written, attributed to Horodecki et al. [13])

"A density matrix ρ ∈ m_A ⊗ m_B is distillable if and only if there exists a finite n and projections P_A : H^{⊗n}_{m_A} → H₂ and P_B : H^{⊗n}_{m_B} → H₂ such that σ = (P_A ⊗ P_B) ρ^{⊗n} (P_A† ⊗ P_B†) is entangled. In 2 ⊗ 2, a density matrix σ is entangled if and only if it is NPT."

### 2.3 Lemma 6 (exact)

"A positive linear map Λ : B(H_n) → B(H_m) is k-positive if and only if (1_n ⊗ Λ)(|ψ⟩⟨ψ|) ≥ 0, for all vectors |ψ⟩ ∈ H_n ⊗ H_n which have Schmidt rank at most k."

### 2.4 Lemma 7 (exact)

"A linear positive map Λ : B(H_n) → B(H_m) is 2-positive if and only if, for all |Ψ_β⟩ = |0, β₀⟩ + |1, β₁⟩ with ⟨β₀|β₁⟩ = 0, ⟨β₀|β₀⟩ = ⟨β₁|β₁⟩ = 1, (1₂ ⊗ Λ)(|Ψ_β⟩⟨Ψ_β|) ≥ 0."

Lemma 7 requires orthogonal and normalised β's. The proof is in DVS Appendix A (not extracted).

### 2.5 Theorem 4 (exact)

"Let ρ be a bipartite density matrix on d ⊗ d. Let S : B(H_d) → B(H_d) be a completely positive map which is uniquely determined by ρ = (1_d ⊗ S)(|Φ⁺⟩⟨Φ⁺|). Let Λ : B(H_d) → B(H_d) be a linear positive map defined as Λ = T ∘ S, where T is matrix transposition in the basis {|i⟩}. There exists no projections P_A : H_d → H₂ and P_B : H_d → H₂ such that (P_A ⊗ P_B) ρ (P_A† ⊗ P_B†) is entangled if and only if the map Λ is 2-positive. … The density matrix ρ is not distillable if and only if for all n = 1, 2, … the map Λ^{⊗n} is 2-positive."

Note: DVS's "not distillable" is the undistillability of this report.

### 2.6 Proof steps (as written, condensed)

- Part 1 (single copy): if no 2 ⊗ 2 projection of ρ is entangled, then by Lemma 2 (the PT-positivity statement for 2 ⊗ m), eq. (5.11) (1₂ ⊗ T)[(P_A ⊗ 1)ρ(P_A† ⊗ 1)] ≥ 0 holds for all P_A. Using (5.7)–(5.8) this is eq. (5.12): (1₂ ⊗ Λ)(|Ψ*_α⟩⟨Ψ*_α|) ≥ 0. Lemma 7 then gives 2-positivity of Λ.
- Part 2 (n copies): undistillability gives eq. (5.14), (1₂ ⊗ T)[(P_A ⊗ 1)ρ^{⊗n}(P_A† ⊗ 1)] ≥ 0 for all P_A and all n. Using T ≅ T_{d^{⊗n}} up to a unitary, this is eq. (5.15): (1₂ ⊗ Λ^{⊗n})(|Ψ⟩⟨Ψ|) ≥ 0 for all maximally entangled |Ψ⟩ ∈ H₂ ⊗ H_{d^n}. Lemma 7 gives 2-positivity of Λ^{⊗n}. Converse: if Λ^{⊗n} is not 2-positive, a 2 ⊗ 2 subspace exists on which ρ^{⊗n} is entangled.

---

## 3. Horodecki, Horodecki, Horodecki, quant-ph/9801069 (PRL 80, 5239 (1998))

### 3.1 Main statement (exact, as written)

"Suppose now that the state ̺ is distillable. This means, that Alice and Bob are able to obtain pure singlet two-qubit pairs for N tending to infinity. This however implies, that for some finite N, they are able to obtain an inseparable two-qubit state ̺̃_2q."

Summary (exact): "It is remarkable, that the question whether a state is distillable or not has been reduced to the one whether there is a two-qubit entanglement in a collection of N pairs for some N. Thus the latter condition is the necessary and sufficient condition for any given state to be distilled. Indeed, as shown above, if a state ̺ is distillable then there exist two-dimensional projections P_A and P_B so that the state ̺′ given by eq. (9) is inseparable. Conversely, if the latter condition is satisfied then ̺ can be distilled by projecting ̺^{⊗N} locally by means of P_A and P_B and then applying the protocol proposed in [12] which is able to distill any two-qubit inseparable state."

Eq. (9) (as written): ̺′ = (P_A ⊗ P_B) ̺^{⊗N} (P_A ⊗ P_B).

### 3.2 2 ⊗ 2 step (exact, as written)

"Peres showed that the criterion must be satisfied by any separable state [14]. It has been also shown [15] that for two-qubit (and qubit-trit) states the criterion is also sufficient condition for separability."

So "inseparable 2 ⊗ 2" is equivalent to "NPT 2 ⊗ 2" by [15]. The PRL itself says "inseparable"; the NPT wording in the task is the 2 ⊗ 2 consequence.

Open question as written: "There is an open question, whether the condition implies satisfying Peres criterion."

---

## 4. Faisal, arXiv:2611.34921 (local PDF, pdftotext reading order)

### 4.1 Theorem 1 (exact)

"Theorem 1. Let SWAP|i, j⟩ = |j, i⟩ on C⁸ ⊗ C⁸, and let ρ = (23 I − 3 SWAP)/1448. Then ρ is an NPT state, and its distillable entanglement under two-way LOCC is zero. More precisely, for every n, every two-qubit state that a separable operation produces from ρ^{⊗n} with nonzero probability has fidelity at most (1 + √2)/4 < 0.61 with a Bell state."

Faisal's own note on the criterion (as written): "for every n and for all projectors P_A on Alice's systems and P_B on Bob's systems that have rank two, the operator (P_A ⊗ P_B) ρ^{⊗n} (P_A ⊗ P_B) has a positive partial transpose." This is the contrapositive use of Horodecki's criterion (Section 3 above), not a derivation from Ω.

### 4.2 Lemma 1 (exact)

"Lemma 1 (ρ is NPT). The matrix ρ is a state, and ρ^Γ |u⟩ = −|u⟩/1448. So ρ is an NPT state."

### 4.3 Lemma 2 (exact; the product form is introduced here)

Definitions (as written, eq. (1)): "L(X) = 5 Tr(X) I − 3 X^T, M(X) = 18 Tr(X) I + 37 X, and we let C = L ⊗ M. So L acts on Alice's system and M acts on Bob's system. For n copies, let C_n = C^{⊗n} and |u_n⟩ = |u⟩^{⊗n}."

Lemma 2 (exact): "The maps L and M of (1) are completely positive, and for every n, ρ^{⊗n} = C_n(|u_n⟩⟨u_n|) / (37 · 1448)^n, where C_n = (L ⊗ M)^{⊗n} and |u_n⟩ = |u⟩^{⊗n}."

Proof step that uses the product form (as written): "We apply L to the first factor and M to the second factor of |u⟩⟨u| = Σ_{i,j} |i⟩⟨j| ⊗ |i⟩⟨j|. This gives C(|u⟩⟨u|) = 720 I + 185 I − 54 I − 111 SWAP" and "= 37(23 I − 3 SWAP) = 37 · 1448 ρ."

### 4.4 Lemma 3 (exact statement)

"Lemma 3 (the matrix Q). There is a linear map S on 64 × 64 matrices whose Choi matrix Q = J_S is Hermitian and satisfies J + Q ⪰ 0, (2a); J − Q ⪰ 0, (2b); Q^{Γ_in} ⪰ 0, (2c); (J − Q)(|u⟩ ⊗ I) = 0, (2d), where J is the Choi matrix of C, Γ_in is the partial transpose on the two input systems, and I is the identity on the two output systems."

Proof: "Appendix A gives a Hermitian matrix Q on (C⁸)^{⊗4} explicitly and explains how the four conditions are checked." Not re-checked here.

### 4.5 Lemma 4 (exact)

"Lemma 4 (from one copy to all copies). Let n ≥ 1. For vectors |v⟩ and |w⟩ in (C⁸ ⊗ C⁸)^{⊗n}, let Ω_{v,w} be the block matrix

Ω_{v,w} = [ C_n(|w⟩⟨w|)  C_n(|v⟩⟨w|) ; C_n(|w⟩⟨v|)  C_n(|v⟩⟨v|) ].

Then, for all |v⟩ and |w⟩ with |v⟩ + |w⟩ = |u_n⟩, Ω_{v,w} ⪰ 0.   (3)"

Proof, steps as written:
- (i) S_n is completely copositive: Choi matrix of S ∘ T is Q^{Γ_in} ⪰ 0 by (2c); tensor power by Fact 1(d).
- (ii) S_n and C_n agree on |z⟩⟨u_n| and |u_n⟩⟨z|: from (2d), (J − Q)(|u⟩ ⊗ I) = 0, giving S(|a⟩⟨u|) = C(|a⟩⟨u|), then the adjoint trick, then tensor products.
- (iii) C_n − S_n is completely positive: its Choi matrix is J^{⊗n} − Q^{⊗n} = 2 Σ_{c: m(c) odd} J_{c₁} ⊗ … ⊗ J_{c_n}, with J_± = (J ± Q)/2 ⪰ 0.
- Assembly: a PSD block matrix with first block row/column Sn(·) is obtained; replacing S_n by C_n keeps it PSD; then with z = v, the matrix is multiplied by E = [I −I; 0 I] from both sides, giving Ω_{v,w}.

Remark (as written): "Lemma 4 is the new ingredient of the proof … Second, if C_n were completely copositive, then Ω_{v,w} itself would be positive semidefinite for all |v⟩ and |w⟩. But C_n is not completely copositive."

### 4.6 Lemma 5 (exact statement)

"Lemma 5 (bound on the coherence). For every n and for all positive semidefinite operators X₀, X₁, Y₀, Y₁ as above, K = ‖√(D₀₀) ρ^{⊗n} √(D₁₁)‖₁ ≤ (p₀₀ p₀₁ p₁₀ p₁₁)^{1/4}. (4)"

Setup (as written): D_ij = X_i ⊗ Y_j, p_ij = Tr(D_ij ρ^{⊗n}), and R_n = C_n(|u_n⟩⟨u_n|). "So in this proof we define p_ij and K with R_n in place of ρ^{⊗n}."

Intermediate inequality (5), as written: K ≤ √(p₀₀ p₀₁) + √(p₁₀ p₁₁) + 2√(p₀₁ p₁₀).

### 4.7 Lemma 5 proof, Steps 1 to 5 (as written, condensed)

- Step 1: Appendix B Part 2 constructs |v⟩, |w⟩ with |v⟩ + |w⟩ = |u_n⟩. R_n = R_vv + R_ww + R_wv + R_vw (eq. (6)). Populations a_ij, b_ij with p_ij = a_ij + b_ij (7), and a_0j ≥ a_1j, b_0j ≤ b_1j (8).
- Step 2: κ(G) = ‖√D₀₀ G √D₁₁‖₁, so K ≤ κ(R_vv) + κ(R_ww) + κ(R_wv) + κ(R_vw). Block bound (9): if [G₁₁ G₁₂; G₂₁ G₂₂] ⪰ 0 then κ(G₁₂) ≤ √(Tr(D₀₀G₁₁) Tr(D₁₁G₂₂)). Proof in Appendix B Part 1 (Cauchy–Schwarz for the trace on the rescaled PSD block).
- Step 3:
  - (a) κ(R_vv) ≤ √(a₀₀ a₁₁), using the block with all four blocks R_vv.
  - (b) κ(R_ww) ≤ √(b₀₀ b₁₁), same way.
  - (c) κ(R_wv) ≤ √(b₀₀ a₁₁), using the PSD block [|w⟩⟨w| |w⟩⟨v|; |v⟩⟨w| |v⟩⟨v|] mapped by C_n (CP by Lemma 2).
  - (d) κ(R_vw) ≤ √(b₀₀ a₁₁), "This is the place where we need Lemma 4." The block Ω_{v,w} = [R_ww R_vw; R_wv R_vv] ⪰ 0 gives R_vw in the upper right corner. Quote: "From complete positivity we can also get a positive semidefinite block matrix with R_vw in the upper right corner, but its diagonal blocks are then R_vv and R_ww, in this order. With that matrix, we get from (9) only the bound √(a₀₀ b₁₁)."
- Step 4: sum the four bounds, then use a₀₀ ≤ p₀₀, a₁₁ ≤ a₀₁ ≤ p₀₁, b₀₀ ≤ b₁₀ ≤ p₁₀, b₁₁ ≤ p₁₁ to get (5).
- Step 5: rescale X₀ → λX₀, X₁ → X₁/λ and tensor powers X_i^{⊗t}; let t grow to get (4).

### 4.8 Lemma 6 (exact)

"Lemma 6 (ρ is bound). The state ρ is entangled. For every n, every two-qubit state that a separable operation produces from ρ^{⊗n} with nonzero probability has fidelity at most (1 + √2)/4 with a Bell state. Hence ρ is bound entangled."

Proof (as written, condensed): the state ρ is NPT by Lemma 1, so entangled by Peres. For a product Kraus operator A ⊗ B, put X_i = A†|i⟩⟨i|A, Y_j = B†|j⟩⟨j|B. Then s = p₀₀ + p₁₁, r = p₀₁ + p₁₀, and Lemma 5 gives |⟨00|τ|11⟩| ≤ ½√(s r) (eq. (10)). Cauchy–Schwarz extends this to sums of Kraus terms. Fidelity: ⟨Φ|τ|Φ⟩ = ½(s + 2Re⟨00|τ|11⟩) ≤ ½(s + √(s(1−s))), with s = cos²θ, which is at most (1 + √2)/4.

### 4.9 Appendix B (exact, as written)

Part 1 (the block inequality (9)): "Suppose that the block matrix with the blocks G₁₁, G₁₂, G₂₁, G₂₂ is positive semidefinite. We multiply its first block row and its first block column by √D₀₀, and we multiply its second block row and its second block column by √D₁₁. … In a positive semidefinite block matrix, the upper right block can be written as G′₁₂ = √G′₁₁ W √G′₂₂, where W is a matrix whose operator norm is at most one. By the Cauchy–Schwarz inequality for the trace, ‖G′₁₂‖₁ ≤ √(Tr G′₁₁ Tr G′₂₂)."

Part 2 (construction of v and w; the product form is used here):
- "We group the systems so that C_n = L_n ⊗ M_n, where L_n = L^{⊗n} acts on Alice's systems and M_n = M^{⊗n} acts on Bob's systems. Let L_n† and M_n† be the adjoint maps for the inner product Tr(X†Y), and let E_i = L_n†(X_i), F_j = M_n†(Y_j)."
- "The adjoint of a completely positive map is completely positive, so E_i and F_j are positive semidefinite."
- Eq. (11), as written: Tr(D_ij C_n(|x⟩⟨y|)) = ⟨y|(E_i ⊗ F_j)|x⟩.
- Two commuting operators: H = E₀ + E₁, E_i′ = N E_i N with N = H^{−1/2} on the support. Then E₀′ and E₁′ commute, and P is the projection onto the nonnegative eigenspace of E₀′ − E₁′.
- Vectors: |v⟩ = (N P N^{−1} ⊗ I) |u_n⟩ and |w⟩ = |u_n⟩ − |v⟩, so |v⟩ + |w⟩ = |u_n⟩.
- Proof of (8) and (7) as written, from (11) and the commutation.

Part 3 (rescaling and tensor powers): derives (4) from (5) (as written, condensed in Section 4.7 above).

---

## 5. Which step uses the product form C = L ⊗ M, and which does not

| Step | Location | Uses C = L ⊗ M? | Note |
|---|---|---|---|
| L, M CP; C_n CP | Lemma 2, Choi computations | Yes (CP of C_n as a tensor product of CP maps) | Used later in Lemma 4 remark and Lemma 5 Step 3(c) |
| ρ^{⊗n} = C_n(\|u_n⟩⟨u_n\|)/(37·1448)^n | Lemma 2 proof | Yes | "We apply L to the first factor and M to the second factor"; the identity needs the local factorisation |
| Lemma 3 conditions (2a)–(2d) | Lemma 3 | Yes, through J and Q (computed for this C) | Verified by a computer search (Appendix A); not re-checked here |
| Lemma 4, Ω_{v,w} ⪰ 0 for v + w = u_n | Lemma 4 proof, steps (i)–(iii) | No | Works for any C with some Q satisfying (2a)–(2d); uses only C_n = C^{⊗n} and Choi facts |
| Lemma 5, Steps 1–4 (use of Ω via item (d)) | Lemma 5 main text | No, beyond the existence of (v, w) | Uses CP of C_n (Lemma 2) and Lemma 4 |
| Lemma 5, Appendix B Part 2, C_n = L_n ⊗ M_n, eq. (11) | Appendix B Part 2 | **YES: this is the step** | E_i = L_n†(X_i), F_j = M_n†(Y_j) and Tr(D_ij C_n(\|x⟩⟨y\|)) = ⟨y\|(E_i ⊗ F_j)\|x⟩ |
| Lemma 5 remark: C_n ∘ T = (L∘T)^{⊗n} ⊗ (M∘T)^{⊗n} | Lemma 5 proof, remark on copositivity | Yes | Only used to say C_n is not completely copositive; not in the inequality chain |

Answer to the question as posed: the exact step in Lemma 5 that uses the product form is Appendix B, Part 2, the sentence "We group the systems so that C_n = L_n ⊗ M_n" and the definitions E_i = L_n†(X_i), F_j = M_n†(Y_j), which give eq. (11). That factorisation is what produces the vectors v, w with populations (7) and (8). Lemma 4 itself (the statement Ω_{v,w} ⪰ 0 for v + w = u_n) does not use the product form and holds for any CP C that admits a Q with (2a)–(2d). The product form enters Lemma 2 (to get ρ^{⊗n} ∝ C_n(|u_n⟩⟨u_n|)) and Appendix B Part 2 (to split the trace).

---

## 6. Which criterion follows most directly from Ω_{v,w} ⪰ 0 for all v + w = u_n

Ranking by how directly each criterion's hypothesis matches the Ω block condition. This is a reading of the extracted text, not a proof.

1. DiVincenzo et al. Theorem 4 with Lemma 7 (2-positivity via 2 × 2 blocks). This is the closest in form. Lemma 7 tests 2-positivity by the 2 × 2 block (1₂ ⊗ Λ)(|Ψ⟩⟨Ψ|) with Ψ = |0⟩|β₀⟩ + |1⟩|β₁⟩, and Ω_{v,w} has the same shape with β₀ = w, β₁ = v, up to the off-diagonal placement. Two caveats:
   - Placement. Theorem 4 uses Λ = T ∘ S (transposition on the output), while Ω is built from C_n without transposition. Ω is Hermitian, so Ω^T = conj(Ω), and the placement difference is a transposition. This identity was read off by inspection of the block layout and was not verified by calculation. Under it, Ω ⪰ 0 is 2-positivity of the copositive-side map C_n ∘ T on the restricted family, which is not literally the form stated in Theorem 4.
   - Restriction. Lemma 4 gives Ω ⪰ 0 only for v + w = u_n, not for all Schmidt-rank-2 pairs (β₀, β₁) that Lemma 6/7 needs. So Ω alone does not give full 2-positivity. Faisal's Lemma 5 Appendix B Part 2 supplies pairs of this type: v = (N P N^{−1} ⊗ I) |u_n⟩ with a non-orthogonal "projection" N P N^{−1}. It does not cover all rank-2 pairs.

2. Horodecki 1998 (projection criterion) and Costa Rico eq. (2) (partial transposition on Schmidt-rank-2 vectors). These need the partial transpose of the projected ρ^{⊗n}, i.e. of (P_A ⊗ P_B) ρ^{⊗n} (P_A ⊗ P_B), or of ⟨v, (ρ^{T₁})^{⊗n} v⟩. Ω gives values of C_n on rank-1 pieces |v⟩⟨w| with v + w = u_n, not these partial transposes directly. Faisal does not derive the projection criterion from Ω. Faisal uses the criterion in the contrapositive direction, after Theorem 1 (Section 4.1 above), and reaches the coherence bound (Lemma 5) through Ω and the populations argument.

3. Costa Rico Theorem 1 (quadratic form q^{(n)}(α, C) ≥ 0 for rank-≤2 C). This is a scalar inequality on rank-2 matrices, and its proof is an expansion of (1 + αF) products. Ω is a block-PSD condition on C_n, not on the Werner quadratic form. The link would go through ρ^{⊗n} and the Werner structure, so this is the least direct route from Ω. Its Corollary 1 is a separate fact that already gives 2-undistillability of Faisal's state (flagged reading in Section 1.4).

Conclusion: DiVincenzo et al. Theorem 4 (2-positivity, Lemma 7 block form) is the criterion most directly implied by Ω ⪰ 0. Two gaps remain: the transposition placement, and the restriction of Ω to v + w = u_n, which must be extended to all rank-2 test pairs (Faisal's Appendix B Part 2 handles this for the projector-type pairs). The projection (Horodecki) and rank-2 quadratic-form (Costa Rico) criteria need additional steps from Ω.

---

## Not done
- No proofs or calculations were run. Lemma 3 (the matrix Q, Appendix A) and Lemma 6 (fidelity bound) were read, not checked.
- The journal citations in the task (LMP 115:47 (2025); PRA 61, 062312 (2000)) were not checked against the fetched text.
- The placement and restriction points in Section 6 are readings, not verified identities.
- The task's path `scratchpad/lit/2611.34921.pdf` does not exist; the file was used from `scratchpad/srch/` (see the sources list above).
- Nothing committed to git.
