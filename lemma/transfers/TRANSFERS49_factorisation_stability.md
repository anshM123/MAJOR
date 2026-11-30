# TRANSFERS49: quantitative factorisation stability

Scope: exact statements and constants, each checked against a fetched source (ar5iv HTML or arXiv PDF + pdftotext). Scratch texts are in /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit49/.

Correction to the brief: arXiv:1712.01722 is NOT Demianowicz–Augusiak. ar5iv shows it is a tensor-completion / indoor-localisation paper (t-SVD). Treat that ID as wrong.

## 1. Approximate product / Fannes-type continuity

**1a. Audenaert, "A sharp Fannes-type inequality for the von Neumann entropy", arXiv:quant-ph/0610146 (VERIFIED, PDF).**
- Base-2 logs, T = ½‖ρ−σ‖₁.
- Fannes (eq. 4, as quoted): |S(ρ)−S(σ)| ≤ 2T log₂d − 2T log₂(2T), valid for 0 ≤ T ≤ 1/(2e); eq. (5): ≤ 2T log₂d + 1/(e ln 2) for larger T.
- Theorem 1 (sharp): for d-dimensional states, |S(ρ)−S(σ)| ≤ T log₂(d−1) + H(T, 1−T). Tight for ρ = Diag(1−T, T/(d−1),…), σ = |0⟩⟨0|.
- Use: a state whose trace distance to a pure state is ε has entropy at most ε log₂(d−1) + H(ε,1−ε), so O(ε log d) for small ε. This controls the Schmidt weight outside the top component of the reduced state, which turns "nearly pure marginal" into "nearly product" with an explicit O(ε) (up to log d) constant.

**1b. Gentle measurement lemma. Winter, IEEE TIT 45 (1999) 2481; arXiv:quant-ph/9907077 (ACCESSED, but this ID is Winter's PhD thesis, not the lemma paper).**
- The lemma as used is verified only in the form quoted in arXiv:2103.15110, Appendix A, Lemma 1 (quoting Lemma 5 of Ogawa–Nagaoka, IEEE TIT 53): for a state ρ and 0 ≤ X ≤ I, ‖ρ − √X ρ √X‖₁ ≤ 2√(1 − Tr[ρX]).
- The √ rendering in the PDF text is garbled, so the placement of the square roots is read from context.
- Use: if a projector-like X on the marginal has ⟨X⟩ ≥ 1−ε, the disturbance is ≤ 2√ε. This is the source of √ε scalings, and the same mechanism appears in McKague 1c below.

**1c. Schmidt coefficients vs ‖ρ_A − pure‖: exact constant NOT VERIFIED.** The Fuchs–van de Graaf route was not fetched.

## 2. Matrix perturbation (flattenings)

**2a. Davis–Kahan sin θ, and the variant with explicit constants. Yu, Wang, Samworth, arXiv:1405.0680 (VERIFIED, ar5iv/PDF).**
- Theorem 1 (Davis–Kahan): with δ the eigen-gap between the block and the rest, ‖sin Θ(V̂,V)‖_F ≤ ‖Σ̂−Σ‖_F / δ (same with operator norm or any unitarily invariant norm).
- Theorem 2 (eq. 2): ‖sin Θ(V̂,V)‖_F ≤ 2 min(d^{1/2}‖Σ̂−Σ‖_op, ‖Σ̂−Σ‖_F) / min(λ_{r−1}−λ_r, λ_s−λ_{s+1}).
- Eq. (3): there is an orthogonal Ô with ‖V̂Ô−V‖_F ≤ 2^{3/2} min(…)/min(gap).
- Use: for a 9×9 flattening XY† ≈ λI₃⊗(rank one), take Σ = XY†-type Hermitian operator and V the rank-one eigenvector. The explicit gap constants give ‖X,Y‖ perturbations of order ‖error‖/gap.

**2b. Wedin's sin θ theorem (Wedin 1972, BIT): NOT VERIFIED.** Original is not on arXiv. Its statement appears only as a citation in 2a ("Wedin (1972) provided the analogue ... for general real matrices"). BLOCKED for the exact constants.

**2c. "Stability of rank deficiency" for the 9×9 case: no source found.**

## 3. Entangled subspaces

**3a. Geometric measure for subspaces. arXiv:1907.12463, "Entanglement of genuinely entangled subspaces and states: exact, approximate, and numerical results" (VERIFIED, PDF).**
- E_GM(ψ) = 1 − max_{ψprod} |⟨ψprod|ψ⟩|²; subspace measure E(S) = min_{ψ∈S} E(ψ). S contains a product vector iff E(S) = 0.
- Theorem 2: for the 2×d CES S^θ_{2×d} ⊂ ℂ²⊗ℂ^d (dim d−1), E_GM = ½(1 − √(1 − sin²θ sin²(2π/d))). At θ=π/2 this gives ½(1−cos(π/d)).
- Use: a "every vector product across A|B" condition is a sup over a compact set, so smallness of E(S) quantifies how far S is from containing a product vector. The √ comes from overlap-to-distance.

**3b. Demianowicz & Augusiak, PRA 98, 012313 (2018): arXiv ID NOT VERIFIED.** The brief's 1712.01722 is wrong (see above). BLOCKED.

**3c. Bhat, Int. J. Quantum Inf. 4, 325 (2006): NOT FETCHED.** Cited in 3a as ref. [11]. BLOCKED.

## 4. Robust self-testing (operator identities to tensor structure)

**4a. Yang & Navascués, arXiv:1210.4409, "Robust self testing of unknown quantum systems into any entangled two-qubit states" (VERIFIED, PDF).**
- From approximate identities (eq. 25): ε′² = ε₂ + |sinθ| ε₃ + 2|cosθ| ε₄.
- Final bound (eq. 32): ‖Φ(|ψ′⟩) − |junk⟩⊗|ψ⟩‖ ≤ 2ε, with local isometry Φ = Φ_A⊗Φ_B. Here ε is the input correlation parameter defined in the paper; I did not verify its definition beyond the printed step.
- Use: the local-isometry-plus-junk form is exactly the target "close to factorised across {i,j} | rest" conclusion.

**4b. McKague, "Self-testing graph states", arXiv:1010.1989 (VERIFIED, ar5iv).**
- Definition 5: ε-simulation. Definition 6: δ-equivalence via local isometry and junk state.
- Theorem 2 (as printed): if the experiment ε-simulates, it is δ-equivalent with δ = (n/2)(5n²+11n+4)·√ε.
- Eq. (60): ⟨ψ|M|ψ⟩ ≥ 1−ε ⇒ ‖|ψ⟩−M|ψ⟩‖₁ ≤ √(2ε). This is the √ε mechanism. A second, different δ formula also appears in the extracted text, so it is flagged as ambiguous.

**4c. SWAP-isometry self-testing, Yang, Vértesi, Bancal, Scarani, Navascués, arXiv:1307.7053: seen only in search snippets, NOT VERIFIED.**

**4d. Stability of the tensor product of two algebras: no source found.**

## Not verified / BLOCKED
- Wedin 1972 (BIT), exact constants. No arXiv copy.
- Fannes 1973 (Commun. Math. Phys. 31, 291). Not arXiv. Its statement is confirmed only as quoted in Audenaert eq. (4).
- Winter 1999 gentle-measurement original (IEEE TIT 45, 2481); Ogawa–Nagaoka TIT 53 (arXiv ID not located). Only the quote in arXiv:2103.15110 was read.
- Demianowicz–Augusiak PRA 98, 012313 arXiv ID. Bhat IJQI 4, 325. Not fetched.
- Fuchs–van de Graaf (Schmidt vs trace distance). Not fetched.
- Yang, Vértesi, Bancal, Scarani, Navascués arXiv:1307.7053. Snippet only.

## Follow-up

Method: WebSearch for IDs, then WebFetch. PDF URLs returned binary (FlateDecode) and gave no text, so the HTML/ar5iv renderings were used where they existed. The WebFetch results are model summaries of the page text, so exact strings should be spot-checked before a citation is final.

**F1. Demianowicz & Augusiak, PRA 98, 012313 (2018). Correct arXiv ID: 1712.08916 (VERIFIED title, ar5iv).**
- Title confirmed: "From unextendible product bases to genuinely entangled subspaces" (Demianowicz, Augusiak). The journal reference is not printed in the fetched text, so PRA 98, 012313 is taken from the search snippet only.
- Read ar5iv pages 0–100000 and 100000–end. No quantitative statement on distance from product vectors or on geometric measure of entanglement appears.
- Quantitative content found is dimension-only: Eq. (10) (maximal GES dimension, unequal local dimensions), Eq. (11) (equal d: (d^(N−1) − 1)(d − 1)), Theorems 1–4 (dimensions (d−1)², d^N − (2d^(N−1) − 1), d^(N−2)(d−1)², and a bound for subspaces orthogonal to a given form), and Fact 8 with Eqs. (73)–(74) (witness W_GES, with ε defined as a minimum over biproduct pure states; no value evaluated).
- Correction to the brief's ID: arXiv:1712.08916 is the paper. Entry 1907.12463 (Section 3a above) is the entanglement-measure source.

**F2. Wedin sin Θ theorem: restatement with constants (Cai–Zhang, arXiv:1605.00353, ar5iv) (VERIFIED as a model summary of ar5iv, Sec. 2.3 and Theorem 1).**
- Wedin's theorem as restated, under gap δ = σ_min(Σ̂₁) − σ_max(Σ₂) > 0, with Z the perturbation:
  max{‖sin Θ(V, V̂)‖, ‖sin Θ(U, Û)‖} ≤ max{‖Z V̂‖, ‖Û^T Z‖} / δ
  and the Frobenius analogue with ‖·‖_F. No further constants are stated. Theorem numbering for this restatement is not given (stated in prose, Sec. 2.3).
- Cai–Zhang's own Theorem 1, with α := σ_min(U^T X̂ V), β := ‖U_⊥^T X̂ V_⊥‖, z_ij = ‖Z_ij‖, and α² > β² + z₁₂² ∧ z₂₁²:
  Eq. (2.4) right: ‖sin Θ(V,V̂)‖ ≤ (α z₁₂ + β z₂₁)/(α² − β² − z₂₁² ∧ z₁₂²) ∧ 1
  Eq. (2.5) left: ‖sin Θ(U,Û)‖ ≤ (α z₂₁ + β z₁₂)/(α² − β² − z₂₁² ∧ z₁₂²) ∧ 1
  (Frobenius versions with ∧ √r.)
- Original Wedin (1972, BIT 12): BLOCKED (see list).

**F3. Fuchs–van de Graaf (quant-ph/9712042, title "Cryptographic Distinguishability Measures for Quantum Mechanical States") (PARTIAL, arXiv HTML v2 summary).**
- The fetched text gives, as Theorem 1, Eq. (46): with B(ρ₀,ρ₁) = Tr √(√ρ₀ ρ₁ √ρ₀) (Eq. 24) and D = ½‖ρ₀ − ρ₁‖₁,
  1 − B(ρ₀,ρ₁) ≤ D(ρ₀,ρ₁) ≤ √(1 − B(ρ₀,ρ₁)²).
- Convention: B is the root fidelity (not squared). Writing F = B² gives 1 − √F ≤ D ≤ √(1 − F), but that substitution is mine, not the paper's.
- Corollary on reduced states close to pure ⇒ global close to product (√ε scaling): NOT FOUND in the fetched text. BLOCKED for that item. The only other result is Eq. (27), multiplicativity of B under tensor products.

**F4. Approximate tensor factorisation from an approximate operator identity (Van Loan–Pitsianis / nearest Kronecker product): NOT FOUND.**
- WebSearch returned background only: the NKP problem reduces to a rank-one SVD of a rearranged matrix (Van Loan–Pitsianis, 1993). The source arXiv:1912.02392 was unreadable as PDF, and no stability or perturbation theorem for NKP or for approximate Kronecker structure was found.
- Van Loan–Pitsianis (1993) is not open-access and was not fetched.

## BLOCKED / not verified
- Wedin 1972, BIT 12: no open copy located; original not fetched.
- Stewart–Sun, Matrix Perturbation Theory: not fetched (not open access located).
- Demianowicz–Augusiak PRA 98, 012313: journal page not fetched; arXiv:1712.08916 read via ar5iv only.
- Bhat, IJQI 4, 325 (2006): still not fetched.
- Fuchs–van de Graaf PDF: https://arxiv.org/pdf/quant-ph/9712042 (binary, unreadable). HTML used: https://arxiv.org/html/quant-ph/9712042v2
- Cai–Zhang PDF: https://arxiv.org/pdf/1605.00353 (binary). arxiv.org/html/1605.00353 returned 404. ar5iv used: https://ar5iv.labs.arxiv.org/html/1605.00353
- Chen et al. monograph (open access): https://arxiv.org/pdf/2012.08496 (only the abstract page was read).
- Van Loan–Pitsianis (1993) "Approximation with Kronecker products": no open URL located.
- Corollary "reduced ε-close to pure ⇒ global √ε-close to product": not found in any fetched source.
