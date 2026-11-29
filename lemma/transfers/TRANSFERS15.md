# TRANSFERS15 — literature extraction: k-positivity of tensor powers, Schmidt-number witnesses, competitor sweep

Date of sweep: 2026-11-29. Scope: literature only. No proofs, no calculations.
Quote status: "[checked]" = quoted from the full arXiv HTML text (downloaded and stripped to text in
/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit15/). "[not checked]" = cited or
surfaced by search only, full text not reached.

---

## 1. k-positivity of tensor products / powers

### 1a. Müller-Hermes, Reeb, Wolf, "Positivity of linear maps under tensor powers", arXiv:1502.05630 [checked]
- Definition 1: "A linear map 𝒫 : ℳ_{d1} → ℳ_{d2} is called n-tensor-stable positive for some number n ∈ ℕ if the map 𝒫^{⊗n} ... is positive. ... 𝒫 is called tensor-stable positive if the map 𝒫 is n-tensor-stable positive for all n ∈ ℕ."
- Example I.1: completely positive maps and maps ϑ_{d2} ∘ 𝒯 (𝒯 CP) are tensor-stable positive; these are called "trivial".
- Theorem 2: "There are no non-trivial tensor-stable positive maps 𝒫 : ℳ_2 → ℳ_d or 𝒫 : ℳ_d → ℳ_2 for any d."
- Theorem 3: for 𝒫_p := 𝒲_p ⊗ (ϑ_d ∘ 𝒲_p), p ∈ [−1,1]; "If there exists a non-trivial tensor-stable positive map ... then there exists p ∈ [−1,0) such that the map (1) is tensor-stable positive."
- Theorem 4: "If there exists a non-trivial tensor-stable positive map ... then there exist NPPT bound-entangled states ... in ℳ_{d1} ⊗ ℳ_{d1} as well as in ℳ_{d2} ⊗ ℳ_{d2}."
- Open status, verbatim: "Our construction ... does not seem to suffice for constructing a non-trivial tensor-stable positive map (i.e. one for all n ∈ ℕ), and at the time of writing we do not know whether such a map exists."
- Historical note in the paper: tensor-stable positive maps were introduced by M. Hayashi as "tensor product positive maps" (Hayashi, book, ch. 5).

### 1b. "Halos and undecidability of tensor stable positive maps", arXiv:2110.02113 (author list not re-verified in this pass) [checked, partial]
- Defines "essential tsp" = tsp, neither CP nor co-CP. Proves existence of essential tsp maps over the hypercomplex field (Theorem 5), and undecidability for tensor-stable positivity on the matrix multiplication tensor. Does NOT resolve the complex-matrix case (per abstract/intro; not fully read).

### 1c. Filippov, Magadov, "Positive tensor products of maps and n-tensor-stable positive qubit maps", arXiv:1604.01716 [checked]
- Abstract: "Positivity of maps Φ_1 and Φ_2 is a necessary but not a sufficient condition for positivity of Φ_1 ⊗ Φ_2. We find a non-trivial sufficient condition for positivity of the tensor product map beyond the cases when both Φ_1 and Φ_2 are completely positive or completely co-positive. We find necessary and (separately) sufficient conditions for n-tensor-stable positive qubit maps ... Particular cases of 2- and 3-tensor-stable positive qubit maps are fully characterized."
- Intro, verbatim: "2-positive maps of the form Φ^{⊗n} are analyzed in the paper [32] and play an important role in the distillation problem [21]." Ref [32] is Størmer, "Tensor powers of 2-positive maps," J. Math. (bibliography line 1130 of the extracted text). **Størmer 2-positive tensor powers: cited, not fetched (not on arXiv).**
- Definition: "The linear map Φ is called k-positive if the map Φ ⊗ Id_k is positive."

### 1d. Chruściński–Kossakowski, "Spectral conditions for positive maps", arXiv:0809.4909 [checked, abstract only]
- Abstract: "It is shown how the spectral conditions enable one to construct linear maps on tensor products of matrix algebras which are positive but only on a convex subset of separable elements."
- No theorem on k-positivity of P⊗Q for general P, Q found in the abstract. Searches did NOT locate a separate Chruściński–Kossakowski paper titled on k-positivity of tensor products. Treat that item as not found.

### 1e. Tomiyama (geometry of positive maps II), Størmer (book, "Positive linear maps of operator algebras", Acta Math/ Springer 2013) [not checked]
- Not on arXiv, not reached. Do not quote from memory. Needs library access.

### 1f. 2-positivity not closed under tensor products: direct statement in the 2026 endpoint preprint [checked]
- arXiv:2607.24479 (Bharti, Gajjala, Haug), Sec. 3, verbatim: "Although unrestricted 2-positivity is not stable under tensor products, the partial-trace form itself factorizes exactly on tensor-factorized operators." (Sec. 8)
- Concluding discussion (extracted-text line ~1169; section number not confirmed): "The map Φ_d^{⊗2} is 2-positive, but tensoring it with another copy of Φ_d is precisely the new assertion to be proved; it cannot be assumed."
- Sec. 3 recursion discussion (extracted-text lines ~418–426): "In the map formulation, the same obstruction is the absence of a general tensor-product closure law for 2-positive maps."

---

## 2. Schmidt-number witnesses of tensor-product form

### 2a. Terhal, Horodecki, "Schmidt number for density matrices", quant-ph/9911117 [checked]
- Abstract, verbatim: "k-positive maps witness Schmidt number, in the same way that positive maps witness entanglement." and "Schmidt number does not necessarily increase when taking tensor copies of a density matrix ρ; we give an example of a density matrix for which the Schmidt numbers of ρ and ρ⊗ρ are both 2."
- Theorem 1 (verbatim): "Let ρ be a density matrix on ℋ_n ⊗ ℋ_n. The density matrix ρ has Schmidt number at least k+1 if and only if there exists a k-positive linear map Λ_k such that (1 ⊗ Λ_k)(ρ) ≱ 0."
- Theorem 2 (verbatim): "The state ρ_F in ℋ_N ⊗ ℋ_N has Schmidt number k if and only if (k−1)/N < F ≤ k/N."
- Nonadditivity passage (verbatim fragment): "Let us consider tensor copies of the state ρ_F, i.e. ρ_F^{⊗m} ... We will give an example of two copies of ρ_F in ℋ_2 ⊗ ℋ_2 which will show that this bound can be tight."
- Relevance: the witness form is per-copy k-positivity; the tensor-product form W^{⊗n} is NOT asserted to be a Schmidt-number-3 witness in this paper. No statement in quant-ph/9911117 gives "W^{⊗n} is a Schmidt-number-(k+1) witness" for general W. Treat as not found.

### 2b. Sanpera–Bruß–Lewenstein; 2018–2026 Schmidt-number witness papers [not checked]
- Not searched in depth within this sweep. Gap, to be filled if needed.

---

## 3. Status of the endpoint (the open problem) per the most recent literature

### 3a. Bharti, Gajjala, Haug, "Two-copy nondistillability of Werner states: sharp partial-trace inequalities and finite-copy extensions", arXiv:2607.24479, dated 26 July 2026 [checked]
- Abstract (verbatim): "We solve the two-copy distillability problem for Werner states in every local dimension. ... This implies that a Werner state ρ_α is two-copy distillable if and only if α < −1/2. In particular, the two-ququart state ρ^{(4)}_{−1/2} is two-copy undistillable, resolving Problem 5 of Horodecki, Rudnicki, and Życzkowski."
- Theorem 1.1 (sharp rank-two partial-trace inequality, verbatim): "If C ∈ ℒ(U⊗V) and rank C ≤ 2, then ‖Tr_U C‖₂² + ‖Tr_V C‖₂² ≤ 2‖C‖₂² + ½|Tr C|². If dim U, dim V ≥ 2, the two constants are jointly sharp."
- Corollary 1.2: "For every d ≥ 2 and −1 ≤ α ≤ 1, the Werner state ρ_α is two-copy distillable if and only if α < −1/2." Also: "for every d ≥ 3 and −1/2 ≤ α < −1/d, the state ρ_α is NPT and two-copy undistillable."
- Theorem 3.1 (map formulation, verbatim): "For fixed integers d ≥ 2 and k ≥ 1, and α ∈ [−1,1], the following are equivalent: (1) ρ_α is k-copy undistillable; (2) Φ_{α,d}^{⊗k} is 2-positive; (3) q_k(α, C) ≥ 0 for every C with rank C ≤ 2." With Φ_{α,d}(X) = Tr(X) I_d + αX. "In particular, the unrestricted endpoint conjecture is equivalent to 2-positivity of every tensor power of Φ_d := Φ_{−1/2,d}, Φ_d(X) = Tr(X) I_d − ½X."
- Central open status (verbatim, Sec. 9): "The central unresolved question is still the endpoint q_k(−1/2, C) ≥ 0 for unrestricted rank-two C and k ≥ 3. A proof for all k would establish NPT bound entanglement in the Werner family. A counterexample for some finite k would instead exhibit strictly collective distillability requiring more than two copies."
- Abstract-level status (verbatim, Sec. 1): "None of the concurrent two-copy approaches currently settles the unrestricted endpoint for k ≥ 3."
- Partial k≥3 result (verbatim, Sec. 8/9): "Costa Rico ... proved endpoint positivity for a nontrivial three-copy subclass: self-adjoint rank-two operators with one positive and one negative eigenvalue. The general rank-two three-copy form ... remains unresolved by the present argument."
- Constants γ_k (verbatim): "α ≥ −γ_k ⟹ ρ_α is k-copy undistillable in every dimension." Authors: "The constants γ_k are certified lower bounds ... not claims of optimality when k ≥ 3."
- Structural obstruction (verbatim): "Hence an induction that merely invokes the (k−1)-copy theorem would apply that theorem outside its hypotheses."

### 3b. Wu, Zou, "Sharp Plücker Geometry for Three-Copy Werner Distillation", arXiv:2608.02647, v1 31 Jul 2026 [checked, abstract + structure]
- Abstract (verbatim, key sentences): "We analyze the first unresolved three-copy Werner endpoint ... Together these inequalities prove endpoint nonnegativity for every positive semidefinite rank-two coefficient operator and for the complete normal rank-two sector in arbitrary finite local dimensions. For genuinely nonnormal operators, an exact crossed-Gram criterion proves nonnegativity when one local output–input support overlap is at most two, including every system with a qubit-sized factor, and when either support plane contains a product ray."
- READ AS: a partial three-copy result. Not a full k=3 endpoint proof: nonnormal rank-two case is covered only under extra overlap/product-ray conditions. Paper text itself states (verbatim): "Even a future closure of the complete three-copy problem would remain a finite-copy result ..." i.e. the complete three-copy problem is still described as open.
- NOTE: this is the paper most likely to be the "k=3 claimed" item in the task context. Its abstract does not claim the complete k=3 endpoint; it claims partial coverage. Verify the rest before using the word "proved".

### 3c. Other 2026 two-copy preprints surfaced by search [not checked beyond snippet]
- arXiv:2607.21367 "A solution to 2-copy distillability of Werner states" (Fu, Gao, Park per 2607.23416 reference): two-copy result, snippet only.
- arXiv:2607.23416 "A partial-trace matrix inequality and Werner-state distillability": two-copy, snippet only.
- arXiv:2607.24309 "On the two-copy distillability of Werner states and a new partial trace inequality": two-copy, snippet only.
- arXiv:2608.08836 "Two-copy distillability of one-copy-undistillable negative-partial-transpose states in every dimension" (v2, 5 Oct 2026): title verified in full text; abstract not reached in this pass.
- Costa Rico, arXiv:2310.05726 (published Lett. Math. Phys. 115, 47 (2025), per later reference): partial-trace reformulation; surfaced by search, not read in full.

---

## 4. Competitor sweep: arXiv quant-ph new listing, Thursday 26 Nov 2026 [checked: listing page]

Only the 26 Nov 2026 announcement was retrievable (https://arxiv.org/list/quant-ph/new, 172 entries). No Zenodo record was found by search (query: "zenodo Werner state distillability undistillable partial trace 2026"). math.OA / math-ph listings for 26–29 Nov were NOT checked.

### NEW COMPETITOR CLAIM: arXiv:2611.34921, Islam Faisal, "Bound Entanglement with Negative Partial Transpose Exists", v1 25 Nov 2026 [checked, full text]
- Theorem 1 (verbatim): "Let SWAP |i,j⟩ = |j,i⟩ on ℂ⁸⊗ℂ⁸, and let ρ = (23 I − 3 SWAP)/1448. Then ρ is an NPT state, and its distillable entanglement under two-way LOCC is zero. More precisely, for every n, every two-qubit state that a separable operation produces from ρ^{⊗n} with nonzero probability has fidelity at most (1+√2)/4 < 0.61 with a Bell state."
- Paper states that, in the notation of its Ref. [9], it is the Werner state ρ(8, −3/23) (the reference's authors were not checked).
- Lemma 4 ("from one copy to all copies") is the claimed new ingredient.
- Status caveats (verbatim from paper's AI-disclosure line): "Generative AI ... assisted with finding the Werner state and write this paper ... Another version of this paper will be posted soon, with further edits and verification code." Single author, v1, no verification code yet. Unrefereed.
- Relation to the open problem: this is a d=8 Werner state at α = −3/23, NOT the qutrit endpoint α = −1/2. It is not a direct claim about Φ_3^{⊗k}. It does claim all-copy (every n) undistillability for an NPT Werner state, which is the same kind of statement as the conjectured endpoint but at a different parameter. Compare with 2607.24479 Sec. 3/8 status before relying on it. Treat as a competitor claim to check, not an established result.

Other 26 Nov listings matching the keywords (Werner / distillab / Schmidt / partial trace / tensor-stable / 2-positive): only the Faisal paper and an unrelated PPT-entanglement study (multiqubit PPT states, not Werner, not k-positivity). No other new claim found.

---

## Top-5 summary (one line each)
1. Müller-Hermes–Reeb–Wolf (1502.05630): "Are there any non-trivial tensor-stable positive maps?" remained open; Theorem 4 gives NPPT bound entanglement as a consequence of their existence.
2. Filippov–Magadov (1604.01716): "Positivity of maps Φ_1 and Φ_2 is a necessary but not a sufficient condition for positivity of Φ_1 ⊗ Φ_2"; 2-positive tensor powers are attributed to Størmer ("Tensor powers of 2-positive maps"), not fetched.
3. Terhal–Horodecki (quant-ph/9911117): "k-positive maps witness Schmidt number" (Thm 1), and Schmidt number "does not necessarily increase when taking tensor copies"; no tensor-product witness theorem found there.
4. Bharti–Gajjala–Haug (2607.24479), Thm 3.1: "ρ_α is k-copy undistillable" ⇔ "Φ_{α,d}^{⊗k} is 2-positive"; the same paper: "The central unresolved question is still the endpoint ... for k ≥ 3."
5. Wu–Zou (2608.02647): partial three-copy endpoint result only (normal rank-two sector plus nonnormal under overlap/product-ray conditions); not a complete k=3 proof per its own abstract.

## New competitor
- Islam Faisal, arXiv:2611.34921 (v1, 25 Nov 2026; listed 26 Nov): claims NPT bound entanglement for the d=8 Werner state (23I−3SWAP)/1448, i.e. ρ(8,−3/23), with all-copy undistillability (Thm 1). Single author, unrefereed, self-described AI-assisted; verification code not yet posted.

## Gaps
- Størmer (Tensor powers of 2-positive maps; Positive linear maps of operator algebras), Tomiyama II, Chruściński–Kossakowski tensor-product k-positivity: not reached.
- Sanpera–Bruß–Lewenstein and 2018–2026 Schmidt-number witness papers: not searched in depth.
- Zenodo: no record found.
- math.OA / math-ph sweep for 26–29 Nov: not done.
