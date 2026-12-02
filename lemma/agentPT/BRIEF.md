# Agent PT: prove or refute conjecture PT

READ FIRST:
- lemma/agentDIR/NOTES.md, plus lemma/agentDIR/*.py. Reuse the code; ptprod.py is an O(n) evaluator for product spans.
- lemma/SUPER_PROMPT2.md: the problem, everything proved, the dead routes.
- /home/user/anshm123/werner-npt-research/OBSTRUCTIONS.md (READ-ONLY).

## Setting
- s = 2/5, r = 3/5, μ_n = rⁿ/3.
- C = UW† has rank ≤ 2, with U: ℂ² → (ℂ³)^{⊗n} an isometry and W: ℂ² → (ℂ³)^{⊗n} arbitrary. N = ‖C‖² = Tr W†W.
- 𝒲 = ⊗_j(I − s·Swap_j) on (two copies of (ℂ³)^{⊗n}); 𝒲 ⪰ rⁿ.
- **The 4×4 matrix:** K = (U⊗W)†𝒲(U⊗W) on ℂ²⊗ℂ² (logical ⊗ logical). It is PSD.
- **Exact facts (verified numerically):**
  - q(C) = Tr(K·F), F = swap on ℂ²⊗ℂ², i.e. q = S − A with S = Tr(KP_sym) and A = ⟨ψ⁻|K|ψ⁻⟩;
  - T := Tr K;
  - the target q ≥ μ_n N is the sharp Werner conjecture, which would give NPT bound entanglement at d = 3.

## CONJECTURE PT
There is an orthonormal basis (ξ₀, ξ₁) of ℂ² such that, with τ = (ξ₀ξ₁ + ξ₁ξ₀)/√2,

  ⟨ξ₀ξ₀|K|ξ₀ξ₀⟩ + ⟨ξ₁ξ₁|K|ξ₁ξ₁⟩ + (1/3)⟨τ|K|τ⟩ ≥ ⟨ψ⁻|K|ψ⁻⟩.

## Why PT implies the target
- ⟨τ|K|τ⟩ ≥ rⁿ‖(U⊗W)τ‖² = rⁿN/2, so (2/3)⟨τ|K|τ⟩ ≥ μ_n N.
- The target in the same basis reads: diag + ⟨τ|K|τ⟩ ≥ A + μ_n N. PT plus the bound above gives exactly that.

## Equivalent forms
- (a) 3q ≥ min over logical frames of q′, where q′ = ‖u₀⊗w₁ + u₁⊗w₀‖²_𝒲 in that frame.
- (b) 5q ≥ λ₂ + λ₃ − λ₁, where λ₁ ≥ λ₂ ≥ λ₃ are the eigenvalues of the 3×3 Werner Gram matrix of the Pauli twists C_J = U(n̂·σ)ΣW′†.
- Note ⟨ξξ|K|ξξ⟩ = q of the rank-one dyad (Uξ)(Wξ)†.

## Evidence so far
- Adversarial searches at n = 1, 2, 3 (full qutrits) and n = 4, 5 (qubits) give min slack 0. PT is tight at the equality set, the tilted spectator, the Dicke sign-flip family and an isotropic family (equal singular values, G = 5q·I).
- GHZ_n^± is fine for n ≤ 7 (slack ≥ 4μ).
- The stronger PT′ (some single twist with q(C_J) ≤ 5q) is FALSE: an exact n = 7 qubit-supported counterexample exists (not in the repo). So PT is the weakest form left.
- The averaged form T ≤ 8q is FALSE from n = 5 (GHZ₅).

## Tasks
1. **Try hard to REFUTE PT at n ≥ 6.**
   - Qubit-supported and product-span constructions, using ptprod.py with K = 2, 3, 4 components and n up to 12.
   - Tensor-power families; perturbations of the tight families.
   - Constructions that make PT′ fail: there, every single twist is large, so check whether the eigenvalue spread λ₁ − λ₂ still pays.
   - Verify any violation in exact or high-precision arithmetic, and confirm rank C = 2.
2. **If PT survives, try to PROVE it.**
   - Show that the set 𝒦_n of achievable (K, N) satisfies PT for all n.
   - One route: show the maximising basis can be chosen as the SVD basis of C or of some explicit 2×2 matrix, then prove the resulting fixed-basis inequality by a tensor-product or induction argument on 𝒲 = (I − sSwap)⊗𝒲_{n−1}.
   - Be careful: PT is convex in K, so naive splitting goes the wrong way. Find structure that survives.
   - Also test whether PT holds with τ-weight c < 1/3, which gives slack to spend: what is the smallest c for which PT stays true numerically?
3. Report PROVED / NUMERICAL / CONJECTURE.

## Rules
- Work in lemma/agentPT/ only. Run `python3 -I` from that directory. No files over 10MB. Do not commit.
- Keep computations lean; the machine is shared with background searches.
- Write RESULTS.md and return a concise summary.
