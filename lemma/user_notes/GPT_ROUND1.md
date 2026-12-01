# Results from the five parallel chats (tasks A–E), 1 Dec 2026 (taken as given)

## A: excess-spending descent (SCI_κ)
- **On the bounded-block family κ does NOT go to 0.** κ_n → 1 [proved, including parameters that vary with n].
  - The 62/65 point is the n = 3 case of κ_n = (4^n − 2)/(4^n + 1).
- **SCI_κ with κ = 2/15 [proved] for every range in Sym^n(E), dim E = 2**, with arbitrary co-range. It also holds for generalised contractions.
  - Proof route: (i) the qubit bosonic margin γ ≥ (13/27)a^n; (ii) Young columns; (iii) a separable spare-site contraction.
  - With a nonzero ee-coefficient, κ improves to 2/9.
- **Open:** SCI_κ for generic rank-2 contraction spaces. These are C-dependent, of size at most 6×6.

## B: matrix-valued induction
- **Exact signed recursion (B1):** G_n ⪰ 0 ⟺ λ_max(N) ≤ 5/2.
- **Shifted pinned Schur invariant (B3):** P⊥(R − μ_n I − T_μ)P⊥ ⪰ 0, where T_μ = Σ_ℓ 3^{−ℓ} D_ℓ^{⊗n}. It propagates at the FULL sharp margin.
  - **Proved:** R_n ≥ μ_n for every plane containing a product vector, with equality classified.
  - **Proved with exact rational certificates:** the same holds when the plane contains a tensor product of singletons and maximally entangled qutrit DIMERS. That class includes product-free planes.
- **Refuted:** the block-diagonal-relative and marginal-relative invariants (exact counterexample 81/353 < 1/3).

## C: H₁ sharp margin
- **Exact sector operator:** K_c = rI + s·Vac − sT + s²α†α. The target is K_c ⪰ (1/5)r^c I.
- **Proved for all n:**
  - every sector with c ≤ 4;
  - the shared-frame bound (SF), with the determinant threshold raised to ≈0.352–0.369;
  - the collective resolvent lemma (RL), using [L₁, L₂] = 0;
  - the heavy-block theorem (HB).
- **Consequences for all n:**
  - the sharp margin holds whenever d_max ≥ 4/5;
  - it also holds whenever at most one site block has rank 2.
- **Open:** several substantial rank-2 blocks at once. The next step is to keep a two-heavy-site core.

## D: slice-dimension dichotomy
- **The dichotomy is FALSE.** Counterexample (D1): a perturbation of the GSCI example with 3-dimensional slice spaces at every site. It defeats every replacement C′ in Hom(V_Y, V_Z): R₃ = 43891/205135 < 27/125.
- **Proved:**
  - if every slice is 2-dimensional, the plane is a product span or W-type (tangent), and it is qubit-supported, so R ≥ 5^{−n};
  - the sharp margin holds for W-type planes, for product spans with one locally orthogonal pair, and for common product spans.
- **Open:** independent non-orthogonal product spans. This is a 4×4 Hadamard-product inequality, ⊙H_i ⪰ μ_n ⊙G_i.

## E: counterexample hunt
- **No violation anywhere**, at s = 2/5 or s = ½. The searches covered:
  - tensor-power families up to n = 512;
  - root-of-unity families, where R/μ → 3;
  - site-dependent families;
  - balanced Dicke planes for n = 9–20, with exact integer certificates: R > 14μ_n on a symmetric co-range;
  - H₁ concentrated frames at n = 14.
- **Shared-plane H₁ inequality H ⪯ 𝓑(V)I [proved].**
- **Stability family:** planes at distance 0.1 from the equality set reach R → 1.0662μ_n. So any stability theorem must allow near-equality away from the equality set.
