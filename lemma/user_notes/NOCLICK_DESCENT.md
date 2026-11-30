# User's results, 30 Nov 2026 (6): no-click descent, bounded density, geometric budget (taken as given)

Setting: s = 2/5, a = 3s − 1 = 1/5, q/‖C‖² = E[(−a)^K], p_i = ‖Tr_i C‖²/(3‖C‖²).

1. Cat-padding obstruction: see CAT_PADDING.md.

2. No-click descent.
   - Choose a minimal-N witness with score −d, where d ≥ δ.
   - Q_i is separable, so for every nonempty S with H_S = {some click in S}:
         −E[(−a)^K 1_{H_S}] ≥ d − δ + δ Pr(H_S).   (1)
   - Summing (1) over singletons and using −k(−1/5)^k ≤ (1 − (−1/5)^k)/6:
         δ Σp_i + (N − 1/6)(d − δ) ≤ (1 + δ)/6.   (2)
   - **Bounded-density theorem (BD).** If a witness of margin δ exists, then one exists with Σ_i p_i ≤ (1 + δ)/(6δ), independently of N.

3. Stripping budget.
   - If Σ_{i∈S} p_i < 5d, a negative rank-2 witness exists on S^c.   (3)
   - Sharper: it suffices that E[5^{−K} 1_{K odd} 1_{H_S}] < d.   (4)

4. Nuclear-norm / determinant descent.
   - Definitions: v(C) = 2σ₁σ₂ and 𝒩(C) = ‖C‖²_* = ‖C‖² + v.
   - Contraction identity: v(C_xy) = v(C)√(det A_x det B_y), where A_x = U_x†U_x and B_y = V_y†V_y.   (5)
   - Local deficit: D_i = 1 − 8E_{x⊥y}√(det A_x det B_y) = (1/3)Tr(ρ_{U,i}ρ_{V,i}) + 8E[α_xβ_y − √(det A_x det B_y)] ≥ 0.   (6)
   - Budget: with θ = v/‖C‖² ≥ δ/(1−δ),
         Σp_i + θΣD_i ≤ (1 + δ(1+θ))/(6δ),   (7)
         ΣD_i ≤ (1 + 2δ)(1 − δ)/(6δ²).   (GD)

5. Diffuse obstruction to scalar arguments.
   - The formal click law P(K=0) = 1/15, P(K=1) = 3/5, P(K=2) = 1/3, with uniformly chosen sites, has score −1/25.
   - Its densities are diffuse: p_i = 19/(15N).
   - It satisfies every scalar minimality constraint (1) at δ = 1/25.
   - It is not known to be realisable by a rank-2 matrix.

6. Status.
   - Proved: stripping of high-density spectators; bounded total density; the improved stripping budget; bounded local overlap; a bounded determinant deficit.
   - Open: seven-site localisation for reduced witnesses.

## Coordinator's note
The diffuse law in §5 has K ≤ 2, so it lives on the TWO-CLICK SLICE (Tr_J C = 0 for |J| ≥ 3). Hence a "bounded-click EP" for M = 2 would exclude it exactly:
- statement: rank-2 C with Tr_J C = 0 for all |J| ≥ 3 has q_s ≥ 0 for s ≤ ½;
- this is the M = 2 analogue of FO1/single-click EP.
Note that FO1 (P₁ ≤ 2/3) alone does not exclude it, because P₁ = 3/5 there.
