# Agent MX: results

## Summary

Target 1 is done and Target 2 is done at qubit sites. Full proofs, with every step checked numerically, are in PROOF.md.

| Statement | Status |
|---|---|
| (MX), all K | **PROVED** (PROOF §1) |
| FP1 for **all** anchors, all d_A, d_B, all K, in the stronger trace-norm form ‖Z_A‖₁ ≤ D^A_UD^A_V + √(E^A_0E^A_1) | **PROVED** (§2) |
| AMAH₂(0) (the t → 0 endpoint) for every d and K. Earlier this was conditional on FP1 | **PROVED** (Cor. 2.4) |
| Family P1×_A at d_A = d_B = 2: ‖Z_A‖₁ + ¼‖σ‖₁ ≤ D^A_UD^A_V + √(E^A_0E^A_1) | **PROVED** (§3) |
| Family AB lemma at d = 2 | **PROVED** (§3) |
| AMAH₂(1) at d_A = d_B = 2, all K, strong split form Σ_S‖Z_S‖₁ ≤ D^AD^A + D^BD^B + Σ_S√(E^S_0E^S_1) | **PROVED** (Thm 3.3) |
| Hence **AMAH₂(t) for all t ∈ [0,1] at d = 2**, all K (in particular K = 3 and t = 2/3) | **PROVED** (Cor. 3.4) |
| AMAH₂(1) at d = 3 | **NUMERICAL** only: the strong split holds at K = 2, 3. A proof is open (§4 of PROOF) |

K = 3 is covered everywhere, since every result holds for all K.

## 1. Definitions re-checked, and a correction

- **Definition check.** The definitions of FP1 and (MX) agree with agentAMAH2. Brute-force swap operators reproduce:
  - (MX) = 2·FP1 at u0 = v0 = Φ, to 5·10⁻¹⁶ (mx_equiv.py).
  - The normal-form formulas, to 4·10⁻¹⁶ (fp1_nf.py, star_check.py).
- **Correction to agentAMAH2 Prop 3.2(c).** The claimed general normal form u0 = v0 = √p0|00⟩ + √p1|11⟩ is **not general**.
  - Under GL(2)_A × U(B_u) × U(B_v), the only anchor invariant is the singular-value ratio of U0⁻¹V0.
  - The equal-anchor form u0 = v0 = Λ is mapped by M = Λ⁻¹ to u0 = v0 = Φ. So "FP1 at p0 ≠ p1" in that form is just (MX) (mx_equiv.py (2)).
  - The genuinely general normal form is **U0 = I, V0 = Λ = diag(λ, 1/λ)**. That is the case proved in §2.

## 2. How the proofs work (key ideas)

### (MX)

Take the pinching N_l of W_l in an eigenbasis of W_l†W_l.
- It satisfies N_lN_l† ≤ W_l†W_l.
- The remainder E_l is traceless, with ‖E_l‖ ≤ ‖W_l⁰‖.
- The E-part goes to the D-term by Cauchy–Schwarz.
- The N-part goes to the energy, because the stacked matrix [N_l†U_k] has rank ≤ 2, so ‖·‖₁ ≤ √2‖·‖₂.

No convex-roof decomposition is used, which avoids the obstruction in agentAMAH2 Prop 3.3.

### General FP1

**Reformulation.** In the normal form, with X = adj U and Y = Λ⁻¹V, FP1 becomes (*):

  ‖[Tr(Y_l†ΛX_kΛ)]‖₁ ≤ √(Σ‖X⁰‖²Σ‖Y⁰‖²) + √(TrΛ²·Σ‖X_kΛY_l‖²).

**Proof outline.**
1. Pinch Z_k = ΛY_kΛ in an eigenbasis of ΛCΛ, where C = ΣY_kY_k†.
2. The diagonal part goes to the energy, by Cauchy–Schwarz weighted by the eigenvalues κ_i.
3. The off-diagonal part goes to the D-term. This uses a new exact identity.

**D-cost identity (Lemma 2.3).**

  ‖Y⁰‖² − ‖offdiag_f(ΛYΛ)‖² = ½|Tr(Λ⁻¹JΛY)|² + 2Re(η̄⟨f_1,ΛYY†Λf_2⟩).

When summed over the family, the η-term vanishes because ΛCΛ is diagonal.

### Family P1× (the correction term)

- In normal form, σ = 4[Tr(X_k⁰ΛY_l⁰Λ⁻¹)].
- Its diagonal part (in the f-basis) is (δ/2)J. It costs exactly the leftover D-budget ½Σ|δ|² from the D-cost identity.
- Its off-diagonal part fits into the energy budget. The reason is that Λf_i and Λ⁻¹f_j are orthogonal with equal norms.

### Family AB term at d = 2

- Z_AB = ab† has rank one, so ‖Z_AB‖₁ = ‖abᵀ‖_F.
- abᵀ = w00·W1 − μ, where μ_kl = (τ_kl + σ_kl)/4 is the matrix of mixed 2×2 minors.
- So the two family P1× corrections pay for the AB excess. This is the family analogue of P1X §7.

## 3. Numerics (all with `python3 -I`, in this folder)

### Proof-chain checks

Each link is checked separately. Gaps are relative.

| Proof | Script | Result |
|---|---|---|
| (MX) | mx_proof_check.py | 20k random and degenerate families: all links ≥ −7·10⁻¹⁶ |
| FP1 | fp1_proof_check.py | 2 × 20k families, diagonal and non-diagonal Λ: identities to 2·10⁻¹³, inequalities ≥ −5·10⁻¹⁴ |
| Family P1× | fax_proof_check.py | 3k families: chain equality to 3·10⁻¹⁵; budgets ≥ −1.4·10⁻¹³ |
| AMAH₂(1) at d = 2 | amah1_d2_check.py | 1.5k brute-force families with general anchors: all gaps ≥ 0 |

### Adversarial searches (L-BFGS, minimum relative slack)

| Statement | Settings | Min slack |
|---|---|---|
| General-anchor FP1 | λ0 = 0.707, 0.4, 0.15; K = 2 | ≥ −2·10⁻¹⁶. Tight only at u ∝ u0, v ∝ v0 (fp1p_adv.py, insp.py) |
| W-only sufficient condition (Q) | K = 1, 2, 3; λ = 0.5, 0.2 | max ratio 1 + 2·10⁻¹⁵, i.e. tight (q_adv.py) |
| Family P1×, Frobenius / trace-norm forms | K = 2, 3, 4; λ = 1, 0.7, 0.6, 0.5, 0.3 | ≥ −6·10⁻¹⁶ (fax_var.py, fax_adv.py) |
| Split AMAH₂(1) at d = 2 | K = 3 | 4·10⁻⁹ |

### d = 3

| Statement | Settings | Min slack |
|---|---|---|
| Strong split AMAH₂(1) | K = 2, 3 | 1·10⁻¹³ and 0 (split3.py) |
| Family single-plane P1× at (2,3), arbitrary plane, trace-norm correction | K = 1, 2, 3 | ≥ −1.2·10⁻¹⁶ (fp84.py) |
| P1X two-point construction, family version | — | **fails**: ratio up to 1.044 (f2p.py) |

## 4. What is left: AMAH₂(1) at d = 3

The P1X d = 3 route needs two family statements, and the second is the real gap:

1. **Family single-plane P1× at (2,3) for an arbitrary B-plane.**
   - PROVED when the planes are the B-supports of the compressed anchors (support restriction plus Thm 3.1).
   - NUMERICAL in general.
   - P1X's two-point lemma does not extend as it stands (see the d = 3 table).
2. **A family Schmidt-adapted AB bound.**
   - For K = 1, the antisymmetric tensor Ξ ∈ Λ²A⊗Λ²B can be Schmidt-diagonalised. This kills the six off-diagonal plane blocks.
   - For K ≥ 2, Ξ acquires an extra Λ²(C^{1+K}) leg, and simultaneous diagonalisation is generically lost.
   - CONJECTURE: a different AB argument is needed, for example one that pairs the trace-norm corrections ¼‖σ_J‖₁ and ¼‖τ_J‖₁ over all nine plane blocks.

**Suggested next step.** Look for a d = 3 analogue of the pinching proof that works with all three A-planes and all three B-planes at once, instead of a two-point split.

## 5. Files

| File | Purpose |
|---|---|
| PROOF.md | Proofs (§§1–3) and the d = 3 status (§4) |
| fp1_nf.py, star_check.py, mx_equiv.py | Definitions, normal forms, reformulation (*) |
| mx_proof_check.py, fp1_proof_check.py, dc_sym2.py | (MX) and FP1 proof checks; D-cost identity (symbolic) |
| fam2.py, fax_proof_check.py, amah1_d2_check.py | Family P1× and AMAH₂(1) at d = 2 |
| fax_adv.py, fax_var.py, fax_star.py, fax_adv.out | Adversarial family P1× and split |
| fp1p_adv.py, insp.py, fp1p_best_*.npy | Adversarial general-anchor FP1 |
| c1_split.py, c2_single.py, p_sdp.py, gp_split.py, q_adv.py, q_opt.py, qx.py, candA.py, dc_slemma.py, dc_sym.py | Exploration that led to the proofs (sufficient conditions, S-lemma multiplier) |
| split3.py, fp84.py, f2p.py, ab3.py, d3_numerics.out | d = 3 numerics |
