# Agent POL: results

Labels:
- **PROVED**: in PROOF.md, with every step checked numerically or symbolically.
- **NUMERICAL**: adversarial search plus families.
- **CONJECTURE**.
- **REFUTED**.

## Verdict

- **Target 1 is PROVED, and FO♯(U,U) is now unconditional.**
  - (D1) holds for every frame.
  - The closed form g_j(U,U) = 2F(ρ_jL, ρ̃_jL) − 4Tr(ρ_jLρ̃_jL) holds for every frame, not only full rank.
  - With agentRS's QI this proves FO♯ at u = v, with independent SL(2) in every sector.
  - agentRS's numerical "attainment" remark, min_qF(θρ₊, ρ₋) = F(ρ, ρ̃), is also proved.
- **Target 2 (general u ≠ v) is NOT proved.** But it is now reduced exactly, and proved on a new class.
  - **New PROVED inequality (MID):** g_j(U,V) ≥ ½[g_j(U,U) + g_j(V,V)] at every site. It comes from an exact split identity.
  - **Consequence:** exc(U,V) = Σ_jβ_j + ½[exc(U,U) + exc(V,V)] − R(U,V), with β_j ≥ 0. Here R depends only on the two Wootters-norm profiles t_j = Tr ρ_jρ̃_j.
  - **Hence FO♯(U,V) is PROVED whenever the t-profiles coincide.** This includes all locally-unitarily related pairs, F4, F4ψ and Bell.
  - More generally it holds whenever R ≤ the sum of the two QI slacks.
- **The brief's polarisation programme** produced exact identities, but no proof. The polarised identity is exact; the bilinear e₂-chain built on it is refuted; GEOM survives every test but cannot be summed.

## 1. PROVED (PROOF.md)

| result | statement | key idea |
|---|---|---|
| Lemma 0 | g_j(U,V) = inf_{A∈SL(2)} 4Tr[(I⊗A)ρ_jL(I⊗A)†(½I − σ_jL)]. So every sector value is a two-qubit quantity, with R_j(σ) = ½I − σ (reduction map). | FOS Lemma 1 + Bloch algebra |
| Theorem 1 | inf_A Tr[ρ^AR_j(ρ)] = ½(Σλ)² − Σλ² for full-rank ρ, with the optimum at a positive A (pure boost), and ≥ for all ρ. For frames: g_j(U,U) = 2F − 4t exactly, (D1), and min_qF(θρ₊, ρ₋) = F(ρ, ρ̃). | SL(2)×SL(2) invariance; Verstraete normal form (Bell-diagonal); a Klein-group computation reduces inf over SL(2) to a linear programme on a "polygon" polyhedron; u.s.c. + density |
| Corollary 1 | FO♯(U,U) for all frames. exc(U,U) = 2(ΣF_j − 1 − 2\|H\|²) = twice the QI slack. At u = v, FOS's Δ_j = 2(F_j − 1). | Theorem 1 + agentRS QI |
| Theorem 2 (MID) | g_j(U,V) ≥ ½(g_j(U,U) + g_j(V,V)). Exact split (S): val_{ρσ}(WQ) = ½val_{ρρ}(Q) + ½val_{σ′σ′}(Q) + 2‖(ρ − σ′)^{Q^{1/2}}‖², with σ′ = σ^{W†}. | Factor C = A₂†A₁ with equal moduli, then polarise Tr(XY) |
| Corollary 2a | exc(U,V) = Σβ_j + ½(exc_UU + exc_VV) − R. Here R = Σ_j(D^j_U − D^j_V)² − 3(X_U − X_V)², X² = (Σt − 1)/2 and (D^j)² = (1 + t_j − t_k − t_l)/2. | sum MID |
| Corollary 2b | FO♯(U,V) whenever t_j(U) = t_j(V) for all j, e.g. V = (W_A⊗W_B⊗W_C)U·M | R = 0 |
| Corollary 2c | FO♯(U,V) whenever R ≤ (ΣF − 1 − 2h_U²) + (ΣF′ − 1 − 2h_V²) | — |
| Prop. 3 | Polarised identities, exact in sympy (32 variables). (I1) Σ_jTr(Y_U^jY_V^j) = ½H_UH_V − 4det N, with N = Ψ_Uᵀσ_y^{⊗3}Ψ_V (2×2). (I2) POL-ID Σ_j[e₂(Y_UV + Y_VU) + 2e₂(Y_U,Y_V)] = 3H_UV² + (3/2)H_UH_V. (I3) Σ_je₂(Y_U, Y_UV + Y_VU) = (3/2)H_UH_UV. (I4) Σ_je₂(Y_U,Y_V) = (5/4)H_UH_V + 2det N. | polarisation of agentRS's identity, Schouten |
| Prop. 4 | For jointly Bell-diagonal pairs: g = 2√(FF′) − 4max_m λᵀP_mλ′. So GEOM holds for this class. | same LP as Theorem 1 |

**Structural remarks.**
- g_j(U,V) is invariant under SL(2) on j shared by both frames, and under *independent* SL(2) on L for U and for V. This is why the cross terms H_UV and Y_UV (not invariant) cannot enter a per-site bound directly, while det N and H_UH_V can.
- Lemma 0 shows that the per-site value is CG3's entanglement-swapping quantity, here in plain two-qubit form.

## 2. NUMERICAL

| statement | evidence | file |
|---|---|---|
| GEOM per site: g_j(U,V) ≥ 2√(F^UF^V) − 4√(t^Ut^V) | adversarial (torch L-BFGS, joint over frames and A) with **fixed principal angles** (θ₀, θ₁): 10 settings between (0,0) and (π/2,π/2), 6 starts each: min ≥ −1·10⁻¹² (tight); all 12 families both orders and 500 random pairs: min −2·10⁻⁸ | `adv_geom.py` → `adv_geom.out`, `geom_fam.py` → `geom_fam.out` |
| FO♯ at fixed angles | 5 settings, min ≥ 0 (tight at ~10⁻⁹) | `adv_geom.out` |
| u = v r-values | CG3's Wootters numbers of P_j(U,U) are {2Σλ², 4(λ₁λ₂+λ₃λ₄), 4(λ₁λ₃+λ₂λ₄), 4(λ₁λ₄+λ₂λ₃)}, matching the Bell-diagonal Q_m of Theorem 1 | `ex1.py` |
| (The FOS/CG3 r-formula = SL-infimum) | agrees with Lemma 0's infimum to 8 digits | `t0.out` |

## 3. REFUTED / dead ends for u ≠ v

| candidate | result |
|---|---|
| **MIDX:** exc(U,V) ≥ ½[exc(U,U) + exc(V,V)], both summed and per site (which would have given FO♯ at once) | **FALSE, exact:** U = (\|000⟩, \|011⟩), V = (\|000⟩, \|101⟩) (GHZ on BC vs on AC) gives exc_UV = 1, exc_UU = exc_VV = 2. All β_j = 0 here; the D-profile mismatch R = 1 is paid only by the QI slacks. (Two short adversarial runs had missed it: `adv_mid_*.out`; found via `adv_dist.py`.) |
| **DIST:** 2Σ_j inf_{W,A}‖(ρ_j − σ_j^W)^A‖² ≥ R, i.e. dropping the diagonal slacks in (S) | FALSE (−0.998, same mechanism, boosts → ∞) — `adv_dist_sum.out` |
| Local per-site lemmas β_j ≥ sup over admissible X of [(D − D′)² − (X − X′)²], with X ≤ √t or X ≤ ½√F | FALSE (−0.106 and −0.5; `ex4.py`, `ex7.py`). X = \|H\|/2 is global, so the cross-site coupling is essential, as FOS found. |
| D-form GEOM summed: Σ_j√(F_jF′_j) ≥ 3/2 + ΣDD′ − (3/2)cc′ + ¾hh′ | FALSE on F1 (−1.37) and onesite-GHZ (−1.0), although the per-site D-form bound holds; `ex2.py` |
| B1 (bilinear e₂ chain): g_j ≥ 4\|e₂(Y_U^j,Y_V^j)\| − 2√(t_jt′_j), and its sum with (I4) | FALSE (per site −2.0; summed chain −1.45); `ex13.py` |
| Weighted MID (ratios k ≠ 1) | impossible: the coefficient of TrQ² becomes 1 − (k + 1/k)/2 < 0 with Q unbounded. Only the balanced split works. |

## 4. What is left, and suggested next steps

- **Exact remaining statement (Corollary 2a):** Σ_jβ_j + ½(exc_UU + exc_VV) ≥ R(U,V).
  - R is an explicit function of the two t-profiles.
  - exc_XX = 2·(QI slack).
  - β_j = (split-identity slacks at the optimal Q) + 2‖(ρ_j − σ′_j)^{Q^{1/2}}‖².
  - The MIDX example shows that the QI slack is genuinely needed: β = 0 there, and R is paid by ½(exc_UU + exc_VV) = 2 ≥ 1.
- **Promising:** a QI *with profile term*, i.e. a lower bound for the QI slack ΣF_j − 1 − 2h² in terms of how far the profile (D_j)_j is from those of QI-tight frames, combined with a lower bound of β_j by an SL(2)-orbit distance between ρ_j and σ_j. Both pieces are two-qubit/profile statements.
- **Proposition 4 suggests a closed form of g(ρ, σ) in general.** It would be the "Klein-convolution" of Wootters data, giving GEOM exactly. A proof of GEOM in general likely needs CG3's signed-concurrence lemma (still only numerical); the LP method of Theorem 1 is a template for it.

## Files

Run with `python3 -I <script>` from `lemma/agentPOL/`.

- **Libraries.**
  - `pol.py`: numpy, Lemma 0 functional, `ginf`.
  - `tpol.py`: torch.
  - `feats.py`: all per-site quantities and the families.
  - `rslib.py`: copied from agentRS.
- **Proof checks.**
  - `chk_D1.py` → `chk_D1.out`: Theorem 1, steps S0–S6.
  - `chk_mid.py` → `chk_mid.out`: Theorem 2, (S), the closed form for all frames, attainment, Corollary 2b, the MIDX counterexample.
  - `chk_inv.py` → `chk_inv.out` and `sym_inv.py` → `sym_inv.out`: Proposition 3, exact.
  - `chk_bellpair.py` → `chk_bellpair.out`: Proposition 4.
  - `t0.py` → `t0.out`: Lemma 0 against the r-formula.
- **Searches.**
  - `adv_geom.py` (`run_geom.sh` → `adv_geom.out`).
  - `adv_mid.py` → `adv_mid_*.out`.
  - `adv_dist.py` → `adv_dist_*.out`, with `adv_dist_sum_1.npy` the MIDX/DIST counterexample.
  - `geom_fam.py`, `polid.py`.
  - `ex1.py`–`ex13.py`: explorations cited above.
