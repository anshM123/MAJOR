# Agent AMAH2: results

## Summary

**AMAH₂ at d = 3 is still a CONJECTURE.** It is NUMERICAL: no violation was found, and the bound is tight only at degenerate points. This run did not prove it.

**The key question has a negative answer, and this is PROVED.** AMAH₂ is not AH₂ applied to a dilated frame with an inert ancilla. Moreover, no average of AH₂ over superposition frames gives a constant better than √K.

**Proved structure (PROOF.md):**
- AMAH₂ for all t ∈ [0,1] is equivalent to the two endpoints AMAH₂(0) and AMAH₂(1).
- AMAH₂(0) follows from one explicit lemma, family-P1 (FP1).
- FP1 reduces to a one-parameter statement about families of 2×2 matrices. At the maximally entangled anchor it is a fidelity inequality.

**Proved weak form:** AMAH₂ holds with the constant K/m_K in place of 1, for example π/2 at K = 2.

**Obstruction (PROVED):** the Wootters/convex-roof step of the P1 proof fails for families with K ≥ 3. The P1 proof therefore does not lift as it stands.

Labels used below: **PROVED**, **NUMERICAL**, **CONJECTURE**, **REFUTED**.

---

## 1. Definition check

**Status: PROVED (consistency check).**

The definition is taken verbatim from agentLIFT PROOF.md §1:

Σ_k Σ_{S≠∅}|z_S(u0,u^k,v0,v^k)| ≤ t√(Σ_k‖u0∧u^k‖²)·√(Σ_k‖v0∧v^k‖²) + √(e0·Σ_{k,l} e(u^k,v^l)).

**Fit with Theorem A.** This is exactly what Theorem A consumes:
- the families are the spectator slices (√ω_x u_x, √ω_x v_x);
- the energy has all cross pairs, because e1 ≥ Σ_{x,y} e_A(u_x,v_y);
- the S_A = ∅ terms are handled separately in the D-part.

**What the n = 3 step needs.** The n = 3 step through a common-line site needs AMAH₂ only for **K = 3**, one member per spectator letter.

**Evaluator check.** The torch evaluator core.py matches a brute-force implementation with explicit swap matrices to 4·10⁻¹⁶ (t0_check.py).

## 2. Numerics

**Status: NUMERICAL.** Method: torch L-BFGS minimisation of the relative slack (RHS − LHS)/RHS. Most runs fix the overlap angles Σ‖u0∧u^k‖², so that the search cannot collapse to u^k ∥ u0.

| Statement | Settings | Minimum relative slack |
|---|---|---|
| AMAH₂, free anchors | t = 0.3, 2/3, 1; K = 2, 3, 6, 9 | −5·10⁻¹⁵ to 6·10⁻⁵. Tight only at degenerate points (D = 0, u^k ∥ u0, or K = 1-like) |
| AMAH₂, fixed anchors, t = 2/3 | Bell (φ⁺, ψ⁺), φ⁺ = φ⁺, qutrit Bell (Φ₃, shift), product with overlaps 0.5/0.5, entangled with Schmidt spectrum (0.8, 0.5, 0.2) | 0.138, 0.249, 0.237, 0.067, 0.262 |
| AMAH₂(1) (t = 1 endpoint), same anchors | as above | 3·10⁻¹⁵ (Bell, tight), 0.214, 0.086, 0.021, 0.016 |
| AMAH₂(0) (t → 0 endpoint) | K = 2, 3, free and fixed anchors | free ≈ 0; fixed anchors ≥ 0.156 |
| FD₂, the strongest mixed form Σ_S‖S^{1/2}Z_SR^{1/2}‖₁ ≤ RHS | rank 2, t = 2/3 | 8·10⁻¹² (tight, no violation) |
| FP1 (family-P1) | d_A = 2 with d_B = 2, 3, 4, 6 and K = 3, 4; d_A = d_B = 3 with K = 2, 3, including the "swapped" structure | ≥ −1.3·10⁻¹⁶ (tight) |
| (MX), the maximally entangled normal form of FP1 | K = 1, 2, 3, 5 | ≥ −3·10⁻¹⁶ (tight) |
| Split t = 1 endpoint: Σ_kΣ_S\|ζ_S(k)\| ≤ D^A_UD^A_V + D^B_UD^B_V + √(e0(1)E1(1)) | K = 1, 2, 3 | ≥ 5·10⁻¹⁶ (tight) |

**Scripts and logs:** t1_adv.py, run1.out, run2.out, t7_fd.py, t2_fp1.py, t4_fp1q.py, t5_mx.py, t6_split1.py.

**No counterexample was found** to AMAH₂, FD₂, FP1, (MX), or the split endpoint.

## 3. Proved statements (details and checks in PROOF.md)

### Proposition 1 (PROVED): affinity reduction

For any local dimension, AMAH₂(t) holds for all t ∈ [0,1] if and only if AMAH₂(0) and AMAH₂(1) both hold.

- The proof is the family version of agentAH2 Corollary 1.2: after dividing by t, the quadratic form is affine in t.
- t = 1 is sharp, since AH₂ already fails for t > 1.

### Lemma 2.1 (PROVED): the dilation question

Take any inert-ancilla dilation (anchors u0⊗α and v0⊗β; pair-1 vectors Σu^k⊗a_k and Σv^l⊗b_l), or any frame built linearly from the family. Its cross terms are

ẑ_S = Σ_{kl} C_{kl} z_S(k,l), with C of rank one and independent of S.

AMAH's left side needs S-dependent diagonal phases. So **AMAH₂ is not AH₂ on a dilated frame.**

Even the coherent maximum, with diagonal C that is the same for every S, is strictly smaller. On random K = 3 families the AMAH left side against the best coherent one is 12.35 vs 9.95 and 9.15 vs 7.83 (t12_dilation.py).

### Lemma 2.2 (PROVED): averaging no-go

Average AH₂ over superpositions u(a) = Σa_k u^k and v(b) = Σb_l v^l, with energy-preserving moments E[ā_k a_{k′} b̄_l b_{l′}] = δδ. This recovers at most a fraction 1/√K of the AMAH left side. The proof is a Parseval/Cauchy–Schwarz argument.

### Proposition 2.3 (PROVED): weak AMAH

Σ_kΣ_S|z_S(k)| ≤ (K/m_K)·RHS_AMAH, where m_K = E|Σ_{j≤K} e^{iφ_j}|.

| K | 2 | 3 | 4 | 9 |
|---|---|---|---|---|
| K/m_K | π/2 = 1.571 | 1.904 | 2.222 | 3.357 |

- The proof averages AH₂ over independent random phases on the u-side and the v-side, with test phases c_S = Y_S/|Y_S|.
- It holds wherever AH_n holds for all frames.
- By Lemma 2.2 the constant cannot be pushed below √K by this method.
- Check: t13_avg.py.

### Proposition 3.1 (PROVED): t = 0 endpoint from FP1

FP1_A and FP1_B together imply AMAH₂(0). FP1 is the family version of P1:

Σ_k|ζ_A(k)| ≤ √(Σ_k D^A(u0,u^k)²)·√(Σ_k D^A(v0,v^k)²) + √(E^A_0·Σ_{kl}E^A_{kl}).

### Proposition 3.2 (PROVED): reductions of FP1

- **(a) Pair compression** reduces FP1 to d_A = 2.
- **(b) Support restriction:** components of the family outside the anchors' B-supports do not enter ζ_A and only increase the RHS. This reduces FP1 to d_B = 2.
- **(c) Normal form:** GL(2)_A × U(B) × U(B′) covariance gives u0 = v0 = √p0|00⟩ + √p1|11⟩.
- **(d) Maximally entangled case** (p0 = p1): with W = adj V, FP1 is equivalent to

  **(MX)** Σ_k|⟨W_k,U_k⟩| ≤ √(Σ‖U_k⁰‖²)·√(Σ‖W_k⁰‖²) + √(2Σ_{kl}‖W_lU_k‖²), for 2×2 matrices.

  Equivalently, it is a fidelity inequality: ‖√S√R‖₁ ≤ √(⟨P_Φ^⊥,R⟩⟨P_Φ^⊥,S⟩) + √(2Tr[(Tr_AS)ᵀTr_BR]).

- Checks: t11_checks.py (3, 4), t4_fp1q.py `check`, t5_mx.py.

### Proposition 3.2′ (PROVED): weak FP1

FP1 holds with the full family wedges D_U·D_V in place of D^A_U·D^A_V.

- Proof: slice over B, apply AMAH₁ (Theorem 1) to each slice pair, then use the family Minkowski inequality Σ_i√(Σ_k‖u0_i∧u^k_i‖²) ≤ D_U.
- Hence AMAH₂(0) holds with D-coefficient 2.
- Check: t15_weakfp1.py.

### Proposition 3.3 (PROVED): obstruction for the P1 proof

Lift the P1 proof to families: logical register L = C^{1+K}, a copy permutation G, and the projector Π_L = Σ|χ_k⟩⟨χ_k|. The pure case is Theorem 1, so the lifted proof would need a multi-form convex-roof inequality. That inequality is **false at K = 3**.

- **Example:** u0 = |00⟩ + |11⟩, u¹ = |10⟩ − |01⟩, u² = −2|00⟩, u³ = |10⟩ + |01⟩. The forms are (I, σ_x, σ_z).
- **Effect:** every decomposition has Σ√Q = 2√2, while √Q(ρ) = √6. The ratio is 2/√3.
- **FP1 itself** still holds for this family, with slack ≥ 0.18.
- Checks: t3b_roofcex.py, t14_roofcase.py.

### Known proved classes (restated from agentLIFT)

AMAH₂ holds at t = 2/3 in two cases:
- anchors orthogonally supported at a site (Theorem B, family version, with AMAH₁);
- a common line at a site, u0 = a⊗w and v0 = b⊗w (Theorem A with m = 1).

## 4. Other findings

- **Per-member AH₂ is insufficient (NUMERICAL, exact example).** Take the swapped family u¹ = v² = p and u² = v¹ = q, with p and q products. Then e₁₂ = e₂₁ = 0, so (Σ_k√e_kk)² = 2Σ_{kl}e_kl. Per-member AH₂ followed by Cauchy–Schwarz cannot close the energy, yet AMAH holds with large slack (t12_dilation.py (b)).

- **Product anchors (NUMERICAL, a new candidate route).** Take u0 = a⊗a′, v0 = b⊗b′ with overlaps c, c′. The sectors factorise: Z_A = t·g⊗ω′, Z_B = t·ω⊗g′, Z_AB = t²·g⊗g′, where ω = |b⟩⟨a| and g = |e⟩⟨β| − cP₃ (Theorem 1). Two findings:
  - **Works numerically.** Bound each trace norm by Hölder, as in Theorem 1, giving T1 = Σ (8 terms) |coef|·√(⟨h|S|h⟩⟨g|R|g⟩). Then T1 ≤ RHS holds for all R, S of rank 1, 3 and 9, overlaps (0.5,0.5), (0.9,0.3), (0.2,0.95), (0.7,0.7), and t = 0.3, 2/3, 1. The minimum slack is 0, attained only at u ≈ u0 or v ≈ v0 (t8_prodsplit.py). **CONJECTURE: T1 ≤ RHS. It would prove AMAH₂ (indeed FD₂) for product anchors**, and through Theorem A it would give AH_n for anchors (a⊗a′⊗w, b⊗b′⊗w).
  - **REFUTED as a proof.** Closing T1 ≤ RHS by sitewise mixed-Plücker steps plus Cauchy–Schwarz loses too much:
    - sequential Plücker: −7%;
    - inclusion–exclusion through L₁, L₂ and L₁L₂: −9%;
    - a single two-site Plücker: −21% (t9_energy.py).
    - Dropping the cross term to obtain a block-positivity certificate fails by −0.46 (t10_bp.py).
    - The D-part closes exactly by Cauchy–Schwarz. The loss is entirely in the energy bookkeeping.

## 5. What is left (sharpest form of the gap)

AMAH₂ (all t ∈ [0,1]) follows from two statements, both NUMERICAL and tight:

1. **FP1.** At the maximally entangled normal form this is (MX), equivalently the fidelity inequality above. It is a clean statement about families of 2×2 matrices.
   - P1's product-decomposition (Wootters) proof provably fails for K ≥ 3.
   - A proof must treat (R, S) jointly.
   - The weak FP1, with the full wedge D in place of D^A, is PROVED (Proposition 3.2′, from Theorem 1 by slicing over B and a family Minkowski inequality). It gives AMAH₂(0) with D-coefficient 2.
   - So the whole difficulty of FP1 is the refinement from D to D^A, which is exactly what P1 achieved for K = 1 through Wootters.
2. **AMAH₂(1),** the family "phased L1". Its split form, the family analogue of GSL′, also holds numerically.
   - The P1×/W2 normal-form method uses the GL(2) action on the logical register.
   - A family destroys that symmetry, because the anchor slot is distinguished. Some new idea is needed.

**Practical note.** The n = 3 common-line step needs only K = 3. Families of size 3 are therefore the first target.

## 6. Files (lemma/agentAMAH2/, run with `python3 -I` from this folder)

| File | Purpose |
|---|---|
| core.py | Evaluator: torch, plus a brute-force numpy check |
| t0_check.py | Evaluator check |
| t1_adv.py, run1.sh, run2.sh, run1.out, run2.out | Adversarial AMAH₂ (modes free, bell, bell2, bell3, prodov, ent; fixed overlap angles) |
| t2_fp1.py, t4_fp1q.py | FP1 at d = 3 and at d_A = 2 with general d_B; formula check |
| t3_roof.py, t3b_roofcex.py, t14_roofcase.py | Convex-roof obstruction |
| t5_mx.py | (MX) and its equivalence to FP1 |
| t6_split1.py | Split t = 1 endpoint |
| t7_fd.py | FD₂ |
| t8_prodsplit.py, t9_energy.py, t10_bp.py | Product-anchor Hölder split and the failed closures |
| t11_checks.py | Affinity, D-split, pair compression, support restriction |
| t12_dilation.py | Dilation and coherent gap; swapped family |
| t13_avg.py | Weak AMAH via random-phase averaging |
| t15_weakfp1.py | Weak FP1 chain |
