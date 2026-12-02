# Agent CASEE: case (E), entangled anchors with overlapping supports: results

## Status in one line

**The case-(E) inductive step is NOT proved.**

What this agent did establish:

- **Exact structure of case (E).** Exact identities show what case (E) looks like after peeling a site.
- **Why the existing machinery cannot reach it.** A Schmidt-rank criterion (PROVED) and an exact counterexample family (PROVED) show this. The counterexample reaches arbitrarily close to Theorem B.
- **Route 1 as literally stated is no stronger than AMAH.** The inert-ancilla matrix-anchor AMAH is PROVED equivalent to AMAH.
- **Natural chains are refuted.** Nine of them fail numerically, with explicit numbers.
- **AH and AMAH hold numerically in case (E).** They have ≥ 5.8% relative slack at fixed angle (n = 2, 3). The tightness found is only at the u1 → u0 face.
- **An adaptive-decomposition chain was also tried** (§5). Its triangle step can be made exact at the corner, but the full chain still fails there by 1/8, because the AAMAH right-hand side is too large.

Labels: **PROVED** / **NUMERICAL** / **CONJECTURE** / **REFUTED**. Proofs are in PROOF.md.

---

## 1. Exact structure of a general site (PROVED; PROOF.md Lemma 1)

Use slices at the peeled site c:
- u0 = Σ|f⟩α_f and v0 = Σ|g⟩β_g;
- u1 = Σ|f⟩u_f and v1 = Σ|g⟩v_g.

For S' ⊆ A:

- **Non-c sectors.** z_{S'} = X_{S'} = Σ_{f,g} z^A(α_f, u_f, β_g, v_g). This is the inert-ancilla term.
- **c-sectors.** z_{S'∪c} = t(X − Y), where Y = Σ_{f,g} z^A(α_f, u_g, β_f, v_g). Y is a mixed-anchor term with anchor operator Tr_c|v0⟩⟨u0|.
- **Equivalent forms of the c-sectors.**
  - z_{S'∪c} = t Σ_{f<g} ⟨Φ_{fg}|L'|Ψ_{fg}⟩, with Φ_{fg} = α_f⊗v_g − α_g⊗v_f and Ψ_{fg} = u_f⊗β_g − u_g⊗β_f.
  - z_{S'} = N^s + N^a and z_{S'∪c} = 2tN^a. This is the split into the symmetric and antisymmetric parts at c.

The one-sided formula of agentOVL §4.2 is the special case β_g = δ_{g0}β.

## 2. What exactly blocks case (E)

### 2.1 Schmidt-rank criterion (PROVED; Lemma 3)

Take the one-sided normal form v0 = |0⟩β. The c-sectors are t Σ_k ⟨Φ_k|L'|u_k⊗β⟩, where

  Φ_k = α_k⊗v_0 − α_0⊗v_k ∈ A⊗A.

**Statement.** Φ_k is a product tensor for every v1 iff α_k ∥ α_0 or α_0 = 0. So "every c-plane tensor is a product" is equivalent to "u0 is a product at c, or the supports are orthogonal". Those are exactly the proved cases (V)/(L) and (O).

**Consequence for case (E).** In case (E), the c-sector necessarily contains Schmidt-rank-2 two-copy bras. These pair a u0-slice with a v1-slice, which we call **X-pairing**.

- No AH/AMAH/DMAH/FD instance on n − 1 sites has this form. Those statements pair (u0 with v0) and (u1 with v1).
- So a chain through any of them must first split Φ_k into products.
- The OVL "c-member" (α, u_q, β, v_e) exists only because Φ_k is a product in the overlap case.

### 2.2 Route 1 as literally stated adds nothing (PROVED; Lemma 2, Proposition 2′)

Route 1 proposes "AMAH whose anchor is a matrix carrying the Schmidt index as an inert ancilla" (AAMAH). AAMAH for all anchors is **equivalent** to AMAH.

- The proof is a general-K Minkowski inequality. It extends LIFT's two-slice inequality to K slices.
- AAMAH was also checked adversarially: minimum relative slack 2.5·10⁻¹¹ at |A| = 1 and 10⁻¹⁵ at |A| = 2 (t_aamah.py).
- Therefore the "matrix-anchor" hypothesis can only be used after Φ_k has been split. By §3, splitting fails.

The needed induction hypothesis must handle X-paired (rank-2) bras natively. The irreducible instance is the c-sector of a qubit-plane, crossed-product configuration: u1 = |1⟩x and v0 = |0⟩β both product at c, with u0 and v1 arbitrary. So it is an n-site object, not an (n−1)-site one (CONJECTURE: no single-site-peeling reduction of case (E) to product-type (n−1)-statements exists. This is supported by §3, not proved).

### 2.3 The u1 = u0 face (PROVED; Lemma 4)

On the face u1 = u0, AH reduces to per-sector Cauchy–Schwarz. There the c-sector bra is the c-swap tensor of e(u0, v1). Any valid chain must therefore be compatible with Cauchy–Schwarz on that face.

## 3. Refuted chains (REFUTED; explicit numbers)

"Rel." is the minimum over adversarial runs of (RHS_n − bound)/RHS_n. A negative value is a refutation.

| # | Chain or candidate | Worst case found | Script |
|---|---|---|---|
| R1 | **Orthogonal/spectator split** of each Φ_k, the natural "Theorem B + Theorem A" chain | **Exact family** (PROOF Prop. 5): u0 = γ\|00⟩ + s\|11⟩, v0 = \|00⟩, u1 = u0, v1 = −2γ\|00⟩ + √(1−4γ²)\|11⟩. The split bound/RHS → **9/8** as γ → 0, while the true LHS/RHS → 7/8. So it fails for every γ > 0, arbitrarily close to Theorem B (γ = 0, where the split is exact). Adversarial: −12.5% (free angle); −3.2% (φ⁺ vs \|00⟩, θ = 0.6); −17.7% (random one-sided, θ = 0.6); −1.4% (φ⁺⊗\|0⟩ vs \|000⟩, n = 3, θ = 0.6) | t_splitcx.py, t_T3E.py |
| R2 | **SVD of M = Ω0 − I_c⊗Tr_cΩ0** on c⊗A, then the triangle inequality (generalisation of OVL step T1) | φ⁺ vs \|00⟩: −12.5% (free), −3.2% (θ = 0.6). φ⁺ vs φ⁺: −66.5% (free), −23.0% (θ = 0.6). φ⁺ vs ψ⁺: −66%, −31%. Tilted: −8.7% | t_T1gen.py |
| R3 | **Non-c sectors bounded alone** by inert-ancilla AH_{n−1} with sliced D (Schmidt bases). The true c-part is compared with the leftover budget | −15.5% / −6.1% (φ⁺ vs \|00⟩); −66% / −23% (φ⁺ vs φ⁺); −37% / −6.8% (random); −4.0% (L+O, γ = 0.2); −3.8% (GHZ vs \|000⟩, n = 3, θ = 0.6). So the non-c and c parts must share one budget | t_budget.py |
| R4 | **Sym/antisym split at c**: \|N^s + N^a\| ≤ \|N^s\| + \|N^a\| | −66% for generic anchors. It passes for φ⁺ vs \|00⟩ (+2.9%) but fails on spectator pieces | t_sa.py |
| R5 | **Pattern (PA) form**: Σ_T((1+2t)^{\|T\|} − 1)\|⟨Π_T u0v1, Π_T u1v0⟩\| ≤ RHS | −167% at n = 2 | t_pa.py |
| R6 | **XB**, a bound for an X-paired member: ‖x‖‖b‖‖Φ‖ + √(E_aE_y)/‖Φ‖ | −24% at \|A\| = 1 | t_xb.py |
| R7 | **A-valued Ptolemy at c**: c-sectors ≤ √(W(u0,u1)W(v0,v1)) + √(W(u0,v0)W(u1,v1)), with W the c-swap energies (H_A-weighted or plain D) | −67% at n = 2 | t_avp.py |
| R8 | **Identity/traceless split at c** (R_c has eigenvalue 2 on the identity component and −1 on traceless ones) | Analytic: on spectator anchors it over-counts by a factor 1 + 4t/3 | — |
| R9 | **Adaptive GL(2) decomposition of Φ_k fed into one AAMAH family** (§5) | chain/RHS = 1.125 at the R1 corner (γ = 0.1 and 0.01); the triangle step itself is exact | t_adapt_corner.py |

**What these failures have in common.** Every failure comes from cancellation inside one c-sector, between pieces that a product-type hypothesis must treat separately. R1 shows this happens on the scale-invariant corner u1 = u0, v1 ≈ u0, at any distance from Theorem B.

## 4. Positive numerics (NUMERICAL)

### 4.1 AH and AMAH for case-(E) anchors

Adversarial runs with a fixed overlap angle θ (|⟨u0,u1⟩| = |⟨v0,v1⟩| = cos θ). For AMAH (K = 2) the two members have unequal fixed weights. Script: t_ahE.py.

| Anchors | n | K | θ | Minimum relative slack |
|---|---|---|---|---|
| φ⁺ vs \|00⟩ | 2 | 1 | 0.6 / 1.2 | 6.16% / 15.1% |
| φ⁺ vs φ⁺ | 2 | 1 | 0.6 / 1.2 | 10.7% / 5.0% |
| φ⁺ vs ψ⁺ (Bell) | 2 | 1 | 0.6 / 1.2 | 15.6% / 5.0% |
| tilted, cos·\|00⟩ + sin·\|11⟩ vs \|0⟩(\|0⟩+\|1⟩) | 2 | 1 | 0.6 / 1.2 | 8.4% / 9.4% |
| φ⁺ vs \|00⟩ / φ⁺ vs φ⁺ / φ⁺ vs ψ⁺ / GHZ vs \|00⟩ | 2 | 2 | 0.6 | 6.16% / 10.7% / 17.1% / 6.16% |
| φ⁺⊗\|0⟩ vs \|000⟩ / GHZ vs \|000⟩ | 3 | 1 | 0.6 | 6.16% / 5.78% |
| φ⁺⊗\|0⟩ vs \|000⟩ / GHZ vs \|000⟩ / GHZ⁺ vs GHZ⁻ | 3 | 2 | 0.6 | 6.16% / 5.78% / 8.51% |

- **Free angle.** The slack goes to 0, at the degenerate face u1 → u0 (Cauchy–Schwarz equality).
- **Small θ.** The slack shrinks smoothly: for φ⁺ vs \|00⟩ it is 1.3·10⁻³ at θ = 0.05 and 1.5·10⁻² at θ = 0.2.
- **Tight points.** None was found away from this face.

### 4.2 Other checks

AAMAH (Proposition 2′) is tight but never violated, at |A| = 1 and 2.

## 5. A new direction: adaptive decomposition (NUMERICAL, partial)

**The triangle step can be made exact.** Φ_k has rank 2, but its product decomposition is not unique: Φ_k = Σ_r a_r⊗y_r with (a_r) = (α_k, −α_0)G and (y_r) = (v_0, v_k)G^{−T}, for any G ∈ GL(2). The decomposition may depend on the whole configuration.

- At the R1 corner, minimising over G makes the triangle step **exact**: bound = true LHS, ratio 0.875–0.879 of RHS (t_bestdec.py).
- So the cancellation in R1 is not intrinsic to splitting. It is intrinsic to the *fixed* orthogonal/spectator split.

**The adaptive pieces fit into one family.** Every adaptive piece a_r is a combination of anchor slices. So all members — the non-c member, and the c-pieces scaled by √t — form **one** AAMAH family with the single anchor (u0 with inert c, β). Such a chain needs only AMAH_{n−1} (via Proposition 2′) plus an energy comparison.

**R9 (REFUTED): the adaptive joint chain fails at the same corner.** The chain is:
1. take, per configuration, the best G_1, G_2;
2. put the non-c member and the four c-pieces into one sliced AAMAH bound;
3. add the empty sectors by the triangle inequality.

At the R1 corner the chain/RHS ratio is 1.1252 at (γ = 0.1, c = −2), 1.1250 at (γ = 0.01, c = −2) and 1.0206 at (γ = 0.1, c = −1). It is 0.79 (exact) at c = +1. (t_adapt_corner.py; log out_adapt_corner.txt.)

Here the triangle step is exact, so the whole 1/8 is lost in the **AAMAH right-hand side**. On this face D_U = 0, but the AAMAH D-part Σ_m‖α_f∧X_{m,f}‖² of the pieces does not vanish. The AAMAH energy also cannot see the c-swap part of e1.

**Conclusion.** On the face u1 = u0, any proof must:
- produce a D-part that vanishes, and
- pay for the c-sector with the energy of e(u0, v1).

No product-type family bound does this: their D-parts are evaluated on pieces, not on u1. A full adversarial outer optimisation of the adaptive chain (t_adapt.py) was started and then stopped as unnecessary once the corner failed.

## 6. Small unconditional consequence (PROVED; PROOF Corollary 6)

Since AH₂ (d = 3) and H₂ are proved, Theorem B at n = 3 is unconditional. AH₃ therefore holds for every frame whose anchors have orthogonal c-supports at some site, with arbitrary slices and arbitrary pair 1. The family version (AMAH₃) still needs AMAH₂, which is open for general anchors.

## 7. Assessment and recommendations

1. **The obstruction is exactly X-pairing** (Lemma 3). The c-sector of a case-(E) site pairs u0-slices with v1-slices in Schmidt-rank-2 tensors. Product-type hypotheses on n − 1 sites can only see it after a split, and fixed splits fail at the scale-invariant corner (R1, exact 9/8).
2. **What remains viable.** Neither a fixed split (R1) nor an adaptive split fed into AAMAH (R9) survives the corner. Any successful argument must do both of the following on the face u1 = u0:
   - keep a D-part that vanishes there;
   - pay for the c-sector with the c-swap energy of e(u0, v1).

   The candidates are:
   - (a) An induction hypothesis on n − 1 sites that **natively contains X-paired bras**. This amounts to carrying one marked qubit-plane through the induction. Its RHS must use crossed c-swap energies together with an OVL-style energy lemma.
   - (b) A non-inductive, global argument. Examples are extending the affine-in-t / GSL′ method of AH₂, or a dual-certificate formulation. For fixed (u1, v0, v1), both sides of AH are seminorms in u0, so AH for all anchors is a statement about dual-ball containment.
3. **The base case is also open.** AMAH₂ for general anchors is not proved; only AH₂ is. Every family-version step (Theorems A, OVL, and B-family) at n = 3 needs it. Proving AMAH₂ by extending the P1X/GSL′ argument to families is a concrete and probably easier target than the general step.
4. **Do not pursue:** orthogonal/spectator splits (R1), SVD on c⊗A (R2), bounding the non-c sectors separately (R3), sym/antisym or identity/traceless splits (R4, R8), pattern forms (R5), Ptolemy-type bounds using only c-swap energies (R7).

## 8. Files (lemma/agentCASEE/; run `python3 -I <script>` from this folder)

- **Evaluators.** core.py (evaluator, inert-ancilla sectors), aht.py and killers.py (copied from agentOVL), anchors.py (case-(E) anchors).
- **Identities and lemmas.** t_secform.py, t_lemmas.py, t_aamah.py.
- **Refutations.** t_splitcx.py (exact corner family), t_splitcx3.py (n = 3, 4 version), t_T3E.py, t_T1gen.py, t_budget.py, t_sa.py, t_pa.py, t_xb.py, t_avp.py, t_eprod.py. Inspection: t_insp1.py, t_insp2.py.
- **Positive numerics.** t_ahE.py; logs in out_amahE.txt and out_n3_refute.txt.
- **Adaptive chain.** t_bestdec.py, t_adapt.py, t_adapt_corner.py.
