# Agent AMAH3d: results

**Target met.** AMAH₂(1) at d_A = d_B = 3 is PROVED for all K, so in particular for K = 2 and 3. With AMAH₂(0) and affinity in t, this gives AMAH₂(t) at d = 3 for all t ∈ [0,1]. The same proof works for every d_A, d_B. Full proofs are in PROOF.md; every step was checked numerically.

## Status table

| Statement | Status |
|---|---|
| **Theorem 1 (FS)**: family full-trace-norm P1× at (2, d_B), all d_B ≥ 2, all K: ‖Z_A‖₁ + ¼‖𝕄̂‖₁ ≤ D^A_UD^A_V + √(E^A_0E^A_1). Here 𝕄̂[(k,β),(l,β′)] = ⟨S_β(u0,u^k), S_β′(v0,v^l)⟩_det runs over all B-planes of an orthonormal basis | **PROVED** (PROOF §1) |
| Corollary: family single-plane P1× at (2,3) for **arbitrary** B-planes (agentMX §4, item 2) | **PROVED** (Remark 2) |
| Corollary: P1X's "full trace-norm P1× at (2,3)" (K = 1) | **PROVED** (Remark 2) |
| **Theorem 2**: AMAH₂(1), strong split form Σ_S‖Z_S‖₁ ≤ D^AD^A + D^BD^B + Σ_S√(E^S_0E^S_1), for all d_A, d_B and all K | **PROVED** (PROOF §2) |
| AMAH₂(t), t ∈ [0,1], d = 3 (and all d), all K, trace-norm form | **PROVED** (Cor. 3) |
| AH₂(t) for all d (the K = 1 case; previously open for d ≥ 4) | **PROVED** (Cor. 3) |
| The constant ¼ in FS is sharp, in the sense that 0.3 fails | **NUMERICAL** (slack −0.2) |

## How the proof works

### 1. Avoid the Schmidt step

P1X's d = 3 AB bound needed a Schmidt basis of Ξ ∈ Λ²A⊗Λ²B. That basis is what fails for families. Instead, bound Z_AB over **all** plane pairs J in arbitrary product bases, using the trivial per-block d = 2 argument:

  ‖Z_AB‖₁ ≤ √(E^{AB}_0E^{AB}_1) + Σ_J‖μ_J‖_F, with μ_J = (τ_J + σ_J)/4.

This needs a correction for every block J, not just three of them.

### 2. Pay for every block with a P1× that sees every B-plane (FS)

Each A-plane slice is (2, d_B) data. FS gives the correction ¼‖𝕄̂‖₁. By pinching this is at least ¼Σ_β‖σ_{αβ}‖_F, which covers all β at once. The mirror bound does the same for τ. The corrections then cancel the AB excess, and Cauchy–Schwarz finishes.

### 3. Proof of FS

FS is a pinching proof in the style of agentMX Thm 3.1.

- **Normal form.** U0 = [I 0], V0 = [Λ 0]. The ⊥ columns become extra rows x of X̂ = [X; xᵀ] and extra columns y of Ŷ = [Y y]. Then E = ‖X̂ΛŶ‖² and D² = ‖X⁰‖² + ½‖x‖².
- **The correction.** ¼‖𝕄̂‖₁ is the trace norm of a pairing between "receivers" on the u-side and "items" on the v-side:
  - one item ΛY⁰εΛ per family member, and items Λ sym(εe_b y_rᵀ)Λ;
  - receiver X ↦ Tr(X·Q(·)), and receivers x_r ↦ x_rᵀ(·)e_b, where Q(𝒯) = −𝒯ε.
- **Unifying the receivers.** Choose the receiver basis g_c = εᵀf_c, with f the eigenbasis of ΛĈΛ. Then every receiver is "apply Q, then take a column". This is the key simplification.
- **The split.**
  - The f-diagonal parts go to the D-budget. Their cost is ½Σ|δ|² + ½Σ‖𝒥y‖² (𝒥 = Λ⁻¹JΛ), and a new (2, d_B) D-cost identity shows the budget is exactly D_V² = Σ‖O‖² + ½Σ|δ|² + ½Σ‖𝒥y‖².
  - The f-off-diagonal parts go to the energy budget. The y-items satisfy the exact identity Σ_c|Q(T_c)_{ij}|² = ‖Λf_i‖²|f_i†Λy|², so each ⊥ column of B fills one extra orthogonal slot (0, ‖Λf_i‖e_r) next to MX's two slots Λf_i and Λ⁻¹f_j.
  - Every receiver sees 𝒢 only as a contraction, so arbitrary mixing of items into receivers by the trace-norm unitary costs nothing.

## Numerics (all `python3 -I`, in this folder)

### Proof-chain checks

| Check | Script | Result |
|---|---|---|
| Normal form (2, d_B), m = 1, 2, 3 | nf23.py, fs_proof_check_gen.py | 8·10⁻¹⁶ |
| 𝕄̂ = D₁(4𝒩)D₂ entrywise; Lemma 1.2 (a)–(d); covariance | lemmas_check.py | ≤ 4·10⁻¹⁵ (covariance of ‖𝕄̂‖₁: 2·10⁻¹³) |
| Every link of the FS proof (realisation, receiver change, tracelessness, D-cost identity, D- and energy budgets, zero rows, chain) | fs_proof_check.py, fs_proof_check_gen.py | identities ≤ 3·10⁻¹⁵; D-budget gap ≥ −1·10⁻¹³ (tight for unitary 𝒢); energy gap ≥ +3·10⁻¹⁰; chain ≥ +2·10⁻⁴ |
| Every link of Theorem 2, brute force (swap operators) at d = 3 (150 + 120 families), d = 4 (40), d = 5 (8) | amah3_check.py, amah_d_check.py | all gaps ≥ 0; decompositions and μ_J identity ≤ 1.5·10⁻¹⁴ |

### Adversarial searches (L-BFGS, minimum relative slack)

| Statement | Settings | Min slack |
|---|---|---|
| FS at (2,3) | K = 1, 2, 3, 4 | ≥ −2·10⁻¹⁵ (fs_adv.out) |
| FS at (2,3) with ¼ → 0.3 | K = 2 | −0.2 (fails) |
| FS at (2,4) and (2,5) | K = 1, 2 | ≥ −4·10⁻¹⁶ (fs_gen.out) |
| FF, the fixed-basis three-plane form at (2,3) | K = 1, 2, 3 | ≥ −2·10⁻¹⁵ |
| Strong split AMAH₂(1) at d = 3, seeds Bell / product / overlap / spectator / near-u0 / free | K = 2, 3 | ≥ −3·10⁻¹³ (adv_split3_K2.out) |
| Same, at d = 4 | K = 1, 2 | ≥ −2·10⁻¹³ (adv_split_d4.out) |
| AMAH₂(t), original form, d = 3 | (K, t) = (3, 2/3), (3, 1), (2, 0.3) | ≥ 2·10⁻¹⁶ |

The −10⁻¹³ values are an artefact of the +10⁻¹³·I regulariser in the trace-norm code.

## What was tried and discarded

The brief's idea (ii), an SVD of a 3×3K flattening of Ξ, was not needed.

## Caveats

- The FS normal form assumes rank-2 anchors. The rank-deficient case follows by continuity, since all terms are continuous.
- FS uses the same plane basis for the trace norm on both sides. Different bases on the two sides are allowed by invariance (Remark 1).
- Theorem 2 depends on three earlier results, which I re-checked numerically in amah3_check.py and amah_d_check.py:
  - agentMX Lemma 2.3 (D-cost identity, d = 2);
  - agentMX Lemma 3.2 (μ = (τ+σ)/4);
  - the plane decompositions (agentMX R1 / agentP1X §8.1).

  Corollary 3 also uses agentAMAH2 Prop. 1 and agentMX Cor. 2.4, which I did not re-check.

## Files

| File | Contents |
|---|---|
| PROOF.md | Theorem 1 (FS), Theorem 2 (AMAH₂(1), all d), Corollary 3 |
| lib.py, nf23.py, split23.py | helpers, normal form, split exploration (cvxpy) |
| lemmas_check.py, fs_proof_check.py, fs_proof_check_gen.py | FS proof checks |
| amah3_check.py, amah_d_check.py | Theorem 2 proof checks (brute force) |
| fs.py, fs_gen.py, ff.py, adv_split3.py, adv_split_d.py, adv_amah_t.py | adversarial searches |
| *.out | outputs |
