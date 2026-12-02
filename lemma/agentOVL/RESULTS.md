# Agent OVL: the overlap-site case

## Status

The overlap-site step is **PROVED for γ ≤ 1/√3** (precisely γ² ≤ 1 − t), from AMAH_{n−1} + H_{n−1}, by a new hybrid energy lemma (HEL) that reduces to (E*) at γ = 0. Theorem OVL is stated and proved in PROOF.md.

For 1/√3 < γ < 1 the step is **NUMERICAL**:
- the same proof chain closes numerically up to γ ≈ 0.9;
- for γ ≳ 0.95, no single "AMAH-per-group" chain closes;
- choosing, per configuration, between two explicit chains closes every case tested.

The three site cases (orthogonal, overlap, common line) do **not** cover a general site. The uncovered case is pinned down exactly in §4.

Labels: PROVED / NUMERICAL / CONJECTURE / REFUTED.

## 1. Main results

### 1.1 Exact reduction of the overlap site (PROVED; checked to 10⁻¹⁵ by t_check.py)

**Set-up.** u₀ = a⊗α and v₀ = b⊗β, with γ = ⟨a, b⟩ ∈ [0, 1) and s = √(1−γ²). Choose:
- e ⊥ a in span{a, b} with b = γa + s e;
- q := s a − γ e, a unit vector orthogonal to b;
- r spanning span{a, b}^⊥.

Write slices u_f := ⟨f|u₁ and v_f := ⟨f|v₁. In particular u_q = s u_a − γ u_e and v_e = s v_b − γ v_q.

**Sectors.** The c-operator is |b⟩⟨a| − γI = |e⟩⟨q| − γP_r, which is an SVD. So:
- z_{S'} = z^A_{S'}(α, u_a, β, v_b), for S' ≠ ∅;
- z_{S'∪c} = t[ z^A_{S'}(α, u_q, β, v_e) − γ z^A_{S'}(α, u_r, β, v_r) ], for all S'.

So the c-sectors pair the cross-orthogonal slices: u contracted with b^⊥, and v contracted with a^⊥.

**Plücker identity at the A-level.** u_q⊗v_e − u_e⊗v_q = s·(u_a⊗v_e − u_e⊗v_a). The bracket is the c-antisymmetric part of u₁⊗v₁ in the (a, e) plane, i.e. exactly the c-swap energy W.

This identity holds for tensors x⊗y only. It does not hold for the sesquilinear z^A_{S'}(α, x, β, y) with S' ≠ ∅, because z depends on x⊗ȳ. So it can be applied only to right-hand sides of hypotheses and to energies, never to the left-hand side. That is the real reason a Plücker-type argument cannot be run sector by sector.

**Energies.** e₀ = (1+ts²)ε + ts² = γ²·ε + s²·((1+t)ε + t). This is the exact convex combination of the spectator and orthogonal anchor energies: the cross term vanishes.

### 1.2 Hybrid energy lemma (PROVED for γ² ≤ 1 − t, using H_{n−1}; the threshold is sharp)

e₁ ≥ E_{0r} + (t/s²)·[ e_A(u_q, v_e) + (‖u_q‖‖v_e‖ − ‖u_e‖‖v_q‖)² ],

with E_{0r} = e_A(u_a u_a* + tγ u_r u_r*, v_b v_b* + tγ v_r v_r*).

**Proof idea.**
1. The c-swap energy is t‖W‖²_H = (t/s²)‖u_q⊗v_e − u_e⊗v_q‖²_H, by Plücker.
2. Its plain part is at least (P−Q)² + 2W_D.
3. Its Ẽ-cross term is bounded by H_{n−1} on the crossed frame (u_q, u_e; v_q, v_e).
4. Two triangle inequalities in the Ẽ-seminorm follow.
5. What remains is the quadratic form [[1, −t, −tγ/s], [−t, 1, −tγ/s], [−tγ/s, −tγ/s, 1 + t(1−2γ²)/s²]], which is PSD iff γ² ≤ 1 − t.

**Limits.**
- At γ = 0 it is (E*) of LIFT, needing only t ≤ 1 rather than t ≤ 1/√2.
- The lemma is FALSE for γ² > 1 − t: relative deficit −6.5·10⁻³ at γ = 0.6 and −7.7·10⁻² at γ = 0.7 (t_hel.py). So the threshold 1/√3 is sharp for the lemma itself.

### 1.3 Theorem OVL (PROVED; PROOF.md §3)

**Statement.** Let 0 < t ≤ 1 and γ² ≤ 1 − t (γ ≤ 0.5774 at t = 2/3). Assume AMAH_{n−1} for (α, β), with families of 2 kinds of members, and H_{n−1}. Then AMAH_n, and hence AH_n, holds for (a⊗α, b⊗β), with arbitrary pair-1 vectors or families.

For a qubit site, or more generally u₁, v₁ ∈ span{a, b}⊗H_A, AH_{n−1} + H_{n−1} suffice for AH_n.

**Proof chain.**
1. Triangle inequality at c along the SVD (step T1).
2. AMAH_{n−1} on the group "member 0 + r-letters": {(u_a, v_b), (√(tγ)u_r, √(tγ)v_r)}.
3. AH_{n−1} on the c-member (α, u_q, β, v_e), with its empty sector, bounded by ‖u_q‖‖v_e‖ + √(ε e_A(u_q, v_e)).
4. D-part by Cauchy–Schwarz: everything is at most t D_U D_V + t(P − Q).
5. Energy by Cauchy–Schwarz with the split e₀ = (1+ts²)ε + ts²; then HEL.

**Corollaries (PROVED).**
1. **AH₂ / AMAH₂ unconditionally** for product anchors a⊗a', b⊗b' whenever one site has overlap in [0, 1/√3] ∪ {1}. This uses AMAH₁ and H₁. Previously AH₂ for product anchors was known only with an orthogonal site, a common site, or the one-mismatch class.
2. **Extended class 𝒦'.** The class of LIFT Theorem C is closed in addition under the overlap rule γ ≤ 1/√3 (blocks of ≤ 3 sites, which uses H₂), then extended by common spectators to all n. Example: 3-site product blocks with two of the three overlaps in [0, 1/√3] ∪ {1} (the third arbitrary), times any common product. AMAH_n holds for every n.

## 2. Numerical evidence

All runs use torch L-BFGS and relative slacks. "Seeded" means started from the O3 configuration and from the embedded n = 2 joint-chain counterexample (seeds.py), because random starts at n = 3 miss both failure modes.

### 2.1 Step-by-step check of the Theorem OVL chain (t_verify.py, t_vadv.py, PROOF steps)

**Coverage.**
- Overlaps γ ∈ {0.1, 0.3, 0.5, 1/√3}.
- n = 2 with free overlap angle and fixed angles 0.5 and 1.2.
- n = 3 with free overlap angle and fixed angle 0.5.

**Steps checked adversarially:** HEL, D-part, CS combine, and the final AH_n.

**Result.** The minimum relative slack is ≥ −2·10⁻⁹ in every case, and 0 to 10⁻¹⁵ for the algebraic steps. The −10⁻⁹ values come from the sabs smoothing in the evaluator. On random samples every step is ≥ 0.

**Family version** (t_family.py, K = 2, n = 2): AMAH_n slack, chain slack and family-HEL slack are all ≥ 0 at γ = 0.1, 0.3, 0.5 and 1/√3.

### 2.2 Killer families with an overlap site (t_killers.py n = 3, t_killers3.py n = 4)

Anchors are a⊗α and b⊗β, with (α, β) taken from:
- Bell (φ⁺, ψ⁺) and (φ⁺, φ⁺);
- block (|00⟩, |11⟩);
- the O3 A-part (|11⟩, |00⟩);
- qutrit GHZ vs shifted, and truncated C_k (n = 3);
- GHZ±, qutrit GHZ/shift, C_k (k = 2) and GSCI (n = 4).

| Overlap | AH_n | Proof chain | HEL |
|---|---|---|---|
| γ = 0.3 and 1/√3 | all ≥ −10⁻⁹ | ≥ 0 | ≥ 0 |
| γ = 0.8 | ≥ 0 | ≥ 0 | fails, −0.25 (beyond its range, as expected) |

O1 is a product at both sites, with overlaps 0.6 and 0.707. The chain is ≥ 0 at both sites; HEL does not apply there (γ > 1/√3).

### 2.3 Which chains close, by overlap (t_table.py; minimum relative slack of RHS − bound)

Rows are labelled "n, overlap-angle setting". The angle θ is the overlap angle between u₀ and u₁ (and between v₀ and v₁); "free" means unconstrained.

| n, θ | Quantity | γ = 0.1 | 0.3 | 0.5 | 0.7 | 0.9 | 0.99 |
|---|---|---|---|---|---|---|---|
| n = 2, free | AH_n | 0 | 0 | 0 | 0 | 0 | 0 |
| | proof chain [[0, r], [c]] | 0 | 0 | 0 | 0 | 0 | 0 |
| | joint chain [[0, c, r]] | 0 | 0 | 0 | 0 | **−1.2e−3** | **−1.0e−3** |
| | min of the two | 0 | 0 | 0 | 0 | 0 | 0 |
| n = 3, free, seeded | AH_n | 0 | 0 | 0 | 0 | 0 | 0 |
| | proof chain | 0 | 0 | 0 | 0 | 0 | **−2.9e−2** |
| | joint chain | 0 | 0 | 0 | 0 | **−1.2e−3** | **−1.0e−3** |
| | min of the two | 0 | 0 | 0 | 0 | 0 | 0 |
| n = 2, θ = 0.5 | AH_n / chain / min | ≥ 0 | ≥ 0 | ≥ 0 | ≥ 0 | ≥ 0 | ≥ 0 |
| n = 3, θ = 0.5 | chain | 1.3e−2 | 1.2e−2 | 1.0e−2 | 7.6e−3 | 3.2e−3 | 3.8e−4 |

"0" means |slack| ≤ 3·10⁻⁸.

- At n = 2 with θ = 0.5 the minima are about 10⁻²–10⁻³: AH_n / chain / min = 2.6e−2 at γ = 0.1, down to 1.2e−3 / 6.8e−4 / 9.4e−4 at γ = 0.99.
- At n = 3 with θ = 0.5 the joint chain and the min are ≥ the chain value, and AH_n is ≥ −10⁻⁸.

Further runs:
- **Chain thresholds.** The proof chain closes at n = 3 (seeded) up to γ = 0.9, and fails at γ = 0.95 (−1.4%), 0.98 (−2.5%) and 0.99 (−2.9%) (t_pchain.py). The joint chain fails from γ ≈ 0.8 (−1.2·10⁻⁴; −5.3·10⁻⁴ at 0.85) (t_thr.py).
- **The min of the two chains** closes at n = 3 (seeded, 10 starts) for γ = 0.9, 0.95, 0.98 and 0.99 (t_pmin.py).
- **HEL\*** is the sharp energy condition that the chain actually needs: e₁ ≥ (√E_{0r} + t√e(u_q, v_e))²/(1+ts²) + (t/s²)(P−Q)₊². It holds numerically up to γ = 0.95 at n = 2 and up to 0.9 at n = 3 (t_hels.py). It is not proved beyond 1/√3.

### 2.4 AH_n itself at the overlap site (t_ah.py, n = 2)

There is no violation for any γ ∈ {0.1, …, 0.99} and θ ∈ {free, 0.5, 1.2}. AH_n is tight (slack ~0) at many points, typically with α = β (so ε = 0) and all mass in the empty c-sector. That is a one-site AMAH₁-type tightness, so every step of any proof must be exact there. The OVL chain is.

## 3. Refuted routes, corrections and exact counterexamples

- **O5 correction (agentLIFT t_prodc.py).** The quoted failure "AMAH on all three letter-slices fails by −5.6% to −1.3%" is mostly an artefact.
  - The script weights cross energies by √(ω_kω_l). The AMAH energy of the scaled family (√ω_k x_k, √ω_k y_k) is Σ ω_kω_l e(x_k, y_l).
  - With the correct weights, the joint chain holds for γ ≤ 0.75 and fails only for γ ≳ 0.8, by ≤ 0.15% (t_amahF.py: "prod" vs "sqrt").
  - LIFT PROOF Theorem A states the same √(ω_xω_y) weights. That is harmless there: it is an upper bound on the true AMAH energy.
- **The joint ("AMAH on all letter slices") chain is REFUTED for γ ≥ 0.8.** Explicit n = 2 example at γ = 0.9, rounded to 3 decimals, rows = c-letters (a, e, r) (t_jointcx2.py):
  - α = (0.077+0.178i, 0.103−0.903i, 0.361+0.082i);
  - β = (0.579+0.429i, 0.149−0.421i, 0.468+0.249i);
  - u₁ = [(−0.71+0.167i, −0.024+0.077i, −0.404+0.096i); (−0.388+0.062i, 0.099+0.208i, −0.273+0.084i); 0];
  - v₁ = [(0.06+0.652i, 0.354−0.139i, 0.109+0.462i); (0.033+0.335i, 0.167−0.063i, 0.053+0.232i); 0];
  - all four normalised.

  Then LHS_n = 0.247950, RHS_n = 0.249586 and the joint bound = 0.249875 > RHS, while the OVL chain gives 0.248083 < RHS. The mechanism is that v₁ ≈ b⊗y: the c-member and member 0 share their v-vector, and the ℓ² D-part of AMAH over-counts.
- **Separate chains are REFUTED near γ = 1** (O3-type):
  - [[0], [c, r]]: −5.3·10⁻⁴ at γ = 0.9, −2.5·10⁻² at 0.98;
  - OVL [[0, r], [c]]: −1.4·10⁻² at 0.95.

  At γ = 1 the OVL chain is slicewise AH, and O3 gives exactly 58/27 > 2/3 + 4√11/9.
- **No single partition works near 1.** Fractional groupings reduce to partitions: the bound is concave in the group fractions, so its minimum is at a vertex. At γ = 0.98 and n = 3 (seeded), all 5 partitions of {member 0, c-member, r} fail on some configuration (t_eachpart.py):
  - joint [[0, c, r]]: −1.5·10⁻³;
  - [[0, c], [r]]: −2.5·10⁻²;
  - [[0], [c], [r]]: −2.5·10⁻²;
  - [[0, r], [c]] (OVL): −2.5·10⁻²;
  - [[0], [c, r]]: −2.5·10⁻².

  At n = 2 only the joint chain and [[0, c], [r]] fail, both at −1.5·10⁻³. So the step needs a configuration-dependent choice of grouping (NUMERICAL: min(OVL chain, joint chain) worked on every configuration tested).
- **AMAH with an ℓ¹ D-part** (Σ_k‖u₀∧u^k‖‖v₀∧v^k‖ in place of the ℓ² product) is FALSE: one site, K = 2, deficit −41% (t_amahl1.py). So "best D-part plus joint energy" is not available as a hypothesis.
- **Asymmetric family scalings** (κ ∈ [1/4, 4]) and a coherent empty term do not rescue the joint chain (t_amahK.py).
- **The pure Ẽ-geometry relaxation of HEL\*** fails beyond γ ≈ 0.6 (t_geo.py, t_geo2.py). This relaxation is: four arbitrary vectors for the slice tensors, plus every crossed-frame H constraint in the c-letter plane. So extending the proof past ~0.6 must use the product structure x_f⊗y_g beyond Gram data.
- **Splitting the c-sector as s·w_ae + γ·(w_ee + w_rr)** (orthogonal part + spectator part) fails by orders of magnitude (t_tri.py T3). The SVD split (T1) is the right one: T1 ≤ RHS is tight but never violated.

## 4. Assembling the induction (task 3)

### 4.1 What the three cases cover

At a site c, let supp_u and supp_v be the supports of the c-marginals of u₀ and v₀. Local unitaries at c preserve their dimensions and principal angles. The cases are:

| Case at c | Status |
|---|---|
| (O) supp_u ⊥ supp_v | PROVED, LIFT Theorem B |
| (L) u₀ = w⊗α, v₀ = w⊗β | PROVED, LIFT Theorem A |
| (V) u₀ = a⊗α, v₀ = b⊗β, γ² ≤ 1−t | PROVED, Theorem OVL |
| (V′) same with 1−t < γ² < 1 | NUMERICAL: two chains, configuration-dependent; single chains refuted |
| (E) an anchor of Schmidt rank ≥ 2 across c\|A, with non-orthogonal supports | OPEN |

**The cases do NOT cover a general site, and no local unitary or Schmidt reduction helps.** The Schmidt rank across c|A and the support geometry are local-unitary invariants, and changing the peeled site need not help. Minimal uncovered examples:
- n = 2, u₀ = φ⁺, v₀ = |00⟩: rank 2 vs rank 1 with overlapping supports at both sites;
- n = 2, u₀ = v₀ = φ⁺;
- any n, u₀ = GHZ, v₀ = |0…0⟩.

Product anchors with all overlaps in (1/√3, 1) are case (V′) at every site.

### 4.2 Exact sector formula for case (E) with one product anchor (PROVED, checked by t_entsec.py)

Take u₀ = Σ_j |j⟩α_j and v₀ = |0⟩β (basis at c with b = |0⟩). Then:
- z_{S'} = Σ_j z^A_{S'}(α_j, u_j, β, v_0);
- z_{S'∪c} = t[ Σ_{j≠0} z^A_{S'}(α_j, u_j, β, v_0) − Σ_{k≠0} z^A_{S'}(α_0, u_k, β, v_k) ].

So the non-c sector is an inert-ancilla sum over the u-anchor's Schmidt letters. The c-sector superposes an orthogonal-type part (anchors α_j, j ≠ 0) and a spectator-type part (anchor α_0). Theorem OVL is the case α_j = a_j α.

The natural next statement, a CONJECTURE that is not tested here, is the OVL chain with AMAH_{n−1} replaced by AMAH_{n−1} for anchors carrying an inert ancilla on the u-side. O1 rules out splitting over j, so this must be a genuine "matrix-anchor" AMAH, not a sum of AMAHs.

### 4.3 The induction, precisely

Let 𝒜_m(u₀, v₀) denote AMAH_m for that anchor pair, and let 𝒜_m denote 𝒜_m for all anchor pairs. Note that 𝒜_m ⇒ AH_m ⇒ H_m.

Proved implications, at a site c:
1. (O): 𝒜_{n−1}(slices) ∧ H_{n−1} ⇒ 𝒜_n(u₀, v₀).
2. (L): 𝒜_{n−1}(α, β) ⇒ 𝒜_n(w⊗α, w⊗β).
3. (V), γ² ≤ 1 − t: 𝒜_{n−1}(α, β) ∧ H_{n−1} ⇒ 𝒜_n(a⊗α, b⊗β).

Hence 𝒜_{n−1} ⇒ 𝒜_n holds for every anchor pair that has, at some site, one of (O), (L) or (V). The full step 𝒜_{n−1} ⇒ 𝒜_n additionally needs (V′) and (E).

Base cases:
- 𝒜₁: PROVED (LIFT Theorem 1, any d).
- H₁, H₂: PROVED (H₂ via SV₂).
- AH₂ for anchors not reachable by 1–3 at n = 2: OPEN. These are exactly (V′) at both sites and (E) at both sites, e.g. Bell-type anchors. This is where the "phased L1" (agentAH2) is needed. Alternatively a proof of (V′) and (E) at n = 2 would suffice, because those steps need only 𝒜₁ and H₁, which are known.
- Unconditional consequences for all n: the class 𝒦' of §1.3.

## 5. Files (lemma/agentOVL/; run with `python3 -I`)

- **Core.**
  - ovl.py: overlap-site evaluator and sector formulas.
  - ovlproof.py: the OVL chain, step by step.
  - aht.py, ahcore.py, killers.py: copied from agentLIFT.
  - seeds.py: O3 seed and embedded seeds.
  - adv.py: adversarial driver.
- **Checks of the proof.** t_check.py (identities), t_verify.py and t_vadv.py (steps), t_family.py (K = 2), t_killers.py, t_killers3.py, t_hel.py (HEL threshold), t_entsec.py.
- **Chain studies.**
  - t_tri.py: T1 and T3.
  - t_amahF.py: O5 correction.
  - t_amahK.py.
  - t_part.py, t_part2.py, t_part3.py, t_frac.py, t_frac_seed.py, t_thr.py, t_pchain.py, t_pmin.py, t_eachpart.py, t_table.py.
  - t_jointcx.py, t_jointcx2.py, t_pchaincx.py: counterexamples.
  - t_hels.py: HEL*.
  - t_geo.py, t_geo2.py: relaxations.
  - t_amahl1.py.
- **Saved configurations.** cfg_amahF_fail_g0.90.pt (joint-chain counterexample), cfg_pchaincx.pt (OVL-chain failure at γ = 0.98, n = 3).
- **Run logs.** out_*.txt.
