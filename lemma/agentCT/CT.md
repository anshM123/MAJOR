# agentCT: the click-truncation lemma (CT)

Labels: **[proved]** (complete argument here; user notes, DDE, H4, SC, BON taken as true where cited),
**[numerical]** (float optimisation, "dist" = best value found, i.e. an upper bound on the true minimum),
**[conjecture]**. Only `lemma/agentCT/` was written. Nothing was committed.

Notation as in DDE: σ = 3s − 1 (= 1/5 at s = 2/5), r(C) = q/‖C‖² = E[(−σ)^K], P_k = P(K = k),
V_M = M-slice = {Tr_J C = 0 ∀|J| = M+1} = {K ≤ M a.s.}, μ_M^{(n)} = inf of r over rank-≤2 C ∈ V_M on ≤ n sites,
m_M = (1−2s)(1−s)^{M−1} (= (1/5)(3/5)^{M−1}). Π_{≤M} is the click-count projector on vec C; it commutes with
W^{⊗n} = ⊗(Q_i − σΦ_i).

## 0. Verdict

1. **CT as stated (ratio form, error c·σ^{M+1}P(K>M)) is false** [proved for M = 1, c < 9; for M ≥ 2 conditional on
   the DDE slice minima]. A product on M+1 sites forces c ≥ 9^M (§1.2).
2. **CT is logically redundant in the endgame** [proved, elementary]. Every operator on n ≤ M sites lies on the M-slice,
   so CS_M for all M already implies EP (with margin m_n), and EP ⟺ ∀M BC_M. CT can only be a *quantitative*
   device: "BC_M for one fixed M ⇒ ℓ ≥ −err_M" (§1.3). The same holds for the near-minimiser special case (§1.5).
3. **Every existence form of CT is a positivity inequality** [proved]: CT ⟺ r(C) ≥ μ_M^{(n)} − err; the unnormalised
   form is ⟺ TBC_M: r(C) ≥ −c σ^{M+1}P(K>M), which TB_M implies (§1.1, §1.4).
4. **Ideas 1 and 2 cannot produce the slice** [proved]. Product filters and separable no-click ensembles (random or
   not) land on V_M only by switching off all but ≤ M sites, i.e. by localisation (§2). Random no-click removal acts
   on the click law exactly as an exponential tilt t^K, which is thinning s → (1+σt)/3, never a truncation.
5. **A perturbative (Frobenius-close) click cut works in the "linear Helstrom" regime** [proved, from
   TRACE_NORM_TRIMMING §5, with the reading of its error bound stated in §3.2]. If the trimmed witness has bounded marginal impurity on one side, the user's sector
   projection already is a CT with M = O(E/η²), independent of n (§3.2).
6. **Outside that regime no Frobenius-close rank-2 cut seems to exist** [conjecture; numerical, and proved for a
   restricted class]. In the
   *pair example* (E K = 1/3 fixed, clicks = coincidences of two independent ε-events) the distance from C to
   rank-≤2 ∩ V_M grows with n (rank 2, M = 1: 0.24, 0.36, 0.40 at n = 4, 6, 8; M = 2: 0.05, 0.11, 0.16; rank 1, M = 1: 0.45 → 0.60 at n = 10), while P(K>1) ≈ 0.07 and P(K>2) ≈ 0.01 stay flat. For rank-one C' with
   diagonal marginal supports (contains the natural span) dist² ≥ 1 − ((1+β)/2)² → 3/4 for every fixed M (§3.3).
   So the "cut adapted to the click measure" asked for does not exist as a perturbation; a valid truncation must move
   C by O(1) and use the Werner form, and §2 shows that the local ways of doing that localise.

## 1. What CT can say

### 1.1 Existence = inequality [proved]
"∃ C′ rank ≤ 2 on V_M, ≤ n sites, with r(C′) ≤ r(C) + err" is, by definition of the infimum, the same as
r(C) ≥ μ_M^{(n)} − err. Padding with a |0⟩⟨1| spectator preserves V_M, rank and r, so μ_M^{(n)} is non-increasing
in n, and μ_M^{(n)} ≤ m_M for n ≥ M (DDE 1.5). Hence any valid error satisfies err(C) ≥ μ_M^{(n)} − r(C).

### 1.2 The ratio form with error cσ^{M+1}P(K>M) is false [proved / conditional]
Take the DDE product on N = M+1 sites: one rank-2 site (diag(1,1,0), p = 2/3) and M rank-1 sites (|0⟩⟨0|, p = 1/3).
Then r(C) = (1/5)(3/5)^M = m_{M+1}, P(K>M) = P(K = M+1) = (2/3)3^{−M}, E K = (M+2)/3 (bounded). CT needs
c ≥ (μ_M^{(M+1)} − m_{M+1})/(σ^{M+1}(2/3)3^{−M}).
- **M = 1, rigorous.** On ≤ 2 sites the 1-slice is: one site (p ≤ 2/3), or two sites with Tr C = 0, where
  P₁ ≤ 2/3 is EP₂/FO1₂ (SC.md, Thm U proof). So μ_1^{(2)} ≥ 1 − (6/5)(2/3) = 1/5, and r(C) = 3/25,
  P(K>1) = 2/9: **c ≥ (2/25)/((1/25)(2/9)) = 9.**
- **General M**, using the DDE value μ_M^{(M+1)} = m_M (numerical for M = 2 at n = 3: 0.12; M = 3 at n = 4: 0.072):
  c ≥ (2/5)m_M·5^{M+1}·(3/2)3^M = **9^M**. In the N → ∞ limit (P(K>M) → 1, r → 0) one gets c ≥ μ_M/σ^{M+1} = 5·3^{M−1}.
- So the error of a ratio-CT cannot be o(m_M − m_{M+1}) ≈ (2/5)m_M, although P(K>M) = O(3^{−M}). Equivalently the
  ratio form can never be tail-controlled: products with K = M+1 rarely, but with r = (3/5)·m_M, violate it.
- The task's weaker variant ("any error → 0 as M → ∞") survives, but see 1.3.

### 1.3 Redundancy [proved]
- For n ≤ M there is no |J| = M+1, so **every n-site operator lies on V_M**. Hence BC_M (all n) ⊇ EP_n for n ≤ M,
  and **EP ⟺ ∀M BC_M**; likewise **∀M CS_M ⇒ r ≥ m_n on n sites** (a strengthened EP).
- So "CT + CS_M for all M ⇒ EP" is true but CT plays no role in it. CT is useful only with BC_M for a *fixed* M
  (or M ≤ M₀): it then gives a margin bound, never EP itself. The same applies to TB_M (TB_M(C) = r(C) for n ≤ M).
- Consequence for the programme: the M-indexed conjectures (BC_M, CS_M, TB_M) are a click-count filtration of EP.
  They give EP only through an **induction in M** (BC_{M−1} ⇒ BC_M, DDE §4), not through CT.

### 1.4 The unnormalised form [proved]
CT_abs(M, c): ∃ C′ ∈ V_M, rank ≤ 2, ‖C′‖ ≤ ‖C‖, with q(C′) ≤ q(C) + cσ^{M+1}P(K>M)‖C‖². (This is DDE 6.3's form.)
- C′ = 0 is allowed, so products are no longer counterexamples.
- Given BC_M: CT_abs(M,c) ⟺ **TBC_M(c): r(C) ≥ −cσ^{M+1}P(K>M)** for all rank-2 C (⇐ by C′ = 0; ⇒ by q(C′) ≥ 0).
  TB_M ⇒ TBC_M(1), because W ⪰ WΠ_{≤M} − σ^{M+1}Π_{>M} (eigenvalues (−σ)^k ≥ −σ^{M+1} for k > M).
- Payoff with (BD) (E K ≤ (1+δ)/(6δ), Markov): 6δ²(M+1) ≤ cσ^{M+1}(1+δ). With SC-EP (BC_1) and c = 1: δ ≤ 0.059;
  with BC_2: δ ≤ 0.021; BC_4: δ ≤ 0.0033.

### 1.5 The special case of near-minimisers (task item 3) [proved]
If ℓ < 0, near-minimisers (r ≤ ℓ + ε) have P(K ≥ M) ≤ (2ε + 2σ/M)/((1−e^{−1})|ℓ|) (H4 2.2). CT_abs(M,c) for them and
BC_M give |ℓ| ≤ cσ^{M+1}·2σ/(0.63 M|ℓ|) + o(1), i.e. |ℓ|² ≤ 3.2cσ^{M+2}/M: the same quantitative payoff as 1.4. If
ℓ ≥ 0 the special case holds trivially (C′ = 0). So the special case is exactly as strong, and as hard, as the
general CT_abs; restricting to tail ≤ c/M buys nothing.

## 2. Local mechanisms only localise [proved]

### 2.1 Product filters (idea 1)
C′ = (⊗A_i)C(⊗B_i) gives Tr_J C′ = (⊗_{J^c}A)·Tr_J[(⊗_J G_i)C]·(⊗_{J^c}B), with G_i = B_iA_i (cyclicity on J).
- *Products.* If C = ⊗C_i, then C′ is a product, K′ = Σ independent Bernoulli(p′_i), E z^{K′} = ∏(1 + (z−1)p′_i).
  This is supported on {0..M} iff at most M sites have p′_i > 0.
- *Generic C, n ≥ 2(M+1).* For |J| = M+1 ≤ n − |J|, the map Γ_J : G ↦ Tr_J[(G⊗1)C] is injective for generic
  rank-≤2 C: for C = uv† it is G ↦ U^T G^T V̄, with U, V of full row rank 3^{|J|}; injectivity is Zariski-open.
  So with invertible filters, Tr_J C′ = 0 ⟺ ⊗_J G_i = 0. This never happens, since each G_i is invertible.
- With singular filters, the sites with G_i = 0 are click-free in C′; G_i = 0 with A_i, B_i of rank one is exactly a
  no-click contraction. Applying the same argument to the contracted residual (generic): C′ ∈ V_M forces at most M
  sites with G_i ≠ 0.
- So filtering reaches V_M only by localising clicks to ≤ M sites: the WL/DDE problem.

### 2.2 No-click ensembles (idea 2)
Let A be the kept set. Take *any* separable decomposition of Q_{A^c}, giving residuals C_ν on A. Then
∫‖Tr_J C_ν‖²dν ∝ P(J ⊆ T ⊆ A), where T is the click set. Hence:
- the ensemble lies on V_M ⟺ P(T ⊆ A, |T| > M) = 0. For a click law of full support this means |A| ≤ M;
- for a random A, the retained weight of a configuration T is π(A ⊇ T). For a diffuse law (P(T) = P_k/C(n,k)), the
  retained k-click mass is ≤ P_k·C(M,k)/C(n,k) → 0, except for k = 0;
- *random removal* (each site kept independently with probability t): the residual click law is the tilt
  P_k t^k/E t^K, and the residual score is E[(−σt)^K]/E t^K. This is H4 2.1, i.e. thinning to σ′ = σt. More
  generally, exchangeable removals give completely monotone weights g(k) = E[C(|A|,k)/C(n,k)] (→ ∫t^k dπ(t) as
  n → ∞). If g(M+1) = 0 then |A| ≤ M a.s. and g(k) ≤ C(M,k)/C(n,k) for all k ≥ 1. **No mixture of no-click removals
  has weights ≈ 1 on K ≤ M and 0 on K > M.**
- In generating-function language: C ∈ V_M ⟺ G(z) = E z^K = Σ_J (z−1)^{|J|}3^{−|J|}t_J has degree ≤ M. Random
  removal maps G(z) ↦ G(tz)/G(t), which preserves the degree, so it never truncates.

### 2.3 Combined
Compositions of product filters, thin-site POVMs and separable no-click POVMs are local maps. By 2.1 and 2.2 they
reach V_M from a generic C only by leaving ≤ M click-capable sites. So a click truncation must be **non-product**,
like the Helstrom sector projection.

## 3. Non-product, perturbative truncation

### 3.1 Geometric CT [conjecture, now refuted numerically, §3.3]
GCT: sup over n and over C with E K ≤ L of dist(C, R₂ ∩ V_M)/‖C‖ → 0 as M → ∞.
- If C′ is the nearest point and η the relative distance, then |r(C′)‖C′‖² − r(C)‖C‖²| ≤ (2η + η²)‖C‖², because
  ‖W‖_op = 1. So GCT + BC_M gives r ≥ −(2η + η²).
- GCT is s-free and passes the s-model meta-obstruction. Note dist ≥ ‖Π_{>M}C‖ = √P(K>M)·‖C‖ always, with equality
  iff Π_{≤M}C has rank ≤ 2.

### 3.2 Positive case: bounded impurity ⇒ CT, with M independent of n [proved, given TRACE_NORM §4–5]
- Take the trace-norm-trimmed witness C_* (margin η = δ/2 in q/ξ², Σ_i Tr ρ_iτ_i ≤ L_δ). Read the extraction error
  as 2√(E/(h+1)), with E = Σ_i e_i; the note writes this with E ≤ √(3nL_δ) already substituted. I read e_i as the
  two-sided Helstrom error Tr ρ_iR_i + Tr τ_iP_i, which is consistent with e_i ≤ √(3Tr ρ_iτ_i). Both readings are
  assumptions about the user's write-up, which I do not have.
- Then BC_{2h} gives η ≤ 2√(E/(h+1)). **So BC_M excludes every such witness with E ≤ η²(M+2)/8.**
- Bound on E: take P_i = top eigenprojector of ρ_i. Then e_i ≤ (1 − ‖ρ_i‖_∞) + Tr(ρ_iτ_i)/‖ρ_i‖_∞, so
  **E ≤ min(I_ρ, I_τ) + 3L_δ**, with I_ρ = Σ_i(1 − ‖ρ_i‖_∞) the range impurity (I_τ likewise).
- So in the "linear Helstrom" regime (one side nearly pure-marginal, e.g. a product range) the user's projection is
  already a click-level CT: M = O((I + L_δ)/η²), independent of n. Control numerics (§3.3, `geo_ctrl.py`) agree:
  for site-product uv†, dist²/P(K>M) stays ≈ 5 as n grows.

### 3.3 The pair example: coincidence clicks defeat every perturbative cut
**Construction.** Sites come in pairs (a_p, b_p), p = 1..m, n = 2m. Set
u = ⊗_p(√(1−ε)|00⟩ + √ε|11⟩), v = ⊗_p(√ε|11⟩ + √(1−ε)|22⟩), C = uv† (rank one).
- Per pair, P(J ⊆ clicks) = ε²/3 (one site) and ε²/9 (both sites). So E K = (2/3)mε²; take mε² = L fixed.
- The site marginals are ρ_i = diag(1−ε, ε, 0) and τ_i = diag(0, ε, 1−ε). So Tr ρ_iτ_i = ε², but the impurity, and
  the Helstrom error, are ε per site: I_ρ = I_τ = 2mε = 2√(mL) → ∞.
- A click is a *coincidence* of two independent ε-events (u and v both in |11⟩ at pair p). This is the DDE 5.3
  "defects ~ √n" heuristic made exact.

**Rank-one cut, rigorous for a natural class** [proved]. For rank one, C′ = xy† ∈ V_M ⟺ supp ρ^x_J ⊥ supp ρ^y_J for
all |J| = M+1 (since ‖Tr_J xy†‖² = Tr ρ^x_Jρ^y_J).
- Restrict to J ⊆ S = {b-sites}. Assume these support projectors are diagonal. This includes every x, y in
  span{00,11}^{⊗m} × span{11,22}^{⊗m}.
- Then x lies in the subspace allowing a 1-set A only if every (M+1)-subset of A is "x-coloured", and y similarly
  with "y-coloured". Orthogonality means no J is both. A and B have the same law Bern(ε)^m, so
  P(E_x) + P(E_y) ≤ 1 + β, with β = P(Bin(m,ε) ≤ M).
- Hence **dist² ≥ 1 − ((1+β)/2)² → 3/4 for every fixed M as m → ∞** (with mε² fixed, mε → ∞).
- Inside the span, and for M = 1, the exact optimum is 1 − (1−ε)^m → 1: there the slice forces A ∩ B = ∅ for all
  supports.

**General rank 1 and 2** [numerical] (`geo_pair.py`, torch L-BFGS, penalty continuation μ = 1 … 10⁵, slice
violation ≤ 2e−10). L = mε² = 1/2, so E K = 1/3 and P(K>1) ≈ 0.07 throughout.

| m (n) | ε | P(K>M) | M | dist² rank 1 | dist² rank 2 | dist²/P (rank 2) |
|---|---|---|---|---|---|---|
| 2 (4) | 0.500 | 0.067 | 1 | 0.449 | 0.244 | 3.6 |
| 3 (6) | 0.408 | 0.070 | 1 | 0.511 | 0.362 | 5.2 |
| 4 (8) | 0.354 | 0.071 | 1 | 0.561 | 0.401 | 5.6 |
| 5 (10) | 0.316 | 0.072 | 1 | 0.602 | — | — |
| 2 (4) | 0.500 | 0.0069 | 2 | — | 0.051 | 7.4 |
| 3 (6) | 0.408 | 0.0092 | 2 | — | 0.113 | 12.3 |
| 4 (8) | 0.354 | 0.0103 | 2 | — | 0.163 | 15.8 |

Control (site-product uv†, u_i = (√(1−ε), √ε, 0), v_i = (0, √ε, √(1−ε)), nε² = 0.64, M = 1, rank 1):
dist² = 0.0820, 0.0842, 0.0851 at n = 4, 6, 8. This is bounded and below the one-sided cut value P(Bin(n,ε²) > M).

- Robustness: at m = 3, four random starts (rank 1) and three (rank 2) all hit the same value, 0.51148 and 0.36220.
- At fixed click law, the pair distance increases with n, toward the analytic limit 1 of the optimiser's own ansatz:
  x a product of rotated pair states, and y in the sector of ≤ M "deviating" pairs with each deviation ⊥ x_p.
- The product control does not increase.
- **[conjecture] GCT fails:** for every M, sup_n dist(C_pair, R₂ ∩ V_M) ≥ c₀ > 0, at E K = 1/3.

### 3.4 Reading
- A click needs range *and* co-range to sit in a shared local direction. Any operator of the form LCR acts on the
  range and on the co-range separately, so it can bound the defects of each side but not their coincidences.
- A rank-≤2 C′ must, per coincidence, decide which side gives way (the 2-colouring in 3.3). When the two sides'
  defect sets are independent and dense (√n each, O(1) coincidences), this costs a constant fraction of ‖C‖.
- This is the click-level analogue of OBSTRUCTIONS "single-vector anchors / sector-restricted anchors": the needed
  object is two-replica (crossed), cf. DDE §4.

## 4. What is left
1. Any route through M-slices needs an **M-induction** (BC_{M−1} ⇒ BC_M, or TB_M ⇒ TB_{M+2}), not CT (§1.3).
2. Quantitatively, CT_abs ⟺ TBC_M. The cheapest unconditional target is TBC_1 (rank-2 C: r ≥ −cσ²P(K≥2)) together
   with SC-EP; that gives ℓ ≥ −0.059√c.
3. Witnesses with bounded one-sided impurity are handled by the user's projection (§3.2). The open regime is exactly
   the doubly impure, coincidence-click regime of the pair example. Note that the pair example itself has r > 0
   (rank one), so it obstructs the method, not EP.

## 5. Files
- `ctlib.py`: torch library (t_J by reduced matrices, click law, nearest slice point `geo_dist`).
- `geo_pair.py`: pair example. Logs: `gp_m3.log`, `gp_m3_starts.log`, `gp_m3_r2starts.log`, `gp_m4.log`, `gp_m5.log` (the m = 5 rank-2 run was stopped unfinished), `gp_M2.log`, `gp_m2_M2.log`.
- `geo_ctrl.py`: product control. Log: `ctrl.log`.
- `chk_pair.py`: check of the pair click law against the exact formula.
- `insp_pair.py`: structure of the optimum (m = 2).
