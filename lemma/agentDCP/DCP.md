# agentDCP: the diagonal corner conjecture DCP

Labels:
- **[proved]**: argument given here. The user notes are taken as TRUE. Identities were also checked numerically to 1e-15 on exact examples.
- **[numerical]**: float optimisation.
- **[conjecture]**.

Only this directory was written. Nothing was committed. All background jobs were killed at the end.

Notation:
- C = s₁D₁ + s₂D₂ with D_k = x_k y_k†, an SVD (s₁ ≥ s₂), ρ = s₂/s₁, S = s₁² + s₂².
- Q(X) = D(X) + ‖X‖², with bilinear form Q(X,Y). β_k = D(D_k) = ‖B(x_k,y_k)‖², γ = D(D₁,D₂).
- DCP ⟺ the 2×2 matrix **M = [[1+β₁, γ],[γ̄, 1+β₂]] ⪰ 0** ⟺ |γ|² ≤ (1+β₁)(1+β₂).
- **Sectors.** At each site, Π(c) = Tr(c)·I/3. X_K is the part of X in the trace direction exactly on the sites of K. P_k = Σ_{|K|=k}.
  - D(X,Y) = Σ_K (−2)^{|K|}⟨X_K,Y_K⟩, so Q(X) = Σ_K (1+(−2)^{|K|})‖X_K‖².
  - The slice ⟺ C_K = 0 for all |K| ≥ 2 (Möbius inversion of Tr_J).
- **Dyad data.**
  - h_k = ‖P_kD₁‖² and g_k = ‖P_kD₂‖².
  - m₁ = ⟨P₁D₁, P₁D₂⟩.
  - **H₁ = Σ_{k≥2}(1−(−2)^k) h_k = −3h₂ + 9h₃ − 15h₄ + 33h₅ − …** ("odd minus even" higher-sector mass of D₁), and likewise H₂ for D₂.
  - 𝒫 = [[h₁, m₁],[m̄₁, g₁]], the Gram matrix of P₁ on span{D₁,D₂}.

## 0. Verdict

- **DCP is neither proved nor refuted in general.** No counterexample was found [numerical], including at very small s₂/s₁ (down to 0.003) and from every structured seed. **No threshold ρ₀ appears**: the minimum of λ_min(M) is exactly 0 in every ratio window.
- **New exact reduction [proved]** (§1–§2). DCP splits along the sign of H₁:
  - **Odd case, H₁ ≥ 0: DCP is PROVED.** In fact |γ| ≤ √((1−β₁)(1−β₂)) ≤ 1, which also gives 2S − S₁ ≥ (s₁−s₂)² + S_B. This strengthens the user's pure odd-sector theorem: only the *weighted* condition 9h₃ + 33h₅ + … ≥ 3h₂ + 15h₄ + … on D₁ is needed.
  - **Even case, H₁ < 0: DCP ⟸ λ_max(𝒫) ≤ 2/3.** This is the one-click Ky-Fan statement FO1 of agentSF §5, restricted to the span of the two singular dyads. In particular:
    - **FO1 ⇒ DCP ⇒ SC.**
    - DCP holds whenever h₁ + g₁ ≤ 2/3.
- **In the user's variables** (§3), DCP is exactly
  **|c₀ + t̃/(s₁s₂)|² ≤ (2 − a₀ + t̃/s₁²)(2 − b₀ + t̃/s₂²)**,
  where a₀, b₀, c₀ are a, b, c with each Tr_iD_k projected onto the no-click sector of the other n−1 sites, and t̃ = −s₁²H₁ = s₁²(3h₂ − 9h₃ + 15h₄ − …).
  - With the raw a, b, c, t the same formula holds, but it hides the cancellation.
  - The odd case is t̃ ≤ 0. The even case needs the Gram bound λ_max[[a₀,c₀],[c̄₀,b₀]] ≤ 2.
- **Why the even case is hard.** It cannot follow from Gram, slice and rank-one data alone. The user's 21-site pseudomoment (Addendum 19) has H < 0 and gives M an eigenvalue −3/5 (§4). The missing input is exactly a tensor (FO1-type) bound on P₁ of rank-2 operators.
- **Sharper conjecture (G1): |γ| ≤ 1 on the slice** [conjecture; numerically sharp].
  - It implies DCP, and it is equivalent to the product-case bound for all C.
  - Every max-|γ| and min-Re γ search returned exactly 1 (respectively −1).

## 1. Sector form of DCP [proved]

1. **Pencil decomposition.** For |K| ≥ 2 the slice gives (D₂)_K = −(1/ρ)(D₁)_K. Hence:
   - g_k = h_k/ρ² for k ≥ 2, so H₂ = H₁/ρ²;
   - ⟨(D₁)_K,(D₂)_K⟩ = −h_K/ρ.
2. **Rank-one diagonal.** Using ‖D₁‖² = Σh_k = 1,
   1 + β₁ = Q(D₁) = 2 − 3h₁ − H₁,   and   1 + β₂ = 2 − 3g₁ − H₂.
3. **Cross term.** Using ⟨D₁,D₂⟩ = Σ_K⟨(D₁)_K,(D₂)_K⟩ = 0,
   **γ = Σ_K((−2)^{|K|} − 1)⟨(D₁)_K,(D₂)_K⟩ = −3m₁ + H₁/ρ**.
4. **Hence**
   **M = M_A − H₁ vvᵀ**, where M_A = [[2−3h₁, −3m₁],[−3m̄₁, 2−3g₁]] = 2I − 3σ𝒫σ, v = (1, −1/ρ) and σ = diag(1,−1).
   - v·(s₁,s₂) = 0, so the C direction never sees the higher sectors: (s₁,s₂)M(s₁,s₂)ᵀ = 2S − 3‖P₁C‖² = 2S − S₁(C).
   - That is SC: one-click fraction ≤ 2/3.
5. **Equivalent "generalised (H)" pencil identity.** For all α, β:
   **Q(αD₁+βD₂) = 2(|α|²β₁ + |β|²β₂) + 3‖P₁(αD₁ − βD₂)‖² + H₁|α + β/ρ|²**.
   - At (α,β) = (s₁,s₂) this is the user's (H): Q(C) = 2q_{n,1/2}(C) = 2S_B + 3‖P₁E‖² + Σ_{k≥2}(1−(−2)^k)‖P_kE‖².
   - So DCP is (H)/(SEC) for the whole pencil: 2S_B(W) + 3‖P₁W‖² + 9‖P₃W‖² + … ≥ 3‖P₂W‖² + 15‖P₄W‖² + … for every W ∈ span{D₁,D₂}.
   - Checked to 1e-16 on all exact examples (`check_H.py`).
6. **Basis {C, D₁}.** DCP ⟺ |3⟨P_∅C, D₁⟩ − s₁|² ≤ (3‖P_∅C‖² − S)(1+β₁), checked numerically (`check_reform.py`). In words: Q restricted to span{C, D₁} is PSD.

## 2. The dichotomy [proved]

**Theorem A (odd case).** If H₁ ≥ 0 (equivalently H₂ ≥ 0), then
|γ| ≤ √((1−β₁)(1−β₂)) ≤ 1 ≤ √((1+β₁)(1+β₂)), so DCP holds. Moreover
2S − S₁(C) ≥ (s₁−s₂)² + S_B + 2s₁s₂[1 − √((1−β₁)(1−β₂))].

*Proof.*
- H₁ ≥ 0 gives H₁/ρ = √(H₁H₂). So |γ| ≤ 3|m₁| + √(H₁H₂) ≤ √(3h₁·3g₁) + √(H₁H₂). The second step is Cauchy–Schwarz on the one-click sectors, |m₁| ≤ √(h₁g₁).
- By Cauchy–Schwarz in ℝ², this is ≤ √((3h₁+H₁)(3g₁+H₂)). All four entries are ≥ 0.
- By §1.2, 3h₁ + H₁ = 1 − β₁ and 3g₁ + H₂ = 1 − β₂.
- For the second claim, Q(C) = S + S_B + 2s₁s₂ Re γ, and Q(C) = 2S − S₁. ∎
- Alternatively, the pencil identity §1.5 is a sum of nonnegative terms when H₁ ≥ 0.

Theorem A covers:
- the user's pure odd-sector theorem (no even sectors ≥ 2);
- the "no higher sectors" case (each dyad individually on the slice), where H₁ = 0;
- the 𝔽₃ saturated example, where H₁ = 0 exactly.

**Theorem B (even case).** If H₁ ≤ 0, then M ⪰ M_A. Hence:
- DCP ⟸ M_A ⪰ 0 ⟺ λ_max(𝒫) ≤ 2/3 ("FO1 on span{D₁,D₂}");
- in particular DCP holds if h₁ + g₁ ≤ 2/3. Proof: 9|m₁|² ≤ 9h₁g₁ ≤ (2−3h₁)(2−3g₁) ⟺ h₁ + g₁ ≤ 2/3.

**Corollary.** FO1 (agentSF §5: ‖P₁Z‖² ≤ (2/3)‖Z‖² for every rank-≤2 Z, no slice) implies DCP for every ratio, and hence SC.
- FO1 has numerical support: sup = 2/3 at n = 2, 3, 4 (agentSF).
- So **if DCP fails, it fails in the even case with λ_max(𝒫) > 2/3.** Even there the slack term (−H₁)vvᵀ must also be beaten.

**Cheap bounds do not close the even case.**
- With only |m₁| ≤ √(h₁g₁) and the rank-one bounds 3h₁ ≤ 1 + (−H₁), the worst case is h₁ = (1−H₁)/3 with CS equality. That gives |γ|² = (1 + √(P₁′P₂′))² > 1 = (1+β₁)(1+β₂).
- So the even case needs the genuine cross structure of P₁D₁ and P₁D₂, i.e. FO1-type tensor input. See §4.

## 3. In the requested variables a, b, c, t, β_k [proved]

Let a = Σ_i‖Tr_iD₁‖², b = Σ_i‖Tr_iD₂‖², c = Σ_i⟨Tr_iD₁,Tr_iD₂⟩, and t = s₁²Σ_{|J|≥2}(−1)^{|J|}‖Tr_JD₁‖² (= the same with D₂ and s₂).
- 1 + β₁ = 2 − a + t/s₁², 1 + β₂ = 2 − b + t/s₂², γ = −c − t/(s₁s₂). So
  **DCP ⟺ |c + t/(s₁s₂)|² ≤ (2 − a + t/s₁²)(2 − b + t/s₂²).**
- **First-pass result.** If t ≥ 0 and a + b ≤ 2, DCP holds, by the same Cauchy–Schwarz argument. This is weak, because a counts higher sectors: a = 3Σ_k k h_k.
- **The right variables.** Let a₀ = Σ_i‖P_∅Tr_iD₁‖² = 3h₁ and b₀ = 3g₁, c₀ = 3m₁, and t̃ = −s₁²H₁. Then the identical formula holds:
  **|c₀ + t̃/(s₁s₂)|² ≤ (2 − a₀ + t̃/s₁²)(2 − b₀ + t̃/s₂²).**
  - The higher-sector parts of a, b, c and t cancel exactly: t − t̃ = 3s₁²Σ_{k≥2}k h_k.
  - The odd case is t̃ ≤ 0. The even case needs λ_max[[a₀,c₀],[c̄₀,b₀]] ≤ 2.
  - The relation to the user's t: 4t = Σ_k((−2)^k − 1 + 3k)H_k(E), while 4t̃ = Σ_{k≥2}((−2)^k − 1)H_k(E).
- **Which inequality DCP needs:** Cauchy–Schwarz on ⊕_iP_∅Tr_i in its *sharp Gram form* (FO1 on the span), together with rank-one positivity (β_k ≥ 0). The weighted cut and ⊗(I + ε_iF_i) for other ε are not needed in the odd case, and are insufficient in the even case (§4).

## 4. The even case needs tensor structure [proved]

- **Pseudomoment.** Evaluate the user's 21-site pseudomoment (Addendum 19) formally on the diagonal dyads:
  - G = 2I − ΣG_i + ΣG_ij = −(3/5)P + (7/2)Q;
  - on the C direction φ, the sector weights are w₀ = 2/15, w₁ = 13/15 and w₂ = 0;
  - so Q(C) = 2w₀ − w₁ = −3/5.
- **Consequences.**
  - It satisfies all the Gram, slice, click-sector and swap-sign constraints, yet DCP (and SC) fail.
  - It is an even-case object (H = −3h₂ < 0 in the higher sectors), and it violates FO1 at C (one-click fraction 13/15 > 2/3).
- Theorem A uses only Gram data, the slice, β_k ≥ 0 (the ε = (−…−) swap-sign constraint) and Cauchy–Schwarz. So it holds for pseudomoments too, which is consistent: the obstruction lives only in the even case.
- Addendum 17's diagonal-sector kernels were not needed. In this language Σ_i∫q(T_i) is the E-evaluation of the pencil identity §1.5.

## 5. Tests on exact examples [proved/exact data; `examples.py`, `secex.py`, `check_thm.py`]

| example | s₂/s₁ | β₁, β₂ | γ | H₁ | λ_max(𝒫) | eig M |
|---|---|---|---|---|---|---|
| ABSORPTION §1 (n=4) | 1 | 0, 0 | −1 | −1/3 | 2/3 | (0, 2) |
| §1 thick λ=μ=½ | 0.8 | 0.2, 0 | −0.8 = −ρ | −0.213 | 0.577 | (0.294, 1.906) |
| skew n=4 / n=5 | 1 | 0, 0 | −1 | −0.25 / −0.265 | 2/3 | (0, 2) |
| K₄ base | 1 | 0, 0 | −1 | −0.327 | 2/3 | (0, 2) |
| K₄ thick (1,1) / (3,½) | 0.5 / 0.283 | 0.31 / 0.73, 0 | −ρ | −0.042 / −0.013 | 0.47 / 0.41 | (0.63,1.68) / (0.90,1.82) |
| 𝔽₃ saturated | 1 | 0, 0 | 0 | 0 (odd) | 1/3 | (1, 1) |
| thick n=4, n=6 families | 1 | 0.14 / 0.11 | −0.45…−0.61 (frame-dependent, s₁ = s₂) | < 0 | 0.44 | λ_min ≥ 0.5 |
| SLICE_PV §1 (r,s) = (2,1), (1,½), n=5 | 0.71, 0.87 | 0, 0 | −0.47, −0.77 | −0.11, −0.22 | 0.50, 0.59 | (0.53,1.47), (0.23,1.77) |
| TK n=2 zz† − aa† | 1 | 0.04, 0 | −1 | −1/3 | 0.660 | (0.020, 2.02) |
| CP counterexample τ = .05 | 0.005 | 0.87, 1.19 | −6e-4 | ≈ 0 | 0.05 | (1.87, 2.19) |

- Every equality case (spin-flip/qubit, skew, K₄, ABSORPTION §1) lies in the **even** case with λ_max(𝒫) = 2/3 exactly and |γ| = 1. So FO1-on-span is tight exactly at SC-tight points.
- Several families have γ = −ρ exactly: raw c = 0 and t = s₂², i.e. the (BP)/(WC) saturation t = min s_k².

## 6. Numerics [numerical]

All searches use complex frames, with final slice residual ≤ 7e-11 (relative to s₂²), at n = 3, 4, 5 (`psearch.py`, `esearch.py`, `slsqp.py`; logs in `logs/`).

1. **DCP minimum** (min λ_min(M)/tr M).
   - Ratio windows s₂/s₁ ∈ [0,0.01], [0,0.03], [0,0.1], [0.1,0.3], [0.3,1] at n = 3 (4 starts each). At n = 4: windows [0,0.03], [0,0.1], [0.1,0.5] (random starts), plus 7 example seeds at noise 0.3. At n = 5: skew and PV seeds, and random starts with s₂/s₁ ≤ 0.1.
   - Seeds: CP counterexample, skew, K₄, 𝔽₃, ABSORPTION §1, thick families, PV.
   - **Minimum = 0 in every window.** No value below −1e-6 appeared in about 90 runs. Some seeded runs stopped at local minima (e.g. eig/tr = 1/3).
   - At ρ < 1 the minimisers are degenerate "H₁ = 0" points: both dyads individually on the slice, β₁ = β₂ = 0, |γ| = 1, null vector D₁ + e^{iθ}D₂, with S₁/S ∈ (1, 1.6), **not** SC-tight. So the earlier claim "DCP is tight only at SC-tight points" is false. The extra zeros are the Theorem A equality cases.
   - At ρ = 1 the minimisers are SC-tight.
2. **max |γ| = 1 and min Re γ = −1** in every run (n = 3 all windows; n = 4 seeded). This supports **G1**.
   - Odd-case near-maximisers (from the 𝔽₃ seed) have H₁ ≈ 0.23–0.33 and |γ| → 1 with β → 0, consistent with Theorem A's bound √((1−β₁)(1−β₂)).
3. **Even case forced** (`esearch.py`). Each search constrains the case by a penalty H₂ = H₁/ρ² ≤ −δ, at n = 3 (3 starts per cell) and n = 4 (cross-checks).
   - Three objectives were used: min λ_min(M)/tr M (dcp), max λ_max(𝒫) (fo1), and min λ_min(M_A) (ma). All three land on the **same** extremal point. The constraint is active there (H₂ = −δ), with β₁ ≈ β₂ ≈ 0.

   | δ | s₂/s₁ window (optimum at upper edge) | min λ_min(M)/tr M | max λ_max(𝒫) | \|γ\| |
   |---|---|---|---|---|
   | 0.05 | ≤ 0.03 | 0.0184 | 0.6624 | 0.963 |
   | 0.05 | ≤ 0.1 (n = 3 and n = 4: identical to 6 digits) | 0.015934 | 0.66290 | 0.968 |
   | 0.05 | ≤ 0.5 | 0.00512 | 0.66539 | 0.990 |
   | 0.1 (n = 4) | [0.3, 0.7] | 0.00432 | 0.66540 | 0.991 |
   | 0.3 | ≤ 0.03 / ≤ 0.1 | 0.164 / 0.149 | 0.609 / 0.613 | 0.67 / 0.70 |
   | any | [0.5, 1] | 0 (at s₁ = s₂, SC-tight, H₂ ≈ −0.16) | 2/3 | 1 |

   - So in the even case FO1-on-span holds with strict slack whenever s₂ < s₁, and M_A ⪰ 0 always. The (−H₁)vvᵀ term was never needed [numerical].
   - The slack closes only as H₁ → 0⁻ or at s₁ = s₂ (the SC-equality families).
4. **ρ → 0 limit problem** (`limit0.py`). D₁ is a rank-one slice operator and D₂ ranges over orthonormal frames, without the tangent condition. The value max[|γ|² − (1+β₁)(1+β₂)] = 0 is attained at a = 1, β = 0, |γ| = 1 (n = 2, 3). So **no ρ₀ threshold**, unlike CP: DCP's ρ → 0 limit is itself a valid inequality.

## 7. Summary of status

- **[proved]** the exact sector reduction; DCP in the odd case (H₁ ≥ 0), together with |γ| ≤ 1 and the product-case-type bound there; DCP whenever λ_max(𝒫) ≤ 2/3, or h₁ + g₁ ≤ 2/3; FO1 ⇒ DCP ⇒ SC.
- **[proved]** Gram/slice/rank-one data cannot give the even case (pseudomoment).
- **[numerical]** DCP holds with minimum exactly 0 for all ratios at n = 3, 4, 5. Its zeros are the SC-tight points and the H₁ = 0, β = 0, |γ| = 1 points. There is no ρ₀.
- **[conjecture]** G1: |γ| ≤ 1 on the slice. Also "FO1 on spans of singular dyads", which is the only missing ingredient for DCP.

## Files
- **Libraries.** `cplib.py` and `verify.py` (copied from agentCP, unmodified); `dlib.py` (sectors, Q via sectors, DCP block, sector weights, pencil data).
- **Identity checks.** `check_reform.py`, `check_H.py`, `check_thm.py`, `secex.py`.
- **Examples.** `examples.py`; the CP counterexample comes via `exact_cex.py` and `exact_cex_float.py` (copied).
- **Searches.** `psearch.py` (penalty, ratio windows, seeds), `esearch.py` (even case forced), `slsqp.py` and `alsearch.py` (fixed-ratio constrained; slow), `dsearch.py` and `gsearch.py` (early versions; poor convergence at fixed ratio, results not used), `limit0.py`.
- **Logs and points.** `logs/*.log`, `pts/*.pt`.
