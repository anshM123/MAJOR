# LAGCHECK: proof check of DERIVATIONS_SUMMARY.md, Sections 1 and 2

Scope: the vacuum localised capacity theorem (§1), and its variable-curvature extension (§2). The main job was the two unverified claims in §2(C). This is a correctness check, not a referee report. Lemma 2 (perimeter uncrossing, residual length, existence of the max-flow calibration) and the Euler-characteristic bound −χ(C) ≤ 2g−2+n were taken from the summary and from `../matter/MATTER.md`. I did not re-derive them.

Notation: r₀ = arsinh 1, so sinh r₀ = 1, cosh r₀ = √2, cosh 2r₀ = 3. For two boundary lifts A, B with common perpendicular σ of length d < 2r₀, write k = sinh(d/2) and b = −log k. Parametrise A(t) and B(s) by arclength from their feet. Set r_A(t) = dist(A(t), B), v_A = arccosh(sinh r_A / sinh d) and λ_A(t) = |t| − v_A(t). Define r_B, v_B, λ_B the same way. I_A = [t₋, t₊], and B(s±) is the projection of A(t±) onto B. Set V = arccosh(2√2 / sinh d), the hyperbolic half-length of I_A, and D(u) = dist(A(u), B(u)).

## 0. Verdict

| Item | Status |
|---|---|
| §1 vacuum theorem T − (85+40√2)D ≤ 2π(2g−2+n) | **Correct.** Every formula and constant reproduces. No constant is wrong, though several are loose. One phrase needs rewording (see 1.6). |
| §2(C)(i): \|I_A\| ≤ 14√b + λ₊ + λ₋ | **True as stated.** Proved below with 10.97√b in place of 14√b. With A's own lags it is an exact identity, with 2V ≤ 3.92√b. |
| §2(C)(ii): Δ_γ(u) ≥ 2b + λ₊ + λ₋, u = b + ½log(4/b) + 12 | **True as stated.** Proved below. The additive constant 12 can be lowered to 7.17. |
| §2(A) long case, §2(B) strong case, Jacobi integral (√2 − 1), global sum < 2500 | **Correct.** In (B), "Fermi comparison" must mean the chart about the common perpendicular. A chart about A alone fails for b ∈ [1, 1.04]. |
| **Theorem** T − 2501 D ≤ 2π(2g−2+n) + √2·8πG∫_{C₀}ρ | **Proved**, assuming: complete metric; −1 ≤ κ ≤ 0 on the whole surface (κ < 0 is used only so that common perpendiculars exist); geodesic-boundary core; Lemma 2. The matter coefficient √2 is sharp for this method. K = 2501 is valid; a recount gives about 409. |

Nothing had to be weakened. Specifically:
- There is no counterexample.
- There is no need for a worse matter coefficient λ.
- There is no need to keep matter away from the collars.

## 1. Vacuum theorem (§1). Script: `vacuum_checks.py`, log in `vacuum_checks.log`

| # | Claim | Check | Result |
|---|---|---|---|
| 1.1 | Bisector: tanh r_d(t) = tanh(d/2) cosh t | Hyperboloid model; solve dist(P, A) = dist(P, B) along the normal | ✔ error 5e-13. The bisector of two ultraparallel lines is the line perpendicular to σ at its midpoint; this is the Lambert-quadrilateral formula. |
| 1.2 | w(b) = arsinh √((e^{2b}−1)/2) | Root of r_d(w) = r₀ | ✔ error 4e-13 |
| 1.3 | L(b) ≤ 2w(1 − e^{−b}), O(b^{3/2}) | Quadrature, plus an exact closed form (below) | ✔ max L/bound = 0.924 |
| 1.4 | p_b ≤ 2√b (b ≤ 1); p_b ≤ 2 (b ≥ 1) | Grid b ∈ [1e-8, 60] | ✔ Actual sup p_b/√b = 0.818 and sup p_b = 0.993 |
| 1.5 | Four-point Δ_γ(u) ≥ 4[u − arsinh(k cosh u)] → 4b; Δ(u_b) ≥ 2b | Distances checked to 2e-15; inequality checked in 90-digit arithmetic for b ∈ [1e-30, 100]; analytic proof below | ✔ The bound is tight as b → 0: Δ(u_b)/(2b) = 1 + 1.5b + … |
| 1.6 | Deficiency ∫_{∂_i∪∂_j} δ ≤ d_ij; orientation; same-label | Linear programme over 1-Lipschitz potentials on the 4 points | ✔ Needs anti-parallel strands, which holds. "Same-label" must be reworded. |
| 1.7 | Basmajian shadows disjoint; half-length log coth(d/2) ≥ ½ log 2 | Projection of B(±∞) onto A | ✔ error 1e-14. s_b = b + ½ log(1 + e^{−2b}). |
| 1.8 | Multiplicities 3 (strong), 7 + j (weak) | Packing count ⌊u_max/s_min⌋ + 1 | ✔ True values: 2 (strong) and 3, 4, 5, … = j + 3 (weak). The claims are safe upper bounds. |
| 1.9 | K = 6 + Σ 2(7+j)2^{−j/2} = 42 + 20√2; 1 + 2K = 85 + 40√2 | Sum | ✔ 70.2843 and 141.5685. The corollary's 71 ≥ (1+2K)/2 = 70.78 ✔. |

**Exact one-sided loss (1.3).** Using ∫ sinh(artanh(tanh q cosh t)) dt = arcsin(sinh t sinh q),

L(b) = 2w − 2 arcsin √((1 − e^{−2b})/2) = (4/3) b^{3/2} + O(b^{5/2}).

**Proof that Δ(u_b) ≥ 2b (1.5).**
- Use arsinh x ≤ log 2x + 1/(4x²) and log 2k cosh u = −b + u + log(1 + e^{−2u}).
- Together these give u − arsinh(k cosh u) ≥ b − e^{−2u}(1 + e^{2b}).
- With e^{−2u_b} = e^{−2b} min(b,1)/4, this is ≥ b − min(b,1)/2 ≥ b/2. ∎

**Orientation and the four-point bound (1.6).** Two strands bounding a common strip of C̃ are anti-parallel. They are anti-parallel as ∂C, and also in the calibration orientation, since both strands carry the orientation of ∂W.
- Then the window deficiency is 4u − [f(A(u)) − f(B(u))] − [f(B(−u)) − f(A(−u))] ≥ 4u − D₊ − D₋.
- The linear programme confirms that sup over 1-Lipschitz f equals min(4u, D₊ + D₋). So the four-point bound is the best possible from these four points.
- With parallel orientation the supremum is 4u, so the bound is empty.
- The geodesic between A(u) and B(u) lies in C̃, which is convex, so f is 1-Lipschitz along it.

**"Same-label collisions have zero deficiency" should read "same-label collisions do not occur".**
- The singleton calibration ω_i has δ ≡ 0 on γ_i, because ∫_{γ_i} ω_i = h_i = ℓ(γ_i).
- The four-point bound then forces 0 ≥ 4[u − arsinh(k cosh u)] for every u. Hence k ≥ 1, so two lifts of ∂_iC always satisfy d ≥ 2r₀ and cause no loss.
- Independent test: pairs of pants (x, y, z) with x ≤ y + z, using the pentagon relations cosh(y/2) = sinh(η/2) sinh p and cosh(z/2) = sinh(η/2) sinh(x/2 − p).
  - In 20000 random pants the x-to-x orthogeodesic always had η ≥ 2r₀, with minimum 1.76378 against 2r₀ = 1.76275.
  - In the limit x = y + z → ∞, η → 2r₀ exactly.
- MATTER.md's surgery bound (d ≥ log 3) is weaker but consistent with this.
- The same argument works in variable curvature, by comparison fact F1 below.

**Multiplicity (1.8).**
- Strong windows have half-length u_b = b + log 2. The disjoint shadow cores have half-length s_b ≥ b + ½ log(1 + e^{−2b}).
- So x lies within log 2 of every core whose window contains x. The cores have length > 2.12 > 2 log 2, so at most 2 can meet the interval [x − log 2, x + log 2].
- Weak class j: u_max ≤ 2^{−j} + ½(j+3) log 2 and s_min ≥ ½ log 2, giving count ≤ j + 3 ≤ 7 + j.

**Optional sharpening.** With the exact counts and the exact sup of p_b per class, 1 + 2K = 29.3 instead of 141.6. This is not needed.

## 2. Variable curvature (§2)

**Setting.** The universal cover is Hadamard with −1 ≤ κ ≤ 0. In Fermi coordinates about any geodesic γ the metric is dρ² + G²dσ², with G(σ,0) = 1, G_ρ(σ,0) = 0 and G_ρρ = −κG. This gives:
- G is convex in ρ with G ≥ 1 (from κ ≤ 0).
- G_ρ/G ≤ tanh ρ, hence G ≤ cosh ρ (from κ ≥ −1, by Riccati/Sturm comparison).

The second fact makes every coordinate curve no longer than in the hyperbolic model. So **true distance ≤ hyperbolic distance between the same Fermi coordinates**.

**Three comparison facts.**
- **F1 (chart about σ).** In Fermi coordinates about the common perpendicular, A = {x = 0} and B = {x = d}. So dist(A(s), B(t)) ≤ d_ℍ, where cosh d_ℍ = cosh s cosh t cosh d − sinh s sinh t. In particular
  D(u) ≤ 2 arsinh(k cosh u) for all u.
  Hence the vacuum four-point bound Δ(u) ≥ 4[u − arsinh(k cosh u)] holds verbatim. So do the exclusion of same-label collisions and case (B).
- **F2 (chart about B; the lag ODE).** Write A(t) = (σ(t), r(t)) with r = r_A. Then r'' = (G_ρ/G)(1 − r'²) ≤ tanh r (1 − r'²). So (1 − r'²) cosh² r is nondecreasing, which gives 1 − r'² ≥ cosh²d / cosh²r, v_A' ≤ 1 and λ_A ≥ 0 nondecreasing. This is the summary's computation, and it is correct.
- **F3 (projection speed).** σ' = √(1 − r'²)/G lies in [cosh d / cosh² r, 1]. Let σ_ℍ(v) be the hyperbolic projection parameter, with σ_ℍ' = cosh d / cosh² r_ℍ(v) (from Clairaut). Then, because v' ≤ 1,
  σ(t) ≥ ∫₀^t σ_ℍ'(v(τ)) dτ ≥ ∫₀^t σ_ℍ'(v) v' dτ = σ_ℍ(v(t)).
  - Letting t → ∞ shows the shadow of A on B contains [−s_b, s_b], with s_b = log coth(d/2).
  - Shadows of distinct boundary lifts are disjoint in any Hadamard surface: a normal ray that crosses B cannot reach a lift on the far side, by convexity of C̃.

**Lemma 1 (cross distance).** For u ≥ 0 and v = v_A(u),

D(u) ≤ u + φ(v),   with φ(v) = 2 arsinh(k cosh v) − v.

The same holds with v_B in place of v_A, using the chart about A.

*Proof.*
1. In the chart about B, B(u) = (u, 0) and A(u) = (σ(u), r(u)), with r(u) = r_ℍ(v).
2. By F3 and σ' ≤ 1, 0 ≤ u − σ(u) ≤ u − σ_ℍ(v).
3. The comparison gives cosh D ≤ cosh r cosh(u − σ) ≤ cosh r_ℍ(v) cosh(u − σ_ℍ(v)).
4. The right-hand side is cosh d_ℍ(B_ℍ(u), A_ℍ(v)), and d_ℍ(B_ℍ(u), A_ℍ(v)) ≤ (u − v) + d_ℍ(B_ℍ(v), A_ℍ(v)) = u − v + 2 arsinh(k cosh v). ∎

φ is convex, since (arsinh(k cosh v))'' = k(1+k²) cosh v/(1 + k²cosh²v)^{3/2} > 0.

### 2.1 Claim (ii): proof

Case (C) setting: 0 < b < 1 and |I_A| < 8r₀. Since 0 ∈ I_A, 0 < t₊ < 8r₀. Let λ₊ = λ_A(t₊) ∈ [0, 8r₀) and u = b + ½ log(4/b) + 12 > t₊.

1. By monotonicity λ_A(u) ≥ λ₊, so v_A(u) ∈ [0, w] with w := u − λ₊.
2. By Lemma 1 and convexity of φ, D(u) ≤ u + max(φ(0), φ(w)).
3. Bound φ(w). We have w > b + ½ log(4/b) + (12 − 8r₀). Since arsinh(k cosh w) ≤ w − b + e^{−2w}(1 + e^{2b}),
   φ(w) ≤ w − 2b + 2e^{−2w}(1 + e^{2b}) ≤ w − 2b + e^{−9.9}·b < w − b.
4. Bound φ(0). φ(0) = d < 2r₀ < log 2 + 4.9 < w − b.
5. Hence D(u) ≤ 2u − b − λ₊. Likewise D(−u) ≤ 2u − b − λ_A(t₋).
6. The four-point bound then gives **Δ_γ(u) ≥ 4u − D(u) − D(−u) ≥ 2b + λ_A(t₊) + λ_A(t₋)**. ∎

The same proof works with the B-lags at the projections, λ_B(s±), which is the literal reading of the claim:
- Use Lemma 1 in the chart about A.
- s₊ = σ(t₊) ≤ t₊ < u, so λ_B(u) ≥ λ_B(s₊).
- λ_B(s₊) ≤ s₊ < 8r₀.

The constant 12 is safe. The proof needs only c₀ ≥ 7.17 (`constants_sec2.py`).

### 2.2 Claim (i): proof

**(i-A) identity.** r_A(t±) = 2r₀ gives v_A(t±) = V, so |t±| = V + λ_A(t±). Hence

|I_A| = 2V + λ_A(t₊) + λ_A(t₋),   with 2V ≤ 3.92√b on (0, 1), and 2V/√b → 2√3.

This form already closes the chain with (ii).

**(i-B) literal form, with the lags of B at the projections s± of t±.**

*Lemma 2 (projection lag).* For 0 ≤ t ≤ t₊,

0 ≤ t − σ(t) ≤ E_b := 2r₀ artanh ε_b + ε_b(2r₀ − d),   where ε_b² = 1 − cosh²d/9.

*Proof.*
1. Pointwise: 1 − σ' = 1 − √(1 − r'²)/G ≤ (1 − 1/G) + r'².
2. Convexity of G gives G − 1 ≤ rG_ρ. So 1 − 1/G ≤ r G_ρ/G = r r''/(1 − r'²).
3. On [0, t₊] we have r ≤ 2r₀ and 0 ≤ r' ≤ r'(t₊) ≤ ε_b (by F2). Therefore
   ∫(1 − σ') ≤ 2r₀ artanh r'(t₊) + ε_b(r(t₊) − d). ∎

Also t₊ − s₊ ≤ d + 2r₀, by the triangle inequality.

Since r_B(s₊) ≤ dist(B(s₊), A(t₊)) = 2r₀, we have v_B(s₊) ≤ V. Hence λ_B(s₊) = s₊ − v_B(s₊) ≥ λ_A(t₊) − min(E_b, d + 2r₀), and so

|I_A| ≤ c(b) + λ_B(s₊) + λ_B(s₋),   c(b) = 2V + 2 min(E_b, d + 2r₀) ≤ **10.97√b** < 14√b. ∎

(The maximum of c(b)/√b occurs at b ≈ 0.61. A cruder ∫ r r''/(1−r'²) ≤ 2r₀ ε/(1−ε²) gives 14.47√b, which would just miss 14√b.)

### 2.3 Rest of case (C)

L_A ≤ (1 − e^{−b})|I_A| ≤ (1 − e^{−b})(2V + λ₊ + λ₋), and Δ ≥ 2b + λ₊ + λ₋. So

L_A ≤ (1 − e^{−b}) max(V/b, 1) Δ ≤ √3 √b Δ.

This is stronger than the claimed 8√b Δ. The claimed chain 14b^{3/2} + b(λ₊ + λ₋) ≤ 8√b Δ is also correct.

### 2.4 Cases (A) and (B)

**Case (A).** Perpendiculars from A to B do not cross, so the projections Q± run against B's orientation. The four-point argument with P±Q± (each of length ≤ 2r₀) gives Δ_A ≥ |I_A| + |Q₊Q₋| − 4r₀ ≥ |I_A|/2. Also L_A ≤ |I_A|. Hence L_A ≤ 2Δ_A ✔.

**Case (B).**
- F1 gives Δ(u_b) ≥ 4[u_b − arsinh(k cosh u_b)] ≥ 2b with u_b = b + log 2, and L_A ≤ |I_A| < 8r₀ ≤ 8b ≤ 4Δ ✔.
- Caveat: Lemma 1 alone (chart about A or B) gives only D ≤ u + max(d, φ(u)). Since d = 2 arsinh(e^{−b}) > log 2 for b < 1.0397, that route fails just above b = 1. Use the chart about σ, as MATTER.md does.

### 2.5 Global sum

Per point x of a lift A, count the windows by partner B. Shadows are disjoint, and each contains its core [c_B ± s_b].

| Window type | Location | Count per point | Weight |
|---|---|---|---|
| A-side long | I_A ⊂ Sh(B) ⊕ 2r₀ (CAT(0) Pythagoras) | ≤ 7 | 2 |
| B-side long | Lies inside Sh(B) | ≤ 1 | 2 |
| Strong | [c ± (b + log 2)] | ≤ 2 per side | 4 |
| Weak class j | [c ± u] | n_j = 21, 28, 34, 38, 40, … ≤ 42 + j | 8√b per side |

- With the claimed weights: weighted multiplicity ≤ 32 + 16 Σ n_j 2^{−j/2} = 1767.
- The summary's own bound 56 + 16 Σ(42+j)2^{−j/2} = 2482.2 < 2500 is also correct.
- With the case-C weight √3√b from 2.3 the recount gives 408. So T − 409 D would hold.

### 2.6 Matter term (`jacobi_matter.py`)

- The identity ∫₀^R J = sinh R − ∫₀^R [cosh(R − s) − 1] m J ds holds, with numerical error 1e-8.
- The inequality with coefficient √2 − 1 holds for R ≤ r₀: 3000 random profiles, 0 violations, maximum ratio observed 0.19.
- The coefficient is sharp: a flat layer at the boundary of width 0.001 gives ratio 0.4137 against √2 − 1 = 0.4142.
- Together with A(C) = −2πχ(C) + M(C) this gives total matter coefficient 1 + (√2 − 1) = √2 ✔.

## 3. Numerical tests (`varcurv_lib.py`, `lag_analyze.py`, `run_tests.py`, `summarize.py`)

**Method.** Each metric is written exactly in Fermi coordinates about σ: g = dy² + G(x,y)²dx², with m = 1 + κ ∈ [0, 1] prescribed.
- G comes from the Riccati equation, solved by RK4 on a grid with h_y = 0.01, h_x = 0.02, |y| ≤ 21.
- Geodesics follow x' = sin α e^{−H}, y' = cos α, α' = −H_y sin α (H = log G), integrated by RK4 in numba.
- r_A, r_B and D(u) are computed as well-conditioned two-point problems. r_A and r_B use perpendiculars stopped at a prescribed height. D uses the lowest point of the connecting geodesic.
- Accuracy against closed hyperbolic formulas is ≤ 5e-10.

**Families** (2100 metrics, b log-uniform on [1e-3, 1) for 80% of draws, uniform on [1, 3] otherwise):
- `hyp`: hyperbolic.
- `rev`: κ = κ(y). These are x-translation invariant; quotients are surfaces of revolution with profile G(y).
- `flatcore`: nearly flat band around σ, which produces large lags.
- `xonly`: κ = κ(x).
- `bumps`: random Gaussian bumps.
- `patch`: asymmetric flat patches hugging A or B.
- `field`: smooth random Fourier fields.

Case counts: C 1653, A 266, B 181.

| Quantity (case C unless stated) | Worst value found |
|---|---|
| (i) literal: 14√b + λ_B(s₊) + λ_B(s₋) − \|I_A\| | +0.29 (with 10.97√b: +0.19) |
| (ii): Δ(u) − (2b + λ_A(t₊) + λ_A(t₋)); same with λ_B(s±) | +2.1e-3 (hyperbolic, b = 1e-3; equality would be 2b) |
| Δ/(2b + λ₊ + λ₋) | ≥ 2.000. Empirically even Δ ≥ 2(2b + λ₊ + λ₋), which is not proved. |
| Lemma 2: min(E_b, d + 2r₀) − (t₊ − s₊) | +0.050 |
| Identity \|I_A\| = 2V + λ_A(t₊) + λ_A(t₋) | 4e-16 |
| Weight L/(√b Δ) | 0.577 (claim 8, proof √3) |
| Smallest u with Δ(u) ≥ 2b + λ₊ + λ₋ | ≤ 4.13 (claim uses u ≥ 12) |
| F1, Lemma 1 (both charts), shadow ≥ log coth(d/2) (all cases) | slack ≥ +2.6e-10 (equality holds in ℍ) |
| λ_A ≥ 0 and nondecreasing | true on all grids |
| Case (B): Δ(u_b) − 2b; L/Δ | ≥ +1.18; ≤ 0.67 (claim 4) |
| Largest lags reached in case C | λ_A sum 4.77, \|I_A\| up to 6.93 |

**Adversarial search** (`search_i_literal.py`, 1800 patch metrics aimed at λ_A ≫ λ_B): 0 violations of (i).

**Resolved numerical artefacts.**
- An earlier `rev` family had a jump in κ at y = 0. Its 1e-6 "non-monotone λ" shrank with the grid spacing under refinement (−2.8e-6 → −1.3e-7 as h_y went from 0.01 to 0.00125), so the family was smoothed.
- Flat strips needed special-case solvers. The 4 earlier solver failures were fixed and rerun.

## 4. Summary: proved, tested, open

**Proved (analytically, here).**
- The vacuum theorem with 85 + 40√2. All steps check.
- Claims (i) (literal, constant 10.97 ≤ 14) and (ii) (constant 12, with 7.17 sufficient), via F1–F3, Lemma 1 and Lemma 2.
- Cases (A) and (B).
- Exclusion of same-label collisions.
- Shadow disjointness and half-length.
- Global multiplicity < 2500.
- Matter coefficient √2.

Hence **T − 2501 D ≤ 2π(2g−2+n) + √2·8πG∫_{C₀}ρ** under these hypotheses:
- a complete metric;
- −1 ≤ κ ≤ 0 on all of Σ, because the comparison paths in the universal cover can leave C̃₀ (into W-region and funnel lifts);
- a geodesic-boundary core;
- κ < 0 on the core, for existence of common perpendiculars.

**Tested numerically.** Everything in the table in Section 3, plus every vacuum formula in Section 1.

**Not rechecked here (taken as given).** Lemma 2 of the summary:
- the uncrossing that makes the W_i disjoint, with 2b_ij ≤ d_ij;
- existence of a closed 1-form with |ω| ≤ 1 and Lipschitz primitives that realises E(ij);
- −χ(C) ≤ 2g − 2 + n (verified in MATTER.md).

**Open or optional.**
- Δ ≥ 2(2b + λ₊ + λ₋) holds in all tests but is unproved.
- The constants are far from optimal: about 29 in vacuum and about 409 with matter.

## Files

| File | Contents |
|---|---|
| `vacuum_checks.py` → `vacuum_checks.log` | §1 |
| `constants_sec2.py` → `constants_sec2.log` | c(b), c₀, weight, multiplicities for §2 |
| `jacobi_matter.py` → `jacobi_matter.log` | Matter coefficient |
| `varcurv_lib.py` | Metric and geodesic library |
| `lag_analyze.py` | Per-metric analysis |
| `run_tests.py` | Run as `python3 run_tests.py 2100 1000` (about 5 min on 4 cores); writes `run_tests_1000.json` |
| `summarize.py` | Writes `summary_main.log` |
| `search_i_literal.py` | Run as `python3 search_i_literal.py SEED N`; writes `search_i_literal_seed*.log/json` |
