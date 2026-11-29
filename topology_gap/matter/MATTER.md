# Matter extension of the topology-gap paper: verification and sharpening

Units: L_AdS = 1, q := 8πGρ, κ := √(1 − sup q), c = 3/(2G), so 1/(8πG) = c/(12π).
Scripts in this folder:
- `check_a_dust.py`: symbolic Einstein–dust check.
- `collars.py`: comparison-geometry collision radii.
- `bounds_energy.py`: rescaling band, hexagon test, q_min table, energies.

Context read: Theorem 1 (pp. 1–3) and Methods J, Theorem 11 and Corollaries 12–13 (pp. 16–19) of `../wormhole_topology_gap_v2.pdf`.

## 1(a) Einstein–dust solutions — VERIFIED

I took ds² = −dt² + cos²t·e^{2φ(x,y)}(dx² + dy²) with general φ and computed the curvature symbolically.

- **Field equations.** G_ab − g_ab − (1 + K_h)/cos²t · u_a u_b = 0 identically, with u = ∂_t and K_h = −e^{−2φ}Δφ. So 8πGρ = (1 + K_h)/cos²t.
- **Constraint.** At t = 0 this is the Hamiltonian constraint K = −1 + 8πGρ. The slice is totally geodesic (∂_t cos²t = 0).
- **Dust.** Γ^i_tt = 0 and ∇·(ρu) = 0, so the dust is geodesic and conserved.
- **Sign conditions.** ρ ≥ 0 ⇔ K_h ≥ −1. The condition K_h < 0 is not needed by the field equations. It is used later: K ≤ 0 makes the universal cover a Hadamard surface, and the funnels/cuffs need it.
- **Vacuum regions.** Where K_h = −1, the equations reduce to G − g = 0. In 3D this means constant curvature −1, i.e. locally AdS3.
- **Cauchy property.** With dτ = dt/cos t (τ ∈ ℝ), ds² = cos²t(−dτ² + h) is conformally ultrastatic. The Fuchsian patch t ∈ (−π/2, π/2) is therefore globally hyperbolic, with every slice Cauchy, **iff h is complete**. Add "complete" to the hypothesis.
- **BTZ matching.** If K_h = −1 on the funnel side of each cuff geodesic (on Σ_+), then D(Σ_+) is exactly the vacuum BTZ exterior, with bifurcation surface = cuff.
- **Dust and singularity are hidden.** For p ∈ D⁺(Σ_core), a causal curve from p to a point of D(Σ_+) would yield a past-inextendible curve through D(Σ_+) that meets Σ_core, which is impossible. So the dust and its crunch (ρ ∝ sec²t → ∞ at t = ±π/2 wherever K_h > −1) lie inside the black/white-hole region.
- **Caveat.** If the dust extends outside the cuff, the exterior is BTZ only beyond the dust band. The event horizon then need not coincide with the cuff, although RT is unaffected.

## 1(b) Entropy rescaling — CORRECT IN SUBSTANCE; the wording needs repair

Scaling h₀ → s²h₀ multiplies every length by s and gives K = −1/s².

**Version A: exterior-side band (exact).** Keep the core exactly s²h₀. Put the transition K: −1/s² → −1 in a band of width W on the funnel side.
- Then f'' = −K f > 0, so equidistant circles grow outward.
- Radial projection onto the cuff is length non-increasing, so no minimal cut enters the funnel. All cuts are exactly s times the original.
- K ∈ [−1, −1/s²] throughout, so sup q = 1 − 1/s² exactly.
- Cost: dust sits outside the horizon in the band. The asymptotic BTZ horizon parameter is L_∞/H = 1.0000, 1.0038, 1.044, 1.57 for W = 0.01, 0.3, 1, 3 (s = 2). It tends to 1 as W → 0, and no log cutoff is needed.

**Version B: core-side correction ("collars corrected to −1", vacuum exterior).** This cannot be done while keeping K ≤ −1/s² everywhere.
- In the phase plane, (f')²(f) = ∫ −K·2f df. Making the curvature more negative near the cuff makes f'(f) strictly larger than in the old metric, so the collar can never re-match the untouched core (Sturm comparison).
- Re-matching needs a compensating zone with −K < 1/s², i.e. q > 1 − 1/s². By the identity η(f₂² − f_a²) = (1 − s⁻²)(f_a² − f₀²), the excess η → 0 as the vacuum layer thins. So sup q = 1 − H_c²/H² + η holds for every η > 0, but not exactly.
- The modified annulus is radially compressed, since dr = df/f' is smaller. Curves entering it are therefore **shortened**, so the literal claim "never shortens any competing cut" is false.
- This is harmless. The tight H_c competitors (the tetrahedral systoles) stay outside the scaled collar, at distance ≥ s·arsinh(1/sinh(H_c/2)) = 0.604s. Non-geodesic curves that dip into the band have slack of order their depth, which exceeds the O(η) compression.
- K ∈ [−1, 0) is kept.

**Verdict on (b).** q = 1 − H_c²/H² is attained exactly with exterior dust, and as an infimum with vacuum exteriors. Check: σ(H_c) − 2H_c = 0 to machine precision, so scaled ties are allowed.

## 1(c) Matter-capacity inequality — TRUE; proof ingredients need repair

Statement: (T − J)₊/4 ≤ 2π(2g + n − 2) + 8πG∫_C ρ.

**Euler-characteristic step: correct.**
- area(C) = −2πχ(C) + ∫_C q holds by Gauss–Bonnet with geodesic boundary.
- χ(C) = χ(core) − Σχ(W_i). Components of W_i are not discs (Gauss–Bonnet with K < 0), so χ(W_i) ≤ 0 and −χ(C) ≤ 2g + n − 2.
- Shared frontier components have length ≤ J_ij/2, so ℓ(∂C) ≥ T − ΣJ_ij.
- Half-collars of radius r have area ≥ ℓ·r because f ≥ 1 when K ≤ 0.

**Surgery with t = 5/8, d < 1/2: correct numerically, but the stated route has a gap.**
- The connector bound used is the "Saccheri" distance between ã(t) and b̃(t).
- A Toponogov hinge chain does not give that bound directly: the third side of the second hinge is not monotone in the side length, and the angle bound points the wrong way.
- **Fix (rigorous).** Work in the universal cover, which is Hadamard. Take Fermi coordinates (x, y) about the common perpendicular, with metric dy² + G²dx². Then ã = {x = 0} and b̃ = {x = d}, and K ≥ −1 gives G ≤ cosh y.
- So every true distance is at most the model hyperbolic distance between the same coordinates: D(s, t) ≤ D_hyp, where cosh D_hyp = cosh s cosh t cosh d − sinh s sinh t.
- At s = t = 5/8, d = 1/2: D ≤ 0.5982, so the saving is 4t − 2D = 1.304 > 1 ≥ J_ij. (The even cruder bound D ≤ d·cosh t gives a saving of 1.298.)
- Convexity of C̃ keeps the connector in C. This needs both cuffs ≥ 2t = 5/4.

**Short cuffs need a collar lemma.**
- **Buser–Rodríguez applies.** Buser and Rodríguez, "Toponogov comparison and the collar theorem for complete surfaces" ([arXiv:2507.00104](https://arxiv.org/html/2507.00104v1)), treats complete surfaces with curvature bounded *below* (K ≥ −k²), tori excluded. Our case, K ∈ [−1, 0), is complete and has χ < 0, so the hypotheses hold. I did not read its exact width formula.
- **Independent proof.** In Fermi coordinates about ã, a geodesic tangent to {y = d} satisfies dθ/ds = (G_y/G)cos θ with G_y/G ≤ tanh y. So cos θ ≥ cosh d/cosh y, and its x-range is ≥ 2·arsinh(1/sinh d). This was checked numerically.
- Disjointness from its T_a-translate forces the x-range to be ≤ a. Hence **dist(a, b) ≥ w(a) = arsinh(1/sinh(a/2))** for every simple closed geodesic b disjoint from a, including a second lift of a.
- Note that the hyperbolic collar estimate survives under a *lower* curvature bound.
- w(5/4) = 1.195 > 1/2, which covers the cuffs shorter than 5/4.

**Returning-arc case.**
- Take an arc of length d from cuff c to itself, splitting c into u and c − u.
- One connector per pants loop gives a ≤ u − s − t + D(s, t), and similarly for b.
- Singleton minimality a + b ≥ c forces g(u/2) + g((c − u)/2) ≤ 0, where g(s) = 2s − 2·arsinh(sinh(d/2)cosh s).
- Combined with d ≥ w(c), the worst case over u and c gives a collision radius **r ≥ 0.396**.
- In the u → 0 limit with long c, the bound is r ≥ log(3)/2 = 0.549.

**Collision radii from `collars.py`.**

| Case | Bound on collision radius r |
|---|---|
| Joining, J = 0 | ≥ 0.560 |
| Joining, J ≤ 1 | ≥ 0.452 |
| Returning, worst case over u and c | ≥ 0.396 |
| Returning, u → 0, long c | ≥ log(3)/2 = 0.549 |

So the universal collision radius is r_* ≈ 0.396 > 1/4, and **radius 1/4 is justified**.

**Corollary for the star.** g ≥ (1 − q)H/(4π) − 1 follows correctly: ∫_C q ≤ q·area(C) and area(C) ≤ 4π(g + 1)/(1 − q).

**Schwarz-lemma comparison: correct.** It uses Yau's Schwarz lemma with complete domain metrics:
- K_h ≥ −1 ⇒ h_hyp ≤ h.
- K(κ²h) ≤ −1 ⇒ κ²h ≤ h_hyp.

Here h_hyp is the Poincaré metric of the conformal class, which is convex-cocompact with four funnels. Cut classes are metric-independent, so M_hyp ≤ M and P_hyp ≥ κP. Palesi's bound plus unequal-cuff monotonicity then give √(1 − q)·P ≤ σ(M).

Three caveats:
- q is the sup over the whole Σ, funnels included.
- The bound only gives q_min ≥ 1 − σ²/(4H²) → 5/9, because M_hyp can be as large as H.
- The list in the task omits the Palesi-monotonicity step, which is needed.

**Errors found.**
1. The Toponogov Saccheri step is not justified as stated. The Fermi model comparison fixes it.
2. Completeness of h is a needed hypothesis.
3. The core-side wording of (b) is not literally right.

No error was found in any final inequality.

## 2. Sharpened, q-dependent capacity

**Ingredients.**
- **Curvature ≤ −κ².** Collar Jacobi fields satisfy G ≥ cosh κy and G_y ≥ κ sinh κy.
- **Collision radius from K ≥ −1.** The collision radius r is controlled by the curvature lower bound alone.
- **Area form.** area(collars) ≥ (T − J)·sinh(κr)/κ.
- **Curvature-budget form.** ∫_collars(−K) = ∫G_y(r) ≥ (T − J)·κ sinh(κr).

**Theorem (proved).**

  (T − J)₊ · sinh(κ r_*)/κ ≤ 2π(2g + n − 2) + 8πG∫_C ρ,
  and also (T − J)₊ · κ sinh(κ r_*) ≤ 2π(2g + n − 2),

with r_* = 0.396 universal (all M, J_ij ≤ 1 gives ≥ 0.45 for the joining case). For q → 1 this improves the paper's T/4 to T·0.396. For the genus-0 star it gives κ sinh(κ r_*) ≤ π/H.

**Sharp form.** φ(q, M) = sinh(κ r(q, M))/κ, where r(q, M) is the worst-case collision radius over pinched curvature [−1, −κ²].
- The constant-curvature collar is extremal for the area step.
- As q → 0 the pinching becomes exact, and compactness gives r → r_M = arsinh(coth(M/2)), so φ(0, M) = coth(M/2). This is soft, with no rate.

**Conjectural closed form.** φ = sinh(κ·arsinh(coth(M/2)))/κ.
- It follows if the right-angled hexagon and pentagon comparison (z ≤ z_hyp(a, b, d) for K ≥ −1) holds.
- Evidence: in 20000 random constant-curvature trials (κ ∈ (0, 1)), 9303 had a valid hexagon and none violated the comparison.
- It is not proved for variable curvature. My broken-curve proof reaches the right M → ∞ limit (sinh r → 1) only for long cuffs; short cuffs are the bottleneck.
- It would give g ≥ H φ(q, H)/π − 1 → H coth(H/2)/π − 1 as q → 0.

## 3. Genus-0 q_min(H)

General principle: sup q ≥ 1 − 4π/area(C), with equality only for uniform curvature. Uniform curvature together with E_H forces the scaled hyperbolic star, so the uniform rescaling is optimal *among uniform-curvature cores*.

**Bag of gold.** Concentrating matter raises sup q. Vacuum collars cost curvature budget H·width ≤ 4π, so their width is ≤ 4π/H. Neither helps at large H.

**Vacuum blobs.** The only open improvement of the constant is the reverse idea: O(1)-size vacuum blobs, which at scale H act as negative cone points, on a uniform −λ/H² background. The constant improves iff a hyperbolic four-holed sphere *with negative cone points* realises the star with cuff > H_c. This is open.

**Rigorous bounds.**
- max{1 − σ²/(4H²), 1 − κ_*²} ≤ q_min ≤ 1 − H_c²/H², with κ_* sinh(0.396 κ_*) = π/H.
- Asymptotically: **H_c²/H² ≤ 1 − q_min ≤ 7.93/H**. This improves the claimed 4π/H = 12.57/H; with the conjectured r_M it would be 3.56/H.

| H | q_min lower bound (new) | q_min upper bound |
|---|---|---|
| 20 | 0.607 | 0.985 |
| 100 | 0.921 | 0.9994 |

**True asymptotics: Θ(1/H²)** (proof sketch, not complete). It is equivalent to A_min(H) := min area(C) ≥ A₀H².

Sketch:
- Rescale by 1/H: the cuffs become 1 and the total curvature stays 4π.
- These are surfaces of bounded integral curvature, which form a precompact family (Reshetnyak).
- If area/H² → 0, the limit is a metric ribbon graph of genus 0 with four faces of length 1.
- Bridges are excluded by RT minimality. So every edge of positive length borders two distinct faces i ≠ j, and the curve ∂(F_i ∪ F_j) has length ≤ 2 − 2ℓ_e < 2 = E(ij), a contradiction.

The missing piece is topological control of separating classes under collapse. The answer would mean 1 − q_min ≍ 1/H², so the uniform rescaling is order-optimal and the current 1/H lower bound is lossy by one power. The same argument suggests static matter energy Θ(cH²).

## 4. Physics: energy and exchange rate

**Boundary energies.** Each exterior is exact BTZ with horizon H, so the boundary energies are cH²/(48π²) each, the same as vacuum. The dust is behind the horizons, invisible to one-boundary energies, and is a statement about the state's preparation (a heavy interior insertion).

**Interior rest energy at t = 0.** E_dust = (c/12π)(area(C) − 4π(g + 1)) (plus any band outside C).

**Scaled genus-0 star.** E_dust = (c/3)(H²/H_c² − 1).
- The ratio E_dust/E_BTZ,total → 4π²/H_c² = 6.54.
- So the hidden matter outweighs all four black holes by a factor of about 6.5.

**Rigorous lower bound.** E_dust ≥ (c/3π)(0.396H − π), which is linear. The conjectured true scaling is ∝ cH².

**Exchange rate.**
- In the capacity inequality one handle trades exactly for interior rest energy 4π/(8πG) = 1/(2G) = **c/3**, i.e. four times the AdS→BTZ gap c/12.
- Constructively, the N-fold covers give, at genus g = N − 1, E_dust ≤ (c/3)[H²/((g+1)H_c²) − (g+1)]₊.
- So the marginal cost of removing a handle is (c/3)(1 + H²/((g+1)(g+2)H_c²)). That is c/3 per handle at g ≈ H/H_c, rising to about cH²/(6H_c²) for the last handle.
- Example at H = 20, E/c for g = 0 to 8: 21.7, 10.4, 6.4, 4.2, 2.8, 1.7, 0.8, 0.1, 0.
- Topology is cheap (linear) and matter is expensive (quadratic, conjecturally) for eliminating the static topology cost.
