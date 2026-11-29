# Derivations for the topology-gap Letter (record of results not yet in the v2 manuscript)

Units: L_AdS = 1. Normalised entropy E(U) = 4G S(U) = 6S(U)/c, with c = 3/(2G). "Static" means a totally geodesic time-reflection slice. It does not mean a global Killing field.

## 1. Localised additive-deficit capacity theorem (vacuum, curvature −1)

**Statement.** For a static hyperbolic wormhole of genus g with n funnel ends, let h_i = E(i), T = Σ h_i, d_ij = h_i + h_j − E(ij), and D = Σ_{i<j} d_ij. Then

T − (85 + 40√2) D ≤ 2π(2g − 2 + n).

**Corollary (near-star).** E(i) = H, E(RA) = E(BC) = 2H − ε, and the other pairs equal 2H. This gives g + 1 ≥ (H − 71ε)/π.

**Proof sketch.**

- **(A) Residual region.** Choose disjoint singleton minimising regions W_i by perimeter uncrossing. Shared frontier between W_i and W_j obeys 2b_ij ≤ d_ij. The residual compact region C therefore has ℓ(∂C) ≥ T − D.
- **(B) Normal-ray accounting.** Set r₀ = arsinh 1. Truncate each inward normal ray at its own cut time, not at the first collision.
  - In Fermi coordinates about one boundary lift, the ray from position t becomes equidistant from a second lift (common perpendicular d) at tanh r_d(t) = tanh(d/2) cosh t.
  - Write k = sinh(d/2) < 1 and b = −log k. The affected half-interval is w(b) = arsinh √((e^{2b} − 1)/2).
  - The area lost on one side is L(b) ≤ 2w(b)(1 − e^{−b}). For b → 0 this is O(b^{3/2}).
- **(C) Calibration.** Take the max-flow calibration ω_ij of pair ij: a closed 1-form with |ω| ≤ 1 and period E(ij). Define the deficiency δ = 1 − ω(T). Then ∫_{∂_iC ∪ ∂_jC} δ ≤ d_ij, and same-label collisions have zero deficiency.
  - **Four-point estimate.** For points at signed distance u from the feet, distances are 2 arsinh(k cosh u). With a 1-Lipschitz potential on the universal cover, Δ_γ(u) ≥ 4[u − arsinh(k cosh u)], which tends to 4b as u → ∞.
  - With u_b = b + ½ log(4/min(b,1)), this gives Δ_γ(u_b) ≥ 2b.
  - Existence of the calibration uses L¹ duality and Hahn–Banach on the truncated core. The result is a weakly closed form with Lipschitz local primitives.
- **(D) Overlaps.** Basmajian shadows on a boundary lift are disjoint, with half-length s_b = log coth(d/2) ≥ ½ log 2. The charging weight is p_b = L(b)/(2b), with p_b ≤ 2√b for b ≤ 1 and p_b ≤ 2 for b ≥ 1.
  - Strong collisions (b ≥ 1): multiplicity ≤ 3 and weight ≤ 6.
  - Weak collisions, dyadic class j (2^{−j−1} < b ≤ 2^{−j}): ≤ 7 + j overlapping intervals, each of weight ≤ 2·2^{−j/2}.
  - Hence K = 6 + Σ_j 2(7 + j) 2^{−j/2} = 42 + 20√2.
  - Total lost area ≤ 2KD, so Area(C) ≥ T − D − 2KD. Gauss–Bonnet gives Area(C) ≤ 2π(2g − 2 + n).

## 2. Variable-curvature (matter) extension. THIS IS THE PART TO VERIFY

**Setting.** Curvature −1 ≤ κ < 0, with κ = −1 + 8πGρ (Hamiltonian constraint, time-symmetric slice). The claim is

T − 2501 D ≤ 2π(2g − 2 + n) + √2 · 8πG ∫_{C₀} ρ dA.

**Lemma 1.** Gauss–Bonnet gives A(C₀) = 2π(2g − 2 + n) + 8πG∫ρ exactly. Lemma 2 (residual length and calibration) holds unchanged.

**Collision estimate.** Work in the universal cover of the residual region and take two lifts A, B with common perpendicular d < 2r₀. Let I_A = {t : dist(A(t), B) ≤ 2r₀}. Claimed: the ideal loss is L_A ≤ min(b, 1)|I_A|.

- **(A) Long intervals, |I_A| ≥ 8r₀.** Project the endpoints onto B; the segments have length ≤ 2r₀. Opposite orientations give Δ_A ≥ |I_A| − 4r₀ ≥ |I_A|/2, hence L_A ≤ 2Δ_A.
- **(B) Strong short collisions, b ≥ 1.** Use the four-point estimate at u_b = b + log 2 via Fermi comparison with curvature −1. This gives Δ ≥ 2b and L_A ≤ 4Δ.
- **(C) Weak short collisions, 0 < b < 1 (KEY NEW STEP).**
  - Parametrise B by arclength s from the foot and let r(s) = dist(B(s), A). Define v(s) = arccosh(sinh r / sinh d) and the lag λ(s) = s − v(s).
  - Comparison (curvature ≥ −1) gives r″ ≤ tanh r (1 − r′²). Hence 1 − r′² ≥ cosh²d / cosh²r, so v′ ≤ 1 and λ is nonnegative and nondecreasing. (Spot-checked: correct.)
  - **CLAIMED, UNVERIFIED (i):** |I_A| ≤ 14√b + λ₊ + λ₋, via "nonpositive-curvature projection estimates", where λ± are the lags at the projections of the endpoints of I_A.
  - **CLAIMED, UNVERIFIED (ii):** with u = b + ½ log(4/b) + 12, Δ_γ(u) ≥ 2b + λ₊ + λ₋. The argument compares the physical point B(u) with the hyperbolic model point v(u) = u − λ(u) and bounds the cross-distance by 2u − λ± − b.
  - Then L_A ≤ 14 b^{3/2} + b(λ₊ + λ₋) ≤ 8√b Δ_γ(u).
- **Global sum.** Shadows remain disjoint in nonpositive curvature, with shadow half-length ≥ log coth(d/2). The dyadic weighted multiplicity is ≤ 56 + 16 Σ_j (42 + j) 2^{−j/2} < 2500, so L_ideal ≤ 2500 D.
- **Matter term.** The Jacobi equation J″ = −κJ with m = 1 + κ = 8πGρ gives J(r) = cosh r − ∫₀^r sinh(r − s) m(s) J(s) ds. Integrating up to R ≤ r₀ gives ∫₀^R J = sinh R − ∫₀^R [cosh(R − s) − 1] m J. Since cosh(R − s) − 1 ≤ √2 − 1, A(C) ≥ ℓ(∂C) − 2500D − (√2 − 1)M(C), and therefore T − 2501D ≤ A(C₀) + (√2 − 1)M(C₀).

## 3. Quantum stability (branch independent)

**Statement.** If |S_gen − ℓ/4G| ≤ B uniformly over the variational domain, then inf and sup each shift by at most B. Hence |E_Q(U) − E(U)| ≤ 4G·B and

T_Q − K D_Q ≤ budget + (6B/c) C_{n,K}, with C_{n,K} = n|1 − K(n − 1)| + K n(n − 1)/2.

**Assumptions.** The classical and quantum maximin prescriptions apply on the same domain (Akers–Engelhardt–Penington–Usatyuk 1912.02799).

## 4. Einstein–dust solutions (verified symbolically; see matter/MATTER.md)

- **The solution.** ds² = −dt² + cos²t h, with h a complete 2-metric of curvature −1 ≤ K_h < 0, and 8πGρ = (1 + K_h)/cos²t for pressureless dust with u = ∂_t.
- **Matching.** Where K_h = −1 the region is locally AdS₃; with η = arctanh(sin t) it matches BTZ Kruskal exactly.
- **Rescaling.** Rescale the static genus-0 star at H_c by s = H/H_c, with curvature correction bands on the funnel side of the cuffs. This realises E_H at genus 0 with peak q = 8πG sup ρ = 1 − H_c²/H².
- **Lower bounds on q_min(H).**
  - From the Schwarz/Yau comparison: √(1 − q)·P ≤ σ(M), i.e. q ≥ 1 − σ(H)²/(4H²).
  - From the matter-capacity collar r* = 0.396: q ≥ 1 − κ*², where κ* sinh(0.396 κ*) = π/H.

## 5. Twisted covariant construction (v2 manuscript, Appendix A and Prop. 7)

- **Construction.** X_L = X, X_R = (f_p^{−1})* X, with M_p = [[p, p−1], [p²+1, p²+1−p]] for p odd.
- **Collar bound.** L(γ) ≥ w[i(γ,α) + i(γ,β)] ≥ 2w(p+1), with w = arsinh(1/sinh(1/2)).
- **Simplification.** The user found that one fixed relative Dehn twist suffices for H ≥ 1, with the short-curve length held fixed.

## 6. Static genus bounds (see genus_sharp/GENUS_SHARP.md)

- **Hexagon capacity bound.** If every orthogeodesic has length ≥ 2r, then ℓ(∂C) ≤ 12|χ(C)| arsinh(1/(2 sinh r)). Equality holds for regular right-angled hexagon tilings. For the star this gives H ≤ 6(g+1) arsinh(½ tanh(H/2)).
- **Thresholds.** Genus 0 holds iff H ≤ H_c = 2.457283307908998. Genus 1 is excluded for H > 5.740130; genus 2 is excluded for H > 8.659019.
- **Constructions.**
  - The genus-1 optimum is H₁* = 5.0380683 (numerical), with H₁ ≥ 5.03 certified. The genus-2 optimum is H₂* = 7.5372 (numerical), with H₂ ≥ 7.527 certified.
  - N-fold cyclic covers multiply E by N. The genus becomes N − 1, 2N − 1 or 3N − 1 for the genus-0, 1 or 2 seed respectively.
- **Asymptotic slope.** Lower 1/(6 ln φ) = 0.3463 (proved); upper 2/5.03 = 0.3976 (certified).

## 7. Saddle dominance (see dominance/DOMINANCE.md)

- **Seed.** Tetrahedral gluing of four right-angled hexagons with short sides s_RA = s_BC = s and the rest e^{−t}. H(t) = 4t + log 16 + 4 log cosh(s/2) − 2 log sinh(s/2) + o(1). The separator α has length a = 2H − ε, with ε → −4 log sinh(s/2).
- **Gap.** Giovannini 2507.19291, Thm 4.16 gives |Ṽ_R − V_C| ≤ A(∂M) (topological constant). Then V_R(M) − V_R(M_*) ≥ V_C(M) + π³/ℓ_max − 6π³ − 2C₃ for every other real convex-cocompact filling. The action is ΔI = (c/6π)ΔV_R.
- **Divergence.** The multitwist family f_n = Π T_{b_i}^{n_i} along the horizon curves has bounded |V_R| (Cor 4.14 plus Wolpert), so the real-saddle sum diverges at every c. The family lies above the gap.
- **Status.** Aggregate dominance is conditional on: a regularisation of the sum over fillings; no complex saddles below the gap; e^{o(c)} one-loop factors; and the modular-flow dictionary. Stanford–Yan 2510.19920 handles torus boundaries only.
- **Preparation.** |Ψ_m⟩ = (ρ_RA^{im/2π} ⊗ 1)|Ψ₀⟩ preserves ρ_RA, ρ_BC and all single-boundary density matrices. The bulk effect is (X, X) → (T_α^m X, T_α^{−m} X). Choose m > H/(4w_β).

## 8. Four-dimensional counterexample (time-symmetric vacuum data)

- **Constraint.** With h = dr² + f²dx² + v²dy², set q = f′/f + v′/v and d = f′/f − v′/v. Then R = −2[q′ + (3q² + d²)/4]. With Λ = −3, R = −6 becomes q′ = 3 − (3q² + d²)/4.
- **Mass function.** m = a³(1 − q²/4) with a = √(fv) satisfies m′ = a³qd²/8. (Verified.)
- **Neck.** q = 0, d = 2√3 gives h = dr² + f₀²e^{2√3 r}dx² + v₀²e^{−2√3 r}dy²: constant area, constant mass, changing shape.
- **Core and ends.** The core is h_X + L²dy², with X a curvature −3 four-holed sphere with cuffs h₀ and L = A/h₀. The ends are a product funnel, then the neck, then the black-brane exterior dR²/(R² − μ/R) + R²(e^θ dx² + e^{−θ} dy²).
- **Range.** It realises any μ > A^{3/2} and any torus aspect ratio. Need A^{3/2} < min μ_i.
- **Entropy.** The retraction to the core has 2-Jacobian A/a² ≤ 1 (since q ≥ 0), and coarea in the core then gives Area(Z) ≥ A min(|U|, 4 − |U|).
- **Volume.** The core volume 4πA/(3h₀) is unbounded.
- **Variant.** Taking q = η > 0 small removes the extra minimal tori.
- **Not ruled out.** Killing-static competitors (the lapse equation fails on the product core) are not excluded.
