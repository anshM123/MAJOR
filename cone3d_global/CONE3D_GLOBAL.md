# CONE3D_GLOBAL: a continuity method for the covariant cone in d ≥ 3

Working notes, 28 Nov 2026. Everything is in `cone3d_global/`; nothing else was edited and nothing was committed.
Scripts run with `python3 -I <script>`, and each log sits next to its script. I read `cone3d_flows/CONE3D_FLOWS.md`
(Theorem A) and `cone3d_maximin/CONE3D_MAXIMIN.md` (Theorem L, Lemma A, Example B, the second-order sign
results) and use them without re-deriving them. Primary sources were read in the scratchpad copies:
2508.21823 (GHH), 2601.09987 (GHHS), 2601.09989 (CFWX), 1712.10004 (RW).

Grades: **[proved]**, **[proved mod X]**, **[numerical]**, **[false]** (with a counterexample), **[open]**.
"(R)" means the standard regularity package of CONE3D_MAXIMIN.md (Wall null projection, FG/same-anchor
asymptotics, asymptotically hyperbolic minimal-surface theory with the implicit function theorem).

---------------------------------------------------------------------------------------------------------------

## 0. Verdict

* **The global theorem is not proved.** The continuity method does go through steps 1 and 2. The openness
  step 3 reduces exactly to one local statement, **saturation rigidity (SR)**: at a saturation, the facet
  must vanish component by component. That statement is not implied by any of the tools on the list
  (Hamilton–Jacobi, balance, conormal/EWN ordering, the tie rule). The dilation path gives no leverage on it:
  if SR fails at a first-saturation point, the cone already fails at nearby configurations off the path.
* **Proved (mod (R) and stated hypotheses):**
  1. **Theorem 1 (small configurations, any NEC spacetime, any spacelike slice).** Shrink any configuration
     towards a boundary point inside a fixed spacelike slice σ. Below a scale λ₀ > 0 the renormalised HRT
     vector lies in the RT cone, for every number of parties. FG corrections, slice curvature, boundary
     curvature and ties are all handled. With an assumed precompactness hypothesis, NEC is not needed.
  2. **Theorem 2 (continuity reduction).** In a fixed spacetime, the cone holds at λ = 1 if every saturation
     met along the path is "component-wise matched" (CWM, ties allowed).
  3. **Props. HJ, E, CW, S** (the openness analysis).
     * The Hamilton–Jacobi formula `δS_ren = −d ∫⟨a_X, δX⟩`, checked numerically.
     * Edge rigidity: E_Q ≡ 0 is necessary for openness.
     * CWM implies robustness to all orders; no sign of Q′ or Q″ is needed.
     * **New (Prop. S):** at a saturation whose non-component-wise pieces pass through strict-NEC matter,
       a violation exists in a nearby NEC spacetime. So **if the conjecture is true, every such saturation
       must be component-wise.**
  4. **Prop. N (side result, combinatorial).** A short direct min-cut gadget proof, using no contraction map,
     that every null reduction of a superbalanced RT inequality is an RT inequality. The GHH majorization test
     follows. GHHS/CFWX proved both statements assuming contraction-map completeness; the gadget removes that
     assumption.
* **Disproved:** the "ordering lemma". EWN wedge ordering plus maximin equal-time constraints plus balance do
  **not** imply Q′ ≥ 0 at saturation, not even for MMI. The edge density can take any value (Sec. 4.4).
* **Answer to the coordinator's question.** Saturation at a first-saturation point is **not** necessarily
  component-wise.
  * Known non-CW saturations exist: the GHH light-cone configurations, on null slices, in vacuum.
  * On spacelike slices, CW is *necessary* wherever the pieces meet strict-NEC matter (Prop. S), and CWM is
    *sufficient* for openness (Prop. CW).
  * Whether CW holds there is exactly the missing lemma. The obstruction is that the Riemannian reweighting of
    the L1 proof has no Lorentzian counterpart that avoids circularity (Sec. 7).
* **PRL-grade?** No. Theorem 1 is a clean global-in-spacetime, local-in-size statement and a corollary of
  Theorem A/L. Prop. S and Prop. N are new and sharp but small. Sec. 8 has the honest assessment.

---------------------------------------------------------------------------------------------------------------

## 1. Setting and renormalisation

* (M, g) is asymptotically AdS_{d+1}, d ≥ 3, with FG expansion
  `g = z^{-2}(dz² + g_{μν}(z,x)dx^μdx^ν)`,
  `g(z) = g₍₀₎ + z² g₍₂₎ + … + z^d g₍d₎ (+ z^d log z h₍d₎, d even) + …`.
  Here g₍₂₎ = −(d−2)^{-1}(Ric − R g/(2(d−1)))[g₍₀₎] is local, and g₍d₎ = (const)⟨T⟩ + local.
* σ is a C² spacelike (acausal) boundary Cauchy slice. The parties A_1..A_n are finite unions of regions in σ
  with smooth entangling surfaces ("edges" e). The purifier O is the rest.
* **Edge expansion (R2).** Fix an edge e. Every extremal surface anchored on e has the same near-boundary
  expansion through order z^{d−1} (and through the log term), fixed by the local geometry of e and g₍₀₎
  (Graham–Witten). Surfaces differ first at order z^d, through a normal-bundle vector `a_γ(e,y) ∈ N(e)`.
  N(e) is the 2D Lorentzian normal plane of e in the boundary. So all divergences, all local finite terms,
  and all changes of cutoff or conformal frame are **the same for every surface anchored on e**.
* **Edge-balance.** Q is endpoint-balanced if `Σ_X Q_X b_e(X) = 0` for every edge, where b_e(X) = 1 when e ⊂ ∂X.
  Every superbalanced Q is endpoint-balanced for every configuration. Every primitive RT facet except MI
  instances is superbalanced. For balanced Q, Q(S^ren) is finite and cutoff/frame independent. For the
  others, the divergent coefficient is ≥ 0 (otherwise Q would fail statically), so they hold trivially at
  small cutoff. Following Theorem A, the statement is always "S^ren + Σ_e C_e b_e ∈ RT cone for C_e large".

---------------------------------------------------------------------------------------------------------------

## 2. Step 1: small configurations (Theorem 1)

**Path.** Let D ⊂ σ be a closed coordinate ball containing every edge.

* **Class 𝒟.** The configuration is in 𝒟 if such a D exists. Then σ∖D carries a single label (one party or
  O). This always holds on σ ≅ S^{d−1}: take the chart σ∖{q} ≅ R^{d−1} with q off every edge. It holds for
  bounded configurations on R^{d−1}.
* It **excludes** parties that wrap cycles or are whole boundary components. In particular it excludes every
  realisation of a Rota–Weinberg-type vector: all pairwise MI = 0 forces whole-component parties
  (CONE3D_MAXIMIN §2.4).
* Pick p ∈ D and coordinates x on σ near p. Let Φ_λ(x) = λx be the dilation, extended to a diffeomorphism of
  σ (it fixes q in the S^{d−1} case). Set A_i^λ = Φ_λ(A_i). Then λ = 1 is the given configuration, and
  **σ itself is not moved**.

**Rescaling.**
* Use boundary coordinates (t, x) Gaussian-normal to σ at p, so that σ = {t = 0} and
  `g₍₀₎ = −N²dt² + h_{ij}(t,x)dx dx`, with h(t) = h(0) + 2tK + ….
* Put x = λx̂, t = λt̂, z = λẑ. The rescaled metric is
  `ĝ_λ = ẑ^{-2}(dẑ² + ĝ_{μν}(ẑ,x̂;λ)dx̂dx̂)`, with

  `ĝ(ẑ,x̂;λ) = η + O(λ|x̂|·K)[time-odd] + O(λ²(|x̂|²+ẑ²)·Riem[g₍₀₎]) + O(λ^d ẑ^d ⟨T⟩) + …`

* So on every compact set {ẑ ≤ R, |x̂| ≤ R}, with uniform FG control as ẑ → 0, ĝ_λ → Poincaré AdS in C^k.
  The rates are O(λ) from the extrinsic curvature of σ, O(λ²) from boundary curvature, O(λ^d) from the state.
* The regions become the fixed shapes Â_i on the slice t̂ = 0 of the limit, which is the time-symmetric slice
  H^d. The outer label becomes the exterior of a ball, which is a cap of S^{d−1} after compactification.

**Theorem 1 [proved mod (R), (ND0)].**
* *Hypotheses.* (M, g) satisfies NEC. σ is C² spacelike. The configuration is in 𝒟. (ND0): every RT minimiser
  in H^d of every union of the limit shapes Â_i is nondegenerate. Ties between minimisers are allowed.
* *Conclusion.* There is λ₀ > 0 such that, for all λ ∈ (0, λ₀), the vector S^ren_HRT(λ) satisfies every
  endpoint-balanced RT inequality, for every n. More precisely, S^ren + Σ_e C_e b_e is the RT vector of a
  Riemannian metric on H^d (Theorem L form), equivalently a min-cut vector of a positive graph (Theorem A form).
* *Without NEC.* The same conclusion holds under the precompactness hypothesis (P): HRT surfaces of the
  rescaled configurations stay in a fixed compact rescaled region and converge as λ → 0. Use Theorem A in
  place of Theorem L.

*Proof.*
1. *Localisation (Riemannian).* Let Σ be any anchored achronal slice whose rescaled version converges to H^d on
   compacts.
   * Minimisers on Σ of a union U of the Â_i stay in a bounded rescaled region for small λ.
   * Reason: the local candidate has renormalised area O(1) in rescaled units. A minimal hypersurface reaching
     depth ẑ ~ Z or horizontal distance ~ Z must pass through ~ log Z disjoint unit-hyperbolic balls centred
     on it. Each carries area ≥ c > 0 by the monotonicity formula (bounded geometry, uniform in λ).
   * The excess is ≥ c log Z, so Z = O(1). Closed components never help homology for regions inside D.
2. *Continuation and identification.* Apply Theorem L (CONE3D_MAXIMIN §3.3) to the family ĝ_λ → Poincaré
   with the slices σ̂_λ → {t̂ = 0}.
   * Step 3 of L uses NEC through Wall's projection onto a slice containing the continued minimisers. Step 1
     supplies the Riemannian compactness that L needs on those slices, even though ĝ_λ is close to Poincaré
     only on compacts.
   * This gives S^ren_HRT(λ)(U) = min_{a ∈ Φ₀(U)} Σ_{C∈a} |C^λ| (renormalised), where Φ₀(U) is the finite set
     of nondegenerate RT minimisers of the limit.
   * L is stated for a fixed conformal boundary. Here g₍₀₎ also varies, by O(λ²) on compacts. The implicit
     function theorem in weighted spaces is unchanged. The local edge terms change, but identically for all
     surfaces on one edge (Sec. 1), so the realisation step is unaffected.
3. *Realisation.* L step 4 (or A steps 4–6) turns the minimum over continued candidates into an RT / min-cut
   vector. Ties are allowed: (3.1) of A and step 4 of L are minima over Φ₀(U).
4. *Renormalisation.* S^ren(λ) and the rescaled renormalised entropy differ by local edge terms: the cutoff
   ẑ = ε/λ, and the log λ anomaly terms for even d. These cancel in every balanced Q (Sec. 1).
5. *Outer label.*
   * If σ∖D ⊂ O, the vector is the localised one.
   * If σ∖D lies in a party P, then for X ∋ P the HRT surface is γ(complement in D) ∪ γ_σ, by localisation and
     the non-interaction of far-apart pieces. So `S = S_loc + S(σ)·1[P ∈ X]`.
   * The added term is the cut function of a single edge P–O of weight S(σ) ≥ 0, and the cone is convex. ∎

**Remarks.**
* *Slice curvature is harmless at first order.* Bending σ moves edges in time. By Prop. HJ that changes areas at
  first order by `⟨a_t, δt⟩`, and a_t = 0 for every surface at the time-symmetric limit. So K enters at O(λ²).
  Theorem 1 does not need this.
* *Genericity.* (ND0) is generic in the shapes, by the Fredholm/Sard–Smale argument for minimal hypersurfaces
  with prescribed asymptotic boundary (Alexakis–Mazzeo-type). To reach arbitrary shapes at λ = 1, approximate
  by generic shapes and use continuity of S^ren in the shape at λ = 1, hypothesis (C_shape). λ₀ cannot be
  made uniform near degenerate shapes.
* *Null slices are excluded.* If σ is null at p (light-cone configurations), the rescaled slice does not
  flatten. The GHH light cone is dilation-invariant about its tip. Step 1 fails there, which is consistent
  with Sec. 4.6.
* *Novelty.* Theorem 1 is a rescaled corollary of Theorems A/L. Its content is that **every** NEC spacetime
  and **every** spacelike slice obey the full RT cone for all sufficiently small (generic) configurations;
  with (P), even without NEC. This fits the known NEC-violating violations, which need finite size.

---------------------------------------------------------------------------------------------------------------

## 3. Step 2: closedness and the reduction (Theorem 2)

* **(C)** λ ↦ S^ren(X; λ) is continuous on (0, 1] for every union X.
* (C) holds if HRT surfaces do not jump; it is assumed, as in Theorem A (H3). In 2+1 it is proved
  (supplement, Lemma Ccont).
* Under (C), the set Λ = {λ : S^ren(λ) + C·b ∈ cone} is closed in (0, 1], because the cone is closed and
  finitely generated for fixed n.

**Definition (CWM saturation).** Let Q = Σ_X Q_X S(X) be saturated at λ_*. Assume every X in supp Q has finitely
many nondegenerate HRT surfaces, each a union of components C. Q is *component-wise matched* (CWM) at λ_* if,
for every choice β of HRT surfaces for the positive terms, there is a choice ρ for the negative terms with

  `Σ_{Q_X>0} Q_X χ_{β(X)} − Σ_{Q_X<0} |Q_X| χ_{ρ(X)} ≡ 0`  as a function on components.

χ_γ is the indicator of the components of γ. With unique surfaces, CWM is the CW condition
`Q(χ_C) := Σ_X Q_X [C ⊂ γ_X] = 0` for every C.

**Theorem 2 [proved mod (C), (H3_loc)].**
* *Hypotheses.* Theorem 1 holds for the path; (C) holds. (H3_loc): near each λ where some facet saturates, HRT
  surfaces of g at λ′ converge to HRT surfaces at λ as λ′ → λ.
* *Conclusion.* If every facet saturation occurring for λ ∈ (0, 1] is CWM, the cone holds at λ = 1.
* *Proof.* Let λ_* = sup{λ : (0, λ] ⊂ Λ}; then λ_* ≥ λ₀ > 0 and λ_* ∈ Λ. Suppose λ_* < 1. Unsaturated facets
  stay positive near λ_* by (C). Saturated facets are CWM, hence robust by Prop. CW below. So (0, λ_* + δ) ⊂ Λ,
  a contradiction. ∎
* This is Theorem B of CONE3D_FLOWS specialised to a fixed spacetime. Everything rests on whether saturations
  are CWM.

---------------------------------------------------------------------------------------------------------------

## 4. Step 3: openness

### 4.1 Prop. HJ (edge first law) [derived; numerical check]
For an extremal surface γ anchored on edges e, under a boundary displacement δX of the edges (in N(e)),

  `δS^ren(γ) = −d Σ_e ∫_e ⟨a_γ(e,y), δX(y)⟩ dA_e + (local terms, identical for all surfaces anchored on e)`.

⟨,⟩ is the boundary Lorentzian metric on N(e).
* *Derivation.* The first variation of area is the boundary term ∫_{∂γ_ε} ⟨ν, δX⟩. At the cutoff the conormal
  is ν ≈ −z∂_z X. Write X = X_loc + a z^d. The local part gives the local terms. The a-part gives
  (1/z²)·z·(d a z^{d−1})·z^{−(d−2)} → d a, which is finite, and the sign is fixed by ν pointing to the
  boundary.
* *Orientation.* The formula is orientation-free, so S(X) = S(X^c) is respected. For a moving slice, δX has a
  time component that pairs with a_t.
* *Check* (`hj_strip.py`, log): strips in AdS_{d+1}, d = 3, 4, 5, several widths. dS_ren/dℓ from finite
  differences agrees with −d·a_n from the z^d coefficient to 6 digits. Lorentz covariance of the pairing
  follows because S depends on (Δx² − Δt²)^{1/2}.
* For the dilation path, δX = v n̂ is tangent to σ, so only the spatial components enter Q′(λ).

### 4.2 First-order structure, ties, new branches [proved]
* Define the **edge density** `E_Q(e,y) := Σ_X Q_X b_e(X) a_{γ_X}(e,y) ∈ N(e)`. With unique surfaces,
  `δQ = −d Σ_e ∫_e ⟨E_Q, δX⟩`.
* With ties, S(X) = min over branches b of S_b. The right derivative of S(X) is min_b of the branch derivatives
  (Danskin). So
  Q′(λ^+) = Σ_{Q_X>0} Q_X min_b S_b′ − Σ_{Q_X<0} |Q_X| min_b S_b′.
  This is concave minus concave in the deformation, so it has no sign in general.
* *New branches.* Under (C), a branch born at λ_* in a fold is born with area ≥ S(X; λ_*); a smaller area would
  make S jump down from the left. It enters only as an additional tied branch, with a_γ continuous at the fold.

**Prop. E (edge rigidity is necessary) [proved].** Assume a saturation of Q at a configuration on spacelike σ,
with unique nondegenerate HRT surfaces and (H3_loc). If E_Q(e,·) ≢ 0 on some edge, then a C^∞-small deformation
of the regions (a bump of that edge in the direction of −E_Q), or of the slice, makes Q < 0. Hence the cone
fails at configurations arbitrarily close to the saturation, whether or not they lie on the path.
*Corollary.* The path is irrelevant to the crux. Openness at a first-saturation point is equivalent to local
robustness in **all** directions there.

### 4.3 Prop. CW (CWM ⇒ robust to all orders) [proved mod (H3_loc)]
* At a CWM saturation, for λ near λ_* each S(X) is min_b Σ_{C∈b} w_C(λ). Here w_C is the renormalised area of
  the continuation of C; the implicit function theorem applies by nondegeneracy, and (H3_loc) gives the
  identification.
* Take β(λ) the minimisers for the positive terms and ρ its CWM partner. Then

  `Q(λ) = Σ_+ Q_X w_{β(X)} − Σ_− |Q_X| min_b w_b ≥ Σ_+ Q_X w_{β(X)} − Σ_− |Q_X| w_{ρ(X)} = 0`.

* The same argument works for any perturbation of metric, regions or slice that keeps the components
  continuable. No sign of Q′ or Q″ is used.
* This is the right replacement for "Q″ ≥ 0", which is false (CONE3D_MAXIMIN 3.2: rotating-BTZ MMI coefficients
  −0.031 and +0.230).
* At CW points, Q′ = 0 and all higher derivatives vanish **identically**; the degenerate case Q′ = 0 needs no
  strictification. At non-CW points Q′ = 0 can hold (Sec. 4.6), and then no tool on the list fixes the sign of
  the higher orders.

### 4.4 The ordering lemma is false [false; `ordering_test.py`]
* *Candidate.* At saturation, balance plus the conormal ordering constraints force E_Q to vanish or to have a
  sign. The constraints are:
  * (W) EWN wedge ordering: X ⊂ Y on the same side of e ⇒ `a_Y − a_X ∈ {δn ≥ |δt|}`. This is the leading
    z^d form of γ_X ⊂ EW(Y), and it is what NEC gives at the edge.
  * (L) maximin equal-time constraint: a laminar chain on one smooth maximin slice shares a_t.
* *Counterexample.* Take `a_X = (K|X| + r_X, 0)` with |r_X| ≤ ρ and K ≥ 2ρ. This satisfies (W) and (L)
  exactly. Balance kills the modular part, so `E_Q = Q↓_A(r)` (null reduction on the party owning e), which is
  arbitrary.
* *Numerics.* E_Q ranges over about [−3.5, +3.4] for MMI and over intervals of width up to 27 for the 5-party
  orbits. Both signs occur in every orbit, MMI included.
* *Controls.* Light-cone (modular-null) data give |E_Q| ≤ 2e−15. CW data give E_Q = Σ_C a_C Q(χ_C) = 0
  identically.
* *Consequence.* Local conormal ordering carries **no information** about E_Q. Since MMI is a theorem (Wall), the
  real geometry must satisfy E_MMI ≡ 0 at every MMI saturation. That is a global fact, invisible to the local
  constraints. **Whatever closes the openness step must use the saturation structure, not ordering.**

### 4.5 Prop. S (strict-NEC rigidity) [proved mod (H3) under compactly supported metric perturbations]
*Hypotheses.*
* (M, g) satisfies NEC, as a condition on the metric: R_kk ≥ 0 for null k.
* Q is a facet saturated at a configuration with unique nondegenerate HRT surfaces.
* Some component C with Q(χ_C) ≠ 0 has a *private point* x (on no other component; these exist by unique
  continuation) at which NEC is strict: R_kk(x) > 0 for all null k ≠ 0.

*Conclusion.* There are NEC metrics g_s → g, equal to g outside a small ball around x, with Q(S[g_s]) < 0.

*Proof.*
1. Take `δg = s φ ĥ` with φ a bump at x, supported away from the other components, and tr_C ĥ = 1 on C.
2. By extremality, δw_C = (s/2)∫_C φ dA, which is nonzero with the sign of s, and δw_{C′} = 0 for C′ ≠ C.
3. Strict NEC is open on the compact support, so R_kk[g_s] > 0 there for small |s|. Elsewhere g_s = g.
4. By (H3), uniqueness and the implicit function theorem, S(X)[g_s] = Σ_{C′⊂γ_X} w_{C′}[g_s].
5. Hence Q[g_s] = Q(χ_C) δw_C + O(s²). Choose the sign of s to make this negative. ∎

*Corollaries.*
* If the covariant cone conjecture holds, **every saturation whose non-CW components have private points in
  strict-NEC regions is CW.**
* Applied to MMI, Wall's theorem implies the following nontrivial geometric fact (mod Wall's hypotheses):
  MMI saturations with surfaces through strict-NEC matter are component-wise.
* Non-CW saturations can only live where NEC is saturated along the private points, e.g. vacuum. There the
  allowed NEC perturbations form a one-sided cone, focusing gives concavity, and the GHH majorization
  mechanism is the relevant one. In vacuum, compactly supported conformal bumps cannot preserve NEC: a
  function concave along every null line with compact support vanishes.

### 4.6 The known non-CW saturations: light-cone configurations [proved, from GHH's linear PDE]
* *Setup.* In GHH's light-cone configurations (vacuum AdS_{d+1}, regions on the boundary null cone L of p), for
  X ∋ A every HRT surface lies on the bulk cone 𝓛, with `u_X = u_A + Σ_{i∈X} b_i`. Here the b_i ≥ 0 solve a
  *linear* elliptic PDE.
* *Not CW.* Each X has its own component, so Q(χ_{γ_X}) = Q_X ≠ 0.
* *Edge rigidity nevertheless holds.* The z^d conormal is `a_X = a_A + Σ_{i∈X} β_i ℓ`, where ℓ is null and
  β_i ≥ 0 is the Neumann datum of b_i. This is modular in X, so E_Q ≡ 0 for **every** superbalanced Q, valid or
  not. Region deformations along L preserve saturation.
* *Metric perturbations.* First-order robustness is exactly the majorization test (GHH). It holds for every
  superbalanced RT inequality: GHHS/CFWX via contraction maps, unconditionally by Prop. N below.
* *Second order is open.* For **vacuum** perturbations (gravitational waves), T_kk^(1) = 0, so GHH's h is linear
  and Q^(1) ≡ 0 identically. The sign is decided at O(ε²):
  * the shear term σ² focuses, which is concave and safe by majorization;
  * the second-order displacement terms of the HRT surfaces (the analogue of t(C) in CONE3D_MAXIMIN §3.1) are not
    modular in X and have no known sign.
* This is the sharpest concrete place where openness is undecided. I did not compute it; it needs a 3+1
  linearised-gravity-wave calculation on 𝓛.

---------------------------------------------------------------------------------------------------------------

## 5. Tests

### 5.1 2+1 vacuum (`ads3_cw_search.py`, log) [numerical]
Setup: global AdS3, boundary points on spacelike slices with slope bound s, and parties as unions of arcs. Then
S = min over non-crossing matchings of `log(2(cos Δτ − cos Δθ))`.

* **Critical-point test.** At every saturated balanced facet (275,443 pairs of saturated facet and endpoint, with
  s = 0.7), `max |dQ/dθ_k| = 8e−9`. This is round-off. It agrees with Prop. E: the 2+1 theorem says the cone
  holds, so E_Q ≡ 0 at every saturation.
* **CW-or-tie test.** Hill-climb min Q/D over configurations, restricted to non-CW facet instances, where
  D = Σ_C|Q(χ_C)|. This was done for s = 0, 0.5, 0.9, 0.99.
  * Small values are reached, down to ~1e−5 for Q/D.
  * In 48 of 52 hill-climbed configurations with Q < 1e−2, a CW-saturating branch appears within some tie
    tolerance t*.
  * Every case with Q < 1e−3 is of this type, with Q/t* between 0.5 and 1. So the small values are proximity to a
    **tie with a CW branch**, not genuine non-CW saturations.
  * Four configurations show no CW branch within tolerance 1 (the enumeration of tied branches was capped).
    * Three are near-null, with slopes 0.971–0.990 and Q = 4.9e−4 to 6.9e−3. They are consistent with an
      approach to a light-cone configuration.
    * One is static, with Q = 4.4e−3. It is not small.
* *Reading.* In 2+1 vacuum on spacelike slices, saturations appear to be CW (or limits through CW ties).
  Non-CW zeros are approached only towards null slices. This is SR's 2+1 shadow. It is evidence, not proof.

### 5.2 Rota–Weinberg vector
* *Which constraint excludes it?* No local ordering or EWN constraint does: Sec. 4.4 shows they constrain
  nothing, and the RW direction is an MMI-cone direction.
* *Within the present method.* The RW vector has all pairwise MI zero, so it needs whole-boundary-component
  parties (CONE3D_MAXIMIN §2.4) and lies **outside class 𝒟**. No dilation path reaches it.
* Violations of the 5-party facets inside 𝒟, if any, would have to pass through a non-CWM saturation where SR
  fails.
* The only (conditional) exclusion of v-type vectors is CONE3D_MAXIMIN Theorem C, mod (JM_d).

### 5.3 Abstract data
Sec. 4.4: random (W)+(L)-compatible data violate every candidate sign lemma. CW data and modular light-cone data
pass identically. This is the abstract-data test asked for in the task, and it falsifies the ordering lemma.

---------------------------------------------------------------------------------------------------------------

## 6. Side result: Prop. N (null reductions without contraction maps) [proved; `nr_gadget.py`]

**Prop. N.** Let Q be superbalanced and valid on all min-cut vectors (an RT inequality). Then for every party A,
the null reduction `Q↓A = Σ_{X∋A} Q_X S(X)` is valid on all min-cut vectors.

*Proof (gadget).*
1. Let G₀ be any graph with terminals A, B_1..B_m, O. Construct G′:
   * add edges B_i–O of weight c_i = S_{G₀}(B_i);
   * make each B_i an internal vertex u_i;
   * add new terminals B_i′ with edges B_i′–u_i and u_i–A of weight M > (total weight).
2. For X ∌ A: the paths B_i′–u_i–A are edge-disjoint, so S′(X) = M|X|.
3. For X ∋ A, the min cut uses exactly one M-edge for each i ∉ X, which frees u_i. Therefore
   S′(X) = M|B∖X| + min_{Z⊆B∖X} [S_{G₀}(X∪Z) + c(X∩B) + c(Z)].
   Araki–Lieb plus SA give `S(X∪Z) ≥ S(X) − Σ_{i∈Z} S(B_i)`, so the minimum is at Z = ∅:
   S′(X) = M|B∖X| + S_{G₀}(X) + c(X∩B).
4. Balance and pair-balance kill M|X|, M|B∖X| and c(X∩B). So **Q(S_{G′}) = Q↓A(S_{G₀}) ≥ 0**. ∎

**Corollary (GHH Conjecture 1).** Take G₀ a star: a hub joined to A with weight t, to O with weight w, and to B_i
with weight b_i. Then Q↓A(S_star) = −2 Σ_X Q_X (b(X∖A) − τ)_+, with τ = (Σb + w − t)/2 ranging over all of R.
So the RHS list majorizes the LHS list for all b > 0: every superbalanced RT inequality passes the majorization
test.

*Status vs literature.*
* GHHS 2601.09987 (Thm 1 + Thms 2, 3) and CFWX 2601.09989 prove both statements **assuming every RT inequality
  has a contraction map** (GHHS §2.4, CFWX §1.2).
* The gadget needs only the min-cut definition. I found no star/gadget argument in either paper. GHHS §4.6 uses
  star graphs for a different property (region dominance).
* *Check.* The identity holds to 5e−12 on 21,420 (graph, central party, facet) triples. Q↓A ≥ −4e−15. The
  majorization test has 0 failures in 53,550 draws. Control: 36/40 random superbalanced non-inequalities have a
  graph with Q↓A < 0, and the gadget graph then violates Q itself.
* *Relevance.* First-order robustness at light-cone configurations (Sec. 4.6) holds unconditionally for every
  superbalanced RT inequality, including ones not yet discovered.

---------------------------------------------------------------------------------------------------------------

## 7. The coordinator's question: is saturation component-wise at a first-saturation point?

1. **Sufficient.** CWM ⇒ openness, to all orders, with ties and with no sign condition (Prop. CW).
2. **Not automatic.** Non-CW saturations exist: the GHH light-cone configurations (null slice, vacuum, every
   superbalanced Q). There E_Q ≡ 0 holds through the modular structure of the conormals, and robustness is the
   one-sided majorization property. So "saturation ⇒ CW" is false without restricting to spacelike slices.
3. **Necessary where matter is strict.** By Prop. S, on any slice, if the conjecture holds then saturations whose
   non-CW pieces cross strict-NEC matter are CW. In a fixed spacetime, Prop. E makes E_Q ≡ 0 necessary.
4. **Why it cannot be shown with current tools.**
   * At a time-symmetric point, L1 proves CW by reweighting components with *Riemannian* metrics h′ on Σ₀, for
     which static RT validity is already known.
   * At a non-time-symmetric saturation, the only reweightings available are NEC spacetime perturbations
     (Prop. S) or edge bumps (Prop. E). Using either to conclude CW presupposes the inequality in the perturbed
     spacetime, which is circular.
   * A non-circular proof needs an auxiliary static model whose min-cut structure reproduces the HRT incidence
     data at the saturation. That is exactly what CONE3D_MAXIMIN 2.6 identifies as missing.
   * Maximin cannot supply it at crossing negative families (Example B: joint-maximin slices crease at first
     order).
5. **Evidence for SR on spacelike slices.** It is a theorem at time-symmetric points (L1). It holds at every
   saturation in 2+1 vacuum by the critical-point identity (Sec. 5.1). Numerically, 2+1 saturations on
   spacelike slices are CW up to ties, with the only exception near-null.

**The single missing lemma (SR), stated precisely.**
* *Statement.* Let (M, g) satisfy NEC and (R). Let σ be spacelike. Let Q be a superbalanced RT facet saturated
  at a configuration with nondegenerate HRT surfaces. Then the saturation is CWM.
* *Status.* SR + Theorem 1 + (C) + (H3_loc) + (ND) at saturation points ⇒ the global theorem on class 𝒟, by
  Theorem 2. Conversely, the global theorem ⇒ SR at every saturation whose non-CW pieces meet strict-NEC matter
  (Prop. S). Neither direction covers the vacuum non-CW case completely. There, the second-order light-cone
  problem of Sec. 4.6 is the concrete test.

---------------------------------------------------------------------------------------------------------------

## 8. Status

* **Proved** (mod (R) and the named hypotheses): Theorem 1 [mod (ND0); NEC, or (P) without NEC]; Theorem 2
  [mod (C), (H3_loc)]; Props. HJ, E, CW, S; the light-cone edge identity (4.6); Prop. N and its majorization
  corollary [unconditional, combinatorial].
* **Conditional.** The global theorem on 𝒟 ⇐ SR + (C) + (ND) at saturation points + (C_shape).
* **False.** The ordering lemma (4.4), even for MMI. Also "the path gives leverage": by Prop. E, failure at a
  first-saturation point means failure nearby off the path.
* **Open.**
  * SR itself.
  * Degenerate saturation points (folds, (ND) failure), which the method does not handle.
  * The second-order vacuum light-cone problem (4.6).
  * Configurations outside 𝒟: wrapped regions and whole boundary components, including RW-type data.
* **Global? PRL-grade?** The result is not global.
  * Theorem 1 is global in the spacetime and slice but local in region size, with non-uniform λ₀.
  * Theorem 2 is a reduction and is equivalent in strength to Theorem B of CONE3D_FLOWS.
  * The sharpest new content is Prop. S: under the conjecture, type-2 saturations are confined to NEC-saturating
    regions, and must be component-wise in strict-NEC matter. Prop. N is a clean combinatorial upgrade of
    GHHS/CFWX.
  * Combined with Theorems A/L, this is a solid JHEP/PRD-level package ("the covariant cone holds in every
    controlled regime; any violation needs a non-CW saturation in NEC-saturating geometry"). It is not a PRL
    proof of the conjecture.

## Files
* `CONE3D_GLOBAL.md`: this note.
* `hj_strip.py` / `.log`: Hamilton–Jacobi edge formula check (strips, d = 3, 4, 5).
* `ordering_test.py` / `.log`: abstract counterexample to the ordering lemma, with CW and light-cone controls.
* `ads3_cw_search.py` / `.log`: 2+1 vacuum critical-point identity and CW-or-tie search on spacelike slices.
* `nr_gadget.py` / `.log`: Prop. N gadget identity, the majorization corollary, and controls.
