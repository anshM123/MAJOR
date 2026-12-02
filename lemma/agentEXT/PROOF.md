# agentEXT: extremal reduction for T1 — what the critical points of the normalised functional look like

Labels: **PROVED** (complete proof here; identities/inequalities checked in `chk_ext.py` → `chk_ext.out`, tag [..]),
**NUMERICAL** (scripts and outputs named), **CONJECTURE**, **REFUTED** (exact counterexample).
Run: `cd lemma/agentEXT && python3 -I chk_ext.py > chk_ext.out` (a few minutes). All other scripts: see RESULTS.md.

**Summary.**
1. (PROVED, all n ≥ 3, all d) **Theorem R.** The T1 ratio r = −Q/√(SS′) (agentSHD Cor 2.2: T1 ⟺ r ≤ 1) has a singular
   boundary exactly where a frame vector is a product vector. On that boundary limsup r ≤ t = 2/3, while sup r ≥ 7/9.
   So the supremum is attained at an *interior* critical point, and
   **T1_n ⟸ T1_{<n} ∧ GM_n**, where GM_n says that *some* global maximiser of r has a product vector in its span or a
   common spectator. GM_n is nonvacuous: r* := max r is < 1 numerically. NUMERICAL: every maximiser found, for
   d = 2, n ≤ 7 and d = 3, n ≤ 5, is GHZ_m ⊗ product, which is in class P.
2. (PROVED) **The strong structure statement is false.** "Every critical point of r with r > 0 lies in P ∪ SPEC" fails.
   Every Dicke pair (D_k, D_l) is an exact critical point outside both classes. Exact counterexample:
   (W₃, W̄₃) = (D₁, D₂) at n = 3, with r = 3/4.
   - NUMERICAL: all such points found are saddles of index ≥ 2. There is also a non-symmetric saddle at n = 4
     (r = 0.7510096). No local maximum of r outside class P was found.
3. (NUMERICAL) **Local-SLOCC information cannot force the class.** At every Dicke-pair saddle, the Hessian of r restricted
   to local-SLOCC directions is ≤ 0. Finite SLOCC moves never increase r there. The ascent directions are non-local.
4. (PROVED) **Qubit-site SLOCC calculus.** Exact orbit formula Φ1(gCg†) = Φ1_{n−1}(Tr_j[(g†g⊗1)C]) + det(g†g)·Δ_j(C), with Δ_j
   a relative invariant. Hence T1_{n−1} plus Δ_j(C) ≥ 0 at one qubit site gives T1_n on the whole GL(2)_j-orbit.
   Also the singlet ("spin-flip") form of Φ1 for qubits.
5. (NUMERICAL / REFUTED) **AH_tw.** In basis form R′ = |z|/(tB_t + √(ab)), there are local maxima outside
   anchored ∪ product-cut: the Bell family at n = 2, with R′ = 5/6. So "local maxima lie in the classes" is false for AH_tw.
   For AH the global maximum 1 is attained on the anchored equality manifold, so a structure theorem there must be about
   the tight set itself. See §4.

---

## 0. Conventions (agentSHD, agentMON, agentOVR)

**Sites and patterns.**
- Sites 1..n, each C^d. Π_T = ⊗_{j∈T}P^a_j ⊗_{j∉T}P^s_j.
- t = 2/3, λ = 1 + 2t, c1(k) = (−1)^k(λ^k − 1) + 2t[k odd].
- Φ(X, Y) := Σ_T c1(|T|)Tr[Π_T(X⊗Y)] and Φ1(C) = Φ(C, C).

**[W1]** Σ_T c1(|T|)Π_T = ⊗_j(−t + (1+t)F_j) − (1+t)F_{[n]} + t·1. Hence
  Φ(X, Y) = Σ_R ω_R Tr(X_R Y_R) = Tr[W(X)Y], with
  ω_R = (−t)^{n−|R|}(1+t)^{|R|} − (1+t)[R = [n]] + t[R = ∅],
  W(X) := Σ_R ω_R X_R ⊗ 1_{R^c}, and X_R = Tr_{R^c}X.
- Proof: per site, P^s − λP^a = −t + (1+t)F. Also Σ_T(−1)^{|T|}Π_T = F_{[n]} and Σ_{T odd}Π_T = (1 − F_{[n]})/2. ∎

**Frames and the ratio.**
- A frame U = (u0, u1) is orthonormal. S = Φ(u0u0†), S′ = Φ(u1u1†), Q = Φ(u0u0†, u1u1†).
- agentSHD Cor 2.2: T1_n ⟺ Q ≥ −√(SS′) for every orthonormal frame. Frames with S = 0 or S′ = 0 have a product vector
  in their span, so they are covered by Theorem P.
- Fr° := {frames with S, S′ > 0}, and on it **r(U) := −Q/√(SS′)**. Hence **T1_n ⟺ r ≤ 1 on Fr°**.

**Classes.**
- **P**: span U contains a product vector. T1 is proved here (agentSHD Thm P).
- **SPEC**: span U = (plane on a core) ⊗ φ, with φ a common vector on ≥ 1 spectator sites. T1 for the core implies
  T1 (agentSHD Thm Sp).

**Product geometry.**
- For a unit product π, use a product basis with |0⟩_j = π_j, and let E(x) = {j : x_j ≠ 0}.
- V_k(π) := span{|x⟩ : |E(x)| = k}, and V_{≥2}(π) similarly.
- g(m) := t + (−t)^m for m ≥ 1, with g(0) := 0.
- h(m) := (1+t)^m + (−t)^m − 1.
- On m ≥ 2, min g = g(3) = 10/27 and min h = h(2) = 20/9 [GROW].

---

## 1. The singular boundary of r and the reduction theorem (PROVED, all n, all d)

**Lemma 1.1 (operator thinning; agentSHD Lemma 3.1).** For a unit product π, W(ππ†) = Σ_x g(|E(x)|)|x⟩⟨x| ⪰ 0 [THIN].
Hence:
- Q(π, w) = Σ_x|w_x|²g(|E(x)|) ≥ 0;
- for w ⊥ π, Q(π, w) = 0 ⟺ w ∈ V_1(π);
- S(u) = 0 ⟺ u is a product. Indeed, S(u) ≥ (40/9)(1 − s_∅(u)), since the self-law lives on even T and c1(2j) ≥ c1(2).

**Lemma 1.2 (quadratic growth off the product manifold).** Let u be a unit vector and π a closest unit product, i.e. one
maximising |⟨π|u⟩|. Fix phases so that u = cπ + εa with c = √(1−ε²) and a ⊥ π a unit vector. Then:
- a ∈ V_{≥2}(π);
- S(u) = c²ε²s(a) + 4cε³Re Φ(πa†, aa†) + ε⁴S(a) exactly;
- s(a) = 2Σ_x|a_x|²h(|E(x)|) ≥ 40/9.

So S(u) ≥ (40/9)ε² − Kε³, with K depending only on n and d. [GROW, err 1e−15]

*Proof.*
1. **First-order condition.** Perturb π inside the product manifold, π → π + δv with v ∈ V_1(π). Maximality forces
   ⟨v|u⟩ = 0, so a ⊥ V_1(π).
2. **Expansion of S.** Expand Φ(uu†, uu†) in ε. The terms in ε⁰ and ε¹ vanish, because W(ππ†)π = g(0)π = 0.
3. **The ε² coefficient.** It is c²[Φ(πa† + aπ†) + 2⟨a|W(ππ†)|a⟩]. By [W1], with (πa†)_R = |0_R⟩⟨a_{R;0}| and
   a_{R;0} := (1_R ⊗ ⟨0_{R^c}|)a:
   - Φ(πa†, πa†) = Σ_R ω_R⟨0_R|a_{R;0}⟩^* … = 0, because ⟨0_R|a_{R;0}⟩ = ⟨π|a⟩ = 0;
   - Φ(πa†, aπ†) = Σ_x|a_x|²Σ_{R⊇E(x)}ω_R = Σ_x|a_x|²((1+t)^{|E(x)|} − 1 − t);
   - ⟨a|W(ππ†)|a⟩ = Σ_x|a_x|²g(|E(x)|).
   Adding these gives s(a).
4. **The bound h ≥ 20/9.** h(2) = 2t(1+t) = 20/9 and h(3) = 10/3. Also
   h(m+2) − h(m) = (1+t)^m(2t+t²) − t^m(1−t²) > 0. ∎

**Lemma 1.3.** For a unit product π and w ∈ V_1(π): W(ww†)π = κπ, with κ = Σ_R ω_R Σ_{j∉R}‖w_j‖² [V1, residual 3e−16].

*Proof.* Write w = Σ_j|w_j⟩_j⊗|0⟩_rest with w_j ⊥ |0⟩. Then
(ww†)_R = Σ_{j,k∈R}|w_j0⟩⟨w_k0| + (Σ_{j∉R}‖w_j‖²)|0_R⟩⟨0_R|. The first part annihilates |0_R⟩. ∎

**Lemma 1.4 (second-order forms at a one-site frame).**
- **Setting.** π = |0ⁿ⟩, π₁ = |1⟩₁|0^{n−1}⟩, a ∈ V_{≥2}(π), b ∈ V_{≥2}(π₁).
- **Notation.** E₁(x) is the excitation set relative to π₁.
- **Formulas.**
  - X(a,b) := Φ(πa† + aπ†, π₁b† + bπ₁†) = −2t Re Σ_{x: x₁=0}(1+t)^{|E(x)|} ā_x b_{x+e₁};
  - A(a) := ⟨a|W(π₁π₁†)|a⟩ = Σ_x|a_x|²g(|E₁(x)|);
  - B(b) := ⟨b|W(ππ†)|b⟩ = Σ_x|b_x|²g(|E(x)|).
  - [ONE, err 7e−16]
- **Inequality.**

  −X(a,b) − 2√(A(a)B(b)) ≤ t·√(s(a)s(b)),

  with equality on spectator data a = |0⟩₁χ, b = |1⟩₁χ.
  [ONE: numerical sup = 0.6666666666; SPEC1: r ≡ t on one-site-core ⊗ spectator frames, err 1e−15]

*Proof.*
1. **Formula for X.** In Φ(πa†, π₁b†), each R-term contains ⟨a|π₁⟩ or ⟨a|π⟩, both 0.
2. For Φ(πa†, bπ₁†), only R ∌ 1 survives, because ⟨π₁,R|0_R⟩ = 0 if 1 ∈ R. Each such R-term pairs a_x (x₁ = 0, E(x) ⊆ R)
   with b_{x+e₁}.
3. Σ_{E⊆R⊆[n]∖1}ω_R = (1+t)^{|E|}·(−t).
4. **The inequality.** For x with x₁ = 0 and m = |E(x)| ≥ 2, put α_x = |a_x| and β_x = |b_{x+e₁}|. Then
   - |E₁(x)| = m + 1 for a_x;
   - b_{x+e₁} has excitation set of size m + 1 relative to π, and m relative to π₁.
   Dropping unpaired components only increases A, B, s(a), s(b). Using (1+t)^m = h(m) + g(m+1)/t:

   −X ≤ 2tΣ_x h α_xβ_x + 2Σ_x g(m+1)α_xβ_x ≤ 2t√(Σhα²·Σhβ²) + 2√(A B) ≤ t√(s(a)s(b)) + 2√(AB). ∎

**Lemma 1.5 (first-order terms near a one-site pair).**
- **Setting.** π, π′ are unit products with site overlaps c_j := ⟨π′_j|π_j⟩, where |c₁| ≤ ½ and |c_j| ≥ ½ for j ≥ 2.
  Put η² := Σ_{j≥2}(1 − |c_j|²).
- **Claim.** For every unit a ∈ V_{≥2}(π):

  |⟨a|W(π′π′†)|π⟩| ≤ K(|c₁|η + η²)  and  Q(π, π′) ≥ k·η²,

  with K = 2·4ⁿ and k = g(2)(3/4)4^{−(n−2)}.
- Also |c₁| ≤ 2^{n−1}|⟨π|π′⟩|. [CLAIMF: ratio ≤ 0.60 over scales 10^{−1..−3}]

*Proof.*
1. **Spectral form.** W(π′π′†) = Σ_{|F|≥2}g(|F|)P′_F, where P′_F projects onto excitation set exactly F relative to π′.
2. **Expansion.** Write π′_j = c̄_jπ_j + β_j with β_j ⊥ π_j. Each tensor factor of P′_Fπ is a combination of π_j and β_j:
   - for j ∈ F, the factor is (1−|c_j|²)π_j − c_jβ_j;
   - for j ∉ F, it is |c_j|²π_j + c_jβ_j.
3. **Pairing with a.** Since a ⊥ V_0 ⊕ V_1, only terms with ≥ 2 β-factors survive. Each such term is bounded by a
   product containing |c₁||β_k| or |β_j||β_k| with j, k ≥ 2. Summing over F and the terms gives the first bound.
4. **Lower bound on Q.** Q ≥ Σ_{k≥2}g(2)‖P′_{{1,k}}π‖² = g(2)Σ_k(1−|c₁|²)(1−|c_k|²)Π_{j≠1,k}|c_j|².
5. **Last claim.** |⟨π|π′⟩| = Π_j|c_j|. ∎

**Proposition 1.6 (boundary values of r).** Let U* = (u0*, u1*) lie in the closure of Fr° but not in Fr°. Without loss of
generality u0* = π is a product. Then exactly one of three cases holds:

- **(a)** Q(π, u1*) > 0. Then r → −∞ at U*.
- **(b)** u1* ∈ V_1(π) and u1* is entangled. Then limsup_{U→U*} r(U) ≤ 0.
- **(c)** u1* = |b⟩_j ⊗ π_rest, a one-site frame. Then limsup_{U→U*} r(U) ≤ t = 2/3.

This is sharp: r ≡ t on one-site-core ⊗ spectator frames.
- NUMERICAL (`bl_test.py`): sup r on frames at distance ε from the boundary point is 0.18 / 0.019 / 0.0019 in case (b)
  (ε = 10^{−1,−2,−3}), and exactly 0.66667 in case (c), for n = 3, 4 (d = 2) and n = 3 (d = 3).

*Proof.*

**Cases are exhaustive.** By Lemma 1.1, Q(π, u1*) = 0 with u1* ⊥ π forces u1* ∈ V_1(π). A product vector in V_1(π) is a
single-site deviation.

**(a)** Q is continuous and S → 0.

**(b)** Write u0 = cπ_k + εa (Lemma 1.2). Then π_k → π up to phase, and S ≥ (40/9)ε²(1 − o(1)) while S′ → S′(u1*) > 0.
Expand

  Q = ⟨u1|W(u0u0†)|u1⟩ = c²⟨u1|W(π_kπ_k†)|u1⟩ + 2cε Re⟨a|W(u1u1†)|π_k⟩ + ε²Φ(aa†, u1u1†).

- The first term is ≥ 0 (Lemma 1.1).
- The third term is O(ε²).
- In the middle term, W(u1u1†)π_k → W(u1*u1*†)π = κπ (Lemma 1.3), and ⟨a|π_k⟩ = 0. So
  ⟨a|W(u1u1†)|π_k⟩ = ⟨a|(W(u1u1†)π_k − κπ_k)⟩ → 0.

Hence −Q ≤ o(ε) and r ≤ o(1).

**(c)** Take local unitaries so that u0* = |0ⁿ⟩ and u1* = |1⟩₁|0^{n−1}⟩.

1. **Decomposition.** Write u0 = cπ + εa and u1 = c′π′ + δb with closest products (Lemma 1.2). Then ε, δ > 0 → 0 and
   (π, π′) → (u0*, u1*). Put M_0 = c²ππ†, M_1 = cε(πa† + aπ†), M_2 = ε²aa†, and N_j likewise for u1. Expand
   Q = Σ_{i,j≤2}Φ(M_i, N_j).
2. **Zeroth order.** q := Φ(M_0, N_0) = c²c′²Q(π, π′) ≥ 0.
3. **Mixed first-order terms.** By Lemma 1.5, |Φ(M_1, N_0)| + |Φ(M_0, N_1)| ≤ 2K(ε + δ)(|c₁|η + η²).
4. **Using orthogonality.** From ⟨u0|u1⟩ = 0:

   |⟨π|π′⟩| ≤ 2[(ε + δ)√(Q(π,π′)/g(3)) + εδ].

   This uses |⟨a|π′⟩| ≤ ‖P_{V≥2(π)}π′‖ ≤ √(Q(π,π′)/g(3)) from Lemma 1.1, and likewise for ⟨π|b⟩. Combined with
   η ≤ √(q/k), the mixed first-order terms are ≤ o(1)·q + o(εδ).
5. **Diagonal second-order terms.** Φ(M_2, N_0) = c′²ε²A(a), with A computed at the pair (π, π′). Also
   Φ(M_0, N_2) = c²δ²B(b) and Φ(M_1, N_1) = cc′εδX(a, b).
6. **Remainder.** The terms with i + j ≥ 3 and i, j ≥ 1 are O(εδ(ε + δ)).
7. **Lower bound on Q.** By AM–GM:

   Q ≥ (1 − o(1))q + εδ[2√(AB) + X] − o(εδ) ≥ εδ[2√(AB) + X] − o(εδ).

8. **Conclusion.** With Lemma 1.2 for S and S′:

   r ≤ (−X − 2√(AB))/√(s(a)s(b)) + o(1).

   The function Ψ := −X − 2√(AB) − t√(s(a)s(b)) is LU-invariant and continuous on the compact bundle
   {(π, π′, a, b) : a ∈ V_{≥2}(π), b ∈ V_{≥2}(π′) unit}, since the tangent spaces of the product manifold vary
   continuously. By Lemma 1.4, Ψ ≤ 0 on one-site pairs. Hence Ψ ≤ o(1) near them, and s ≥ 40/9 gives
   limsup r ≤ t. ∎

**Theorem R (reduction to interior maximisers).** Let n ≥ 3 and d ≥ 2.
1. r attains its supremum r*_n on Fr°.
2. r*_n ≥ r(GHZ₃ ⊗ |0⟩^{n−3}) = 7/9.
3. Every global maximiser is an interior critical point of r.
4. T1_n ⟺ r*_n ≤ 1.
5. Consequently **T1_n ⟸ T1_m (m < n) ∧ GM_n**, with:

   **GM_n:** some global maximiser of r lies in P ∪ SPEC.

*Proof.*
- Frames form a compact set. A maximising sequence has a limit point U*. If U* ∉ Fr°, Proposition 1.6 gives
  limsup r ≤ t < 7/9 ≤ r*, a contradiction. So U* ∈ Fr° is an interior maximiser, hence critical.
- **If U* ∈ P:** Theorem P gives Φ1(C) ≥ 0 for every C on its span, so r(U*) ≤ 1.
- **If U* ∈ SPEC:** Theorem Sp gives Φ1(C) = E[λ^M]Φ1(C_c) + (E[λ^M] − 1)(σ₁² + σ₂² − 2tσ₁σ₂) ≥ 0 by T1 for the core.
  So again r(U*) ≤ 1. ∎

GM_n is **nonvacuous**: r*_n < 1 numerically (§2), so the global maximisers are honest interior points with a value below
the threshold. Only *one* maximiser in the classes is needed. Theorem R makes no claim about other critical points, and
§2 shows that none can be made from first-order information.

---

## 2. Critical points outside the classes exist (PROVED existence; NUMERICAL indices)

**Proposition 2.1 (symmetric criticality).** Let G be a compact group acting on the pairs of orthogonal lines by local
unitaries, site permutations and complex conjugation; r is G-invariant. If a frame's pair of lines is an isolated fixed
point of a subgroup H ≤ G, the frame is a critical point of r (Palais).

**Corollary 2.2 (class-P critical points).** GHZ_m ⊗ |0⟩^{n−m} = ((a + b)/√2, (b − a)/√2), with a = |1^m0^{n−m}⟩ and
b = |0ⁿ⟩, is a critical point of r for every m ≥ 2, n and d.

*Proof.* Take H generated by:
- the diagonal phase torus at the core sites, |1⟩_j → e^{iθ_j}|1⟩_j with Σθ_j = 0. Its trivial isotypic part is
  span{a, b};
- the stabiliser of |0⟩ at spectator sites and of span{|0⟩, |1⟩} at core sites (for d > 2);
- the flip X^{⊗m} on the core, which exchanges a and b.

The H-fixed lines near u0 and u1 lie in span{a, b} and are fixed by the flip. The only such lines are [a + b] and [a − b],
which are isolated. ∎ [SC: |grad r| ≤ 4e−15, n = 3..6, also LU-rotated and d = 3 embeddings]

**Corollary 2.3 (Dicke pairs; outside the classes).** For n ≥ 3 and 1 ≤ k < l ≤ n − 1, the frame (D_k, D_l) is a critical
point of r.
- The collective phase U(1) (charge k ≠ l) together with S_n leaves only the lines [D_k] and [D_l] fixed nearby.
- Its span contains **no product vector**. A product vector in the symmetric subspace has the form v^{⊗n}, and its D_0
  and D_n coefficients cannot both vanish unless v = 0.
- It has **no spectator**. The single-site marginals of D_k (1 ≤ k ≤ n−1) are mixed, so ρ_B of the projector is never
  pure.

[SC: gradients ≤ 4e−15 at all Dicke pairs, n ≤ 6]

**REFUTED: "every critical point of r with r > 0 lies in P ∪ SPEC".**
- **Exact counterexample:** n = 3, d = 2, U = (W₃, W̄₃) = (D₁, D₂).
  - S = S′ = 40/27, Q = −10/9, so **r = 3/4**.
  - max_π‖P_Uπ‖² = 3/4, so there is no product vector.
  - [SC; chk_ext.out]
- Further exact critical points with r > 0 outside the classes include:
  - (D₂, D₃) at n = 5, with r = 22/27;
  - (D₃, D₄) at n = 7 (r = 0.8599) and at n = 8 (r = 0.8647) (`dicke_crit.out`).
- NUMERICAL (Hessians, `dicke_crit.out`, `nt_*.out`): every one of them is a **saddle**. The number of ascent directions
  is:

  | point | ascent directions |
  |---|---|
  | (D₁, D₂), n = 3 | 2 |
  | (D₁, D₂), n = 4 | 5 |
  | (D₂, D₃), n = 5 | 2 |
  | (D₁, D₄), n = 5 | 42 |

- The Levenberg–Marquardt critical-point search (`newton_t1.py`) also finds a non-symmetric saddle at n = 4:
  - r = 0.75100957, index 2;
  - single-site spectra (0.392, 0.608) ×3 and (0.497, 0.503);
  - max product overlap 0.99963, so the span has no product vector;
  - file `pts/nt_n4_d2_s1_0.npy`.
- Further OUT saddles at n = 4 were met while ascending from (D₁, D₂): r = 0.7508975 (index 3) and r = 0.6947285
  (index 4).
- Following the unstable directions of every OUT saddle (with a small random kick) always ends at a class-P local maximum:
  GHZ₃ for n = 3 and n = 4, GHZ₅ for n = 5 (`unstable.out`, `unstable2.out`).
- The class-P point GHZ₄ is itself a saddle: 8 ascent directions at n = 4, 10 at n = 5.
- GHZ₃ ⊗ 0 (n = 4, 5) and GHZ₅ (n = 5) are local maxima.

**Proposition 2.4 (local SLOCC cannot see the class) — NUMERICAL.**
- At every Dicke-pair saddle with r > 0 (n ≤ 5), the Hessian of r restricted to local-SLOCC directions
  δU = (Σ_jX_j)U, X_j ∈ gl(2), has top eigenvalue 0 (`slocc_dirs.out`).
- At (D₁, D₂) for n = 3, 4, 5, at (D₂, D₃) for n = 5, 6, and at (D₃, D₄) for n = 6, 120 random finite SLOCC moves all
  decrease r (best change between −3e−4 and −1e−3). A local maximisation over the GL(2)ⁿ-orbit started at g = 1 gains
  ≤ 2e−15 (`slocc_finite.out`).
- So the Dicke pairs are local maxima of r **on their SLOCC orbit**. Their ascent directions are non-local.
- At GHZ₄ (a class-P saddle) all 8 ascent directions are SLOCC.

**REFUTED (consequence): "stationarity + second order in all local SLOCC directions forces a product vector".** The Dicke
pairs are counterexamples. Any proof of GM_n must use non-local (plane) directions, or global information.

---

## 3. SLOCC calculus at qubit sites (PROVED)

**Proposition 3.1 (orbit formula).** Let site j be a qubit and g ∈ GL(2) act on site j, with H := g†g. Put
C_H := Tr_j[(H⊗1)C] (an operator on n − 1 sites) and

  Δ_j(C) := Φ1_n(C) − Φ1_{n−1}(Tr_jC) = −2(1+t)Σ_{T∌j}(−1)^{|T|}(λ^{|T|} − 1) p_{T∪j}(C).

Then

  **Φ1_n(gCg†) = Φ1_{n−1}(C_H) + det(H)·Δ_j(C)**,  and  **Δ_j(gCg†) = |det g|²Δ_j(C)**.

[ORB: rel. err 1e−15, 2e−14]

*Proof.*
1. Σ_{T∌j}c1Π_T = P^s_j⊗W⁰ and Σ_{T∋j}c1Π_T = P^a_j⊗W¹.
2. For a qubit, (g⊗g)†P^a(g⊗g) = det(H)P^a, since Λ²C² is one-dimensional. Then
   (g⊗g)†P^s(g⊗g) = H⊗H − det(H)P^a.
3. Hence Φ1(gCg†) = Tr[(H⊗H⊗W⁰)(C⊗C)] + det(H)·Tr[(P^a_j⊗(W¹ − W⁰))(C⊗C)].
4. The first term is Φ1_{n−1}(C_H), since W⁰ is the (n−1)-site Φ1 operator.
5. Setting H = 1 identifies the bracket with Δ_j.
6. c1(k+1) − c1(k) = −2(1+t)(−1)^k(λ^k − 1) (agentMON §2) gives the closed form. ∎

**Corollary 3.2.** Assume T1_{n−1} (any C on n−1 sites). If some qubit site j has Δ_j(C) ≥ 0, then T1_n holds on the whole
orbit {gCg† : g ∈ GL(2)_j}.

*Proof.* C_H is PSD of rank ≤ 2. So Φ1_{n−1}(C_H) ≥ 0, and det H ≥ 0. ∎

Conversely, T1_n on the orbit ⟺ inf_{H≻0}Φ1_{n−1}(C_H)/det H ≥ −Δ_j(C). This is a Lorentz-cone copositivity condition,
and both sides are relative invariants of weight |det g|².

**Corollary 3.3 (second-order condition at a hypothetical negative minimiser).**
- **Hypothesis.** C* minimises N = Φ1/(TrC)² over rank-≤2 PSD C, and N* := N(C*).
- **Claim.** For every qubit site j, the quadratic form

  F_j(K) := Φ1_{n−1}(C_K) + det(K)Δ_j(C*) − N*⟨K, ρ_j⟩²

  (ρ_j the site-j marginal of C*) is **positive semidefinite on all of Herm(2)** (indefinite K included), and F_j(1) = 0.

*Proof.* F_j ≥ 0 on the cone {H ≻ 0} and vanishes at the interior point 1. A quadratic form with that property has
F_j(1 + sK) = s²F_j(K). ∎

- In particular Φ1_{n−1}(C₀₀ − C₁₁) ≥ Δ_j + N*(a − b)², where a = TrC₀₀ and b = TrC₁₁.
- None of these conditions produced a contradiction. Proposition 2.4 explains why: they hold at genuine non-class
  critical points.

**Proposition 3.4 (singlet form of Φ1 for qubits).** With C̃_S = σ_y^{⊗S}C̄_Sσ_y^{⊗S}:

  Φ1(C) = Σ_{|S|≥2}(−1)^{|S|}((1+t)^{|S|} − 1 − t)·Tr(C_S C̃_S).   [AFORM: rel. err 4e−16, n = 2..5]

*Proof.* Π_T = Σ_{U⊆T^c}(−1)^{|U|}P^a_{T∪U}⊗1. Möbius inversion gives Φ1 = Σ_Sĉ(|S|)a_S, with
ĉ(s) = Σ_kC(s,k)(−1)^{s−k}c1(k) = (−2)^s((1+t)^s − 1 − t). For qubits, a_S = Tr[P^a_S(C_S⊗C_S)] = 2^{−|S|}Tr(C_SC̃_S). ∎

- The coefficients alternate in sign: + at |S| = 2, − at |S| = 3, and so on.
- Under local SLOCC, Tr(C_SC̃_S) picks up Π_{j∈S}|det g_j|², and its S^c-part is "measured" by H_{S^c}. This is the
  multi-site version of Proposition 3.1.

**Remark (wrong normalisation).** NUMERICAL (`orbit_t1.py`): minimising N = Φ1/(TrC)² over the local GL(d)ⁿ-orbit of a
random rank-2 C always drives some g_j to the boundary (cond ~10⁸–10¹²). The limit is a one-site frame, where N = 0. So
"orbit infimum attained at the boundary" carries no information for N. The ratio r, whose singular boundary is controlled
by Proposition 1.6, is the right normalisation.

---

## 4. AH_tw on general frames (NUMERICAL; one REFUTATION)

**Functional.** R′(U, V) = |z|/(tB_t + √(ab)) in the basis form of agentOVR Prop 2:
- a = ⟨u0v0|Â|u0v0⟩, b = ⟨u1v1|Â|u1v1⟩, z = ⟨u0v1|Â|u1v0⟩;
- AH_tw ⟺ R′ ≤ 1 for all frames (the basis is part of the frame).

**Search.** R′ was maximised from random starts (`crit_ah2.py`). Each converged point was classified as:
- **ANCH**: ε(U,V) = min⟨uv|Â|uv⟩ = 0, i.e. a common product vector (agentOVR Thm 1);
- **CUT**: a common product cut;
- **OUT**: neither.

**REFUTED: "every local maximum of the AH_tw ratio lies in ANCH ∪ CUT".** At n = 2 (d = 2 and d = 3), L-BFGS converges
(|grad| ≤ 3e−9) to a continuum of local maxima with:
- R′ = 5/6 exactly: a = b = 2/3, |z| = 10/9, B_t = 1;
- ε(U,V) between 0.005 and 0.51, so not anchored;
- n = 2, so no cut.

The value matches the Bell frame u₀ = v₁ = φ⁺, u₁ = v₀ = ψ⁺ (agentSV NOTES, "Option 1 REFUTED"). AH₂ itself is PROVED
(agentAMAH3d/AUDIT2), so this kills only the local-maximum form of the structure approach for AH. The global maximum
R′ = 1 is attained on the anchored equality manifold: in the runs, R′ → 1 only at anchored frames with span U = span V
(ah2_*.out). At n = 3 (d = 2, 3) and n = 4 (d = 2), all 45 ascents ended at anchored frames: GHZ-type local maxima
(R′ = 106/121 at n = 3, 0.924092 at n = 4) or R′ → 1. None was OUT.

**Status for AH.** The analogue of Theorem R needs the singular set {tB_t + √(ab) = 0} and the tight set {R′ = 1}. Unlike
T1, the AH maximum equals the threshold, on the whole OVR equality manifold. So "global maximisers lie in the classes" is
the statement "every tight frame is anchored or product-cut". That statement is **NUMERICAL** (all runs, RESULTS.md),
and it is not a reduction that leaves slack.

---

## 5. What is proved, and the single remaining gap

**PROVED (all n ≥ 3, all d):**
- Theorem R: the T1 ratio r attains its maximum at interior critical points (Proposition 1.6: boundary limsup ≤ 2/3 < 7/9),
  and T1_n ⟸ T1_{<n} ∧ GM_n.
- Corollaries 2.2 and 2.3: exact critical points inside class P (GHZ_m ⊗ product) and outside it (all Dicke pairs). The
  strong structure statement is REFUTED by (W₃, W̄₃), with r = 3/4.
- Propositions 3.1, 3.4 and Corollaries 3.2, 3.3: the qubit-site SLOCC calculus.

**NUMERICAL:**
- Every global maximiser and every local maximiser of r found lies in class P. There were 40 + 40 + 25 + 13 random
  ascents (d = 2, n = 4..7) and 40 + 25 + 10 (d = 3, n = 3..5). The maximisers are GHZ_m ⊗ product, with
  r* = 7/9, 7/9, 259/285, 63/68, 55/57 for n = 3..7.
- Every critical point outside the classes is a saddle (index ≥ 2), and SLOCC-flat.

**The single remaining gap (T1):** **GM_n**, that the maximum of r = −Q/√(SS′) over orthonormal 2-frames on (C^d)^{⊗n} is
attained at a frame whose span contains a product vector or which has a common spectator. Equivalently, by Theorem R, it
suffices to exclude a global maximiser outside P ∪ SPEC.
- Such a proof cannot be first-order: Dicke pairs are critical.
- It cannot be local-SLOCC second-order either: Dicke pairs are SLOCC-maximal.
- It must use ascent directions that move the plane non-locally. In every non-class saddle found, these exist.

For AH_tw the corresponding gap is the tight-set statement of §4. Its local-maximum version is false (Bell family, n = 2).
