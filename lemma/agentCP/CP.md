# agentCP: the corner conjecture CP is FALSE

Labels:
- **[proved]**: argument given here, or verified in exact rational or symbolic arithmetic;
- **[numerical]**: float optimisation;
- **[conjecture]**.

Inputs taken as TRUE: user notes SLICE_COMMON_SUPPORT, SLICE_PRODUCT_VECTOR, SLICE_QUANTITATIVE and ABSORPTION (including Addendum 15).

Only this directory was written. Nothing was committed, and all background jobs were killed.

Notation:
- C = s₁x₁y₁† + s₂x₂y₂† is the SVD of C;
- b_{kl} = B(x_k,y_l) = ε^{⊗n}(x_k⊗y_l);
- Q(C′) = D(C′) + ‖C′‖².

## 0. Verdict
- **CP is false [proved, exact].** At n = 3 there is an explicit rational rank-2 operator C_τ with every Tr_J C_τ = 0 for |J| ≥ 2, and an element C′ of its corner with
  **Q(C′) = 2(972τ² − 5)/243 < 0 for 0 < τ < √15/54.**
  - Padding with |0⟩⟨1| sites carries it to every n ≥ 3. Padding preserves both the slice and Q, since D(|0⟩⟨1|) = 1.
  - So Ω is not PPT, and hence not separable.
- **SC is untouched.** On this family 2S − S₁ = 2(17334τ⁴ + 864τ² + 2059)/(2187τ⁴) > 0, and S₁/S ≈ 0.12, far below 2.
- **The failure needs very unequal singular values.**
  - On the exact family, λ_min(G) < 0 only for s₂/s₁ ≲ 0.01.
  - A ratio homotopy (`ratio3.py`) keeps λ_min < 0 up to s₂/s₁ ≈ 0.026 [numerical]. Two points were re-verified by brute-force partial traces: s₂/s₁ = 0.0191 gives λ_min = −0.0142, and s₂/s₁ = 0.0231 gives −0.0059.
  - Every search with s₂/s₁ ≥ 0.02 from random or unconstrained-bad seeds ended at exactly 0, at a qubit corner (§1.6).
- **Reading.** The slice condition on C controls the corner only through C itself. As s₂/s₁ → 0, the antidiagonal direction x₁y₂† − x₂y₁† becomes completely unconstrained.

## 1. Structure of G [proved]
1. **Formula for G.** ⟨Tr_J(xy†), Tr_J(x′y′†)⟩ = ⟨x⊗y′, F_J x′⊗y⟩, and Σ_J(−1)^{|J|}F_J = ∏(1−F_i) = B†B. Hence
   G_{(kl),(k′l′)} = ⟨b_{kl′}, b_{k′l}⟩ + δ, i.e. **G = Ξ^Γ + 1**, where Ξ = Gram(b_{kl}) ⪰ 0.
   Checked against brute-force partial traces (`t_check.py`, `verify.py`).
2. **In the SVD frame of L,** Q = σ₁²(1+‖b₁₁‖²) + σ₂²(1+‖b₂₂‖²) + 2σ₁σ₂Re⟨b₁₂,b₂₁⟩, and ⟨b₁₂,b₂₁⟩ = Σ_J(−1)^{|J|}⟨Tr_JD₁, Tr_JD₂⟩.
3. **Rank-one L.** Q(xy†) = 1 + ‖B(x,y)‖² > 0.
   - Every 2-plane of ℂ²⊗ℂ² contains a product vector, so G has at most one negative eigenvalue.
   - Hence **CP ⟺ det G ≥ 0.**
4. **Spectral bound.** λ_min(Ξ^Γ) ≥ −½ max_{φ max-ent}⟨φ|Ξ|φ⟩ ≥ −½λ_max(Ξ).
   - Proof: (ψψ†)^Γ has a single negative eigenvalue −√(pq) ≥ −½, with a maximally entangled eigenvector.
   - So λ_max(Ξ) ≤ 2 ⇒ CP holds.
   - The observed equality spectrum (0,2,2,2) is exactly Ξ = 2φφ†.
   - The trace version TrΞ ≤ 2 is FALSE on the slice: TrΞ = 4 occurs, with G = 2·1 [numerical, `ttsearch.py`].
5. **Off-slice −4/3.** D is multiplicative on tensor products. At n = 3, C′ = Π_{01}⊗|Φ⟩⟨Φ| gives D = (−1)(4/3)‖C′‖².
6. **Why the SF minima are exactly 0.**
   - On a corner with common qubit support at each site, Q = 2‖sym(C′σ_y^{⊗n}ᵀ)‖² ≥ 0 with no slice needed (S22 §2). It vanishes iff V is the σ_y-twist of Ū.
   - Every SF and agentCP minimiser with s₂/s₁ not small had all site marginals of rank 2, i.e. this trivial mechanism [numerical, `anal2.py`].
7. **n = 2 [numerical].**
   - At n = 2 the slice is just Tr C = 0. Every rank-2 corner contains an invertible traceless L, since the 3-plane of traceless L cannot lie in the quadric {det L = 0}.
   - So CP at n = 2 means "Q ≥ 0 for every rank-2 operator on ℂ³⊗ℂ³". Min 0 over 20 starts (`n2.py`), so it is consistent.
   - The counterexample therefore genuinely needs n ≥ 3.

## 2. The counterexample
**Limit-corner lemma [proved].** Take site 0 with levels e0, e1, and ξ_k, η_k on the other sites. Let
U = span{e0⊗ξ₁, e1⊗ξ₂} and V = span{e1⊗η₁, e0⊗η₂}. Since Φ factorises and the site-0 form is I − ww† (w on the (12),(21) dyads),
G = diag(1+‖B(ξ₁,η₁)‖², [[1, −h],[−h̄, 1]], 1+‖B(ξ₂,η₂)‖²), with h = ⟨B(ξ₁,η₁), B(ξ₂,η₂)⟩.
So λ_min = 1 − |h|, and the bad direction is x₁y₂† ∓ x₂y₁†.

**Slice realisation at n = 3 [proved].** Suppose:
- ⟨η₁,ξ₁⟩ = ⟨ν,ξ₁⟩ = ⟨η₁,μ⟩ = 0;
- Tr₁(ξ₁ν† + μη₁†) = 0 and Tr₂(ξ₁ν† + μη₁†) = 0;
- s₂⟨η₂,ξ₂⟩ = −⟨ν,μ⟩.

Then C_τ = τ⁻²(e0ξ₁ + τe1μ)(e1η₁ + τe0ν)† + s₂(e1ξ₂)(e0η₂)† lies on the slice for every τ > 0. As τ → 0 its corner tends to (U,V). This is a check of each pair and triple trace; site 0 kills every off-diagonal site-0 term.

**Explicit data.** Write e_{ij} = e_i⊗e_j on sites 1,2.
- ξ₁ = (e₀₀ + 8e₁₁ + 4e₂₂)/9
- η₁ = (8e₀₀ + e₁₁ − 4e₂₂)/9
- ξ₂ = η₂ = w = (−2e₀₀ + 2e₁₁ + e₂₂)/3
- ν = e₀₁ + e₁₀, μ = −ν, s₂ = 2

With these, h = −248/243, so the limit value is λ_min = −5/243.

**Exact verification.**
- `exact_cex.py` (Fractions): every |J| ≥ 2 trace is exactly 0. For C′ = x₁y₂† − x₂y₁†:
  - τ = 1/100 gives Q = −12257/303750;
  - τ = 1/20 gives Q = −257/12150.
- `exact_sym.py` (sympy, symbolic τ):
  - Q(C′) = 2(972τ²−5)/243;
  - ‖C′‖² = 2(1+2τ²);
  - the slice is verified symbolically.
- Float check (`exact_cex_float.py`): λ_min(G) agrees, and the n = 4 padded copy gives the same value.

**Best value in this mechanism.**
- Diagonal family: α + γ = 1, β² = 2αγ, c = α − γ. Then
  sup|h| = (1+c²)/4 + √(c²(1−c²) + (1+c²)²/16) [proved].
- Its maximum is 2/5 + 4√6/15 (sympy), so inf λ_min(G) ≤ (9 − 4√6)/15 ≈ −0.0532.
- Unconstrained optimisation over all limit corners of this shape, real or complex, reaches the same value [numerical, `limit.py`, `hmax.py`].
- The first failing corner was found by an optimiser that drove s₂ → 0 (`sr3_unc.log`). `ift.py` and `family.py` turned it into genuine rank-2 slice operators.

## 3. The ⊗(I + ε_iF_i) suggestion (coordinator / Addendum 15)
- **What it gives.** On corner dyads, ⊗(I + ε_iF_i) ⪰ 0 gives Ξ_ε ⪰ 0, i.e. (Σ_J ε^J F_J)^Γ ⪰ 0, where F_J is the 4×4 Gram form of ‖Tr_J XLY†‖². CP needs the Γ of the ε = (−…−) member to be ≥ −1. These are positivity statements in the x⊗y Gram, not in the realigned form.
- **SDP relaxation (`sdp_eps.py`) [numerical].** Constraints: F_J ⪰ 0, F_∅ = 1, all 2ⁿ constraints Ξ_ε ⪰ 0, and the slice F_J vec Σ = 0 for |J| ≥ 2.
  - The relaxation still allows Q(C)/S = −2 at n = 3 and −3 at n = 4.
  - So this family plus slice cannot prove even SC. This matches SF §2: dimension-free linear certificates fail.
- **Conclusion.** Any successful use of these operators must also use rank or local-dimension information. The CP counterexample shows it must also use the singular values.

## 4. What survives [conjecture / numerical]
- **DCP**: the 2×2 block of G on {x₁y₁†, x₂y₂†} (SVD frame of C) is PSD. This is equivalent to Q(aD₁+bD₂) ≥ 0 for all a, b, and it contains SC and Q(E) ≥ 0 (E = s₁D₁ − s₂D₂).
  - On the counterexample family its eigenvalues are ≈ (1.88, 2.19).
  - DCP minimisation (`dcp.py`, n = 3: 4 runs; n = 4: 1 run) gave min 0, attained only at SC-tight points (S₁/S = 2).
- **CP_ρ**: CP for s₂/s₁ ≥ ρ₀, with ρ₀ ≥ 0.026 needed. This has weak support: random floor searches gave 0 at ρ = 0.02, 0.1 and 0.3.
- **Lesson for SC.** Certificates must weight by Σ. Any statement uniform over the whole corner is false.

## Files
- Library and checks: `cplib.py`, `verify.py`, `t_check.py`.
- Exact counterexample: `exact_cex.py`, `exact_sym.py`, `exact_cex_float.py`.
- Mechanism: `limit.py`, `limit2.py`, `hmax.py`, `mech.py`, `family.py`, `ift.py`, `cont.py`.
- Searches: `search.py`, `search2.py`, `search3.py`, `ratio3.py`, `ttsearch.py`, `dcp.py`, `uncon.py`, `n2.py`.
- SDP: `sdp_eps.py`.
- Logs: `*.log`.
- Copied from agentSF (unmodified): `omega.py`, `gram4.py`, `s22lib.py`, `chk_ppt.py`.
