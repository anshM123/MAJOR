# Agent L: Faisal's NPT-bound-entanglement preprint (arXiv:2611.34921v1) and its qutrit reach

Labels: **[exact]** verified in exact arithmetic or exact symbolic algebra; **[num]** verified numerically;
**[read]** checked by reading the argument line by line; **[not checked]**.

## 0. Summary

1. **Faisal's d = 8 proof looks correct.** I found no gap.
   - Lemma 3: (2a)–(2d) hold for the Appendix-A matrix Q. **[exact]** (integer arithmetic, all 4096 rows, all charge blocks.)
   - Lemma 2, Lemma 4, Lemmas 5–6 and Appendix B: correct. **[read]**, with independent numerical spot checks of Lemma 4 at n = 1, 2. **[num]**
2. **For qutrits the mechanism cannot reach ρ(3, −1/2). It cannot reach any NPT qutrit Werner state either.**
   Take L, M in the covariant family. Then Lemma 4's conclusion Ω_{v,w} ⪰ 0 already fails at n = 1 for every
   α < α₁(3) = −0.1836066, the real root of 81α⁴ − 18α² + 68α + 13 = 0 in (−1, 0).
   - This is a *necessary* condition, so it rules out every certificate Q, one-copy or n-dependent.
   - The NPT threshold is −1/3, so the mechanism certifies only PPT qutrit Werner states.
   - The one-copy SDP certifies α ≥ −0.18312 (best qutrit α). **[num]**
3. **Across dimensions** the reachable |α|·d grows roughly like √d. d = 8 is the smallest dimension where the
   covariant mechanism reaches the NPT region. That explains Faisal's choice of d = 8 and his near-threshold α = −3/23.
4. **L_g and the box hypothesis (agent J §6) are out of reach of a Faisal-type certificate.** Both have a qutrit Werner
   factor at α = −1/2 on every old site, and the one-copy obstruction tensors through (§4).

## 1. Verification of the d = 8 claim

Systems are ordered (A_in, B_in, A_out, B_out). J = J_L ⊗ J_M, with J_L = 5I − 3F and J_M = 18I + 37uuᵀ.
Q = (1/40) Σ_π m_π U_π^{Γ₂}, with permutations in lexicographic order of (π(1), …, π(4)) and (U_π)_{r,c} = Π δ(r_i, c_{π(i)}).

- `v1_numeric.py` **[num]**:
  - Q is symmetric.
  - λ_min(J+Q) = 12.49, λ_min(J−Q) = 0 (to 1e−12), λ_min(Q^{Γin}) = 0.075.
  - The (2d) residual is 3e−14.
- `v2_exact.py` **[exact]**:
  - All matrices are scaled by 40, which makes them integer.
  - Off-block entries vanish exactly. The charge blocks have sizes {1:56, 3:336, 6:280, 22:8, 42:28}, which matches Table I.
  - Every block of 40(J±Q) and 40Q^{Γin} is PSD, by exact Fraction elimination (a zero pivot forces a zero row).
  - (J−Q)(u⊗I) = 0 holds exactly.
  - I checked all blocks, not just one representative per orbit.
- Lemma 1 (ρ^Γ u = −u/1448) and Lemma 2 (C(uuᵀ) = 37(23I − 3F)): Lemma 2 is checked **[exact]** in `v3_omega_n2.py`
  (integer-valued floats), and Lemma 1 **[read]**. The n-copy form is the tensor power.
- Lemma 4 **[read]**:
  - (i) The Choi matrix of S∘T is Q^{Γin}, and tensor powers preserve this.
  - (ii) (2d) gives S(|z⟩⟨u|) = C(|z⟩⟨u|), and the Hermiticity of J and Q gives the adjoint version. Products span.
  - (iii) J = J₊ + J₋ and Q = J₊ − J₋ give J^{⊗n} − Q^{⊗n} = 2Σ_{odd} J_{c₁}⊗…⊗J_{c_n} ⪰ 0. This is the standard
    odd-sign identity and it is correct.
  - The block-matrix manipulations are correct, including the transpose bookkeeping: the result is
    [[C(uu†), C(zu†)], [C(uz†), C(zz†)]] ⪰ 0, and E-congruence turns it into Ω_{v,w}.
  - Numerical spot check for Faisal's maps **[num]**:
    - n = 1: G(|01⟩) has λ_min = 1.48 > 0, and 20 random z give λ_min > 0.
    - n = 2: λ_min(G)/max|G| is +1.3e−2 for a random z, +2.0e−4 for z = |01⟩|23⟩ and +2.0e−4 for z = |01⟩⊗u (`v3.log`).
- Lemma 5 and Appendix B **[read]**:
  - (11) is correct.
  - E₀′ and E₁′ commute because E₀′ + E₁′ = Π. P commutes with both.
  - a_{0j} ≥ a_{1j} and b_{0j} ≤ b_{1j} hold, and the cross terms Tr(D_{ij}R_{vw}) vanish, which gives (7).
  - The four κ bounds are correct. (d) is exactly where Ω is needed, and (9) follows from Hölder.
  - Step 4 gives (5).
  - The rescaling X₀ → λX₀, X₁ → X₁/λ leaves K invariant.
  - The tensor-power step K^t ≤ 2g^t + 2h^t gives K ≤ g. The case h > g is handled by K ≤ √(p₀₀p₁₁) = g²/h, and the
    zero cases are fine.
- Lemma 6 **[read]**:
  - Rank-one D's give K = |τ_{00,11}|.
  - Cauchy–Schwarz over Kraus operators is correct.
  - The fidelity bound ½(s + √(s(1−s))) ≤ (1+√2)/4 is correct.
- Reductions **[read]**:
  - LOCC ⊂ SEP, and keeping one output pair is LOCC, so a bound F ≤ 0.604 < 1 gives E_D = 0.
  - A rank-2 projection with an NPT output would give an NPT two-qubit state. That state is distillable (HHH 1997), and
    the composite operation is separable, which contradicts the bound.
  - The corollary on additivity and convexity uses known results (Eggeling–Vollbrecht–Werner–Wolf,
    Vollbrecht–Wolf activation, Shor–Smolin–Terhal) correctly. **[read]**
- Remarks, not gaps:
  - The fidelity bound (1+√2)/4 is weaker than 1/2. That is enough, since only F < 1 is needed.
  - K ≤ (p₀₀p₀₁p₁₀p₁₁)^{1/4} is itself implied by "all rank-2 outputs PPT" (K ≤ min(√(p₀₀p₁₁), √(p₀₁p₁₀)) ≤ g).
    So Lemmas 5–6 lose nothing. All the strength sits in Lemma 4.
  - C_n is never copositive. The new idea is the anchored decomposition C = S + (C−S), with S co-CP and C−S CP, where
    S agrees with C on every |z⟩⟨u| and |S| ≤ C in the Choi sense. The decomposition is tensor-stable because of the
    odd-sign trick.

## 2. The analogous SDP, and the map of its feasible region

Setup (`sdp.py`):
- L(X) = a·TrX·I + b·Xᵀ and M(X) = c·TrX·I + e·X, normalised to a = c = 1.
- Then ρ ∝ (d+b+e)I + be·F, so α = be/(d+b+e).
- L is CP iff |b| ≤ 1, and M is CP iff e ≥ −1/d. NPT needs b < α < 0 < e.
- This is the general U-covariant family (J_L ∈ span{I, F}, J_M ∈ span{I, uuᵀ}). The mirror family, with the transpose
  on Bob's map, is equivalent.
- For fixed (L, M), J is invariant under Ū⊗U⊗Ū⊗Ū. Twirling therefore puts Q, without loss of generality, in the
  walled-Brauer commutant span{U_π^{Γ₂}}: 24 real coefficients with q_π = q_{π⁻¹}. This span is 23-dimensional at d = 3.
- The PSD constraints are imposed on one charge block per S_d-orbit (sizes ≤ 6d − 6). This is exact.
- (2d) is imposed on the charge sectors of u⊗|o⟩, with o ∈ {00, 01, 10}.
- The SDP maximises a margin t, with J+Q ⪰ tI, Q^{Γin} ⪰ tI and J−Q ⪰ 0. Bisection on α runs with an inner
  optimisation over b (`thresh.py`).
- Sanity check: Faisal's parameters give a feasible point with a large margin.

Results:
- α* is the most negative α certified by a one-copy Q. **[num]**: the SCS and Clarabel solvers agree to about 1e−7 on
  spot checks, and bisection resolution is ≤ 6e−5.
- α₁ is the n = 1 necessary bound from z = |01⟩, described in §3. It is **[exact]** for d = 3, 4 and **[num]** for d ≥ 5.

| d | α* (one-copy SDP) | α*·d | α₁ (n=1 necessary, z=\|01⟩) | α₁·d | NPT threshold −1/d | b* | e* |
|---|---|---|---|---|---|---|---|
| 3 | −0.18312 | −0.549 | −0.183607 | −0.551 | −0.3333 | −0.545 | 1.24 |
| 4 | −0.16972 | −0.679 | −0.171871 | −0.687 | −0.25 | −0.574 | |
| 5 | −0.15844 | −0.792 | −0.160078 | −0.800 | −0.2 | −0.593 | 1.61 |
| 6 | −0.14864 | −0.892 | −0.149008 | −0.894 | −0.1667 | −0.605 | 1.76 |
| 7 | −0.14004 | −0.980 | −0.140049 | −0.980 | −0.1429 | −0.612 | 1.90 |
| 8 | −0.13256 | −1.060 | −0.132595 | −1.061 | −0.125 | −0.616 | 2.02 |
| 9–12 | | | −0.1263, −0.1208, −0.1160, −0.1117 | −1.14 … −1.34 | | | |

Observations:
- The one-copy Q is essentially tight against the n = 1 necessary condition. Faisal's α = −3/23 = −0.13043 sits
  between −1/8 and α*(8) = −0.13256.
- **d = 8 is the smallest dimension where the covariant mechanism reaches the NPT region at all.** At d = 7, α₁·d = −0.980 > −1.
- For d = 3 the mechanism stops at α ≈ −0.183. It does not reach the PPT boundary −1/3, and it is far from the endpoint −1/2.
- Because it never enters the NPT region for qutrits, there is no qutrit certificate to write down.
- For the record, the Lemma 5–6 fidelity bound would be (1+√2)/4 in any dimension. That is enough for undistillability
  (only F < 1 is needed) but it is not < 1/2.

## 3. Why the endpoint is unreachable: the one-copy obstruction

**Necessary condition.**
- Lemma 4's conclusion, for all v with v + w = u_n, is equivalent (by the E-congruence, with z = v) to
  G_n(z) = [[C_n(uu†), C_n(zu†)], [C_n(uz†), C_n(zz†)]] ⪰ 0 for all z.
- This is (T_qubit ⊗ C_n)(|ξ⟩⟨ξ|) ⪰ 0 for ξ = |0⟩u_n + |1⟩z, i.e. copositivity of C_n on the planes through u_n.
- Taking z = |01⟩ ⊗ u_{n−1} gives G_n = G_1(|01⟩) ⊗ ρ̃^{⊗(n−1)}. So **failure at n = 1 kills the route at every n,
  for any certificate** (one-copy Q, n-dependent Q, or anything else that yields Lemma 4).

**Worst direction.**
- Numerically, the worst z is z = vec(Z) with Z rank one and nilpotent, i.e. a product vector orthogonal to u, such as
  |0⟩|1⟩ (`omega1.py`).
- Minimising over all z and over b gives α₁(3) = −0.18359 (`omega1_thresh.py`). That equals the z = |01⟩ value.

**Exact analysis** (`schur01.py`, sympy, a = c = 1).
- The Schur complement ρ − X C(zz†)⁻¹ X†, with X = C(|01⟩⟨u|), has eigenvalues:
  - d+b+e ± be (those of ρ);
  - λ_A = d+b+e − e²(1+b);
  - λ_B = (d+(d+1)b+e+be)/(1+b);
  - **λ_C = (d + (d+1)b + e(1+2b) − e²(1+b))/(1+b)**;
  - a pair λ_± = [−(b²e² − b² + be² − 2be − 2(d+1)b + e² − 2e − 2d) ± √(…)]/(2(1+b)).
- The pattern was derived symbolically at d = 3 and d = 4 and is linear in d. It was not proved for general d.
- For d = 3 and d = 4, λ_C binds; for d ≥ 5, λ₋ binds. The heuristic reason: for fixed b, λ_C ≥ 0 caps e at roughly
  √(d/(1+b)), while |α|·d ≈ |b|·e needs e ≳ 1/|b| just to reach the PPT boundary.
- d = 3, exactly: maximising −α on λ_C = 0 (Lagrange, then resultants, in `alpha1_poly.py`) gives α₁(3) as the root
  −0.183606590961694 of **81α⁴ − 18α² + 68α + 13**, at b = −0.543056 and e = 1.255005. **[exact]**
  - The other eigenvalues are positive there: 2.99, 3.07, 3.87, 0.31.
  - For α < α₁(3), every covariant (L, M) violates Ω ⪰ 0 at z = |01⟩.

**Caveats.**
- Non-covariant factorisations: ρ = J_{L∘M′}, with an arbitrary middle dimension k. An alternating SDP over
  (J_L, Q) and (J_M, Q) (`alt.py`) was run with k = 3 (a k = 4 run was started but stopped unfinished), from the covariant optimum and from perturbed
  starts, at α = −0.19 and −0.15. **[num, heuristic]**
  - From the covariant optimum it stays at the covariant value: the covariant optimum is a stationary point.
  - Perturbed starts end lower.
  - I found no improvement, but this is a non-convex search and it is **not a proof** that non-covariant factorisations fail.
- Lemma 5 only uses v = (Z⊗I)u_n with Z = N P N⁻¹ idempotent.
  - The idempotents Z_t = |0⟩⟨0| + t|0⟩⟨1| satisfy G((Z_t⊗I)u) → G(|01⟩) up to scale as t → ∞, so the obstruction
    persists inside this class of Z.
  - Whether Appendix B's N, P, built from actual filters X₀ and X₁, produce such Z_t is **[not checked]**.
  - A route that weakens Lemma 4 to only the v that Appendix B produces is not ruled out here. Proving that weaker
    statement is, however, essentially the original problem.

**Relation to OBSTRUCTIONS.md.**
- Barrier 1 (no fixed-level decomposable certificate):
  - Faisal's object is a decomposition of the factorisation map C_n = S_n + (C_n − S_n), co-CP plus CP. It is not a
    decomposable witness for Φ^{⊗N}, so the barrier does not apply to it directly.
  - Its price is the one-copy copositivity-on-anchored-planes condition, which is strong. At d = 3 it already fails
    inside the PPT region.
  - So the route is "decomposable at the level of C" and pays for it.
- Barrier 2 (Δ⊗id; cb-norm 17/15):
  - The certificate is per-factor and uses that every factor is the same (L, M, Q), so it is not of the
    Δ⊗id-contraction type.
  - It does not conflict with the barrier, but nothing in it is specific enough to the endpoint to help there.
- Barrier 3 (finite building blocks):
  - The route is a fixed finite building block (one Q), as the barrier anticipates. It succeeds only far from the
    endpoint, at α·d ≈ −1.06 in d = 8, where the per-copy negativity |α|d − 1 is small.
  - At the qutrit endpoint (α·d = −3/2), the needed negativity per copy is far beyond the |α|d ≲ 0.55 the route
    tolerates at d = 3.

## 4. Interaction with agent J's lemma L_g and the box hypothesis

- L_g reads q_n(a∧b) + g·q_n(Im(ab† − ba†)) ≥ 0. Like H_n(ℓ, u), it is a positivity statement for
  W^{⊗n} ⊗ σ_g, with W = ρ(3, −1/2)^Γ up to scale on every old site and σ_g an open-site weight.
- A Faisal-type certificate for it would need, at least, a Lemma-4-type Ω ⪰ 0 for the factorisation of the old sites.
  Choosing z = |01⟩ on one old site and the anchor u elsewhere factors G as G₁(|01⟩) ⊗ (PSD).
- G₁(|01⟩) is not PSD at α = −1/2 < α₁(3) for every covariant (L, M). So **no Faisal-type one-copy (or tensor-product)
  certificate proves L_g, for any g, or H_n**, with covariant local maps.
- This includes L_0 and L_1, i.e. EP_n itself: the route cannot even reproduce the black-box g ≤ 2 range.
- The route's only possible use for J's programme is the high-dimension, near-PPT regime. That regime is irrelevant to
  the qutrit endpoint.

## Scripts

| file | purpose |
|---|---|
| `v1_numeric.py` | d = 8 numerical check of (2a)–(2d) (about 3 min; writes a 128 MB Q_d8.npy, now deleted) |
| `v2_exact.py` | d = 8 exact integer and Fraction check of (2a)–(2d) (about 10 s) |
| `v3_omega_n2.py` | exact Lemma 2 check; numerical Lemma 4 check at n = 2 for Faisal's maps (log in `v3.log`) |
| `sdp.py` | covariant-family SDP with Q in the walled-Brauer commutant, on orbit-representative charge blocks |
| `thresh.py` | bisection for α*(d); logs in `thresh_d.log` |
| `scan3.py`, `scan_d.py` | coarse scans |
| `omega1.py`, `omega1_thresh.py` | n = 1 necessary condition, minimised over z (and over b) |
| `omega01.py` | α₁(d) at z = \|01⟩ for d = 3…12 |
| `schur01.py`, `alpha1_exact.py`, `alpha1_poly.py` | exact Schur-complement eigenvalues; the exact threshold and its quartic |
| `alt.py` | non-covariant alternating SDP search; log in `alt_runs.log` |

## Sum-of-products (added after the Pullagurla and Eriksson records)

### S1. Unflagged sums: the SDP for (2a)–(2d) **[num]**

Setup (`sdp_sum.py`):
- Each product of covariant CP maps L_t ⊗ M_t has Choi matrix in the tensor product of two 2-dimensional simplicial cones.
- So every sum Σ_t L_t ⊗ M_t is a nonnegative combination of the four extreme products L_± ⊗ M_r, where:
  - L_± = Tr·I ± T, with Choi I ± F;
  - M_1 = id, with Choi uuᵀ;
  - M_2 = d·Tr·I − id, with Choi dI − uuᵀ.
- The SDP over (λ ∈ ℝ⁴₊, Q) is jointly convex. It is normalised by C(uuᵀ) = I + αF.

Results:
- **d = 3: feasible down to α = −0.34480** (α·d = −1.034). This is in the NPT region, which confirms Remark 9(c) of Pullagurla.
  - The solution has λ ≈ (0, 0.287, 0.063, 0.005), so it is dominated by L₋ ⊗ id.
- **d = 4: feasible down to α = −0.28056** (α·d = −1.122).
- At α = −½ (d = 3) the best margin is −0.229, so the SDP is infeasible.

### S2. The one-copy obstruction for sums

- Lemma 4 does not use the product form. Moreover G_n(|01⟩ ⊗ u_{n−1}) = G_1(|01⟩) ⊗ ρ^{⊗(n−1)} still holds for C_n = C^{⊗n}.
- So G_1(z) ⪰ 0 for all z remains *necessary*, for every certificate type.
- What changes is the cone of C: G_1(|01⟩) is linear in λ, and the LMI threshold over sums is
  **α = −0.39538 (d = 3) and −0.34064 (d = 4)** (`g01_sum.py`) **[num]**. For single products it was −0.18361 and −0.17187.
- Consequently **α = −½ is excluded for every sum-of-covariant-products certificate** (unflagged, hence also flagged).
  - This is numerical LMI infeasibility; an exact dual certificate has not been written.

### S3. Lemma 5 for sums: what breaks, and the flag dilation

**What breaks.**
- With C_n = Σ_τ L_τ ⊗ M_τ (τ a string of n term labels), identity (11) becomes
  Tr(D_ij C_n(|x⟩⟨y|)) = ⟨y|Ê_ij|x⟩, where Ê_ij = Σ_τ E_i^τ ⊗ F_j^τ.
- Appendix B needs one split u_n = v + w that kills ⟨w|Ê_ij|v⟩ for all four (i, j), with ordered populations.
- That needs a single Alice-side projection commuting with every E_i^τ, which does not exist in general. So Lemma 5 does
  not follow from the unflagged certificate.
- Whether Ω ⪰ 0 for a common v implies undistillability by some other route is **[not checked]**; I found no argument.

**Flag dilation (the right replacement).** **[read; proof below]**
- Definitions:
  - middle space C^T ⊗ C^d for each party;
  - L̃(|t⟩⟨s| ⊗ X) = δ_ts L_t(X) and M̃(|t⟩⟨s| ⊗ Y) = δ_ts M_t(Y). These are CP, being sums of L_t ∘ Ad(⟨t| ⊗ I).
  - ũ = Σ_t |t⟩_A|t⟩_B ⊗ u.
- Then (L̃ ⊗ M̃)(ũũ†) = Σ_{t,s} δ_ts δ_ts (L_t ⊗ M_t)(uu†) = C(uu†) ∝ ρ **exactly**.
- So ρ^{⊗n} ∝ (L̃ ⊗ M̃)^{⊗n}(ũ^{⊗n} ũ^{⊗n†}). This is Lemma 2, with ũ in place of u.
- ũ is a vector in the factorisation, not a physical state. The flag t is a summation index of the factorisation of the
  *same* physical ρ on ℂ^d ⊗ ℂ^d. No step gives t to Alice or Bob, and no step measures it.
- So this is **not** the Shor–Smolin–Terhal flagged-mixture situation, where the label is readable and can activate
  distillation.

Checks, lemma by lemma:
- **Lemma 4** uses only J̃, Q̃, the anchor ũ and Hermiticity. Its transposition step uses (S∘T)((ũũ†)ᵀ) = S(ũũ†), which
  holds for any ũ. It holds verbatim.
- **Lemma 5 / Appendix B** uses the product C̃_n = L̃_n ⊗ M̃_n and the vector ũ_n only through v = (NPN⁻¹ ⊗ I)ũ_n. No
  property of ũ (maximal entanglement, reality) is used. It holds verbatim.
- **Lemma 6** and the rank-2 projection corollary act on the outputs ℂ^d ⊗ ℂ^d only and are unchanged. The bound
  F ≤ (1+√2)/4 < 1 is still independent of d and T.

**Flagged conditions are stricter than unflagged ones** **[read; proof below]**
- After the flag-phase twirl (D ⊗ D̄ on the input flags, a symmetry of J̃ and ũ), Q̃ splits into flag sectors:
  - off-diagonal sectors |tt′⟩ (t ≠ t′), where J̃ = J_{L_t} ⊗ J_{M_t′} ⪰ 0 and Q = 0 works;
  - the diagonal sector span{|tt⟩}, where Q̂ = [Q̂_ts] is a T × T block matrix.
- Conditions on the diagonal sector:
  - diag(λ_t J_t) ± Q̂ ⪰ 0;
  - the block matrix with (s, t) entry Q̂_ts^{Γin} is ⪰ 0;
  - λ_t J_t(u ⊗ ·) = Σ_s Q̂_ts(u ⊗ ·) for each t.
- Summing all blocks (Q = 𝟙ᵀQ̂𝟙) gives an unflagged certificate, so **flagged ⇒ unflagged**. The converse fails.
  - The single-flag direction z̃ = |tt⟩ ⊗ |01⟩ gives [[ρ, λ_t X_t], [λ_t X_tᵀ, λ_t Z_t]] ⪰ 0, which needs
    range(X_tᵀ) ⊆ range(Z_t).
  - This **forbids any flag term with L_t = P₋map = Tr·I − ·ᵀ or with M_t = id** ((1 − P_Z)X_tᵀ ≠ 0, `g01_flag.py`
    check). Those are exactly the terms that dominate the unflagged optimum.
  - Hence **Eriksson's d = 4 certificate C = ½(P₊⊗M₁ + P₋⊗M₂) does not dilate as written**: the P₋ term is forbidden
    whatever Q is.
  - Another product decomposition of the same C might dilate; that was not tested.

### S4. The flagged SDP at d = 3: no gain over a single product **[num]**

Implementations: `sdp_flag.py` (direct) and `sdp_flag2.py` (sparse, memory-efficient). They agree on test cases.
- For a fixed flag set, the feasible α form an interval: the SDP is jointly convex in (λ, Q̂) and α enters linearly.

| flag set (covariant products, a = c = 1) | T | feasible | infeasible |
|---|---|---|---|
| 4 extreme generators only | 4 | (none found ≤ −0.105) | −0.105 and below |
| extremes + single optimum (b,e) = (−0.5452, 1.2415) + (−0.7, 0.8), (−0.4, 2.0) | 7 | −0.18203 | −0.18340 |
| extremes + 5×5 grid (b ∈ [−0.95, −0.05], e ∈ [0.2, 8]) | 29 | | −0.19 |
| extremes + 3×3 coarse grid + 3×3 local grid around the single optimum | 22 | | −0.184, −0.187, −0.2 |

- **The flagged (rigorous) route reaches only about −0.183 at d = 3.** That is the single-product value α* = −0.18312.
  - In the T = 7 run the solver puts almost all weight on the single-product optimum.
  - This is nowhere near −1/3, so **no NPT qutrit certificate exists in this class**.
  - There is nothing to export to `../verifier/`.
- The flagged one-copy necessary LMI (z̃ = |tt⟩⊗|01⟩ for each flag, plus common z) is much weaker than the full SDP:
  - it passes at −0.25 (T = 29) and −0.2717 (T = 68), and fails at −1/3 (T = 29), in `g01_flag*.py`;
  - so the full flagged SDP, not this LMI, is the binding object.
- **Caveat:**
  - The flags are finite grids of covariant products. Non-covariant flagged terms were not tried, and no dual proof over
    the continuum of products was written.
  - The evidence is consistent across grids, but it is not a proof that no flagged certificate exists below −0.184.
- Summary for d = 3:

| route | best α |
|---|---|
| single product (rigorous via Faisal) | −0.1831 |
| flagged sums (rigorous via dilation) | ≈ −0.183 (no gain found) |
| unflagged sums (Lemma 5 not available) | −0.3448 |
| any sum-of-products route, necessary n = 1 bound | ≥ −0.3954 |

  - The endpoint −½ is excluded in all cases.

New scripts:

| file | purpose |
|---|---|
| `sdp_sum.py` | unflagged sum-of-products SDP |
| `g01_sum.py` | z = \|01⟩ LMI for sums |
| `sdp_flag.py`, `sdp_flag2.py` | flagged (dilated) SDP |
| `flag_bisect.py`, `flag_test.py`, `flag2_local.py` | flagged runs |
| `g01_flag.py`, `g01_flag_test*.py`, `g01_flag_bis.py` | flagged necessary LMI |
