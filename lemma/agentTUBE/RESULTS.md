# Agent TUBE: results

Setting as in BRIEF.md: s = 2/5, r = 3/5, μ_n = (1/3) r^n, F(C) := q(C) − μ_n‖C‖², C₀ = (P/√2) ⊗ |0⟩⟨0|^{⊗(n−1)},
M_n = equality cone {c · P′ ⊗ ⊗_j a_j a_j†}, and d(C) := dist(C/‖C‖, M_n) ∈ [0, 1].
"Profile" means c_n(δ) := min{(R/μ_n − 1)/d(C)² : rank C ≤ 2, d(C) = δ}.
Padding with vacuum spectators shows that c_n(δ) is non-increasing in n.

Labels: **PROVED**, **NUMERICAL**, **CONJECTURE**. "(given H)" marks a proof that uses the Hessian theorem (H), which the brief takes as given.

## 0. Summary

| Question | Answer |
|---|---|
| Does (H) check out? | **NUMERICAL, yes.** At n = 2, 3, 4 the minimum normal coefficient is 4/3 to 12 digits. Q₂ vanishes on the cone tangent (≤ 1e−15) and has no tangent–normal cross terms. Q₂ is exactly block-diagonal in the excitation level k. The spectrum is exactly the brief's mode list plus the value 4 (the traceless A-block), which the list omits. Finite differences along exact rank-2 curves reproduce Q₂. |
| Exact remainder | **PROVED.** In the polynomial chart, F(t) = t²Q₂ + t³Q₃ + t⁴Q₄ exactly (no higher terms). Here Q₄ = F(L₂), where L₂ = [0;E][A,B] has rank ≤ 2. So Q₄ ≥ 0 is exactly the target inequality applied to L₂ (numerically Q₄ ≥ 0 always). Equivalently, in the normal slice: F = ⟨N,KN⟩ + 2Re ᾱ⟨G, N_⊥S M⁻¹ N_S⊥⟩ (§2). |
| Tube radius vs n | **NUMERICAL.** c_n(δ) decreases with n but converges. At δ = 1/2 the infimum over all n is 1.1651, attained already at n = 4 (m = 3 active spectators); no larger n (up to 9) did better. Hence the c = 1 tube has radius ≥ 1/2 for every n tested (generic searches n ≤ 8, Dicke family to n = 201). The c = 1 radius itself is ≈ 0.79 (n = 2) and ≈ 0.73 (n ≥ 3; see §3.3). The c = 1/2 radius is ≥ 0.85 for every n tested. |
| Extremisers | **NUMERICAL.** Every generic search (full qutrit n ≤ 4; qubit spectators n ≤ 8) converges to the Dicke sign-flip family C = (P/√2) ⊗ \|p⟩⟨q\|, with p = Σ f_k D_{m,k} and q = Σ (−1)^k f_k D_{m,k}. The only exception is n = 2 at δ ≥ 0.75. |
| Proved tube | **PROVED (Lemma F):** for C = X ⊗ \|p⟩⟨q\| (X any rank-≤2 site-1 operator; p, q arbitrary, entangled, on n − 1 sites), R ≥ μ_n(1 + (11/3105) d²) for ALL d and ALL n. This is global and uniform, and it contains the numerically extremal family together with all product-, Dicke- and GHZ-spectator families. **PROVED (given H):** a uniform-in-n tube for perturbations supported on at most K spectators, with radius ≍ μ_{K+1}. |
| Remaining gap | **CONJECTURE (T).** R ≥ μ_n(1 + d²) for d ≤ 1/2, all n, all rank-2 C. The missing piece is the cubic term Q₃ for operators whose spectator part is entangled with site 1, controlled in a weighted norm (§5). |

## 1. Task 1: the Hessian (H) [NUMERICAL]

Script: `hessian_check.py` (output in `hessian_check.out`) and `weighted_coercivity.py` (`weighted_coercivity.out`).

The second variation of F along rank-2 curves C₀ + tL + t²L₂ + … is

  Q₂(L) = ⟨L, KL⟩ + 2Re⟨G, √2 L_{⊥S} L_{S⊥}⟩,  K = W^{⊗n} − μ,  G = KC₀ (diagonal, supported on ⊥⊥).

We build Q₂ as a real quadratic form on the real tangent space of the rank-2 manifold, which has dimension 8·3ⁿ − 8.

**Cone tangent.** The cone tangent is the REAL span of C₀, iC₀, the Hermitian P-rotations and the Hermitian spectator rotations (real dimension 4n + 2). It is not the complex span: that would wrongly include i·(Hermitian rotation), where Q₂ = 8.

| n | normal dim | min Q₂/(μ‖N‖²) | max \|Q₂\| on tangent |
|---|---|---|---|
| 2 | 54 | 1.333333333333 | 6e−16 |
| 3 | 194 | 1.333333333333 | 8e−16 |
| 4 | 622 | 1.333333333333 | 7e−16 |

**Spectrum** (coefficient units Q₂/(μ‖N‖²)):
- n = 2: 4/3 (×4), 4 (×6), 14/3, 20/3, 8, 10.
- n = 3: adds 20/9 = a₂ − 1 + b₂, 100/9, 112/9, 40/3, 44/3.
- n = 4: adds 10/3 = a₃ − 1 − b₃, 106/27, 566/27, 590/27, 202/9, 70/3.

All of these are the brief's modes (a_k − 1 ± b_k, 5a_k − 1 ± b_k, 5a_k − 1 ± 4b_k), plus the value 4 (traceless A-block, multiplicity 6).

**Multiplicity of the minimum.** The minimum 4/3 has multiplicity 4, 16, 36 for n = 2, 3, 4. It comes from k = 1 (a₁ − 1 + b₁) and k = 2 (a₂ − 1 − b₂ = 4/3 as well).

**Curve check.** Along exact chart curves with random normal velocity, (R/μ − 1)/t² → Q₂/μ (agreement to 1e−6 at t = 1e−3).

**Weighted coercivity [NUMERICAL; it follows from (H) once the modes are known to be level-pure].** Q₂ has zero coupling between excitation levels (checked to 0.0 exactly). The per-level minimum over normal directions is 4 (k = 0), 4/3 (k = 1), 4/3 (k = 2), 10/3 (k = 3). Hence

  Q₂(N) ≥ (12/25) μ ‖N‖_w²,  ‖θ‖_w² := ‖A‖² + Σ_y a_{k(y)} (|B_{·y}|² + |E_{y·}|²/2),

uniformly in n, with equality at k = 2. In general, min_k (a_k − 1 − b_k)/a_k = 1 − (3/5)^k − (2/5)^k ≥ 12/25 for k ≥ 2, and the value is 4/5 at k = 1.

## 2. Task 2: exact remainder structure [PROVED]

Script: `poly_identity.py` (identity verified to 1e−14 at n = 2, 3, 4 for random complex data and t ∈ {0.37, 1.3, −0.8}).

**(2.1) Polynomial rank-2 chart.** Every rank-2 C with invertible C_SS can be written C = U V†, where U = [I; tE] and V† = [I/√2 + tA, tB], i.e.

  C(t) = [[I/√2 + tA, tB], [tE/√2 + t²EA, t²EB]].

The brief's Schur chart is the same operator with E = D(I/√2 + tA)⁻¹. With L₁ = [[A,B],[E/√2,0]] and L₂ = [[0,0],[EA, EB]] = U₁V₁†:

  F(C(t)) = t² Q₂ + t³ Q₃ + t⁴ Q₄  EXACTLY, where
  Q₂ = ⟨L₁, K L₁⟩ + 2Re⟨G, EB⟩,  Q₃ = 2Re⟨L₁, K L₂⟩,  Q₄ = ⟨L₂, K L₂⟩ = F(L₂).

Proof: C = C₀ + tL₁ + t²L₂, KC₀ = G is supported on ⊥⊥ while L₁ has zero ⊥⊥ block, and F(C₀) = 0. So in this chart the only nonlinearity is a single cubic and a single quartic term. In the brief's Schur chart the same function is rational, obtained by substituting E = D(I/√2 + tA)⁻¹.

**(2.2) Structure of the quartic.** L₂ = [0;E]·[A,B] has rank ≤ 2. Therefore Q₄ = q(L₂) − μ‖L₂‖² ≥ 0 is EXACTLY the target inequality applied to L₂.
- It cannot be used unconditionally: it is circular.
- Numerically Q₄ ≥ 0 in every direction tried. In `remainder_ratios.py`, the maximum of −Q₄/(Q₂‖θ‖²) is 0 at n = 2, 3.
- Under the target, F(t)/t² = Q₂ + tQ₃ + t²Q₄ ≥ Q₂ − Q₃²/(4Q₄). So the cubic is the only genuine obstruction.

**(2.3) Normal-slice form.** For C = αC₀ + N with N normal to M_n:

  F(C) = ⟨N, KN⟩ + 2Re ᾱ⟨G, N_⊥⊥⟩,  N_⊥⊥ = N_⊥S (αI/√2 + N_SS)⁻¹ N_S⊥  (rank-2 constraint).

This is exact, using KC₀ = G and F(C₀) = 0.

**(2.4) The curvature weights.** G is diagonal with

  G_yy/μ = (1/√2) · ω₁(y₁) · (−2/3)^{k(y)},  ω₁ = 1 (y₁ ∈ {0,1}), −4 (y₁ = 2),  for y ∉ S,

where k(y) is the number of excited spectators. This is where b_k = (2/3)^k comes from. Each excited spectator costs a_1 = 5/3 in ⟨·,W·⟩ relative to μ, and each diagonal "spread" e₀₀ ↔ e_aa costs −s/r = −2/3.

**(2.5) Size of the cubic [NUMERICAL].** We maximise κ₃ = −Q₃/(Q₂‖θ‖) over normal θ with L-BFGS (`remainder_ratios.py`):

| n | sup κ₃ (Frobenius) | sup κ₃ (weighted ‖·‖_w) | sup −Q₄/(Q₂‖θ‖²) |
|---|---|---|---|
| 2 | 1.046 | 0.880 | 0 |
| 3 | 1.321 | 1.020 | 0 |

(n = 4 was too slow with finite-difference gradients on a shared machine and was not completed.)

The weighted constant grows more slowly than the Frobenius one. The heuristic per-entry accounting supports **CONJECTURE (W3):** |Q₃| ≤ K μ ‖θ‖_w² ‖θ‖_F with K independent of n. That accounting is: excitation weight a_{|y ∪ y′|} ≤ a_{|y|} a_{|y′|} for EB entries; every coupling of ⊥⊥ to an L₁ entry needs at least one diagonal spread, costing (2/3); and the only O(1) spread is at site 1 (factor −2), which pairs two B-entries at the same level with one level-0 E-entry. Together with Q₄ ≥ 0, W3 would give the Frobenius tube with radius ≍ (12/25)/K.

## 3. Task 3: measured tube profile [NUMERICAL]

**Scripts.**
- `tube_search.py`: full-qutrit generic rank 2, n ≤ 4.
- `tube_gen.py`:
  - `gen` mode: generic rank 2 with site 1 a qutrit and spectators qubits or qutrits, n ≤ 8;
  - `r1` mode: C = (P/√2) ⊗ |p⟩⟨q| with arbitrary p, q.
- `dicke_family.py` and `dicke_sweep.py`: the symmetric sign-flip Dicke family up to large m.

**Method.**
- Objective: minimise (R/μ − 1) + Λ(d² − δ²)². The distance d is recomputed at every step by monotone alternating maximisation over the cone, with the envelope theorem used for gradients.
- Certification of d: a stationary cone point with residual ≤ 1/2 IS the global nearest point, by the normal-slice theorem (D), which the brief takes as given. So d is certified for δ ≤ 1/2. For δ > 1/2, d was re-checked with 60 random cone starts (`verify_far.py`), and any over-estimate of d only lowers the reported ratio.
- Exactness checks:
  - the r1 reduction R/μ_n = q_m(|p⟩⟨q|)/r^m;
  - the Dicke formula in §4.2, cross-checked against brute force;
  - the n = 2 profile coincides with the tilted-spectator benchmark f(δ) = 1 + (8/3)(√(1−δ²) − (1−δ²)) to 6 digits for δ ≤ 0.7.

### 3.1 Minimum of (R/μ − 1)/d² at d = δ (best over all searches at that n)

| n | δ=0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 |
|---|---|---|---|---|---|---|---|---|
| 2 | 1.3300 | 1.3197 | 1.3019 | 1.2753 | 1.2376 | 1.1852 | 1.1110 | 0.9934* |
| 3 | 1.3259 | 1.3045 | 1.2706 | 1.2259 | 1.1708 | 1.1049 | 1.0263 | 0.9309 |
| 4 | 1.3246 | 1.2998 | 1.2624 | 1.2163 | 1.1651 | 1.1049 | 1.0263 | 0.9309 |
| 5 | 1.3239 | 1.2976 | 1.2592 | 1.2147 | 1.1651 | ≤1.1049 | ≤1.0263 | ≤0.9309 |
| 6 | 1.3235 | 1.2964 | 1.2577 | 1.2147 | 1.1651 | ≤1.1049 | ≤1.0263 | ≤0.9309 |
| 7 | 1.3233 | 1.2956 | 1.2569 | 1.2147 | 1.1651 | ≤1.1049 | ≤1.0263 | ≤0.9309 |
| 9 (Dicke m=8) | 1.3230 | 1.2946 | 1.2560 | ≤1.2147 | ≤1.1651 | ≤1.1049 | ≤1.0263 | ≤0.9309 |

Notes on the table:
- \* At n = 2 and δ ≥ 0.75 a configuration entangled across site 1 | site 2 beats the tilted spectator: 0.9934 vs 1.0000 at δ = 0.8. Its operator-Schmidt values are (0.972, 0.234), and its d was verified with 60 random cone starts. This is the only minimiser found outside the Lemma F family. For n ≥ 3 the m = 2 Dicke flip (0.9309 at δ = 0.8) is lower anyway.
- For n ≥ 4 the entries at δ ≥ 0.4 are the minimum over all smaller numbers of active spectators (padding). The symmetric all-site Dicke optimum is larger there: for example, at δ = 0.5 it is 1.176 at m = 5 and 1.181 at m = 6, against 1.1651 at m = 3.
- At δ ≤ 0.3 the minimum keeps decreasing slowly with n, through ever-wider Dicke states; the large-m values are in §3.2.

### 3.2 Large-n limit (Dicke sign-flip family, m = n − 1 active spectators)

Minimum of (R/μ − 1)/d² over the sign-flip family with m active spectators (`dicke_sweep_small_m.out`, `dicke_sweep_m12.out`, `dicke_sweep_large_m.out`):

| m | δ=0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 |
|---|---|---|---|---|---|---|---|---|
| 1 | 1.32999 | 1.31973 | 1.30190 | 1.27525 | 1.23761 | 1.18519 | 1.11098 | 1.00000 |
| 2 | 1.32591 | 1.30444 | 1.27060 | 1.22586 | 1.17081 | **1.10493** | **1.02631** | **0.93090** |
| 3 | 1.32459 | 1.29980 | 1.26243 | 1.21634 | **1.16508** | 1.11218 | 1.06243 | 1.02544 |
| 4 | 1.32393 | 1.29762 | 1.25924 | **1.21472** | 1.17013 | 1.13187 | 1.10824 | 1.11325 |
| 5 | 1.32354 | 1.29637 | 1.25770 | 1.21506 | 1.17613 | 1.14851 | 1.14084 | 1.16619 |
| 6 | 1.32328 | 1.29556 | 1.25685 | 1.21588 | 1.18130 | 1.16090 | 1.16270 | 1.19869 |
| 8 | 1.32295 | 1.29458 | 1.25601 | 1.21753 | 1.18861 | 1.17659 | 1.18844 | 1.23557 |
| 10 | 1.32276 | 1.29401 | 1.25562 | | | | | |
| 12 | 1.32263 | 1.29364 | | | | | | |
| 20 | 1.32237 | 1.29292 | 1.25510 | | | | | |
| 50 | 1.32214 | 1.29229 | 1.25494 | | | | | |
| 200 | **1.32202** | **1.29198** | **1.25491** | | | | | |

Bold marks the minimum over m (for δ ≤ 0.3 the minimum is at the largest m).

**Reading.**
- For δ ≥ 0.4 the worst case uses a FIXED small number of active spectators (m = 4, 3, 2, 2, 2 at δ = 0.4, …, 0.8). It is therefore n-independent for n ≥ m + 1.
- For δ ≤ 0.3 the ratio decreases slowly in m and converges.
- At δ = 0.1 the limit is ≈ 1.3220 (m = 200), consistent with the three-component asymptotics 4/3 − (7/6)δ² = 1.3217.
- The limits are ≈ 1.2920 at δ = 0.2 and ≈ 1.2549 at δ = 0.3; they are converged (m = 50 vs 200 differ by < 3e−4).

### 3.3 Tube radii

- **c = 1.**
  - **n = 2:** radius ≈ 0.795. The tilted spectator crosses 1 exactly at δ = 0.8, and an entangled competitor at ≈ 0.795.
  - **n ≥ 3:** radius = 0.7297 ± 0.0005, set by the m = 2 Dicke flip (ratio 1.0088 at δ = 0.72, 0.9997 at δ = 0.73).
  - **Checks:** the n = 3 full-qutrit generic search reproduces the m = 2 values at δ = 0.6, 0.7, 0.75, 0.8 to 5 digits. For n = 4, 5 the generic and r1 searches find nothing lower than the padded m = 2 values.
  - **Larger m:** larger m only helps the attacker at small δ (δ ≲ 0.4), where the ratio is ≥ 1.21. So the c = 1 radius is bounded below uniformly in n.
  - **NUMERICAL:** radius(c=1) = 0.7297 for all tested n ≥ 3 (generic n ≤ 8, Dicke n ≤ 201); it is certified ≥ 1/2 by the normal-slice theorem, since all of §3.1 at δ ≤ 1/2 is certified.
- **c = 1/2.** No violation was found anywhere.
  - The smallest ratio at large distance, re-verified with 60 random cone starts (`verify_far.py`), is 0.825 (n = 2, d = 0.899, R/μ = 5/3).
  - It is ≥ 0.885 at n = 3 up to d ≈ 0.87 (all verified points).
  - **NUMERICAL:** radius(c=1/2) ≥ 0.85 for n ≤ 5, possibly the whole range. Caveat: the penalty searches at target δ ≥ 0.85 exploited an over-estimated d (single-start cone search) and had to be re-verified, so this regime is less thoroughly searched.
- **Does the radius stay bounded below?** NUMERICAL: yes.
  - The profile converges as n → ∞: ≈ 1.165 at δ = 1/2, 1.2549 at δ = 0.3 and 1.3220 at δ = 0.1 (§3.2, m up to 200).
  - At δ ≥ 0.45 the minimiser uses only 2–3 active spectators, so it is literally n-independent once n ≥ 4.
  - The (13/15)^n shrinking of the old perturbation tubes is an artefact of the method.

## 4. Task 4: what is proved

### 4.1 Lemma F (rank-one spectator block: global, uniform stability) [PROVED]

**Statement.** Let n ≥ 2, X ∈ M₃ with rank X ≤ 2, and p, q ∈ (C³)^{⊗(n−1)} arbitrary (entangled allowed). Then C = X ⊗ |p⟩⟨q| has rank ≤ 2 and

  R_n(C) ≥ μ_n (1 + (11/3105) d(C)²)  for every n and every value of d(C).

The family contains all of the following:
- product-, Dicke-flip- and GHZ-spectator families;
- the brief's three-component extremal family;
- every numerical minimiser of §3 (except n = 2, δ ≥ 0.75).

**Proof.** Normalise ‖X‖ = ‖p‖ = ‖q‖ = 1 and set m = n − 1.

(a) ‖Tr_J(X ⊗ Y)‖² factorises, so q_n(C) = q₁(X) q_m(|p⟩⟨q|).

(b) q₁(X) = 1 − s|Tr X|² and |Tr X|² ≤ rank X ≤ 2. Hence ρ₁ := q₁(X)/(1/5) = 5 − 2|Tr X|² ≥ 1.

(c) ‖Tr_J(pq†)‖² = Tr(ρ^p_J ρ^q_J) = ⟨p⊗q|F_J|p⊗q⟩, where F_J swaps the J-sites of the two copies. Hence q_m(|p⟩⟨q|) = ⟨p⊗q| ⊗_j (I − sF_j) |p⊗q⟩. Since I − sF = r Π_S + (1+s) Π_A,

  σ := q_m/r^m = ⟨ψ| ⊗_j (Π_S + (7/3)Π_A) |ψ⟩ = Σ_J (4/3)^{|J|} ‖Π_A^{(J)} ψ‖²,  ψ = p⊗q.

The eigenvalue (7/3)^{#A} is ≥ 1 + (4/3)·[#A ≥ 1]. Hence σ − 1 ≥ (4/3)(1 − P), with P := ‖Π_S^{⊗m} ψ‖².

(d) R/μ_n = ρ₁σ ≥ ρ₁ + σ − 1, because both factors are ≥ 1.

(e) Distance. Using cone points (P′/√2) ⊗ aa†,

  d² ≤ 1 − α²β² ≤ (1 − α²) + (1 − β²),  α = max_{P′} |Tr P′X|/√2,  β = max_{a product} |⟨a|p⟩⟨a|q⟩|.

Taking P′ ⊇ ran X gives α² ≥ |Tr X|²/2, so ρ₁ − 1 = 4(1 − |Tr X|²/2) ≥ 4(1 − α²).

(f) Product test. Rephase so that γ := ⟨p|q⟩ ≥ 0, and set u = (p+q)/2, v = (p−q)/2. Then:
- Π_S^{⊗m} F_glob = Π_S^{⊗m}, so Π(p⊗q) = Π(u⊗u − v⊗v).
- Hence √P ≤ ‖u‖² √P_test(û) + ‖v‖².
- Harrow–Montanaro (J. ACM 2013, arXiv:1001.0017, Theorem 1) gives P_test(û) ≤ 1 − (11/512) ε_u, with 1 − ε_u = max_c |⟨c|û⟩|². The statement was checked against the paper's text.
- Hence 1 − P ≥ ‖u‖² · 11ε_u/1024 ≥ (11/2048) ε_u.
- Also Π ≤ (I + F_glob)/2, so 1 − P ≥ (1 − γ²)/2 ≥ (1 − γ)/2.
- With c the HM-optimal product, β ≥ |⟨c|u⟩² − ⟨c|v⟩²| ≥ γ − ε_u. Hence 1 − β² ≤ 2(1 − γ) + 2ε_u ≤ (4140/11)(1 − P).

(g) Combining, R/μ − 1 ≥ 4(1 − α²) + (4/3)(11/4140)(1 − β²) ≥ (11/3105) d². ∎

Numerical sanity check of every step: `lemmaF_check.py` / `lemmaF_check.out` (m ≤ 4, random and near-product p, q; all inequalities hold, and step (c) is an identity to 1e−10).

Better constant near the cone: HM Theorem 3 (P_test ≤ 1 − ε + ε² + ε^{3/2}) gives σ − 1 ≥ (4/3)(ε − ε² − ε^{3/2}) ≥ (2/3)d²(1 − O(√d)) for p = q, using d² ≤ 2ε. The global constant 11/3105 is only a worst case far from the cone.

**Remark (PROVED).** The same proof gives a conditional transfer. If the k-site problem has global stability R_k ≥ μ_k(1 + c_k d²), then C = X_k ⊗ |p⟩⟨q| satisfies, for every n, R/μ_n − 1 ≥ c_k(1 − α_k²) + (11/3105)(1 − β²) ≥ min(c_k, 11/3105) d². Here 1 − α_k² is the squared distance of X_k/‖X_k‖ to the k-site cone.

### 4.2 Exact positive expansion for the extremal family [PROVED]

For C = (P/√2) ⊗ |p⟩⟨q|:

  R/μ_n − 1 = Σ_{J ≠ ∅} (4/3)^{|J|} ‖Π_A^{(J)}(p⊗q)‖² ≥ 0.

Every term is non-negative. For p, q in the span of Dicke states D_{m,k} with k ≤ K, only |J| ≤ 2K contributes, and

  R/μ_n = Σ_{j ≤ 2K} C(m,j) (4/3)^j ‖Π_A^{[j]}(p⊗q)‖².

This is the formula used for the large-m computations; it has no cancellation. It explains why this family, which is numerically extremal, has a uniform tube: the excess R/μ − 1 is a manifestly non-negative sum, with no sign-indefinite cubic term. All the nonlinearity sits in the distance, which is a product-test quantity.

### 4.3 Bounded excitation support [PROVED, given H]

**(i) Finite-n tube.** Work in the normal slice (2.3), with α ≥ √3/2 and δ ≤ 1/4. Note that spec W^{⊗n} ⊂ [−1/5, 1], so ‖K‖_op ≤ 1 and ‖G‖ ≤ 1. Write N₁ = N − N_⊥⊥ (normal, in the rank-2 tangent space). Then

  F ≥ Q₂(N₁) − K₀δ³,  K₀ an absolute constant (from ‖K‖, ‖G‖ ≤ 1, ‖M⁻¹‖ ≤ const, ‖N_⊥⊥‖ ≤ const·δ², ‖αM⁻¹ − √2‖ ≤ const·δ),  Q₂(N₁) ≥ (4/3)μ(δ² − O(δ⁴)) by (H).

So R/μ − 1 ≥ (4/3 − ε)δ² for δ ≤ c_ε μ_n. This is the naive tube, of radius ≍ μ_n.

**(ii) Transfer.** If C = C′ ⊗ ⊗_{j∉T} a_j a_j† with |T| ≤ K spectators carrying all the perturbation, then:
- R_n(C)/μ_n = R_{K+1}(C′)/μ_{K+1}, by factorisation and the local-unitary invariance of q;
- d_n(C) ≤ d_{K+1}(C′).

So every (K+1)-site tube transfers to all n. Combined with (i): **a tube of radius ≍ μ_{K+1}, uniform in n, for perturbations supported on ≤ K spectators.**

This is weak; it is recorded only because the brief asked for the K-bounded version. Lemma F is the substantive uniform statement.

## 5. What remains

**CONJECTURE (T).** For all n and rank-2 C with d(C) ≤ 1/2: R_n(C) ≥ μ_n(1 + c·d²), with c = 1 (numerically c = 1.165 works at δ = 1/2, and ≈ 1.10 at δ = 0.6).

**CONJECTURE (X).** The tube profile is attained by product-across-site-1 operators X ⊗ |p⟩⟨q|, i.e. by the family where Lemma F holds. This is numerical evidence that (T) is true. If (X) could be proved, even only locally, it would reduce (T) to Lemma F with the sharp constants of §3.

**Gap.** The missing analytic step is the cubic term Q₃ = 2Re⟨L₁, K L₂⟩ for perturbations where site 1 is entangled with the spectators (the A-, E-at-site-1-excitation and B mixing). Specifically, one needs |Q₃| ≤ K μ‖θ‖_w²‖θ‖ (W3) together with an unconditional substitute for Q₄ ≥ 0, which is circular.

Both are consistent with the numerics:
- κ₃ is ≈ 1.0–1.3 at n = 2, 3;
- Q₄ ≥ 0 in every direction tried;
- the generic minimisers (n ≥ 3, and n = 2 for δ ≤ 0.7) have operator-Schmidt rank 1 across site 1 | rest, i.e. zero entanglement in the worst case (`inspect_gen.py`: second operator-Schmidt value ≤ 2e−4).

**Most promising next step.** Prove (X) locally. Decompose C = X⊗Y + (entangled part Z) with Z normal to the product family. Then show that the cross terms of F between X⊗Y and Z are dominated by the Q₂-coercivity of Z: Z lives in levels where Q₂/μ ≥ (12/25)a_k, and its curvature coupling decays like (2/3)^k.

## Files

- Core: `tube_core.py`, `tube_gen.py`.
- Task 1: `hessian_check.py` (+ `.out`), `weighted_coercivity.py` (+ `.out`).
- Task 2: `poly_identity.py` (+ `.out`), `remainder_ratios.py`.
- Task 3:
  - `tube_search.py` → `prof_n3.out`, `prof_n4.out`;
  - `tube_gen.py` → `r1_runs.out`, `gen_sd2_runs.out`, `r1_large.out`, `gen_large.out`, `far_runs.out`;
  - `dicke_family.py`, `dicke_sweep.py` → `dicke_sweep_small_m.out`, `dicke_sweep_m12.out`, `dicke_sweep_large_m.out`;
  - `verify_far.py`, `inspect_r1.py`, `inspect_gen.py`;
  - worst-case operators `w_*.npz`, `worst_*.npy` (all small).
- Task 4: `lemmaF_check.py` (+ `.out`).
