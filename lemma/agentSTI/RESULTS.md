# Agent STI: results (stability-carrying induction)

Setting as in BRIEF.md: s = 2/5, r = 3/5, μ_n = r^n/3, R_n = q_n/‖C‖², rank C ≤ 2.
S_n(c, φ): R_n(C) ≥ μ_n(1 + c·φ(d(C))). The step test is
LB_i(C) = 8·E_U[μ_{n−1}(1 + cφ(d(C_U)))‖C_U‖²] − q_{n−1}(Tr_i C)/15 ≥ μ_n(1 + cφ(d(C)))‖C‖².
φ ∈ {d², min(d², 1/4), min(d², 1/10), d²/(1+d²)}, c ∈ {1/3, 1/2, 2/3, 1}. Below, "d²" always means d(C)².

## Bottom line

- **The inductive step S_2(c) → S_3(c) fails for every tested (c, φ).** The failure is exact, at
  C = GHZ₃ = |000⟩⟨000| + |111⟩⟨111|. [PROVED: an analytic argument; the Haar means are confirmed numerically]
- **More generally, no nondecreasing φ and no c > 0 work at GHZ₃**, as long as S_2(c, φ) itself is true. [PROVED]
- **Any distance-only stability profile F_n(d) dies on the GHZ chain**, even one that changes with n, is the best
  possible profile, or also depends on the local trace weights p⃗. It cannot certify R_5 ≥ μ_5 at GHZ₅.
  [PROVED; the recursion is in exact rationals]
- **Mechanism.**
  - The trace term is large: q_2(Tr_i C)/(15‖C‖²) = (13/27)μ₃, at every site.
  - The contractions are far from equality (d² ∈ [1/2, 3/4]). But every valid d-profile has to pay them at most 5/3,
    because GHZ₂⁻ = |00⟩⟨00| − |11⟩⟨11| has d² = 3/4 and R₂ = (5/3)μ₂.
  - Their true average is 7/3. The missing 2/3 is phase information (|Tr C_U|²), which d cannot see.
- **S_3 → S_4 was not reached**, because no (c, φ) passes at n = 3.
- **Weaker variant, S_2(c, d²) ⇒ the plain target R_3 ≥ μ_3.** For c ∈ [0.53, 8/9] this passes on every targeted
  family, including GHZ₃ and the ua† + vb† certificate-killer. [NUMERICAL] It cannot be iterated: by the GHZ recursion
  it breaks at n = 5 at the latest.

## 0. Identity 12 [PROVED; checked numerically]

- **Proof.** For an orthonormal pair, E[xx†⊗yy†] = (I − F/3)/8. Hence
  8·E_U q_{n−1}(C_U) = Σ_{kl} q_{n−1}(C_kl) − q_{n−1}(Tr_i C)/3.
  Since q_n = Σ_{kl} q_{n−1}(C_kl) − s·q_{n−1}(Tr_i C), the identity follows with coefficient 2/5 − 1/3 = 1/15.
  The norm identity is the same computation with s = 0.
- **Checked** (`t_ident.py`) at n = 2, 3, at every site, on random rank-2 C:
  - the exact second-moment formula agrees with q_n to about 1e-13;
  - Monte Carlo with 2·10⁴ samples agrees to 0.3%.
- **Remark.** The 1/15 is the smallest possible trace coefficient. Contractions ⟨x|C|y⟩ with overlapping x, y give a
  twirl αI + βΩΩ† with β/α ∈ [−1/3, 1], but W needs −2/5. So the trace term cannot be avoided with product
  contractions. [PROVED]

## 1. The base S_2(c, φ)

c*_φ is the largest c for which S_2(c, φ) holds, c*_φ = inf_C (R_2/μ_2 − 1)/φ(d).

**Upper bounds on c*_φ** [PROVED, from explicit C]:
- They come from the tilted spectator P ⊗ |a⟩⟨b_θ|. Its exact distance is
  d² = 1 − ((1 + cos θ)/2)², and R/μ = 1 + (2/3)sin²θ. This is exactly the L3 upper curve.
- GHZ₂⁻ has d² = 3/4 and R/μ = 5/3. Its sup ≤ 1/4 is proved by bounding |Tr PX|, where X is diagonal.

| φ | c*_φ ≤ | attained at |
|---|---|---|
| d² | **8/9** | GHZ₂⁻; also the tilted spectator at θ = π/2 |
| min(d², 1/4) | 1.2376 | tilted spectator at d² = 1/4 |
| min(d², 1/10) | 1.2982 | tilted spectator at d² = 1/10 |
| d²/(1+d²) | 4/3 | d → 0 (Hessian) |

**Adversarial search** (`s2_base3.py`):
- Method: an evolution strategy (ES), population 48, 200 generations. It is seeded with GHZ₂±, a θ-grid of tilted
  spectators and random C. The distance comes from batched alternating maximisation, checked against a general
  routine to 1e-8; winners are rechecked with 40 restarts.
- **No C was found below the bounds in the table.** See `s2v3_*_out.txt`. The best values found were 8/9 (GHZ₂⁻ and
  tilted θ = π/2, exact), 1.2484 (at d² = 0.24997), 1.3073 (at d² = 0.075) and 1.3418 (at d² = 0.0085, tending to
  4/3). All of them lie on the tilted-spectator curve.
- Conclusion: c*_φ equals the tilted-spectator value. [NUMERICAL]
- So, NUMERICALLY:
  - S_2(c, φ) holds for every c ∈ {1/3, 1/2, 2/3} and every φ, and for c = 1 with the capped and saturating φ;
  - **S_2(1, d²) is FALSE**, by GHZ₂⁻ (PROVED).

## 2. Inductive step at n = 3

**Method** (`sti.py`, `n3_families.py`):
- The Haar part E[‖C_U‖²] is exact: it equals (1 − p_i/3)/8.
- The φ part is Monte Carlo over 1000 Haar pairs (2000 for GHZ). The standard error is reported; it is ≤ 0.007 everywhere.
- d(C_U) uses the batched n = 2 sup (3 basis starts + 4 random starts, 30 alternating steps). d(C) uses 30 random
  restarts. Both are feasible-E values, which give an upper bound on d. That is conservative for d(C) on the right-hand
  side. For d(C_U), the n = 2 sup is low-dimensional and agrees with the 40-restart routine.

In the table below, the two numbers in each cell are:
- **step**: the worst-site-maximised max_i LB_i / [μ₃(1 + cφ(d(C)))‖C‖²];
- **tgt**: max_i LB_i/(μ₃‖C‖²), i.e. S_2(c) ⇒ the plain target at n = 3.

| family | R/μ₃ | d² | φ = d², c = 1/3 | c = 2/3 | c = 1 | min(d², .1), c = 1/3 | d²/(1+d²), c = 1 |
|---|---|---|---|---|---|---|---|
| **GHZ₃⁺** | 2.111 | 0.750 | **0.692** / 0.862 | **0.733** / 1.094 | **0.763** / 1.326 | **0.645** / 0.666 | **0.742** / 1.054 |
| GHZ₃⁻ | 3.889 | 0.750 | 0.931 | 0.934 | 0.936 | 0.932 | 0.952 |
| GSCI a³, b³ (\|⟨a,b⟩\| = ½) | 2.908 | 0.689 | 0.771 / 0.948 | 0.795 / 1.159 | 0.812 / 1.370 | 0.747 / 0.772 | 0.804 / 1.132 |
| ua† + vb† killer | 2.673 | 0.772 | 0.777 / 0.977 | 0.810 / 1.227 | 0.834 / 1.478 | 0.740 / 0.764 | 0.821 / 1.179 |
| C_k, k = 5 | 1.892 | 0.110 | 1.004 / 1.041 | 1.020 / 1.095 | 1.035 / 1.150 | **0.991** / 1.024 | 1.023 / 1.124 |
| C_k, k = 10 | 1.239 | 0.029 | 1.001 / 1.011 | 1.006 / 1.025 | 1.010 / 1.040 | 1.000 / 1.010 | 1.008 / 1.037 |
| C_k, k = 20 | 1.061 | 0.0075 | 1.000 / 1.003 | 1.001 / 1.006 | 1.003 / 1.010 | 1.000 / 1.003 | 1.002 / 1.010 |
| tilted, θ = π/2 | 1.667 | 0.750 | 1.333 / 1.667 | 1.111 / 1.667 | (1.014 / 1.774)* | 1.613 / 1.667 | 1.167 / 1.667 |
| Dicke-flip, f₁ = 0.40 | 1.463 | 0.305 | 1.148 / 1.265 | 1.111 / 1.337 | 1.079 / 1.408 | 1.198 / 1.237 | 1.117 / 1.378 |
| near-eq, ε = 0.20 | 2.094 | 0.129 | 1.053 / 1.099 | 1.062 / 1.154 | 1.071 / 1.209 | 1.045 / 1.080 | 1.061 / 1.183 |
| tilted, θ = 0.3 | 1.058 | 0.044 | 1.043 / 1.058 | 1.028 | 1.013 | 1.043 | 1.015 |
| Dicke-flip, f₁ = 0.15 | 1.061 | 0.045 | 1.020 / 1.036 | 1.014 | 1.008 | 1.020 | 1.009 |
| near-eq, ε = 0.05 | 1.073 | 0.008 | 1.003 | 1.004 | 1.005 | 1.003 | 1.005 |
| random | 8.94 | 0.969 | 1.289 | 1.304 | 1.314 | 1.273 | 1.321 |

Full tables for all φ and c are in `n3_fam_*.txt`.

(*) In the φ = d², c = 1 column the hypothesis S_2(1, d²) is FALSE (c*_{d²} ≤ 8/9), so those LB values are not valid
bounds. In the tilted θ = π/2 row, LB > q₃: one contraction is the n = 2 tilted spectator at θ = π/2, where the false
hypothesis over-credits. Every other column uses a hypothesis that held numerically in §1.

**Worst ratio found: GHZ₃⁺.** Its exact form (`ghz3_exact.py`, 4·10⁶ samples) is

  ratio = [(10/9)(1 + c⟨φ⟩_w) − 13/27]/(1 + cφ(3/4)),  with ⟨d²⟩_w = 0.6343, ⟨d²/(1+d²)⟩_w = 0.3867,
  and ⟨min(d², d₀²)⟩ = d₀² for d₀² ≤ 1/2.

The step ratios at c = 1/3, 1/2, 2/3, 1 are:

| φ | c = 1/3 | c = 1/2 | c = 2/3 | c = 1 |
|---|---|---|---|---|
| d² | 0.692 | 0.714 | 0.733 | 0.763 |
| min(d², 1/4) | 0.667 | 0.683 | 0.698 | 0.726 |
| min(d², 1/10) | 0.645 | 0.653 | 0.660 | 0.673 |
| d²/(1+d²) | 0.676 | 0.696 | 0.713 | 0.742 |

An adversarial ES run minimised the tgt ratio for φ = d², c = 2/3 (`n3_adv_d2_c067_tgt.txt`).
- Setup: population 8, 15 generations, 96 common Haar pairs; seeds were GHZ₃, perturbed GHZ₃ and random C.
- It did not go below GHZ₃. The careful value there is 1.097, with K = 1000.
- This is a short run, so treat it as weak evidence. [NUMERICAL]

**Near equality the step is fine.** For the tilted and Dicke-flip families, LB/μ₃ − 1 ≈ 1.19·d². So the step closes
there for c ≲ 1.19.
- On the tilted spectator, LB equals q₃ exactly. All its contractions are equality points, where S_2 is tight.

**A second failure, C_k with k = 5:** step ratio 0.991 for φ = min(d², 1/10), at all c. Mechanism:
- d(C)² = 0.110 sits just above the cap, so the right-hand side is charged the full cap;
- the contractions mostly have d_U² < 1/10;
- the trace term at site 1 is 0.573μ₃.

## 3. The exact failing C and the mechanism [PROVED]

**C = GHZ₃⁺ = |000⟩⟨000| + |111⟩⟨111|.** At every site:
- p_i = 1 and b_i = q_2(Tr_i C)/‖C‖² = 13/25, so b_i/(15μ₃) = 13/27;
- the contractions are C_U = α|00⟩⟨00| + β|11⟩⟨11|, with α = x̄₀y₀ and β = x̄₁y₁;
- the exact distance is d(C_U)² = 1 − max(|α|², |β|²)/(2(|α|² + |β|²)), which lies in [1/2, 3/4];
- R_2(C_U)/μ_2 = 5/3 + (4/3)|α+β|²/(|α|² + |β|²);
- d(GHZ₃)² = 3/4 exactly.

Hence LB/(μ₃‖C‖²) = (10/9)⟨F_2(d_U)⟩ − 13/27. For any valid profile, F_2(d_U) ≤ F_2(3/4) ≤ 5/3: the first inequality
uses monotonicity, the second the GHZ₂⁻ bound. Therefore:

- **(a) Fixed c, nondecreasing φ.** The ratio is ≤ 10/9 − (13/27)/(1 + cφ(3/4)). This is < 1 unless
  1 + cφ(3/4) ≥ 13/3. But S_2(c, φ) forces 1 + cφ(3/4) ≤ 5/3. So the step fails, and the ratio is
  ≤ 10/9 − (13/27)(3/5) = 0.822 for every admissible (c, φ).
- **(b) The GHZ chain, n-dependent nondecreasing profiles F_n(d)** (even F_n(d, p⃗), since p_i = 1 along the chain).
  - Setup: let F_n(3/4) ≤ y_n be the best that the step can certify at GHZ_n^±.
  - Exact inputs: R_n(GHZ_n^±) = r^n ± (−s)^n. The contractions of GHZ_n are GHZ_{n−1}(α, β), with d² ≤ 3/4.
    Choosing the sign at each n gives trace term (1/3)(1 + (2/3)^{n−1})μ_n.
  - Recursion: y_2 = 5/3, y_n = (10/9)y_{n−1} − (1/3)(1 + (2/3)^{n−1}).
  - Values: **y_3 = 37/27, y_4 = 265/243, y_5 = 1777/2187 < 1** (`ghz_nogo.py`).
  - So no such scheme certifies R_5(GHZ_5⁺) ≥ μ_5, whatever profile is used at n = 2, 3, 4. With the + sign only, it
    fails at n = 6 (y_6 = 16873/19683).
- **(c) Non-monotone profiles.** At n = 3 the tilted-spectator curve already bounds any profile by 5/3 on
  d² ∈ [1/2, 3/4]. So LB(GHZ₃)/μ₃ ≤ 37/27 for every d-only profile. That is fatal for an n-independent profile only if
  it also requires F(3/4) > 37/27.

**Classification.** Both effects occur together.
- The trace term is large: 0.48μ₃, against a contraction factor of only (10/9)μ₃ per unit of profile.
- The contractions are not near equality: they are GHZ₂-like, with d² ≥ 1/2. But a distance-only profile pays them at
  most 5/3, while their true mean is 7/3. GHZ₂⁺ and GHZ₂⁻ have the same d and the same p⃗, so no function of (d, p⃗)
  can tell them apart.

## 4. Proposed modification [CONJECTURE / design constraints]

A working Φ must be **phase-sensitive**: it must separate GHZ₂(α, β) from GHZ₂(α, −β). The natural quantity is the
one already in identity 12, the trace-term size b_i(C) = q_{n−1}(Tr_i C)/‖C‖².
- On the GHZ₂ family, R_2/μ_2 = 5 − (10/3)·b exactly. So b determines R_2 there, while d does not.
- Candidate: S'_n: R_n ≥ μ_n[1 + cφ(d) + κ·ψ(d)·(β* − β(C))_+], with β(C) = max_i b_i/(15μ_n).
  - The factor ψ(0) = 0 is required: equality points have β = 2/3 > 0 at the P-site, and R = μ there.
  - Necessary at n = 3: the credit on GHZ₂-type contractions must average ≥ 4/3 just for the target. To carry
    S_3(c) at GHZ₃ it must average ≥ (9/10)(1 + cφ(3/4) + 13/27).
- Untested beyond these constraints. Every Φ built only from (d, p⃗, local spectra) is ruled out by §3(b).

## Files

| file | contents |
|---|---|
| `sti.py` | library: q_n, contractions, batched distance, step evaluator |
| `t_ident.py` | identity 12 checks |
| `t_d.py` | distance checks |
| `ghz_nogo.py`, `ghz_nogo_out.txt` | exact GHZ recursion |
| `ghz3_exact.py`, `ghz3_exact_out.txt` | closed-form GHZ₃ ratios |
| `ghz3_nonmono.py` | non-monotone check at GHZ₃ |
| `n3_families.py`, `n3_fam_*.txt` | family tables |
| `n3_adv.py`, `n3_adv_*.txt` | adversarial ES at n = 3 |
| `s2_base*.py`, `s2*_out*.txt` | S_2 base searches |
