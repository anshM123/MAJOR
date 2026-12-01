# Agent STI2: results (phase-sensitive (d, β) induction)

Setting as in BRIEF.md: s = 2/5, r = 3/5, μ_n = r^n/3. b_i(C) = q_{n−1}(Tr_i C)/‖C‖², β = b/(15μ_n), taken as the
max, mean or min over i. "Envelope" E_n^mode(d, β) = inf{R_n/μ_n : d(C) = d, β_mode(C) = β}. The strongest induction
uses Φ_{n−1} = E_{n−1} and LB(C) = max_i [8·E_U μ_{n−1}Φ_{n−1}(C_U)‖C_U‖² − b_i‖C‖²/15].
Throughout, LB/μ_n = R_n/μ_n − (40/3)·E_U[(R_{n−1}/μ_{n−1} − Φ_{n−1})(C_U)·‖C_U‖²]/‖C‖² (identity 12, exact).

## Bottom line

- **n = 3, the decisive test: PASSES for all three β variants.** [NUMERICAL] LB/μ₃ ≥ 1.42 on every killer.
  - At GHZ₃⁺: LB/μ₃ = 1.81 (max), 1.79 (mean), 1.45 (min). The d-only scheme gave ≤ 37/27.
- **n = 4, 5 along the GHZ chain: still passes** (GHZ₅⁺: 1.90 max, 1.68 mean, 1.12 min). [NUMERICAL]
- **But the scheme is dead for every β variant.** [PROVED, given one NUMERICAL n = 2 witness] Deficits at the
  rank-one product Π_n = |0…0⟩⟨0…0| are amplified exactly by 10/9 per level, so the target fails at Π_n for:
  - n ≤ 12 with β = max;
  - n ≤ 10 with β = mean;
  - n ≤ 7 with β = min.
  The GHZ chain gives the same picture: death at n = 12, 10 and 6 respectively.
- **The same mechanism kills every finite-parameter invariant tested.**
  - Adding τ = |Tr C|²/‖C‖² and all b_i makes n = 2 exact, but leaves a deficit of 0.64 at Π₃.
  - Exactness at level n needs the full vector of partial-trace purities, so the number of parameters must grow
    with n. [PROVED structure; the impossibility claim is CONJECTURE]

## 0. Exact facts used [PROVED]

**(a) n = 2.** R₂ = 1 − s(b₁ + b₂) − s²τ, with τ = |Tr C|²/‖C‖². This is a one-line expansion. Consequently:
- with b₁, b₂ ≤ b and τ ≤ 2 (rank 2), E₂^{max} and E₂^{mean} are at least max(1, (0.68 − 0.8b)/μ₂);
- E₂^{min} ≥ 1.

**(b) n = 3.** R₃ = 1 − sΣ_i b_i − s²Σ_{i<j}‖Tr_{ij}C‖²/‖C‖² + 2s³τ. Checked numerically to 1e-16. In general R_n
is a linear function of the 2^n − 1 normalised partial-trace purities t_J, and b_i only sees combinations of them.

**(c) The GHZ family.** Take GHZ_n(α, β) = α|0ⁿ⟩⟨0ⁿ| + β|1ⁿ⟩⟨1ⁿ|, with m = max(|α|², |β|²)/w and τ = |α + β|²/w. Then:
- R_n/μ_n = 5 − 6β_n at every n, with β_n = (1/3)(1 + (−2/3)^{n−1}(τ − 1)). On this family β determines R exactly.
- d² = 1 − m/2. This is proved for n = 2 in agentSTI and checked numerically for n = 3, 4.
- All contractions stay in the family, p_i = 1, and the deficit is amplified by (5/3)(1 − p/3) = 10/9.

**(d) Rank-one products.** Π_n = |0ⁿ⟩⟨0ⁿ| has d² = 1/2 exactly (|Tr((P⊗⊗aa†)Π)| ≤ 1), β = 1/3 (every variant)
and R/μ_n = 3. Every contraction is a multiple of Π_{n−1}, with 8E‖C_U‖² = 2/3. Hence, for ANY invariant I and any
propagated profile:

  Φ_n(I(Π_n)) ≤ (10/9)·Φ_{n−1}(I(Π_{n−1})) − 1/3,  i.e.  δ_n ≥ (10/9)·δ_{n−1},  where δ_n = 3 − Φ_n(I(Π_n)).

- The target at Π_N needs δ_N ≤ 2.
- So an all-n proof needs δ_n = 0 for every n: every C in the I-fibre of Π_n must have R_n ≥ 3μ_n.
- General rank-one products ⊗|a_j⟩⟨b_j| behave the same way. Their deficit factor is (5/3)(1 − p/3) ≥ 10/9, and the
  relative deficit δ/R grows by (1 − p/3)/(1 − 2p/5) ≥ 1.

## 1. n = 3: the strongest (d, β) induction [NUMERICAL]

**How E₂ was computed.**
- Method: SLSQP over rank-2 C = UV† on (ℂ³)^{⊗2}. The gradients of b_i, τ, R and d² are exact: for d² this uses the
  envelope theorem with a fast alternating maximiser over (a, P, θ) (`ov2.py`).
- Each optimiser is seeded at the point itself. Every reported witness is re-verified with 40 restarts to 2e-6.
- Witness values are upper bounds on the envelope, so the LB values below are **upper estimates of what any (d, β)
  scheme can certify**.

**Where E₂ was computed.**
- On the GHZ₂ region (m ∈ [1/2, 1], τ between its extremes): an 11 × 11 grid (`grid2.py`, `grid2_pass1.npz`).
- At each Haar contraction of the killers: an envelope search per sample, K = 40 per site (`killers.py`,
  `kill_*.log`). The ± in the table is one standard error.

**Results.** In the table, floor = the d-blind bound from 0(a); a floor ≥ 1 gives a pass that does not depend on the
optimiser.

| C | R₃/μ₃ | LB/μ₃, max | LB/μ₃, mean | LB/μ₃, min | floor (max / mean) |
|---|---|---|---|---|---|
| GHZ₃⁺ | 2.111 | 1.81 (grid); 1.79 ± .04 | 1.79; 1.76 ± .04 | 1.45; 1.42 ± .09 | 0.973 / 0.973 |
| GHZ₃⁻ | 3.889 | 3.59 | 3.59 | 1.69 | 3.23 |
| GSCI a³, b³ | 2.908 | 2.29 ± .06 | 2.29 ± .06 | 1.49 ± .09 | 1.37 |
| ua† + vb† killer | 2.673 | 1.99 ± .04 | 2.05 ± .04 | 1.54 ± .07 | 1.04 / 1.11 |
| C_k, k = 5 | 1.892 | 1.61 ± .03 | 1.69 ± .02 | 1.36 ± .04 | 1.03 / 1.52 |
| C_k, k = 10 | 1.239 | 1.18 ± .005 | 1.20 ± .005 | 1.11 ± .01 | 1.0004 / 1.14 |

- **Every killer passes the target at n = 3**, for all three variants. The killer and C_k rows use the best site.
- **The phase information does what agentSTI predicted.** At GHZ₃⁺ the contractions are worth ⟨E₂⟩_w = 2.07, against
  5/3 for d-only and 7/3 exactly; 4/3 is needed.
- **E₂ against the GHZ line 5 − 6β** (`grid2_pass1.log`):
  - The envelope sits strictly below the line except at the GHZ₂⁺ corner, where τ = 2 is extremal. For example, at
    m = 0.8, τ = 1 the witness has R = 2.519 against 3.
  - With β = min the envelope collapses to about 1.65–1.9 everywhere: raising the other b_i is free.
- **The d-blind floor misses GHZ₃⁺ only narrowly (0.973).** So for β = max or mean, d is needed only at GHZ-like C.

## 2. n = 3 → 4 → … : the GHZ chain and the product chain

**E₃ on the GHZ₃ region** [NUMERICAL]: a 6 × 6 grid, n = 3 SLSQP with 216 real parameters (`grid3.py`, `grid3.log`).
- Fresh losses are up to 0.79 (max), 1.03 (mean) and 2.2 (min).
- At the product point: E₃ = 2.214 (max; the same witness works for every variant), 1.967 (mean) and 2.119 (min).

**Chain recursion** (`chain.py`, `chain_fresh.log`).
- Definitions:
  - Y_n(pt) = min(E_n(pt), LB_n(GHZ_n(pt))) is an upper bound on any propagatable Φ_n on the GHZ family;
  - the loss is ℓ_n = (5 − 6β_n) − Y_n;
  - the inherited part of ℓ_n is (10/9)·(the Haar average of ℓ_{n−1} over the contraction points).
- Fresh losses are included only at n = 2, 3, so the death levels below are upper bounds.

| n | max: GHZ⁺ / GHZ⁻ | mean: GHZ⁺ / GHZ⁻ | min: GHZ⁺ / GHZ⁻ |
|---|---|---|---|
| 4 | 3.08 / 1.88 | 3.01 / 1.73 | 1.60 / 1.27 |
| 5 | 1.90 / 2.69 | 1.68 / 2.55 | 1.12 / 1.44 |
| 6 | 2.39 / 1.86 | 2.19 / 1.60 | 1.24 / **0.97** |
| 8 | 1.90 / 1.66 | 1.59 / 1.33 | 0.76 / 0.60 |
| 10 | 1.46 / 1.35 | 1.04 / **0.93** | < 0.2 |
| 12 | **1.00 (0.995)** / **0.95** | 0.46 / 0.41 | < 0 |

The loss grows roughly like (10/9)^n: the contraction Markov chain drifts to m → 1, i.e. to Π_n.

**Product chain** [PROVED from 0(d), given the n = 2 witness].
- The witness: a qubit-supported rank-2 C with d² = 1/2, b₁ = b₂ = 3/5 (β = 1/3 in every variant), τ = 1.5505 and
  R₂/μ₂ = 2.265976. It is stored in `prodwit_n2.npy` and `prodwit_real.npy` (a real 4 × 4 version).
  - Its b_i and R are exact quadratic evaluations.
  - Its d² = 1/2 is verified with 200 restarts to 1e-14. [NUMERICAL]
- Hence δ₂ ≥ 0.734 and δ_n ≥ 0.734·(10/9)^{n−2} > 2 at n = 12. So the target is not certified at Π₁₂ = |0¹²⟩⟨0¹²|,
  where R = 3μ.
- Mean variant: the n = 3 fresh witness gives δ₃ ≥ 1.033, so it dies at n ≤ 10.
- Min variant: the n = 2 witness has R₂/μ₂ = 1.7797, so δ₂ ≥ 1.22 and it dies at n ≤ 7.
- **Conclusion.** No choice of profiles Φ_n(d, β), however n-dependent, propagates through identity 12 beyond n = 11
  (max), 9 (mean) or 6 (min).

## 3. What invariant would be needed [PROVED structure + CONJECTURE]

**Necessary condition [PROVED].** By 0(d), the invariant I must be exact on the fibre of every rank-one product, at
every n. The same holds on the GHZ_n(α, β) family (amplification 10/9, true value 5 − 6β). Any positive deficit there
grows geometrically and eventually exceeds the bounded slack, since R/μ is about 3 on these families.

**The product is not a local minimum of R** [PROVED]:
- along D = diag(1, t, 0) at one site, R = r^{n−1}(1 + t² − s(1 + t)²)/(1 + t²) = r^n − 2s·r^{n−1}·t + O(t²);
- so the I-fibre of Π_n must avoid a first-order descent direction of R.

**Adding parameters** [NUMERICAL]:
- (d, b₁, …, b_n, τ) is exact at n = 2, by 0(a).
- At n = 3 its product fibre contains a C with R₃/μ₃ = 2.361 (`prod_tau.py`), a deficit of 0.64. So the scheme
  still dies, at n ≤ 14.
- By 0(b), exactness at n = 3 also needs Σ_{i<j}‖Tr_{ij}C‖². At level n it needs the full purity vector (t_J), which
  makes Φ_n = R_n/μ_n: the scheme becomes circular.

**CONJECTURE.** No fixed finite-parameter invariant built from distance, trace terms, sector masses or local spectra
can propagate through identity 12 for all n. A working invariant must carry R_n itself on the fibres of the rank-one
products and of the GHZ family (to first order at the product), so its complexity has to grow with n.

This agrees with OBSTRUCTIONS.md barrier 3 ("its complexity grows with n"). The concrete obstruction is the unstable
fixed point Π_n with multiplier 10/9 = (5/3)(1 − 1/3).

## Files

| file | contents |
|---|---|
| `lib2.py`, `ov2.py` | n = 2 quantities, gradients and fast overlap |
| `libn.py`, `envn.py` | general n: W^{⊗n}, b_i, overlap, constrained envelope solver |
| `env3.py`, `grid2.py` | n = 2 envelope solver; GHZ₂-region grid (`grid2_pass1.npz/.log`) |
| `grid3.py` | E₃ on the GHZ₃ region (`grid3.npz/.log`) |
| `ghz3_lb.py`, `ghz3_lb_out.txt` | LB at GHZ₃^± from the grid |
| `killers.py`, `kill_*.log/.npz` | per-sample envelope LB at n = 3 |
| `killers_cheap.py`, `killers_cheap_out.txt`, `quick_lb.py` | d-blind rigorous floors |
| `chain.py`, `chain_fresh.log` | GHZ chain recursion to n = 16 |
| `prod_n.py`, `prod3.log`, `prodwit*.py/.npy` | witnesses in the product fibre (n = 2, 3) |
| `prod_tau.py` | the (d, b, τ) fibre test |
