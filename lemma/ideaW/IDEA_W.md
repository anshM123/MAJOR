# ideaW: independent stress test of the adapted compression lemma

**Verdict: the claim is FALSE.** Counterexamples (D = min_i r(C_i) − r(C) > 0) turn up at once
among random rank-2 C. They also appear among full-support C (ν₃ ≥ δ) with a healthy
eigen-gap, for k = 2 and 3. At the constrained near-minimisers of r themselves (test 2), the
claim held in every run.

I wrote the code from the definitions only. I did not read ideaP/ or agentV/.

## Code
- `core.py` has q, r, partial traces (einsum), the analytic gradient of q, the reduced operators,
  the compression C_i = (P⊗I) C (Q⊗I), D, and the ν₃ gradient. P_ran comes from QR of F, the
  co-range from A (C = F A†). P and Q are top-2 eigenprojectors of ρ_i and σ_i.
- `sanity.py` checks: q against an explicit k=2 formula, finite-difference gradients of q and ν₃,
  Tr ρ_i = 2, and r > 0 on random samples.
- `verify_k2.py` and `verify_saved.py` are an **independent loop-based k=2 implementation**. They
  get the bases from an SVD of C and use explicit loops for the partial traces. They reproduce
  every k=2 D value to about 1e-15.
- `test1.py` covers random rank-2 C. `test2.py` runs L-BFGS on r plus the hinge penalty
  λ Σ max(0, δ−ν₃)², applied to **both** the ρ_i (range) and the σ_i (co-range), with λ stepped
  through 1e1…1e5 and a gauge re-orthonormalisation between stages.
- `test3.py` does adversarial maximisation of D. Methods: `hill` (adaptive Gaussian hill-climb,
  20000 steps), `nm` (Nelder–Mead, adaptive, 40000 evaluations) and `hillgap` (hill-climb with a
  penalty keeping the gap ν₂−ν₃ ≥ 0.05 on every ρ_i and σ_i, 15000 steps).
- `test4_constrained_adv.py` is an extra test. It maximises D inside the critical regime: it starts
  from the test-2 minimisers and penalises r > τ, ν₃ < δ and, optionally, a gap < γ.
- `variant_check.py` is a side check that builds ρ_i from CC† instead of P_ran. That variant
  fails too: 73% pass at k=2 with worst D 0.043, and 81% pass at k=3 with worst D 0.030.

All runs used OMP_NUM_THREADS=1. Each finished in under 20 minutes, and memory use was tiny.

## Test 1: random rank-2 C (seed 12345)
| k | N | fraction satisfying claim | worst D | median D | min r |
|---|---|---|---|---|---|
| 2 | 200 | 0.695 | +0.0812 | −0.0208 | 0.487 |
| 3 | 100 | 0.85  | +0.0268 | −0.0202 | 0.530 |
| 4 | 30  | 0.967 | +3.6e−4 | −0.0230 | 0.473 |

Many failures have large eigen-gaps, so the failure does not come from an ambiguous P. One example
is k=2 sample 190: min gap 0.37, D = +0.0384, r = 0.718, r_i = (0.7567, 0.7574).
That sample is saved as `counterexample_test1_k2_wellgapped.npz`. The worst sample (index 144) is
saved as `counterexample_test1_k2.npz`.

## Test 2: constrained near-minimisers (penalty on ν₃ of all ρ_i and σ_i)
| k | δ | starts | min r found | max D | all satisfy? | min ν₃ achieved |
|---|---|---|---|---|---|---|
| 2 | 0.02 | 10 | 0.01586 | −0.01255 | yes | 0.01998 |
| 2 | 0.05 | 10 | 0.03610 | −0.01693 | yes | 0.04999 |
| 2 | 0.10 | 10 | 0.06343 | −0.02196 | yes | 0.09999 |
| 3 | 0.02 | 10 | 0.00491 | −0.00469 | yes | 0.01994 |
| 3 | 0.05 | 10 | 0.01197 | −0.01068 | yes | 0.04999 |
| 3 | 0.10 | 10 | 0.02326 | −0.01842 | yes | 0.09998 |
| 4 | 0.02 | 3  | 0.00261 | −0.00260 | yes | 0.01997 |
| 4 | 0.05 | 3  | 0.00615 | −0.00551 | yes | 0.0473 |
| 4 | 0.10 | 3  | 0.01244 | −0.01012 | yes | 0.0968 |

At the near-minimisers, min_i r(C_i) is much smaller than r(C), often by a factor of 5 to 100.
Here the claim holds comfortably. The scaling looks like min r ≈ 0.6–0.8·δ at k=2,
≈ 0.24·δ at k=3 and ≈ 0.13·δ at k=4. The minimisers are saved in `t2out/`, and the full
results are in `test2_results_k*.json`.

## Test 3: adversarial maximisation of D (20 random starts each)
| k | method | max D | min over starts | starts with D > 0 |
|---|---|---|---|---|
| 2 | hill | 0.4310 | 0.222 | 20/20 |
| 2 | Nelder–Mead | 0.4529 | 0.284 | 20/20 |
| 2 | hill + gap ≥ 0.05 | **0.5182** | 0.350 | 20/20 |
| 3 | hill | 0.2267 | 0.150 | 20/20 |
| 3 | Nelder–Mead | 0.0903 | 0.037 | 20/20 |
| 3 | hill + gap ≥ 0.05 | **0.3340** | 0.184 | 20/20 |

Without a gap constraint, the optimiser drives some ρ_i to ν₂ ≈ ν₃ (gap about 1e−4), where P
jumps. With the gap held at 0.05 or more, D gets even larger, so the counterexamples are
genuine. Best k=2 case: r = 0.449 and r_i = (0.9677, 0.9676). Files are
`counterexample_test3_k{2,3}_{hill,nm,hillgap}.npz`, which hold F, A, C, D, r and r_i.

## Extra (test 4): adversarial search in the critical regime
I hill-climbed from the test-2 minimisers to maximise D, with penalties for r > τ and ν₃ < δ,
and optionally for a gap < 0.05.
| k | δ | τ (r cap) | gap ≥ 0.05? | max D | starts with D > 0 |
|---|---|---|---|---|---|
| 2 | 0.02 | 0.032 (2·r_min) | no | −0.0030 | 0/10 |
| 2 | 0.02 | 0.1 | yes | +0.0248 | 9/10 |
| 2 | 0.02 | 0.3 | yes | +0.171 | 10/10 |
| 2 | 0.05 | 0.072 (2·r_min) | no | +0.0047 (ν₃ = 0.0497) | 9/10 |
| 2 | 0.05 | 0.072 | yes | −0.0009 | 0/10 |
| 2 | 0.10 | 0.127 (2·r_min) | no | +0.0448 | 10/10 |
| 2 | 0.10 | 0.127 | yes | **+0.0497** | 10/10 |
| 3 | 0.02 | 0.0098 (2·r_min) | no | −0.0032 | 0/10 |
| 3 | 0.05 | 0.024 (2·r_min) | no | −0.0025 | 0/10 |
| 3 | 0.10 | 0.0465 (2·r_min) | no / yes | −0.00024 / −0.0018 | 0/10 |
| 3 | 0.02 | 0.1 / 0.2 / 0.3 | no | +0.022 / +0.067 / +0.114 | 1/10 each |

Cleanest full-support counterexample: `counterexample_fullsupport_k2_d0.1_gapped.npz`.
- k = 2, r(C) = 0.12758, r(C_1) = 0.17727, r(C_2) = 0.17727, so D = +0.0497.
- ν₃ ≥ 0.09998 on all ρ_i and σ_i. The smallest gap ν₂−ν₃ is 0.051, on ρ_2.
- C has exactly rank 2.
- D stays in [0.0493, 0.0498] under 200 random relative perturbations of size 1e−3.
- The loop-based implementation confirms it.

So even inside the "near-zero, full-support" band (r ≤ 2·r_min at fixed δ), the claim fails at
k=2. At k=3 no counterexample turned up within r ≤ 2·r_min, though δ = 0.1 came close
(−2.4e−4). There, failures only appeared once r reached about 0.1.

## Takeaway
The adapted compression lemma "min_i r(C_i) ≤ r(C)" is false for general rank-2 C. Generic random
C fails 30% of the time at k=2 and 15% at k=3. It is also false for full-support, well-gapped C
with fairly small r at k=2. What the data does support is the weaker statement: **at the
constrained minimisers of r**, the compressions reduce r strongly. Any proof has to use
minimality, or near-minimality at about r ≤ 2·r_min, which test 4 shows is not enough at k=2. It
cannot rest on a pointwise inequality.
