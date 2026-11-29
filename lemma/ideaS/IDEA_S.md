# IDEA_S: numerical tests of KF2, KF3, TR, GAP, RATIO, L1

W_t = I - t*Phi on C^3(x)C^3, Phi = |Omega><Omega|, Omega = sum_i |ii>. For k copies,
M(p,q) = (p(x)q)^dag W_t^{(x)k} (p(x)q), p and q 2-dim subspaces of (C^3)^{(x)k}
(rows and columns arranged copy by copy).

## Files (this folder)

- `ideas.py`: solver. Applies W_t^{(x)k} implicitly. Validated against an explicit `kron`
  construction to 1e-16 for k=1,2 and t=0.5, 0.55. Modes: KF2, KF3, TR, GAP, L1, RATIO.
  Usage: `python3 ideas.py --k K --t T --mode M --starts S --maxiter I`.
- `padding.py`: the exact padding identity below, checked for k=2..6 and t=0.5, 0.51, 0.55.
- `patterns.py`: product-ness of minimisers and local searches from product seeds (run for k=2).
- `results/`: JSON logs and `.npz` minimisers (`*_min.npz`); `results/logs/` has per-start lines.
- `stormer6.py`: copy of the original script. `.gitignore` covers `*.npy` and `__pycache__/`.
  Minimisers are saved as `.npz`, which the `.gitignore` does not cover. Nothing committed.

## Corrections to the starting observations

1. **KF2 minimum at k=2 is 0.4917620, not 0.5.** Spectrum 0.16117, 0.33059, 0.83883, 0.89902,
   confirmed with the independent brute-force Gram matrix. 36 of 40 random starts reach it;
   4 stall at 0.5.
2. **GAP at k=1 is not 2^{-k}.** At k=1, M = I - t g g^dag, so the spectrum is (1-ts, 1, 1, 1)
   with s = ||P Omega||^2 in [0, 2]. So lambda_2 == 1, and min lambda_2 = 1, not 1/2.
3. **Product seeds explain the 2^{1-k} observation.** Local minimisation from seeds built from the
   k=1 minimiser (`patterns.py 2 KF2 8`) lands exactly on 0.5, spectrum (0, 1/2, 1/2, 1/2). The true
   minimum 0.4918 is reached from generic, GHZ and coordinate seeds, not from product seeds.

## Exact padding identity (proved; verified numerically)

Append a copy with e0: p_{k+1} = p_k (x) e0, q_{k+1} = q_k (x) e0. Then
M_{k+1} = <e0 e0| W_t |e0 e0> * M_k = (1-t) * M_k.
The spectrum at k+1 equals (1-t) times the spectrum at k, to about 1e-16 (checked k=2..6, t=0.5, 0.51, 0.55).

At t = 1/2 the factor is 1/2 per copy, so each of KF2, KF3, GAP and TR satisfies
min(k+1) <= (1/2) * min(k). Consequences (exact upper bounds on the minima):

- **KF2 fails at every k >= 2.** The padded k=2 minimiser gives 0.98352 * 2^{1-k} for every k.
  Values: k=3 0.2458810, k=4 0.1229405, k=5 0.0614703, k=6 0.0307351, against 2^{1-k}.
- **TR:** min Tr M <= 3 * 2^{1-k}.
- **KF3:** min <= 2^{2-k}.
- **GAP:** the GAP minimiser at k=2 (lambda_2 = 0.2500344) padded twice gives lambda_2 = 0.0625086 at k=4,
  above 2^{-4} by relative 1.4e-4 (the same relative margin as the k=2 search optimum).

## Results at t = 1/2

Search values are upper bounds. The padded values are exact upper bounds too.
Where a search value is above a padded bound, the search missed the global minimum.

| k | KF2: min lambda1+lambda2 (2^{1-k}) | KF3: min sum of 3 (2^{2-k}) | TR: min Tr M (3*2^{1-k}) | GAP: min lambda2 (2^{-k}) |
|---|---|---|---|---|
| 1 | 1.0 (1), 40 starts | 2.0 (2), 40 starts | 3.0 (3), 40 starts | 1.0 (1/2, but lambda_2 == 1) |
| 2 | **0.491762**, 40 starts (36 reach it) | 1.0 (1), 40 starts | 1.5 (1.5), 40 starts | 0.250034 (0.25), 40 starts |
| 3 | **0.245881**, 10 starts | 0.5 (0.5), 10 starts | not run (padding bound 0.75) | 0.125101 (0.125), 10 starts |
| 4 | padding **0.1229405** (violation); search 0.1249985, 3 starts, missed it | search 0.265 after 2 starts (killed); padding bound 0.25 | search 0.375003 after 2 starts (killed); padding 0.375 | search 0.069554, 3 starts; padding 0.0625086 (above 1/16) |

Search runs at k=4 used 3 starts and maxiter 800. They are not converged and miss the known
minima (see the KF2 and KF3 rows). Only the padded configurations give reliable k=4 values.

## Minimiser pattern (Task 3)

- k=2 KF2 minimiser: both p and q contain an exact product vector (product fidelity 1.0). The
  orthogonal complement inside each plane has product fidelity 0.973, so the planes are not spanned by products.
- The k=3 KF2 minimiser spectrum is the k=2 spectrum halved (0.16117/2 = 0.08059 vs 0.08061 found).
- At k=1 every plane pair with p = q has s = ||A^dag A||_F^2 = 2 and is a KF2 and TR minimiser.
  The padding uses only e0 on rows and columns (<e0 e0|W|e0 e0> = 1-t), so it works for any k=1 minimiser.
- The k-copy minimisers found are the k=2 minimiser tensored with e0 copies. These are products of a
  lower-copy minimiser with one-copy vectors, not products of one-copy 2-planes.

## RATIO

**Fails.** At k=2 the KF2 minimiser has lambda1 = 0.1612 < 1/4 and lambda1+lambda2 - 1/2 = -0.00824
(`results/RATIO_k2_t0.5_sweep.json`). This is the KF2 violation restricted to lambda1 < 2^{-k}.

## Past the endpoint (t = 0.51, 0.55)

- k=1: lambda1 = 1 - 2t (negative for t > 1/2), lambda2 = 1, so KF2 = 2 - 2t < 1. KF2 fails at k=1.
- k=2 search (`results/*_t0.51_main.json`, `*_t0.55_main.json`):
  - KF2 min: 0.471165 (t=0.51), 0.392116 (t=0.55). Padded bounds 0.471173 and 0.392331.
  - L1 (lambda1) min: -0.02 = 1-2t (t=0.51) and -0.10 = 1-2t (t=0.55), with spectrum (1-2t, 1, 1, 1).
- So at t>1/2, lambda1 goes negative at k=2 too, with the same k-independent value 1-2t as at k=1. KF2 fails in two ways.
  - The KF2 minimiser at t=0.51 has lambda1 = 0.147 > 0, so KF2 fails even where lambda1 >= 0.
  - KF2 is therefore not tied only to the sign of lambda1, and it already fails at t=1/2.
- Relative KF2 deficit at k=2: 1.6% (t=1/2), 5.8% (t=0.51), 21.5% (t=0.55).

## Not done / stopped

- Search (not just padding) at k=4 for KF3 and TR: stopped after 2 starts each (CPU shared with other users, load ~15 on 4 cores). Their logs are in `results/logs/`.
- Search at k=3 for TR: never run (it was in a cancelled batch).
- Search at k=4 for KF2 and L1 at t=0.51 and 0.55: cancelled (padding bounds already show KF2 violations).
- A search at k=4 with many starts is needed before claiming the k=4 minima of KF3 and GAP.

## Answers to the task

- **Survive at k=4 (no counterexample found)**: GAP (padded config 0.0625086, just above 1/16, and no violation
  in search) and TR (min Tr M <= 0.375 by padding; search 0.375003). KF3 has no counterexample, but the k=4 search
  (0.265) is above its padding bound 0.25, so KF3 at k=4 is not established by search.
- **Die at k=4**: KF2 (explicit counterexample 0.1229405 < 0.125) and RATIO (inherits KF2).
- **Minimisers**: the k=2 minimiser tensored with e0 copies, not products of one-copy 2-planes.
- **Past t = 1/2**: KF2 fails at k=1 (trivially, via lambda1 = 1-2t), and fails at k=2 with lambda1 >= 0 at t=0.51
  and t=0.55. KF2 does not survive the endpoint. It is also already false at t=1/2.
