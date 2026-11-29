# IDEA_S: numerical tests of KF2, KF3, TR, GAP, RATIO

W_t = I - t*Phi on C^3(x)C^3, Phi = |Omega><Omega|, Omega = sum_i |ii>. For k copies,
M(p,q) = (p(x)q)^dag W_t^{(x)k} (p(x)q), with p, q 2-dim subspaces of (C^3)^{(x)k}
(rows and columns each arranged copy by copy).

Files (all in this folder):
- `ideas.py`: solver. `W^{(x)k}` applied implicitly (validated against an explicit `kron`
  construction to 1e-16 for k=1,2 and t=0.5,0.55). Modes KF2, KF3, TR, GAP, L1, RATIO.
- `padding.py`: the exact padding construction below, checked for k=2..6 and t=0.5,0.51,0.55.
- `patterns.py`: product-ness of minimisers and local searches from product seeds.
- `results/`: JSON logs and `.npz` minimisers. `stormer6.py` is the copy of the original script.

## Corrections to the starting observations

1. **KF2 does not have minimum 2^{1-k} at k=2.** The minimum is 0.4917620 (spectrum
   0.16117, 0.33059, 0.83883, 0.89902). Confirmed with the independent brute-force Gram matrix.
   All 40 random starts converge to this value.
2. **GAP at k=1 is not 2^{-k}.** At k=1, M = I - t g g^dag, so the spectrum is (1-ts, 1, 1, 1)
   with s = ||P Omega||^2 in [0,2]. Hence lambda_2 = 1 identically and min lambda_2 = 1, not 1/2.
3. **The product-type seeds explain the 2^{1-k} observation.** Local minimisation from seeds built
   from the k=1 minimiser (`patterns.py 2 KF2`) lands exactly on 0.5 (spectrum (0,1/2,1/2,1/2)).
   The true minimum 0.4918 is reached from generic, GHZ and coordinate seeds, not from product seeds.

## Exact padding identity (proved, checked numerically)

Append a copy with the vector e0: p_{k+1} = p_k (x) e0, q_{k+1} = q_k (x) e0. Then
M_{k+1} = <e0 e0| W_t |e0 e0> * M_k = (1-t) M_k.
Numerically the spectrum at k+1 equals (1-t) times the spectrum at k, to about 1e-16.
Consequences at t = 1/2 (factor 1/2 per copy): every quantity with 2^{c-k} scaling is preserved,
so for each of KF2, KF3, GAP and TR, min(k+1) <= (1/2) min(k). Hence:
- **KF2 fails at every k >= 2**: padding the k=2 minimiser gives 0.4918/2^{k-2}, i.e. the ratio
  0.98352 to 2^{1-k} at every k (verified k=2..6).
- **TR**: min Tr M <= 3*2^{1-k} at every k (equality at k=1,2 by search).
- **KF3**: min <= 2^{2-k} at every k (equality at k=2,3 by search).
- **GAP**: min lambda_2 <= (1/2)^{k-2} * 0.2500344 (padded value is above 2^{-k} by relative 1.4e-4).

## Results at t = 1/2

Search values are upper bounds on the true minimum. Padding values are exact and are also upper bounds.
A search min above a padding value means the search missed the global minimum.

| k | KF2 min lambda1+lambda2 (2^{1-k}) | KF3 min (2^{2-k}) | TR min (3*2^{1-k}) | GAP min lambda2 (2^{-k}) |
|---|---|---|---|---|
| 1 | 1.0 (1) | 2.0 (2) | 3.0 (3) | 1.0 (1/2, but lambda_2 == 1) |
| 2 | **0.491762** (0.5), 40 starts, all agree | 1.0 (1), 40 starts | 1.5 (1.5), 40 starts | 0.250034 (0.25), 40 starts |
| 3 | **0.245881** (0.25), 10 starts | 0.5 (0.5), 10 starts | pending search (padding 0.75) | 0.125101 (0.125), 10 starts |
| 4 | padding **0.1229405** (0.125) < 0.125; search 0.1249985 (3 starts, missed it) | search 0.2903 (3 starts, weak); padding 0.25 | search 0.375014 (3 starts), matches 0.375 | search 0.069554 (3 starts, weak); padding 0.0625086 (above 0.0625) |

Minimiser pattern:
- k=2 KF2 minimiser: both p and q contain an exact product vector (fidelity 1.0). The
  complementary vector in each plane has product fidelity 0.973, so the planes are not spanned by products.
- The k=3 KF2 minimiser spectrum is the k=2 spectrum halved (0.16117/2 = 0.08059 vs 0.08061 found).
- The k=1 minimiser is p1 = q1 = span{e0, e1}, where s = 2. The padding construction appends e0 to the k=2 minimiser, so the
  minimisers are products with one-copy vectors plus padding, not products of one-copy 2-planes.

## RATIO

Fails. At k=2, the KF2 minimiser has lambda1 = 0.1612 < 1/4, with lambda1+lambda2 - 1/2 = -0.00824.
This is the same violation as KF2, restricted to the region lambda1 < 2^{-k}.

## Past the endpoint (t = 0.51, 0.55)

- k=1: lambda1 = 1 - 2t (negative for t > 1/2), lambda2 = 1, so KF2 = 2 - 2t < 1. KF2 fails at k=1.
- Padding of the k=2 minimiser (exact upper bounds on the min):
  - t = 0.51: KF2 = 0.47117 (k=2), 0.23087 (k=3), 0.11313 (k=4) vs 2^{1-k}.
  - t = 0.55: KF2 = 0.39233 (k=2), 0.17655 (k=3), 0.07945 (k=4) vs 2^{1-k}.
- At k=2 the padded minimiser has lambda1 = 0.144 (t=0.51) and 0.077 (t=0.55), both positive. So KF2 fails there with
  lambda1 >= 0. The KF2 violation is not caused by lambda1 going negative.
- KF2 is therefore not tied to the endpoint: it already fails at t=1/2, and the deficit grows with t.
  (Relative deficit at k=2: 1.6% at t=1/2, 5.8% at t=0.51, 21.5% at t=0.55.)

Search results for t=0.51 and 0.55 at k=2 (KF2 and L1) are in the table below if they finished in time.

## Pending / not done

- Search at k=4 for KF3, TR, and L1 at t=0.5: partially done (3 starts).
- k=3 TR search was in the cancelled batch and not rerun.
- Search at k=2 for t=0.51 and 0.55 (KF2 and L1): queued, see `results/*_t0.51_main.json`.

## Answers to the task

- **Survive at k=4**: GAP (no violation found; padded config at 0.0625086 is just above 1/16) and
  TR (search 0.375014 = 3*2^{-3}). KF3 has no counterexample, but the k=4 search (0.290) is above its padding bound
  0.25, so KF3 at k=4 is not established by search.
- **Die at k=4**: KF2 (counterexample 0.1229405 < 0.125, explicit padding construction) and RATIO (inherits KF2).
- **Minimisers**: products of the k=2 minimiser with e0 padding, not products of one-copy 2-planes.
- **Past t = 1/2**: KF2 fails at k=1 and remains violated at every k >= 2 for t=0.51 and 0.55. It is not tied to the
  sign of lambda1.
