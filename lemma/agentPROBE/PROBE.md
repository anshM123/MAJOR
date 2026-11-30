# agentPROBE: parity interference, Theorem G margin, and the "middle"

Labels: **[proved]** (argument given here), **[numerical]** (float optimisation or evaluation).
Inputs taken as TRUE: user_notes/SEPARABILITY_AND_TYPICAL.md.
Only this directory was written. Nothing was committed. No background jobs were left running. Total compute was about 25 minutes, with n ≤ 6 for the optimisations.

Conventions:
- q_{n,s}(C) = ⟨vec C, W^{⊗n} vec C⟩, where W = I − s|Ω⟩⟨Ω| on (row_i, col_i) and Ω = Σ|jj⟩. This was checked against the subset sum.
- μ_n(s) := min_{rank C ≤ 2} q_{n,s}(C)/‖C‖².
- ε_J uses the operator norm and the orthonormal left-singular basis of ran C.

## 1. (PI) is exactly equivalent to rank-2 positivity [proved]

**Identity.** For any pair {i,j}, set U_θ = P₊^{ij} + e^{iθ}P₋^{ij}. This is unitary and acts on the range only. Then

  q(U_θC) = q(C₊) + q(C₋) + 2Re(e^{iθ}⟨C₊, W^{⊗n}C₋⟩), and so **Y − X = min_θ q(U_θC)**.

Also ‖U_θC‖ = ‖C‖, and C ↦ U_θC maps the rank-≤2 set onto itself. Consequences:

- **(a)** For a fixed pair, min_C (Y − X)/‖C‖² = μ_n.
- **(b)** min_C max_pairs (Y − X)/‖C‖² = μ_n.
  - Lower bound: (b) ≥ (a).
  - Upper bound: at a minimiser C* of q (it exists by compactness), every pair has Y − X ≤ q(C*) = μ_n.
- So "(PI) for every pair", "(PI) for some pair" and "q ≥ 0 on rank 2" are **the same statement** at each n.
  - (PI) is therefore not a reduction.
  - It also cannot fail on every pair at a C that has q(C) ≥ 0 in the whole U_θ-orbit.
  - A C where (PI) fails for every pair exists iff μ_n < 0.

**Numerics [numerical]** (`t1.py`, `t1.log`; L-BFGS over rank-2 factors, 4–8 starts). Every column agrees with μ_n.

| n | s | min q | (a), pair {1,2} | (b), best pair | (1−2s)(1−s)^{n−1} |
|---|---|---|---|---|---|
| 3 | 2/5 | 0.072000 | 0.072000 | 0.072000 | 0.072 |
| 4 | 2/5 | 0.043200 | 0.043200 | 0.043200 | 0.0432 |
| 5 | 2/5 | 0.025920 | 0.025920 | 0.025920 | 0.02592 |
| 3 | 1/2 | 1e−15 | 1e−15 | 5e−16 | 0 |
| 4 | 1/2 | 5e−15 | 3e−15 | 8e−16 | 0 |

Verdict:
- At s = 2/5, **(PI) holds for EVERY pair at every C tried, with margin μ_n = 0.2·0.6^{n−1} > 0** [numerical].
- At s = ½ it holds with margin 0, which is tight at the qubit zeros.
- No C failing (PI) on every pair was found.

## 2. Theorem G margin [numerical] (`t2.py`, `t2.log`, `t2b.py`, `t2b.log`)

**Near-minimisers of q_{n,2/5}.** These are the rank-2 minimisers from §1. Each has equal singular values and some ε_i = 1 (a site in a product state).

| n | (13/15)^n | 2Σ(2/5)^{\|J\|}ε_J | slack |
|---|---|---|---|
| 3 | 0.651 | 2.92 | −2.27 |
| 4 | 0.564 | 4.77 | −4.21 |
| 5 | 0.489 | 7.46 | −6.97 |
| 6 | 0.424 | 11.32 | −10.90 |

The slack grows more negative with n: these minimisers are maximally atypical.

**Haar-random planes.** n ≤ 7 uses all J. n = 8 uses all J plus a sampled estimate. n = 10 was not reached in the time budget.

| n | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|
| slack (3 samples) | −0.66…−0.81 | −0.63…−0.69 | −0.61…−0.66 | −0.50…−0.54 | −0.43…−0.44 |
| 2Σ/(13/15)^n | ≈2.3–2.4 | | | ≈2.4 | ≈2.36 |

- The slack is negative at every n ≤ 8.
- Random-matrix model: ε_{|J|} ≈ 3^{|J|−n} + 2·3^{−n/2}. This matches the data to about 15% (n = 7, 8), slightly overestimating.
  - Under the model, the ratio 2Σ/(13/15)^n falls below 1 at **n ≈ 20** (about 18–21 allowing for the overestimate).
  - So typicality via Theorem G starts working only around n ≈ 20. This is consistent with the Gaussian-series estimate (a) becoming useful at n ≈ 16–20.

## 3. The middle [numerical] (`t3.py`, `t3.log`, `t3b.log`, `t3c.py`)

**Scope.**
- 219 stored points: S22 (14; d = 2 points embedded into qutrits), TFP (loc/pts files) and DCP (pts/).
- All have rank 2. Sizes: n = 2: 10, n = 3: 123, n = 4: 67, n = 5: 19.
- Caveat: at n = 3, rank Tr_{B^c}P_X ≤ 2·3 = 6, so rank 9 is impossible there and the rank criterion is inconclusive.

**Theorem G slack.** It is < 0 for all 219 points. The maximum is −0.47.

**No removable pair** (range pair-flattening rank 9 on every pair): **62 points**. All of them have slack < 0, so the middle has 62 points:

| source | n = 4 | n = 5 |
|---|---|---|
| TFP | 29 | 11 |
| DCP | 17 | 5 |

60 of the 62 also have co-range rank 9 on every pair.

**Structure.**
- All 62 are slice-type points. q_{2/5}/‖C‖² lies in [0.200, 1.0], never near μ_n. q_{1/2}/‖C‖² lies in [5e−7, 1.0].
- 16 of them have q_{1/2} < 1e−2. All 16 share:
  - σ₂/σ₁ ≈ 1;
  - S₁ ≈ 2‖C‖², i.e. R = 2 tight;
  - range local rank 3 at every site, so they are not qubit-supported.

  These are the "filtered spin-flip" maximisers of S22 §3 and TFP one-excitation points.
- **Exact q_{1/2} zeros with no removable range pair**, at n = 5 (saved in `middle_qhalf_zeros_n5.pt`):

  | point | q_{1/2} | co-range |
  |---|---|---|
  | DCP `ps_dcp_PV_sec1_r2_s1_n5` (2 points) | 1e−14 | qubit-supported (local rank 2), so co-range pair rank ≤ 4 |
  | DCP `ps_dcp_skew_n5_51_0` | 4e−12 | local ranks 3 |

  At all three, q_{2/5} = 0.2 exactly. Every pair has Y − X = q at both s = 2/5 and s = ½.
- The S22 points all have a removable-rank pair. Their pair ranks are 4 (qubit) or 7–8 (`best_4_3`, `best_5_3`), and q_{2/5} = 0.2.

## Files

| file | contents |
|---|---|
| `plib.py` | q, W^{⊗n}, PI terms, flattening ranks, ε_J and Theorem G slack |
| `t1.py`, `t1q6.py` | PI and q minimisation; outputs `t1_n*_s*.pt` |
| `t2.py`, `t2b.py` | Theorem G slack |
| `t3*.py` | middle survey; rows in `t3_rows.pt` |
