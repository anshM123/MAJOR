# Idea Q: shape of the positivity region R_k (d=3, rank-2 C)

Files: `qlib.py` (model, gradient, minimiser, witness formula), `mk_test.py` (copy of the baseline),
`check_grad.py`, `rank1_check.py`, `k2_boundary.py` (+ `k2_boundary.json`), `fit_boundary.py`,
`witness_test.py`, `scan.py`, `k3_slices.py` (+ `k3_slices.json`), `k4_check.py`, `minimisers.py`.
Logs in `logs/`. Runs used OMP_NUM_THREADS=1 (multithreaded BLAS was 1000x slower on this box).

## 1. Analytic facts (checked numerically)

**Witness family.** Let Pi be a rank-2 projector on copy i and psi a unit vector on the other copies.
For C = Pi (x) |psi><psi|, ||C||^2 = 2 and
  q_k(t,C) = 2 (1 - 2 t_i) q_{k-1}(t_{-i}, psi),
because Tr(Pi)=2 gives a factor 2 on the J-terms containing i and the J-terms not containing i give Tr_J psi (x) Pi.
Hence q_k(t,C)/||C||^2 = (1-2t_i) q_{k-1}(t_{-i}, psi).

**Rank-1 analogue.** For psi a unit vector, q_k(t,psi) = sum_J (-t)^J Pur(rho_{J^c}).
For product states, Tr_J of |a><a| gives exactly prod_i (1 - t_i), and for general product |a_i><b_i| the value is prod_i(1 - t_i x_i) with x_i = |<b_i|a_i>|^2 / (norms).
Numerically min over rank-1 C equals prod_i (1-t_i) for random t, k=2 and k=3 (rank1_check.py, worst diff 3e-16).
For k=2 this is analytic: q = 1 - (t1+t2) P + t1 t2 with P = purity of a marginal, P <= 1, so min at P = 1.

**Witness minimum.** Combining the two, the witness family gives
  W(t) = min_i (1 - 2 t_i) prod_{j != i} (1 - t_j).
Since W(t) < 0 whenever some t_i > 1/2 (with the others < 1), R_k is contained in the box [0,1/2]^k for every k.

## 2. Numerical findings

**k=2 boundary (k2_boundary.py, bisection in t2, 40 restarts plus witness seeds, tol 1e-9):**
for t1 in {0, 0.1, ..., 0.5} the largest feasible t2 is 0.5000000 (min at that t2 is 0 to 1e-17).
For t1 in {0.6, ..., 1.0} no t2 is feasible, not even t2 = 0 (min ratio = W = 1 - 2 t1).
So the boundary of R_2 is the two faces t_i = 1/2 of the square [0,1/2]^2. It is symmetric and passes through (1/2,1/2).

**Min equals W inside the box.** scan.py (random t in the box):
  k=2, 300 samples: max |min - W| = 3e-16, no sample with min < -1e-9.
  k=3: see section 4.
Outside the box the true min can be strictly below W, e.g. k=2, t=(0.936, 0.706): min = -0.872 vs W = -0.257.
So W is the right formula only inside the box, which is the only part that matters for the sign question.

## 3. Fits to the k=2 boundary (fit_boundary.py)

| candidate | fit | rms residual |
|---|---|---|
| t2 = 1/2 (box face) | exact | 0 |
| t1 t2 = c | c -> 0 (no useful fit) | 4.6e-1 |
| (1+t1)(1+t2) = c | c = 1.804 | 2.1e-1 |
| log-sum, a log(1-t1) + b log(1-t2) = c | best a = 0: reduces to the constant face | 2e-13 |

The only candidate that fits is the constant face t2 = 1/2. The log-sum fit only matches because a is forced to 0.

## 4. k=3 (k3_slices.py, scan.py)
Full bisection (k3_slices.py) was started but was too slow on the shared, overloaded machine (load ~25 on 4 cores), so it was replaced by direct face checks (k3_faces.py, logs/k3_faces.txt). Results (t1 = t2 = s, rank-2, 6 restarts + witness seeds):

| s | t3 = 0.49 | t3 = 0.51 |
|---|---|---|
| 0.0 | min = +0.0200 = W | min = -0.0200 = W |
| 0.4 | min = +0.0072 = W | min = -0.0200 (W = -0.0072) |
| 0.6 | min = -0.2000 (W = -0.0408) | min = -0.2000 (W = -0.0392) |

So for s <= 1/2 the t3 boundary is 1/2, which is the k=2 prediction. For s = 0.6 nothing is feasible at t3 = 0.49. The k=2 boundary (faces at 1/2) therefore predicts k=3 at s <= 1/2, and the box also predicts that nothing is feasible at s > 1/2. This is a sparse check; the random k=3 box scan (scan.py 3 ...) did not finish and was stopped, so there is no k=3 random-box result.

## 5. k=4 spot checks (k4_check.py, matrix-free, 12 restarts)
Not run. k4_check.py is written (matrix-free, t = (1/2)^4 and a few box points) but was not executed because the machine was overloaded. The uniform t = 1/2 case for k=4 is therefore still unchecked numerically here.

## 6. Minimisers (minimisers.py)
- Interior points with a unique witness minimum (e.g. t=(0.3,0.4), (0.45,0.45,0.3), (0.1,0.2,0.45)):
  the minimiser is exactly Pi_2 (x) |e><e| with Pi_2 on the copy with the largest weight.
  Operator-Schmidt rank across that copy's cut is 1, its one-copy marginal has spectrum (1,1,0), and C has singular values (1/sqrt2, 1/sqrt2, 0, ...).
- On a face t_i = 1/2 the zero-value set is large. The witness family Pi_2^{(i)} (x) |psi><psi| has ratio (1-2t_i) q(psi) = 0 for ANY psi.
  The optimiser found at t=(0.2,0.35,0.5) is Pi_2 on copy 2 (x) an entangled psi on copies 0,1 (operator-Schmidt values 1, 0.56, 0.43, ...).
  At t=(1/2,1/2) (k=2) the optimiser is a non-product rank-2 C with OSchmidt (1, 0.68) and zero ratio.
So the entanglement appears only on the boundary, where it is free.

## 7. What this means for the proposed structure
- The region is a box (k=2 exactly; k=3 see above). A curved boundary such as t1 t2 = c, or (1+t1)(1+t2) = c, is ruled out.
- A form sum_i g(t_i) <= k g(1/2) can only hold if g is constant on [0,1/2] and increases beyond 1/2. That is a degenerate g, not a hidden structure.
- Weight shifting has no slack: for k=2, (t1, 0) with t1 > 1/2 is infeasible, so lowering the other weights cannot rescue a copy above 1/2.
- The peeling identity q_k(t, Pi^{(i)} (x) psi) = 2(1-2t_i) q_{k-1}(t_{-i}, psi) is a genuine induction, but only for the witness family.
  The open part is rank-2 C that is not of this form. The numerics suggest the rank-2 minimum equals the witness minimum throughout the box, i.e. the sharper statement
  min_{rank-2} q_k/||C||^2 = min_i (1-2t_i) min_psi q_{k-1}(t_{-i},psi) = W(t) for t in the box. This is what would need proving.
