# Referee check of lemma/agentSYM/SYM.md: the bosonic endpoint at s = 2/5

All code here is my own (`core.py`, `check1.py`, `check23.py`, `check45.py`, `check5b.py`, plus a `.log` for each). Nothing
is imported from agentSYM. Nothing was committed and no jobs are left running.

**Verdict.** The theorem is VERIFIED: q_{n,2/5}(C) ≥ 0 for bosonic C of every rank when n ∉ {1, 3}, and for rank ≤ 2
when n ∈ {1, 3}. The flaws are in presentation only (items 6 to 8).

## 1. Spectral reduction q = Σ_k γ_{n,k}‖Π_kC‖² — [verified numerically]; the structure is [verified exactly]

- **Projectors.** Π_k is computed independently, as the eigenspaces of the adjoint sl₃ Casimir Σ_ij ad_{E_ij}ad_{E_ji}
  on End(Sym^n ℂ³).
  - Eigenvalues are 2k(k+2), with multiplicity exactly (k+1)³, for k = 0..n.
  - So the decomposition is multiplicity-free. q is invariant under U^{⊗n}, so by Schur q is a scalar on each block.
- **Brute force.** q is computed from all 2^n partial traces on (ℂ³)^{⊗n}, for n = 2..7.
  - Inputs: ranks 1, 2, 3 and full; Hermitian, PSD, complex non-Hermitian and real non-Hermitian C.
  - s ∈ {2/5, ½, ⅓}.
  - Worst error is 3.7e−15 (`check1.log`).
- **Full Gram matrix.** For n = 2, 3, 4 the full Gram matrix equals Σγ_kΠ_k to 2e−15.

## 2. Integral formula — [verified exactly]
- For n ≤ 12, all k, s ∈ {2/5, ½}, three computations agree exactly:
  - the sympy integral;
  - my own rational polynomial expansion;
  - the finite sum in the notes.
- The s = ½ closed forms in the notes also agree, for n < 40.

## 3. Signs at s = 2/5 — [verified exactly]
- **Exact scan for n ≤ 150.** The only negative entries are γ_{1,0} = −1/5 and γ_{3,0} = −1/25. The only zero is
  **γ_{2,1} = 0** (confirmed).
- **Reflection lemma.** I re-derived h′(x) and the x² coefficient: they are correct for every k ≥ s/(1−2s) = 2 and every n.
  A grid check finds no violations for k = 2, 3, 10, and many for k = 1.
- **k = 0.** The SYM.md closed form is valid for odd m only, as stated there. It is exact for odd m < 120.
  - Positivity 0.6·1.5^{m+1} > m + 1.6 fails only at m = 1, 3.
  - The induction step holds.
- **k = 1.**
  - The exact values for m ≤ 15 are positive except at m = 1.
  - The tail bound holds: min w₁ on [0.85, 0.9] is 0.009, max w₁ is 4/27, and the ratio is 1.012 at m = 17 and increasing.
- **Coverage.** The three arguments together cover all n.

## 4. Rank bounds at n = 1, 3 — [verified numerically]
- **Method.** L-BFGS over C = YZ† (12 starts per rank), with a Gram matrix built from brute-force partial traces.
- **n = 1.** The rank-2 minimum is 0.2000, so the bound 1/5 is tight. At rank 3 the minimum is −0.2.
- **n = 3.** The rank-2 minimum is 0.152 ≥ 17/375.
  - The minimum stays positive up to rank 6, and is negative from rank 7.
  - At rank 3 the bound 26/750 is attained.

## 5. Hypothesis — [verified numerically]
- **The decomposition needs both sides symmetric.** The V_(k,k) decomposition is a decomposition of End(Sym^n) only.
- **The conclusion appears to need only one.** I took range in Sym^n with an arbitrary co-range, at any rank and s = 2/5.
  - Method: brute-force Gram for n ≤ 5, and Lanczos for n = 6 (dimension 20412) and n = 7 (dimension 78732). For the
    Lanczos runs, the pair identity was first checked against brute force.
  - Result: the minimum eigenvalue equals the bosonic one for every n from 2 to 7: 0, −0.04, 0.02, 9.6e−4, 0.01216,
    0.0044416.
  - At rank ≤ 2 the minima also coincide, for n ≤ 4.
  - The co-range condition therefore looks removable, but this is unproved.
- **With no symmetry, q fails at every rank.** B has eigenvalue 1 − 3s < 0.

## 6. [error found] The bound 0.36·0.6^n is not uniform
- g_n/0.6^n tends to 0.36, but it equals 0 at n = 2, 0.154 at n = 4 and **0.0123 at n = 5**.
- For odd n it approaches from below.
- So "q ≥ 0.36·0.6^n‖C‖²" fails at arbitrary rank. At n = 2 rank 3 already reaches q = 0.

## 7. [error found, cosmetic] Mislabelled k = 1 values
The k = 1 values "1/5250, 19/393750" in §2.3 are the raw integrals, not γ. The γ values are 1/50 and 38/3125.

