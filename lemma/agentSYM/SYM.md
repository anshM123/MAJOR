# agentSYM: the endpoint on permutation-symmetric (bosonic) operators at large n

Labels: **[proved]** (argument here; cited inputs taken as true), **[numerical]** (floating point or exact evaluation at
finitely many points, validation stated), **[conjecture]**. Only `lemma/agentSYM/` was written (UA scripts copied to
`ua_copy/`, unmodified). Nothing was committed. No jobs are left running.

Target: q_{n,s}(C) = Σ_J (−s)^{|J|} ‖Tr_J C‖_F² ≥ 0 for rank-≤2 C, at s = 2/5 and s = ½. "Bosonic" = range and co-range
in Sym^n(ℂ³), D_n = (n+1)(n+2)/2.

## 0. Verdict

1. **At s = 2/5 the bosonic sector is settled, at every rank, for every n ≠ 1, 3 [proved]; with rank ≤ 2 also at n = 1, 3.**
   - q_{n,s}(C) = Σ_k γ_{n,k}(s) ‖Π_k C‖² on End(Sym^n ℂ³) = ⊕_{k=0}^n V_(k,k) (SU(3) spectrum, bosonic-sector-notes §1(b)).
   - New: γ_{n,k}(s) = E[(U − s)^{n−k}] with U ~ Beta(k+1, k+2) up to a positive factor (a classical moment), and
     **γ_{n,k}(2/5) ≥ 0 for all k whenever n ∉ {1, 3}**, with equality only at (n,k) = (2,1) (§2).
   - Hence q_{n,2/5}(C) ≥ g_n ‖C‖² for every bosonic C of any rank, g_n = min_k γ_{n,k}(2/5) > 0 for n ≥ 4,
     g_n ≈ 0.36·0.6^n. At n = 1, 3 one negative eigenvalue (on the identity component) is beaten by the rank:
     q ≥ (1/5)‖C‖² (n = 1) and q ≥ (17/375)‖C‖² (n = 3) for rank ≤ 2.
   - So **no counterexample to EP can be bosonic at s = 2/5**, and the rank-2 condition is irrelevant there for n ≥ 4.
     The obstruction of UA (anchor-free balanced Dicke planes) is invisible to this certificate: the certificate is the
     SU(3) spectrum, not an anchor.
2. **At s = ½ the bosonic form is genuinely indefinite** (γ_{n,k}(½) has sign (−1)^{n−k}; infinitely many negative
   eigenvalues), so the rank-2 condition is essential. Numerically the rank-2 minimum is **0** (qubit-supported zeros)
   for every n tested: full float search to n = 40 (converged to 0 within 3e−14 for n ≤ 20; for n = 24–40 the search
   stalls at +3e−11 … +6e−8 because of float noise, never below 0), exact re-evaluation of every minimiser, exact
   structured searches at n = 40, 60, 80 (§4). No negative value was found anywhere [numerical].
3. **Rank-2 minimiser at s = 2/5 [numerical, value exact]:** for every n ≥ 4 the minimiser lives in
   End(span{|0^n⟩, W_n}) (one-site marginal (1 − 1/2n, 1/2n, 0), unequal singular values ≈ 0.96 : 0.28), and

       min_{rank C ≤ 2, bosonic} q_{n,2/5}(C)/‖C‖² = λ_min(M_n)·(1 − s)^{n−2},
       M_n = [[(1−s)², −s(1−s)], [−s(1−s), ((1−s)² + (n−1)(1+s²))/n]],

   → (1 − s + s² − s√(1 + (1−s)²))·(1−s)^{n−2} = 0.29352·0.6^{n−2} [the formula is proved for the family; that it is the
   global rank-2 minimum is numerical: float search n ≤ 24 with exact re-check, perturbation test at n = 30, 40, exact
   low-excitation search at n = 12–200].
   n = 2, 3 are exceptions (0.2 and 0.152, equal singular values, marginal (½, ½, 0)).
4. **Letter sectors [proved, trivial]:** range over letters {0,1} and co-range over {1,2} (symmetric or not) gives
   q ≥ (1 − s)^n ‖C‖² for every rank, since on Hom(span{1,2}, span{0,1}) the one-site form is diag(1, 1, 1 − s, 1) ⪰ 0.
   Range over {0,1} with any co-range is Tomar's Lemma 2.6 (q ≥ (1 − 2s)^n‖C‖²). Two-letter range = co-range letters is
   the qubit bosonic sector, where every γ^{(2)}_{n,l}(s) ≥ 0 for s ≤ ½.
5. **Symmetric range, arbitrary co-range.** New exact reduction [proved]: the minimum over all co-ranges equals the
   minimum over co-ranges in Sym^{n₁} ⊗ Sym^{n₂} ⊗ Sym^{n₃} with (n₁, n₂, n₃) balanced (Schur–Weyl + Kostka). Alternating
   minimisation over (symmetric range plane, arbitrary co-range) for n ≤ 8: **the minimum equals the bosonic rank-2 minimum**
   at s = 2/5 and is 0 at s = ½ [numerical]. Cross-check: UA's anchor-free plane span{D(12,4), D(12,8)} gives 0.016470 over
   all co-ranges (UA: 0.0165) by this independent code.

## 1. Table: min q/‖C‖² over rank-2 bosonic C

Columns: **search** = best of the float L-BFGS search (number of starts), re-evaluated exactly at a rational rank-2 point;
**family** = exact value of the span{|0^n⟩, W_n} family, λ_min(M_n)(1−s)^{n−2}; **g_n** = min_k γ_{n,k}(2/5), the proved
all-rank lower bound; **exact L-exc.** = exact rank-2 minimum over the ≤ 3- or ≤ 4-excitation subspace (`lowexc.py`).
At s = ½ the minimum is 0 (qubit zeros); the column gives the search value (float noise ~1e−15 for n ≤ 20).

| n | s = 2/5 search (starts) | s = 2/5 family | s = 2/5 exact L-exc. | g_n (all ranks) | s = ½ search (starts) |
|---|---|---|---|---|---|
| 2 | 0.20000 (28) | (0.2476; not min) | — | 0 | −1.4e−15 → exact +3.9e−18 (28) |
| 3 | 0.15200 (28) | (0.1607; not min) | — | −0.04 (rank ≤ 2: ≥ 17/375) | +3.9e−16 (28) |
| 4 | 0.099293 (14) | 0.099293 | — | 0.0200 | −2.6e−15 → exact +2.1e−18 (28) |
| 5 | 0.060480 (28) | 0.060480 | — | 9.6e−4 | +2.3e−15 (28) |
| 6 | 0.036624 (28) | 0.036624 | — | 0.01216 | −1.9e−15 (28) |
| 8 | 0.013326 (28) | 0.013326 | — | 5.42e−3 | +1.4e−15 (28) |
| 10 | 4.8261e−3 (28) | 4.8261e−3 | — | 2.15e−3 | −1.1e−15 (28) |
| 12 | 1.7441e−3 (28) | 1.7441e−3 | 1.7441e−3 | 8.10e−4 | +1.1e−14 (28) |
| 16 | 2.2708e−4 (28) | 2.2708e−4 | — | 1.05e−4 | −2.6e−14 (28) |
| 20 | 2.9509e−5 (28) | 2.9509e−5 | 2.9509e−5 | 1.33e−5 | −1.7e−15 (28) |
| 24 | 3.8312e−6 (7) | 3.8311e−6 | — | 1.71e−6 | +2.7e−11 (20) |
| 30 | 2.33e−7 (4, not converged) | 1.7905e−7 | 1.7905e−7 | 7.96e−8 | +2.8e−9 (12) |
| 40 | 6.1e−8 (4, float stalls) | 1.0845e−9 | 1.0845e−9 | 4.81e−10 | +6.0e−8 (8, float stalls); long-double polish +5.3e−8 (4, exact ✓) |
| 60 | — | 3.9718e−14 | — | 1.76e−14 | exact structured: ≥ +7.0e−18 |
| 80 | — | 1.4534e−18 | 1.4534e−18 | 6.43e−19 | exact structured: ≥ +6.0e−19 |
| 200 | — | 0.29324·0.6^198 | same | > 0 | — |

Every search value was re-evaluated exactly and is ≥ 0 (`verify_best.log`). Negative float values (≈ −1e−15) are float
noise: the exact values at the same (rounded, still rank-2) points are positive. At n ≥ 30 the float64 search no longer
converges at s = 2/5 (noise 1e−11–1e−9 against values 1e−7–1e−9); there the exact low-excitation search and the local
test below carry the evidence. Local test (`local_test.py`, `local_test.log`): from the family optimum plus a random qutrit
perturbation of relative size 0.1 in all of (Y, Z) (q jumps to ≈ 8e−3), L-BFGS returns to 1.010–1.013× the family value at
n = 30 (4 starts) and stalls at 9–12× it at n = 40 (float noise); no start goes below the family value.

## 2. The moment form of the bosonic spectrum and positivity at s = 2/5

### 2.1 Moment representation [proved]
From bosonic-sector-notes §1(b), γ_{n,k}(s) = Σ_j (−s)^j C(n−k,j) C(n+k+2,j)/C(n,j). Since
C(n+k+2,j)/C(n,j) = B(n−j+1, k+2)/B(n+1, k+2) and Σ_j C(m,j)(−s)^j u^{n−j} = u^k (u − s)^m (m = n − k),

    γ_{n,k}(s) = (1/B(n+1,k+2)) ∫_0^1 (u − s)^{n−k} u^k (1−u)^{k+1} du.

(Checked against the finite sum exactly for n ≤ 8, all k, s ∈ {2/5, ½, ⅓}: `gamma_proof.py` (1).) The same derivation
with C(n+l+1, j) gives the qubit coefficients γ^{(2)}_{n,l}(s) = ∫(u−s)^{n−l}u^l(1−u)^l du/B(n+1,l+1); for d = 2 the
form is ⟨C,(P₀ + (1−2s)P_I)^{⊗n}C⟩ ⪰ 0 anyway. The spectrum {γ_{n,k}} with multiplicities (k+1)³ (d = 3) and 2l+1 (d = 2)
was re-checked numerically against the full matrix of q for n ≤ 5 (`validate.py`, error ≤ 1.4e−14).

So q_{n,s}(C) = Σ_k ‖Π_kC‖² · E_{ν_k}[(U − s)^{n−k}] with ν_k ∝ u^k(1−u)^{k+1}du: **bosonic EP is a statement about
signed moments of Beta laws.** Even n − k: positive. Odd n − k: positive iff the law of U − s puts enough mass above 0.

### 2.2 Reflection lemma [proved]
Let 0 < s < ½, w_k(u) = u^k(1−u)^{k+1}. If k ≥ s/(1 − 2s) then w_k(s+x) ≥ w_k(s−x) for 0 ≤ x < s, hence for odd m

    ∫_0^1 (u−s)^m w_k = ∫_0^s x^m [w_k(s+x) − w_k(s−x)] dx + ∫_s^{1−s} x^m w_k(s+x) dx > 0.

*Proof.* h(x) = log w_k(s+x) − log w_k(s−x) has h(0) = 0 and
h′(x) = 2ks/(s² − x²) − 2(k+1)(1−s)/((1−s)² − x²). h′ ≥ 0 ⇔ ks((1−s)² − x²) ≥ (k+1)(1−s)(s² − x²); at x = 0 this is
k(1−2s) ≥ s, and the x²-coefficient (k+1)(1−s) − ks is positive, so it holds for all x ∈ [0, s). ∎

At s = 2/5, s/(1−2s) = 2: every k ≥ 2 is covered.

### 2.3 The two remaining columns at s = 2/5 [proved]
- k = 0 (n = m odd): (m+1)(m+2)∫(u−s)^m(1−u)du = (1−s)^{m+2} − (m+2)(1−s)s^{m+1} − (m+1)s^{m+2}
  = 0.6^{m+2} − 0.4^{m+1}(m + 1.6) at s = 2/5. Positive iff 1.5^{m+1} > (m+1.6)/0.6: false for m = 1, 3 (values −0.2,
  −0.04: these are γ_{1,0}, γ_{3,0}), true for m = 5 (11.39 > 11), and the gap only grows (×2.25 per step of 2 on the left,
  +3.33 on the right).
- k = 1 (n = m + 1): exact values for odd m ≤ 15 are 0 (m = 1, i.e. γ_{2,1} = 0), then 1/5250, 19/393750, … > 0
  (`gamma_proof.py` (3)). For m ≥ 17: ∫_0^{1−s}x^m w_1(s+x)dx ≥ 0.009·0.05·0.45^m (x ∈ [0.45, 0.5], w_1 ≥ 0.009) and
  ∫_0^s x^m w_1(s−x)dx ≤ (4/27)·0.4^{m+1}/(m+1); the ratio is 1.01 at m = 17 and increasing.
- **Theorem [proved].** γ_{n,k}(2/5) ≥ 0 for all 0 ≤ k ≤ n, n ∉ {1, 3}; the only zero is γ_{2,1}; the only negative values
  are γ_{1,0} = −1/5 and γ_{3,0} = −1/25. (Exact scan n ≤ 120 agrees: `gamma_scan.log`.)
- **n = 1, 3 with rank ≤ 2 [proved].** Π_0 C = (Tr C/D_n) I, so ‖Π_0C‖² = |Tr C|²/D_n ≤ rank·‖C‖²/D_n.
  n = 1: q ≥ ‖C‖² − (6/5)(2/3)‖C‖² = (1/5)‖C‖². n = 3 (γ = −1/25, 1/5, 1/15, 1; D₃ = 10):
  q ≥ (1/15)‖C‖² − (1/15 + 1/25)(2/10)‖C‖² = (17/375)‖C‖² (holds for rank ≤ 6).
- **Margin.** g_n = min_k γ_{n,k}(2/5) is attained at k ∈ {0,1}, g_n/0.6^n → 0.36 = (1−s)² (γ_{n,0} ≈ (1−s)^{n+2}).

### 2.4 Other s [proved for k ≥ s/(1−2s); exact scan otherwise]
For every s < ½ only the finitely many columns k < s/(1−2s) can be negative, and each only for finitely many odd m
(the mass of U − s near u = 1 wins: ((1−s)/s)^m/m → ∞). Exact scan to n = 120: last negative entry at n = 15 for s = 9/20,
at n = 9 for s = 3/7, at n = 3 for s = 2/5; none for d = 2 (proved: there the one-site form P₀ + (1−2s)P_I is ⪰ 0). At s = ½ the threshold s/(1−2s) is infinite
and γ_{n,k}(½) alternates in sign: this is exactly why the s = ½ bosonic problem needs the rank and s < ½ does not
(for n ≥ n₀(s)).

## 3. The rank-2 minimiser at s = 2/5

On span{|0^n⟩, W_n}: the charge ±1 parts |0^n⟩⟨W| and |W⟩⟨0^n| have q/‖·‖² = (1−s)^{n−1}; on a|0^n⟩⟨0^n| + b|W⟩⟨W|,
Tr_J = (a + bk/n)|0⟩⟨0| + b((n−k)/n)|W_{n−k}⟩⟨W_{n−k}| (|J| = k), and the binomial sums give the 2×2 matrix M_n of §0.3
times (1−s)^{n−2} [proved; equal to the exact integer computation for n = 4, …, 30, `gamma_proof.py` (5)].

Evidence that this is the global rank-2 minimum for n ≥ 4 [numerical]:
- float L-BFGS, 28 starts per (n, s) for n ≤ 20 (random, qubit+leakage, near qubit zeros, UA Dicke planes, qutrit Dicke
  pairs, GHZ, coherent), fewer for n = 24, 30, 40; every best point re-evaluated exactly at a rational rank-2 point
  (`verify_best.log`);
- exact search on the L-excitation subspace (states with ≥ n − L zeros, L ≤ 4; exact Gram, `lowexc.py`) at
  n = 12, 20, 40, 80, 200: rank-2 minimum = λ_min(M_n) to 8 digits; the any-rank minimum there is ≈ 0.18–0.21·0.6^{n−2}
  (still positive, as §2 requires).

## 4. s = ½

**Full float search [numerical].** `opt_sym.py`: L-BFGS over complex rank-2 C = YZ† in End(Sym^n ℂ³), seeds as in §3.
Best values: |min| ≤ 3e−15 for n ≤ 12, 2.6e−14 (n = 16), 1.7e−15 (n = 20), +2.7e−11 (n = 24, slow convergence to 0),
+2.8e−9 (n = 30), +6.0e−8 (n = 40; float noise ≈ 1e−9 makes L-BFGS stall; 200 long-double
iterations from 4 starts reach +5.3e−8, still positive). For n ≤ 30 every best point is (close to) a qubit-supported zero
(one-site marginal (½, ½, 0), equal singular values); the stalled n = 40 point still has 3.5% third-letter weight,
and every best point was re-evaluated **exactly** at a nearby rational rank-2 point (factors rounded, so the rank stays 2):
all exact values are ≥ 0 (`verify_best.log`; e.g. n = 24: +3.0e−11).

**Precision [numerical].** The partial-trace sum Σ_k C(n,k)(−s)^k‖Tr_[k]C‖² loses up to n·log₁₀((1+s)/(1−s)) digits.
Measured float64 error vs exact (`prec_test.log`): 1e−15 (n = 10), 1e−12 (20), 4e−10 (30), 1e−9 (40), 1e−4 (60), and
useless at n = 80 (errors 1e−3 to 0.4, and overflow). Long double (`q_grad_ld`) gains three digits (2.5e−10 at n = 60,
`prec_test2.log`). Hence float searches stop at n = 40, and everything at n ≥ 60 below is done in exact arithmetic.
The exact route (integer coefficients in the unnormalised Dicke basis, Tr₁|d_a⟩⟨d_b| = Σ_i |d_{a−e_i}⟩⟨d_{b−e_i}|) costs
1.5 s at n = 40 and 30 s at n = 80 for a dense C.

**Exact structured searches at n = 40, 60, 80 [numerical; every value exact].** `sparse_gram.py`: exact Gram of q on
span{|a⟩⟨b| : a ∈ S_Y, b ∈ S_Z} for Dicke supports of size 7–14, rank-2 minimisation on it, exact re-evaluation:
- 'zero': |0^n⟩, |1^n⟩, W-type states and letter-2 leakage (n−j,0,j), (0,n−j,j), (n−2,1,1), …: **any-rank minimum −1/(2n)
  exactly** (= γ_{n,n−1}(½)), **rank-2 minimum ≥ 0** (6.0e−19 at n = 80, approaching the zero |0^n⟩⟨0^n| ∓ |1^n⟩⟨1^n|);
- 'spin': balanced qubit Dicke states D(n, n/2 ± 2) and their letter-2 neighbours: any-rank minimum down to −3.2e−3,
  rank-2 minimum ≥ 0 (1.9e−23 at n = 40, 1.5e−16 at n = 80);
- 'rand': random qutrit occupations plus one-step letter-2 shifts: everything positive.
So on every support tested the indefiniteness is real (any rank) and the rank-2 restriction removes it.

**Near |0^n⟩ (`lowexc.py`, exact).** With ≤ 3 excitations the form is positive even at any rank at s = ½ (scaled
minimum 0.098–0.109·(½)^{n−2} for n = 12–80), and the rank-2 minimum is again λ_min(M_n)(½)^{n−2} (`lowexc_half.log`).
The negative eigenvalues of the s = ½ form sit away from the product vector, at the balanced and two-cluster supports above.

## 5. Symmetric range with arbitrary co-range

**Reduction [proved].** For a fixed range plane with orthonormal frame x₁, x₂ ∈ Sym^n(ℂ³), q = Σ_{ab}⟨y_b|G_{ba}|y_a⟩ with
G commuting with the diagonal S_n action on (y₁, y₂). So spec G = ∪_λ spec G_λ over S_n-irreps λ with ≤ 3 rows, and the
λ-isotypic part of Fix(S_μ) is V_λ ⊗ (S_λ)^{S_μ} of dimension K_{λμ}·dim V_λ, on which G acts as G_λ ⊗ 1. For balanced
μ = (⌈n/3⌉, …) every λ with ≤ 3 rows dominates μ, so K_{λμ} ≥ 1 and λ_min(G) = λ_min(G|_{Sym^{n₁}⊗Sym^{n₂}⊗Sym^{n₃}}).
The reduced form is assembled from block splittings (`symrange.py`); it agrees with the full 2·3^n-dimensional form for
n ≤ 6 (`val_symrange.log`, to 1e−12) and with UA's independent code on span{D(12,4), D(12,8)} (0.016470 vs 0.0165).

**Search [numerical]** (`run_symrange.py`, alternating exact eigen-steps over range plane and co-range; 10 starts for
n ≤ 7, 6 for n = 8):

| n | s = 2/5: min over sym. range × all co-ranges | bosonic rank-2 min (§3) | s = ½: min |
|---|---|---|---|
| 3 | 0.15200 | 0.15200 | −3.0e−16 |
| 4 | 0.099293 | 0.099293 | −1.9e−16 |
| 5 | 0.060480 | 0.060480 | −6.8e−16 |
| 6 | 0.036624 | 0.036624 | −3.4e−16 |
| 7 | 0.022111 | 0.022111 | −4.7e−16 |
| 8 | 0.013326 | 0.013326 | −9.9e−16 |

Also: for the plane span{|0^n⟩, W_n} itself the minimum over all co-ranges equals the bosonic value for n = 4, 6, 8, 9, 10
to 9 digits (`plane_allco.log`). Starts that stay inside a letter sector (span{D(n,a), D(n,b)}) are invariant under the
alternation and end higher (e.g. 0.0167 at n = 8), consistent with UA's 0.0165 at n = 12.

So for n ≤ 8, letting the co-range be arbitrary does not lower the minimum below the bosonic one at s = 2/5, and does not
make it negative at s = ½. **[conjecture]** For symmetric range the minimum over co-ranges is attained in the trivial
S_n-isotypic component (symmetric co-range); then §2 would give EP at s = 2/5 for every operator with symmetric range.

## 6. Interpretation

- The permutation-symmetric class is *not* where a counterexample hides at s = 2/5: there the form is positive definite
  on all of End(Sym^n ℂ³) for n ≥ 4 (a moment inequality for Beta laws), with margin ≈ 0.36·0.6^n, and the rank-2
  minimum is ≈ 0.2935·0.6^{n−2}, about 2.4× the general conjectured minimum (1−2s)(1−s)^{n−1} = 0.12·0.6^{n−2}.
- This also explains why the anchor method failed there for a reason unrelated to EP: an anchor is a single-vector Schur
  complement, while the bosonic positivity comes from the SU(3) spectrum, i.e. from all of End(Sym^n) at once.
- At s = ½ the rank condition is essential (indefinite spectrum); the zeros are qubit-supported and the evidence
  (n ≤ 40 full search, exact structured searches to n = 80) is that 0 is the minimum.
- Next steps: (i) prove the conjecture of §5 (G_λ ⪰ min G_(n)?) — it would extend §2 to symmetric range with arbitrary
  co-range; (ii) at s = ½, analyse the one-leakage model of bosonic-sector-notes §4 with the rank-2 constraint: in the
  blocks span{f^N, f^{N−1}g} of Sym^N(B_T) at s = ½ only N = 1 is indefinite (direct computation, B_ff = 0), so the rank
  condition has to control a single 2×2 interference per spectator configuration.

## 7. Files (all in `lemma/agentSYM/`)
- `sym_core.py`: bases, bosonic annihilators, float/long-double q and gradient, exact integer route (unnormalised Dicke
  basis), γ formula. `validate.py` (+ `.log`): brute-force partial traces, gradient, exact route, spectrum.
- `prec_test.py`, `prec_test2.py` (+ logs): float64 / long-double error vs exact, n ≤ 80.
- `gamma_scan.py`, `gamma_proof.py` (+ logs): §2.
- `opt_sym.py`, `run_big.sh`, logs `opt_small.log`, `opt_mid.log`, `opt_n*_s*.log`; minimisers `best_n*_s*_d3.npy`;
  `verify_best.py` (+ `.log`): exact rank-2-preserving re-evaluation.
- `lowexc.py` (+ `lowexc*.log`): exact L-excitation analysis, any n.
- `sparse_gram.py`, `run_sparse.sh` (+ `sparse_gram_half.log`, `sparse_gram_25.log`): exact Dicke-sparse searches at
  n = 40–80. `sparse_exact.py`: an earlier Nelder–Mead variant (superseded, no results used).
- `local_test.py` (+ `local_test.log`), `polish_ld.py` (+ `polish_ld.log`, `bestLDpolish*.npy`): §1 local test, n = 40
  long-double polish.
- `symrange.py`, `val_symrange.py`, `run_symrange.py`, `run_sr.sh`, `ua_plane12.py`, `plane_allco.py` (+ logs): §5.
- `ua_copy/`: unmodified copies of the UA scripts.
