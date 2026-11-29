# Agent K: the thin-site lemma L_g, and the minimal-counterexample route

All scripts are in this folder. Nothing was committed. Earlier agents' results were not re-verified.
Labels: **proved** (argument written here), **certified** (explicit witness, value recomputed), **numerical**
(local optimisation; "holds" means no violation found), **conjectured**.

Part I is the brief as first given (L_g). Part II is the coordinator's redirect (minimal counterexamples à la
Tomar, Theorem 6.3).

---------------------------------------------------------------------------------------------------------------

# Part I. The thin-site lemma L_g

L_g(n): q_n(a∧b) + g·q_n(Im(ab† − ba†)) ≥ 0 for complex a, b ∈ (ℂ³)^{⊗n}  (J §6; a∧b = abᵀ − baᵀ).
Real form used in the code (`klib.py`): w = (x₁, x₂, y₁, y₂) real, a = (x₁ − i x₂)/√2, b = (y₁ − i y₂)/√2,
J_ab = w_a w_{b+2}ᵀ − w_{a+2} w_bᵀ, and L_g = ¼[q(J₁₁ − J₂₂) + q(J₁₂ + J₂₁) + g q(J₁₂ − J₂₁)].
Checked equal to J's complex form to 1e−15 (`t1_check.py`).

## I.1 The exact threshold: g*(n) = 2 + 4/(2^{n−1} − 1 + (−1)^n)  (upper bound proved for all n)

**Theorem K1 (proved, all n ≥ 2).** Let v = (e₀ + i e₁)/√2 (isotropic, one qutrit copy), e = e₂, and let X, Y be real
vectors on the other k = n − 1 copies. Put A = v ⊗ X, E = e ⊗ Y and, for real t,

    a = A + tE,   b = i(A − tE).

Then, exactly,

    L_g(a, b) = 4t² [ 2 q_k(YXᵀ) + g q_k(XXᵀ, YYᵀ) + g t² q₁(eeᵀ) q_k(YYᵀ) ].

Hence, whenever q_k(XXᵀ, YYᵀ) < 0, L_g fails for every g > 2 q_k(YXᵀ) / (−q_k(XXᵀ, YYᵀ)) (take t small).
With X = GHZ⁺ = (|0…0⟩ + |1…1⟩)/√2 and Y = GHZ⁻ on qubit subspaces of the k copies:

    q_k(YXᵀ) = ½[1 + 2^{−k} − (−2)^{−k}],   q_k(XXᵀ, YYᵀ) = −½[1 − 2^{−k} − (−2)^{−k}],

so

    g*(n) ≤ g_GHZ(n) := 2(2^{n−1} + 1 + (−1)^n) / (2^{n−1} − 1 + (−1)^n) = 2 + 4/(2^{n−1} − 1 + (−1)^n).

Equivalently (g_GHZ + 2)/(g_GHZ − 2) = 2^{n−1} + (−1)^n = 3·J_{n−1} (Jacobsthal numbers 1, 1, 3, 5, 11, 21, …).

| n | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| g_GHZ(n) | 4 | 4 | 5/2 | 16/7 | 17/8 | 64/31 | 65/32 |

For even n, g_GHZ − 2 = 2^{3−n} exactly; for odd n, 2/(2^{n−2} − 1).

*Proof.* a∧b = i[(A+tE)(A−tE)ᵀ − (A−tE)(A+tE)ᵀ] = 2it(E Aᵀ − A Eᵀ). With t real, A = v⊗X, E real:
ab† − ba† = −2i(AA† − t²EEᵀ), so S = Im(ab† − ba†) = −2[Re(AA†) − t²EEᵀ] and Re(AA†) = ½Π ⊗ XXᵀ (Π the plane
of v). Use q(X₁⊗X₂, Y₁⊗Y₂) = q₁(X₁,Y₁) q_k(X₂,Y₂) and q₁(X,Y) = Tr X†Y − ½ conj(Tr X) Tr Y:
q₁(½Π) = ½ − ½ = 0, q₁(½Π, eeᵀ) = −½, q₁(evᵀ) = q₁(veᵀ) = 1, q₁(evᵀ, veᵀ) = 0 (vᵀe = 0). So
q(a∧b) = 4t²·2q_k(YXᵀ) (the two terms are equal by transpose symmetry), and
q(S) = 4[0 − 2t²(−½)q_k(XXᵀ,YYᵀ) + t⁴ q₁(eeᵀ)q_k(YYᵀ)]. For GHZ±: Tr_K of GHZ± projectors / cross operators over
a nonempty proper K kill the |0…0⟩⟨1…1| terms, which gives the two sums over K. ∎
(Numerical check: the tangent/second-order computation at the zero pair (a, ia) reproduces these values to 1e−11 for
n = 2…7, `t11_tangent2.py`, `tan7.log`; and an unconstrained search in the class "one qutrit + qubits" finds the
same numbers, `t7_oneq.py`.)

**Corollaries.**
- With Proposition L (g ≤ 2 holds, J): **g*(n) → 2, proved** (J's conjecture), at rate g* − 2 ≤ 2^{3−n}(1 + O(2^{−n})).
- J's certified values g*(4) ≤ 5/2, g*(5) ≤ 16/7 and P4's 4 (n = 2, 3) are all the GHZ family. **Conjecture K1:
  g*(n) = g_GHZ(n) for every n.** Evidence: (i) Dinkelbach searches over the class ℂ³ ⊗ (ℂ²)^{⊗(n−1)} for n ≤ 6
  converge to exactly g_GHZ (`t7_oneq.py`); (ii) J's full-qutrit searches at n = 4, 5 found nothing lower; (iii) at
  the GHZ zero, allowing perturbations in the full qutrit space does not lower the tangent value (n ≤ 4,
  `t14_tan_full.py`).
- **The extremal configuration (numerical, n = 4, 5, 6):** the Dinkelbach limits are the zero pair (a, ia),
  a = v ⊗ X with X real, Schmidt rank 2 with weights (½, ½) across every cut (GHZ up to local rotations), and the
  minimising perturbation is (α, β) = (c e⊗GHZ⁻, −ic e⊗GHZ⁻) (`t5_zero.py`, `t9_struct.py`, `t13_nullvec.py`).
  It is **not** on J's 𝒱_ij (only one isotropic factor; the rest is real): it is a zero of Q⁺, a = v⊗(real).
- Consequence for J's box: the thin upper threshold tends to **2, not 1**. J's "u_n ↓ 1" is not supported on the
  thin side; only λ₋ ↑ 1 is.

## I.2 What L_g for g > 2 must use (proved)

**K2 (complex rank two does not help).** If the open plane operator is allowed to be an arbitrary complex rank-2
operator (not x∧y with x, y real), the threshold is exactly 2 already at n = 1: for Y = UV† on ℂ³ ⊗ ℂ², the form
⟨⟨Y|W₃ ⊗ σ_g|Y⟩⟩ is negative for every g > 2 (numerical minimum −1.25e−3 at g = 2.01, `t12_complex.py`), and
the same at (3,3) and (3,2). So any proof of L_g with g > 2 must use the **reality** of x, y (the real-skew
structure). [Remark: the coordinator's scope note says the real-skew sector is the "common-plane" sector, which
Tomar's Theorem C covers at k = 4.]

**K3 (no n-independent argument).** Any argument proving L_g at every n with a fixed g > 2 is impossible, since
g*(n) → 2 (K1). In particular the "span route" (EP_n applied to every rank-2 combination Σ c_ij w_i w_jᵀ of the four
real vectors, plus the PPT structure of the q-Gram) can only give g ≤ 2: it is n-independent. (The cutting-plane
SDP `t2_span_sdp.py` was not run to convergence; K1 makes it unnecessary.)

**K4 (L_g contains a sharp real crossed Cauchy–Schwarz inequality).** By K1, L_g(n) implies

    RCS_k(c):  −q_k(XXᵀ, YYᵀ) ≤ c · q_k(XYᵀ)  for real X, Y on k = n − 1 copies, with c = 2/g.

- c = 1 holds trivially: q_k(XXᵀ,YYᵀ) = ⟨u|P F_tot|u⟩ and q_k(XYᵀ) = ⟨u|P|u⟩ with u = X⊗Y, P = (I − ½F)^{⊗k} ≻ 0,
  F_tot the swap of the two replicas; Cauchy–Schwarz (proved).
- c < 1 for each k (proved, compactness): equality would need F_tot u = −u, impossible for a product X⊗Y.
- Quantitative (proved): 1 − c ≥ 2/(1 + 3^{k_o}), k_o the largest odd number ≤ k. (Split u into its globally
  symmetric and antisymmetric parts; P has eigenvalues 2^{−k}3^{|T|}, |T| = number of antisymmetric copies.)
- Sharp value (numerical, k ≤ 4, real and complex, d = 2, 3, `t15_rcs.py`): c_k = (1 − 2^{−k} − (−2)^{−k}) /
  (1 + 2^{−k} − (−2)^{−k}), attained at GHZ±. That is exactly 2/g_GHZ(k+1). The LP over swap-test overlaps
  t_V = Tr(ρ_X^V ρ_Y^V) with the sector constraints is too weak from k = 3 on (`t16_rcs_lp.py`).

## I.3 Where this leaves the box induction (task 1, second half; task 4)

- The thin threshold of the vector channel is exactly the GHZ value (conjecture K1; upper bound proved), so the
  slack available on the thin u-side at level n is δ_n = g*(n) − 2 ≤ 4/(2^{n−1} − 1 + (−1)^n) ≈ 2^{3−n}: it halves
  at each level, and it is carried by a configuration (one isotropic copy ⊗ real GHZ on the other copies) on which
  the inequality reduces to the sharp real crossed Cauchy–Schwarz inequality RCS_{n−1} (K4).
- Any inductive proof of L_g must therefore (i) use the reality of x, y (K2), (ii) be n-dependent (K3), and
  (iii) prove RCS_{n−1} with constant c_{n−1} = 1 − 2/(2^{n−1} + 1 − (−1)^{n−1}) or better (K4). I did not prove
  L_g for any g > 2 at all n. The obstruction is precise: proving g*(n) > 2 at a given n needs q(S) ≥ 0 on the whole
  zero set of L_2 (which contains the EP_n-zeros of all contractions of X), plus second-order control there.
- "The boxes shrink to {I}": not on the thin upper side, where u_n → 2 (not 1). A thick-site λ₊ search was started
  (`t17_thick.py`) but stopped when the coordinator redirected; whether thick λ₊(n) = g*(n) is open.
- Merging/filtering inductions with thin generators only cannot work at all: all filtered thin weights σ_g are PSD,
  while the merged target W ⊗ σ_{g'} is not, so the thick (W-type, EP_{n+1}) generators are unavoidable. This is N1's
  setting, and the halving of δ_n is the quantitative form of N1's budget problem on the thin side.

---------------------------------------------------------------------------------------------------------------

# Part II. The minimal-counterexample route (Tomar, Theorem 6.3), d = 3, general complex rank-2 C

Notation (Tomar): q_k(t,C) = Σ_J (−t)^{|J|}‖Tr_J C‖² = ⟨ψ_C|(I − tΦ)^{⊗k}|ψ_C⟩; EP_k(t) means q_k(t,·) ≥ 0 on
rank ≤ 2; μ_k(t) = min{q_k(t,C) : rank C ≤ 2, ‖C‖_F = 1}. Theorem 6.3: given EP_{k−1}, EP_k fails iff there is a
"critical zero": t* ∈ (0,½), C of rank 2 with q_k(t*,C) = 0, EP_k(t*), equal full local supports at every copy, and
∂_t q_k(t,C)|_{t*} < 0.

## II.1 Small proved facts about a critical zero at d = 3

- **t* > 1/3** (any k). Per copy I − tΦ = (1 − 3t)I + 3t(I − ⅓Φ), and I − ⅓Φ is separable (Gurvits–Barnum,
  ‖Ω‖²/3 = 1). So q_k(t,C) ≥ (1 − 3t)^k‖C‖² for *every* C (any rank) when t ≤ 1/3. For 1/3 ≤ t ≤ ½ the exact
  interpolation is I − tΦ = (3 − 6t)(I − ⅓Φ) + (6t − 2)(I − ½Φ), so q_k(t,C) = Σ_T (3−6t)^{k−|T|}(6t−2)^{|T|} R_T,
  where every R_T with T ≠ [k] is a sum of q_{|T|}(½, ·) over rank-≤2 contractions (≥ 0 by EP_{k−1}) and R_{[k]} =
  q_k(½, C). (At k = 4 Tomar's α ≥ −0.4979 already gives t* ≥ 0.4979.)
- **Channel form at general t** (J's Lemma 1, redone for arbitrary complex C). Peeling copy i:
  q_k(t,C) = c₂ + c₁ + ((1 − 3t)/3)·c₀, with c₀ = q_{k−1}(t, Tr_i C), c₁ = Σ_ab q_{k−1}(t, ½(C_ab − C_ba)),
  c₂ = Σ_ab q_{k−1}(t, S⁰_ab) (traceless-symmetric part). Proof as in J: the ab-symmetric/antisymmetric cross terms
  cancel in Σ_ab for any C, and Σ_ab q(S⁰_ab, δ_ab T) = 0. The trace weight (1 − 3t)/3 changes sign exactly at
  t = 1/3. With J's black-box cone (twirled rank-2 contractions, valid for complex C), the weights (1 − 3t, 1, 1) are
  in the cone iff 1 − 3t ≥ 0: the same threshold 1/3. So the black-box channel route sees nothing above t = 1/3.
- **Quantitative support condition** (proved). Let ‖C‖_F = 1, fix a copy i, and let ν, ν′ be the third eigenvalues
  (trace-2 normalisation) of the copy-i reduced operators of the projectors onto ran C* and ran C. Put
  δ = √ν + √ν′. Then, given EP_{k−1}(½),

      q_k(t, C) ≥ (1 − 2t)^k (1 − δ)² − 2δ − δ².

  *Proof.* Compress copy i to the top-two eigenspaces Π′ (range) and Π (co-range): C_in = (Π′⊗I)C(Π⊗I) has rank ≤ 2
  and τ_i ≤ 2, so q_k(t, C_in) ≥ (1 − 2t)^k‖C_in‖² by Tomar (6.1). ‖C − C_in‖ ≤ ‖C((I−Π)⊗I)‖ + ‖((I−Π′)⊗I)C‖
  ≤ √ν + √ν′, because ‖C((I−Π)⊗I)‖² ≤ ‖C‖²_op Tr(P_{ran C*}((I−Π)⊗I)) ≤ ν. Finally ‖(I − tΦ)^{⊗k}‖ ≤ 1 for
  t ≤ ½ (eigenvalues are products of 1 and 1 − 3t ∈ [−½, 1]). ∎
  So at a critical zero, √ν₃^{(i)} + √ν₃′^{(i)} ≳ (1 − 2t*)^k / 2 at *every* copy. Since t* ≥ 0.4979 at k = 4, this
  margin is tiny there (≈ 1.5e−10); it is a qualitative, not a useful quantitative, exclusion.

## II.2 Numerics: no full-support near-zero minimisers at k = 3, 4 (d = 3, general complex rank 2)

`mc_lib.py` minimises q_k(t,C)/‖C‖²_F over C = UV† (U, V ∈ ℂ^{3^k × 2}, L-BFGS with analytic gradient) and
reports the third local eigenvalue ν₃ of the range and co-range projectors at every copy.

| run | t | local minima found (value: count) | local supports |
|---|---|---|---|
| k = 3, 30 starts (`mc2_k3_t045.log`) | 0.45 | 0.030250: 22, 0.0550: 2, 0.07525: 6 | ν₃ = 0 at every copy, every minimum |
| k = 4, 30 starts (`mc2_k4_t045.log`) | 0.45 | 0.0166375: 29, 0.0505: 1 | ν₃ = 0 at every copy |
| k = 4, 30 starts (`mc2_k4_t049.log`) | 0.49 | 0.00265302: 22, 0.0052: 2, 0.010004: 6 | ν₃ = 0 at every copy |

Every local minimum found from random starts is **qubit-supported at every copy** (range and co-range); no
full-support local minimum was found, let alone a near-zero one. The global values are exactly the product value
below. (Numerical; random starts only.)

A constrained run (`mc4.py`: minimise q_k(t,C)/‖C‖² subject to ν₃^{(l)} ≥ ε for range and co-range at every copy,
SLSQP with analytic Jacobians) gives at k = 2, t = ½: min ≈ 0.79ε (ε = 0.02), 0.72ε (ε = 0.05), consistent with
Tomar's Conjecture 7.1 (≥ 2^{−k}ε). At k = 3 (`mc4_k3_*.log`, 3 starts, stopped after the first ε):
ε = 0.05 gives min 0.01197 = 0.24ε at t = ½ (Conjecture 7.1 bound: 0.125ε), and **0.04854 at t = 0.45, well above
μ₃(0.45) = 0.03025**. So forcing full support costs a definite margin over the product value at t < ½ (numerical).

## II.3 The product law for the minimum (Conjecture M) — proved at k = 2

**Conjecture M.** For every d, k and 0 ≤ t ≤ ½:

    μ_k(t) = (1 − 2t)(1 − t)^{k−1},

attained at C = Π₂ ⊗ |e⟩⟨e|^{⊗(k−1)} (Π₂ a rank-2 projector on one copy). At t = ½ this is EP_k.

Numerics (`mc3.py`, `mc3_*.log`): equality to 8 digits for (d,k) = (3,2) at t ∈ {0.2, 0.34, 0.4, 0.45, 0.48,
0.495}; (3,3) at t ≤ 0.45; (4,2) at t ≤ 0.48; (2,5) at t ≤ 0.4; **(3,4) at t = 0.4, 0.47, 0.49; (3,5) at t = 0.45** (4 starts; the t = 0.49
run was stopped). All runs use generic complex C = UV†, i.e. the nonnormal sector (ran C ≠ ran C*) is included. No run went
below the product value.

Why it matters for the minimal-counterexample route: a critical zero at t* < ½ is a point where M_k fails
(μ_k(t*) = 0 < (1−2t*)(1−t*)^{k−1}). M_k is a rigid statement (the minimiser is known exactly at every t < ½), so
its own first failure point t_M (if any) is where a *second*, non-product global minimiser appears, with value
exactly (1−2t)(1−t)^{k−1} > 0. That is a margin-carrying version of Tomar's first zero.

**Proposition M₂ (proved, every d).** μ₂(t) = (1 − 2t)(1 − t) for 0 ≤ t ≤ ½.

*Proof.* q₂(t,C) − (1−2t)(1−t)‖C‖² = t·[(3 − 2t)‖C‖² − ‖Tr₁C‖² − ‖Tr₂C‖² + t|Tr C|²]. The bracket is affine in
t, so it suffices to check t = ½ (this is EP₂, Song–Chen) and t = 0, i.e.

    ‖Tr₁C‖² + ‖Tr₂C‖² ≤ 3‖C‖²   for rank C ≤ 2.

Write C = Σ_{j=1,2} s_j |f_j⟩⟨a_j| (SVD, Σ s_j² = ‖C‖² = 1) and view f_j, a_j as d × d matrices F_j, A_j
(orthonormal in Hilbert–Schmidt). Then Tr₂C = Σ_j s_j F_j A_j† = 𝔽Z with 𝔽 = [F₁ F₂], ‖Z‖_F = 1, so
‖Tr₂C‖² ≤ λ_max(F₁F₁† + F₂F₂†) = λ_max(ρ₁), ρ₁ the copy-1 reduced operator of the projector P onto span(f₁, f₂).
Likewise ‖Tr₁C‖² ≤ λ_max(ρ₂). Finally λ_max(ρ₁) + λ_max(ρ₂) = Tr P(|u⟩⟨u| ⊗ I + I ⊗ |w⟩⟨w|) for the top
eigenvectors u, w, and the operator in brackets has eigenvalues 2, 1, 1, …, 0, so by Ky Fan the trace against a
rank-2 projector is at most 2 + 1 = 3. ∎

For k ≥ 3, q_k(t,C) − μ-product is a polynomial of degree k in t, so the two-endpoint argument does not apply. The
first-order (t → 0) part of M_k is Σ_i ‖Tr_i C‖² ≤ (k+1)‖C‖² for rank 2, which reduces in the same way to
Σ_i λ_max(Tr_i P_V) ≤ k + 1 for a plane V. The Ky Fan step that closes k = 2 is too lossy for k ≥ 3: λ₁ + λ₂ of
Σ_i I_i ⊗ |u_i⟩⟨u_i| reaches 5 at (d,k) = (2,3), (3,3) and 7 at (2,4) (`mc6.py`), above k + 1. The inequality
Σ_i ‖Tr_i C‖² ≤ (k+1)‖C‖² itself holds numerically at d = 3, k = 2, 3, 4 (maxima 3.0000, 4.0000, 5.0000, `mc5.py`).
Not proved for k ≥ 3.

**Proposition M-ind (proved; the inductive step for M_k on operators with a thin copy).** Let 0 ≤ t ≤ ½, suppose
M_{k−1}(t) holds (μ_{k−1}(t) = (1−2t)(1−t)^{k−2}), and let C have rank ≤ 2 and τ_i ≤ 2 at some copy i. Then

    q_k(t, C) ≥ μ_{k−1}(t)·(‖C‖² − t‖Tr_i C‖²).

In particular, if ‖Tr_i C‖² ≤ ‖C‖² at such a copy, then q_k(t,C) ≥ (1−t)μ_{k−1}(t)‖C‖² = μ_k^{prod}(t)‖C‖², which
is M_k for that C. The condition is tight: it holds with equality at the |e⟩⟨e| copies of the product minimiser.

*Proof.* Tomar's Lemma 6.1 decomposition at copy i gives q_k(t,C) = (1−2t)Σ_{xy} q_{k−1}(t,C_xy) + 2tΣ_α q_{k−1}(t,C_α),
all with rank ≤ 2, so each term is ≥ μ_{k−1}(t) times its norm². Here Σ_{xy}‖C_xy‖² = ‖C‖², and
Σ_α‖C_α‖² = ⟨ψ_C|(I_K − ½|ω⟩⟨ω|) ⊗ I|ψ_C⟩ = ‖C‖² − ½‖Tr_i C‖². ∎

So M_k, by induction, is reduced to two classes:
- (a) operators with a thin copy, where ‖Tr_i C‖² > ‖C‖² at every thin copy (it is always ≤ 2‖C‖² there). Here
  M-ind only gives (1−2t)μ_{k−1}; the rank-one pieces C_xy, C_α (bound (1−t)^{k−1}) have to be tracked separately.
- (b) operators with full support at every copy: exactly Tomar's critical-zero class, where the Gurvits–Barnum
  split has coefficient 1 − 3t < 0 for t > 1/3. This is the real obstacle, unchanged.

## II.4 Status of the minimal-counterexample route

- **Base case.** EP₄(3) is open (coordinator's note: Tomar proves only t ≤ 0.4979 at k = 4, d = 3), so the
  induction has no base beyond k = 3. At k = 4 a critical zero would need t* ∈ (0.4979, ½), full support at every
  copy, and √ν₃ + √ν₃′ ≳ (1 − 2t*)⁴/2 ≈ 10^{−10} at each copy (II.1). Numerically no full-support local minimum at
  all exists at t = 0.45, 0.49 (II.2), and μ₄(t) is exactly the product value up to t = 0.49 (II.3).
- **Step.** Not proved. What *is* proved: t* > 1/3; Tomar's support conditions; the support-margin bound (II.1);
  M₂ for every d; and M-ind, which carries M_{k−1} to M_k on every operator with a thin copy where
  ‖Tr_i C‖² ≤ ‖C‖². The full-support class (b) is untouched: there the per-copy Gurvits–Barnum split has a negative
  coefficient 1 − 3t, and the stationarity conditions (B_t(C) Q = 0 and P B_t(C) = 0, with P, Q the range and
  co-range projectors; equivalently E_t(ψψ*)φ = 0 and E_t(φφ*)ψ = 0) did not yield a lower-copy zero.
- **Recommended next target.** Prove M_k in class (b) at k = 3 (where EP₃ is known, so M₃ is a pure margin
  statement), then try the induction M_{k−1} ⇒ M_k with the rank-one pieces kept separately.

## Scripts

Part I (thin lemma):
- `klib.py`: q-forms (uniform and mixed local dimensions, general t), the span form of L_g, minimisers, Dinkelbach.
- `t1_check.py`: the real-form L_g equals J's complex form; n = 2 threshold 4.
- `t2_span_sdp.py`: span-route cutting-plane SDP (not run to convergence; superseded by K1/K3).
- `t3_single.py`: one site of dimension d: no violation up to g = 8.
- `t4_wit.py`, `t5_zero.py`, `t6_leak.py`: analysis of J's g* witnesses (the zero a = v ⊗ real, leakage pattern).
- `t7_oneq.py`, `t8_oneq_big.py`: Dinkelbach in the class "one qutrit + qubits" (n ≤ 6).
- `t9_struct.py`: GHZ structure of the extremal zero.
- `t10_tangent.py` (a-fixed tangent, superseded), `t11_tangent2.py` (full second-order form at (a, ia); log
  `tan7.log`), `t13_nullvec.py` (null vector = e ⊗ GHZ⁻), `t14_tan_full.py` (full qutrit perturbations).
- `t12_complex.py`: complex rank-2 open plane, threshold 2 at n = 1 (K2).
- `t15_rcs.py`, `t16_rcs_lp.py`: the real crossed Cauchy–Schwarz constant and its LP relaxation.
- `t17_thick.py`: thick λ₊ search (stopped).
Part II (minimal counterexamples, general complex rank 2, general t):
- `mc_lib.py`: q_k(t, C) on C = UV†, analytic gradient, local-support spectra.
- `mc1.py`, `mc2.py`: μ_k(t) and the census of local minima (logs `mc2_*.log`).
- `mc3.py`: Conjecture M test (logs `mc3_*.log`).
- `mc4.py`: minimum under full-support constraints ν₃ ≥ ε (logs `mc4_*.log`).
- `mc5.py`, `mc6.py`: first-order part of M and the Ky Fan test.
