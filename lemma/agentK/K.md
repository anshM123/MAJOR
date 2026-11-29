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
