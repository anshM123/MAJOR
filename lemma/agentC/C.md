# Agent C: the zeros route (critical zeros along the Werner line)

All scripts are in this folder. Nothing was committed. "Proved" means a complete written proof below. Everything else
is floating-point evidence, used only to find or kill mechanisms.

## 0. Setting and notation

- φ_t(X) = X − t Tr(X) I on one qutrit, Φ_t = φ_t^{⊗n}, q_n(t,C) = ⟨C, Φ_t C⟩ = Σ_S (−t)^{|S|} ‖T_S‖²,
  with T_S = Tr_S C.
- C = AB^* has rank two. 𝓐 = range C and 𝓑 = co-range C, with projectors P_A and P_B. Critical zero:
  Φ_t(C)P_B = 0 and P_AΦ_t(C) = 0.
- λ := 1 − 3t, so t ∈ [1/3, 1/2] corresponds to λ ∈ [−1/2, 0]. E is the projection onto multiples of I, P_0 = 1 − E,
  and Π_K = E^{⊗K} ⊗ P_0^{⊗K^c} (sectors).
- L := C − Φ_t(C), the "local part" of C. δ_n(t) := (1 − 2t)(1 − t)^{n−1}, the sharp-curve constant.

## 1. Structure lemmas (proved)

**Lemma 1 (sector form, group law).** φ_t = P_0 + λE, so Φ_t = Σ_K λ^{|K|} Π_K and q = Σ_K λ^{|K|} ‖Π_K C‖². Also
φ_t φ_u = φ_{t+u−3tu}, that is, λ is multiplicative. Hence L = (id − Φ_t)C = Σ_{K≠∅} (1 − λ^{|K|}) Π_K C. L has no
locally traceless component: it is a sum of terms I_S ⊗ (·) with S ≠ ∅.

**Lemma 2 (block form of a critical zero).** C is a critical zero ⟺ L = C ⊕ L′ is block diagonal for the splitting
(𝓑 → 𝓐) ⊕ (𝓑^⊥ → 𝓐^⊥), with L′ = −Φ_t(C). Equivalently C = P_A L = L P_B: C is the compression of L to a pair of
singular subspaces (L𝓑 ⊆ 𝓐, L^*𝓐 ⊆ 𝓑, and L^*L𝓑 ⊆ 𝓑), and the singular values of C are singular values of L.
*Proof.* P_AΦ(C) = 0 ⟺ C = P_A L, and Φ(C)P_B = 0 ⟺ C = L P_B. ∎
For n = 2, L = t(X ⊗ I + I ⊗ Y) − t²c I with X = Tr_2 C, Y = Tr_1 C and c = Tr C (a 1-local operator). For n ≥ 3, L is
(n−1)-local. **This is the dividing line for everything below.**

**Lemma 3 (each half of the system alone is EP itself; partial traces add nothing).** Fix 𝓑. On
𝓦_𝓑 = {X : X = XP_B}, a space of operators that all have rank ≤ 2, the map H_𝓑(t) : X ↦ Φ_t(X)P_B is the compression
𝓟_𝓑Φ_t𝓟_𝓑. It is **self-adjoint**, with quadratic form q(t,·)|_{𝓦_𝓑}.
- The partial-trace consequences Tr_K(Φ_t(C)P_B) = 0 (K ≠ ∅), with the T_S treated as unknowns, have a solution space
  isomorphic to ker H_𝓑(t). Given the T's, put C := −Σ_{S≠∅}(−t)^{|S|}(I_S ⊗ T_S)P_B; the K-equation then says
  T_K = Tr_K C.
- Hence: "no 𝓑 and no t ∈ [0, t_0] admit a solution of the one-sided system" ⟺ "q_n(t,·) > 0 on nonzero rank ≤ 2 for
  all t ≤ t_0". Use H_𝓑(0) = id and continuity of the eigenvalues. No EP_{n−1} is needed.

So any argument that uses only one of the two equations, or partial traces of one of them, is exactly as hard as
EP_n. The content of the zeros route is the coupling 𝓐 = range C. Numerically (`ptrace_system.py`,
`ptrace_roots.py`), det H_𝓑(t) has many real roots, as self-adjointness predicts. For random 𝓑 at n = 2 the smallest
is 0.55–0.60.

**Lemma 4 (norm reformulations are equivalent, not stronger).** For t ≤ 2/3, H := id − Φ_t ≥ 0, because its
eigenvalues are 1 − λ^k ≥ 0 for |λ| ≤ 1. So q = ‖C‖² − ‖H^{1/2}C‖². By Cauchy–Schwarz for H, the "residual-norm"
bound sup_{rank C ≤ 2} ‖(id − Φ_t)C‖_{(2),F}/‖C‖_F ≤ 1 − δ is **equivalent** to q ≥ δ‖C‖² on rank two. Here
‖·‖_{(2),F} is the Frobenius norm of the top two singular values. So the "singular values of C are singular values of L"
part of Lemma 2 gives nothing beyond q = 0 unless the off-diagonal-block conditions are used. Numerically, the sup
equals 1 − δ_n(t) (n = 2 at t = .45, .49, .5; n = 3 at t = .45), so it is consistent with the sharp curve
(`kyfan_test.py … F`). The trace-norm Ky Fan version is weaker: at n = 2 it already exceeds 1 at t = 1/2 (1.077).

## 2. A product-test-vector inequality for every n (proved)

**Lemma W_n.** For every n, 0 ≤ t ≤ ½, every C of rank ≤ 2 and every product unit vector g = g_1 ⊗ ⋯ ⊗ g_n:

    |⟨g| C − Φ_t(C) |g⟩| ≤ (1 − δ_n(t)) ‖C‖_op,   δ_n(t) = (1 − 2t)(1 − t)^{n−1}.

It is sharp, with equality at C = P ⊗ (aa^*)^{⊗(n−1)} and g = e_0 ⊗ a^{⊗(n−1)}.

*Proof.* Φ_t is HS-self-adjoint and commutes with *, so ⟨g|L|g⟩ = Tr(C M_g) with
M_g = (id − Φ_t)(gg^*) = gg^* − ⊗_i(g_ig_i^* − tI). Complete each g_i to an orthonormal basis. M_g is diagonal in the
product basis h_x (x ∈ {0,1,2}^n, h_0 = g), with eigenvalue μ_0 = 1 − (1−t)^n and μ_x = −(−t)^d(1−t)^{n−d} at Hamming
weight d ≥ 1. For t ≤ ½ every |μ_x| with d ≥ 1 is at most t(1−t)^{n−1} ≤ μ_0. Then
|Tr(C M)| = |Tr(C P_B M P_A)| ≤ ‖C‖_op ‖P_B M P_A‖_1 ≤ ‖C‖_op Σ_x |μ_x| ‖P_Bh_x‖‖P_Ah_x‖ ≤ ‖C‖_op Σ_x |μ_x| m_x, with
m_x = (‖P_Ah_x‖² + ‖P_Bh_x‖²)/2 ∈ [0,1] and Σ m_x ≤ 2. So the bound is at most
μ_0 + t(1−t)^{n−1} = 1 − δ_n. ∎ (Checked adversarially: n = 2 gives 0.936 ≤ 0.945 and n = 3 gives 0.949 ≤ 0.970,
`prodnumrad.py n check`.)

It uses the tensor-power form: the eigenvalues are products of one-copy factors (δ − t). With one factor replaced by
id it gives the correct (true) bound 2t.

**Corollary W′ (zeros route criterion, every n).** If C is a rank-two critical zero of q_n(t,·) with t < ½, then no
product unit vector g has |⟨g|L|g⟩| ≥ ‖C‖_op. In particular:
- L has no product eigenvector (left or right) with eigenvalue of modulus ≥ s_1(C);
- no product g ∈ 𝓐 or g ∈ 𝓑 has |⟨g|C|g⟩| > (1 − δ_n)s_1(C), because there ⟨g|Φ_t C|g⟩ = 0.

This gives a quantitative form, for critical zeros, of the product-singular-vector class of Proposition 26.

So **EP_n would follow from (PNR_n): at every rank-two critical zero, w_⊗(L) := sup_{g product} |⟨g|L|g⟩| ≥ s_1(C)**,
via Proposition 22 (no EP_{n−1} needed).

## 3. Where PNR holds: two copies, normal case (proved)

**Lemma N2.** Let n = 2, and let C be a rank-two critical zero of q_2(t,·) whose marginals X = Tr_2 C and Y = Tr_1 C are
normal, for example C Hermitian. Then t ≥ ½ (for t ∈ [0, ½); no thickness or EP_1 assumption is used).
*Proof.* L = t(X ⊗ I + I ⊗ Y) − t²cI is normal and diagonal in a product orthonormal basis g_{ij} = e_i ⊗ f_j, with
eigenvalues σ_ij. By Lemma 2, 𝓑 is invariant under L^*L = diag|σ_ij|², so the singular values of C are the |σ_ij| at
the levels that 𝓑 meets. Pick g with |σ_g| = s_1(C). Then |⟨g|L|g⟩| = s_1(C), which contradicts Lemma W_2 for t < ½,
since 1 − δ_2 = t(3 − 2t) < 1. ∎ The equality analysis at t = ½ forces m_g = 1 and all mass on the row and column of g,
which is a thin configuration.

**Corollary H2 (Hermitian EP_2 on the whole Werner line, by the zeros route).** q_2(t,C) ≥ 0 for every Hermitian C
of rank ≤ 2 and t ≤ ½. *Proof.* Run Proposition 22 inside Hermitian operators. A minimiser of q/‖C‖² over Hermitian
rank ≤ 2 operators at the first zero t_* is Hermitian-critical, that is, Re⟨Φ(C), XC + CX^*⟩ = 0 for all X. That gives
Φ(C)C = 0, which is full criticality. Lemma N2 then gives t_* ≥ ½. ∎ (EP_2 is known. This is a new mechanism, not a
new theorem.)

The same proof gives, for every n, **Lemma D_n:** no critical zero with t < ½ has all proper partial traces T_S
(S ≠ ∅) diagonal in one product basis. That is equivalent to L being diagonal in a product basis (downward induction on
|S| using Tr_S L = T_S − λ^{|S|}Φ(T_S)). This is a measure-zero class.

*Exact algebra in the Hermitian n = 2 case.* The critical system reduces to the scalar relations
σ_ij = t(r_i + s_j) − t²c, with r_i = Σ_j σ_ij m_ij and s_j = Σ_i σ_ij m_ij, on a 3 × 3 mass pattern. Every Hermitian
critical zero found (`herm_crit.py 2`, 30 runs) has t ∈ {½, 0.5944145, 1, 2}. The thick one, at 0.5944145, is
σ_1 e_0f_0 plus σ_2 times a maximally entangled vector on the {1,2} × {1,2} block. Its t is exactly the real root of
3t³ − 4t² + 3t − 1, the determinant of
[[1 − 2t + t², t²], [t², 1 − t + t²]].

## 4. Census of critical zeros with t free (floating point)

`find_crit.py` / `inspect_crit.py` solve Φ_t(C)P_B = 0 = P_AΦ_t(C) with t as an unknown, starting at t = 0.4–0.45.

- n = 2 (general C, 52 runs): t ∈ {½, 4/7, 0.5900045, 0.5904183, 2/3 (a positive-dimensional family, thick,
  Tr C = 0, nilpotent), 3/4 (balanced marginals I·2/3, nilpotent), 0.98220, 1}. Thick ones start at 0.5900045.
  **Nothing lies in [1/3, ½).** Starts at t = 0.4 always flow up to t ≥ ½.
- n = 3 (general, 16 runs): 16 different t-values from 0.5608 (thick 0.04) to 0.748. The smallest thick t moves
  toward ½ as n grows. That fits "no margin uniform in n": an algebraic gap above ½ will not survive in n.
- Hermitian n = 3: t ∈ {0.5719, 0.6323, 0.6388, 0.6399, 0.8821, 0.9043, 1}.

## 5. Where it breaks (precise)

The mechanism of §§2–3 has two halves:
- (i) an inequality on a family 𝒯 of test vectors: sup_{C,g∈𝒯} |⟨g|L|g⟩|/s_1(C) < 1 for t < ½;
- (ii) an algebraic fact at critical zeros: some g ∈ 𝒯 has |⟨g|L|g⟩| ≥ s_1(C).

(i) needs 𝒯 small and (ii) needs 𝒯 large. Test against the real critical zeros, which all have t ≥ ½ where (i) does not
bite, to see whether (ii) can be a general fact:

1. **𝒯 = product vectors.** (i) is proved for every n (Lemma W_n). (ii) holds at n = 2 when L is normal (Lemma N2).
   It **fails** at n = 2 for non-normal L: w(L)/s_1 = 0.67–0.98 at genuine critical zeros (`numrad_check.py`). At
   n = 2, W(L) = W(α) + W(β), so the product numerical range is the whole numerical range, and only ‖L‖ ≤ 2w(L) is
   available, which gives t ≥ 0.19. (ii) also **fails** at n = 3 for Hermitian C: w_⊗(L)/s_1 = 0.845 (t = 0.639),
   0.896 (t = 0.882), 0.75–0.95 at t = 1 (`prodnumrad.py 3 'herm_n3_*'`). The cause is that L is (n−1)-local, so the
   top eigenvector of L is entangled.
2. **𝒯 = bipartite products x ⊗ y (copy i | rest).** (i) still holds numerically at n = 3, t = .45 (sup 0.991). (ii)
   fails at n = 3 Hermitian critical zeros (0.936 at t = 0.639, 0.966 at t = 0.882) (`bipnumrad.py`).
3. **𝒯 adapted to C (the top eigenvector or singular pair of C).** (ii) is automatic, and (i) becomes the
   "dominance" inequality Re⟨u|Φ_t(C)|w⟩ > 0, which **fails**:
   - Hermitian, n = 3: −0.0117 at t = 0.45, at a minimiser supported on local qubits, and so by continuity also at
     thick C. It holds at t = 0.35 and 0.40.
   - General, n = 2: −0.045 at t = 0.49 and −1/16 at t = ½. At n = 2 Hermitian it holds, with min equal to δ_2.
   (`diagdom.py`, `dom_general.py`.)

So the product-test-vector mechanism closes exactly the cases where L = C − Φ_t(C) has a product eigenbasis (n = 2
normal, or the Lemma D_n class) and no further. The obstruction is the (n−1)-locality and non-normality of L. Lemma 3
shows that dropping one of the two critical equations, or using only partial traces, gives back EP_n. Lemma 4 shows
that norm or Ky Fan bounds on L give back the sharp-curve inequality. **No algebraic identity forcing thinness was
found.** The t-spectrum of thick critical zeros is a set of algebraic numbers that approaches ½ from above as n grows
(0.590 at n = 2, 0.561 at n = 3). No t-independent identity, and no fixed-degree elimination, can produce the bound ½
uniformly; it has to come from an inequality, and every inequality met here is EP_n or the sharp curve in disguise.

Second-order remark (Bernstein form, given EP_{n−1}). q(t,C) = Σ_k (1−τ)^{n−k}τ^k Q_k(C), with τ = 2t and
Q_0, …, Q_{n−1} ≥ 0. So for fixed C the root in t is unique and simple, and ∂_t q(t_*, C_*) < 0 at a first-crossing
minimiser. This adds no constraint beyond Lemma 3, because the minimiser is a kernel vector of the self-adjoint
H_{𝓑_*}(t_*), whose lowest eigenvalue crosses zero with negative slope.

## Scripts
`clib.py` (Φ_t, partial traces, thickness); `find_crit.py`, `inspect_crit.py`, `herm_crit.py` (critical zeros with t
free; outputs `crit_n2_a.out`, `crit_n2_inspect.out`, `crit_n3_a.out`, `herm_n2.out`, saved `sol_*.npy`,
`herm_*.npy`); `ptrace_system.py`, `ptrace_roots.py` (Lemma 3); `kyfan_test.py` (Lemma 4); `prodnumrad.py` (Lemma W_n
check and PNR at critical zeros); `numrad_check.py` (n = 2 numerical radius at critical zeros); `bipnumrad.py`;
`diagdom.py`, `dom_general.py` (dominance).
