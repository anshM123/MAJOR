# Agent J: the appended-site vector channel and candidate operator-valued hypotheses

Target: Q_n(z) = Σ_K (−1/2)^{n−|K|} ‖Im ρ_K‖² ≥ 0 for isotropic z ∈ (ℂ³)^{⊗n} (EP_n).
All scripts are in this folder. Nothing was committed, and earlier agents' results were not re-verified.

Labels used below:
- **proved**: a complete argument is written here.
- **certified (numerical)**: an explicit floating-point J was found, and the stated value was recomputed with an
  independent code path (`jlib.py` + agent D's `Q_def`). The values are many orders of magnitude above rounding error.
  These give one-sided bounds.
- **numerical**: local optimisation (L-BFGS, a few random or seeded starts). "Holds" means no violation was found,
  and that is all it means.
- **conjectured**.

## 0. Summary

**No all-n proof.** What this work gives instead:

1. **A cleaner channel-resolved form of the step (proved, §1).** Pass from z to the real skew rank-2 operator
   J = x∧y (z = (x+iy)/√2). Appending a site splits
   4Q_{n+1}(z) = q_{n+1}(J) exactly into two parts, s + c₁:
   - s = c₂ − c₀/6 is the symmetric-channel part: j = 0 (trace) and j = 2 at the new site, both carried by
     *skew* n-site operators;
   - c₁ = 2 Tr R is the vector (ε, j = 1) channel. Here R is the 3 × 3 q_n-Gram of the ε-contracted
     *symmetric* operators A^c = ½ ε_{cab} x_a ⊙ y_b.

   So the appended-site vector channel trades the Q⁻ (skew) side for the Q⁺ (symmetric) side. This is the
   entangled version of the product law. The decomposition is cleaner than G's ξ-form, whose three terms have
   no useful signs (§1c).

2. **The admissible vector-channel weights (§3).** For fixed n, let 𝒢_n be the set of symmetric 3 × 3 matrices
   G such that s + 2 Tr(GR) ≥ 0 for every J. Then:
   - 𝒢_n is a convex, O(3)-invariant set, and 𝒢_{n+1} ⊆ 𝒢_n (proved);
   - EP_{n+1} ⇔ I ∈ 𝒢_n.

   Its scalar section [λ₋(n), λ₊(n)]:

   | n | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
   |---|---|---|---|---|---|---|---|
   | λ₋(n) | 0 | 0 | 1/4 | ≥ 1/4 | ≥ 0.4375 | ≥ 0.4764 | **≥ 0.69999** |
   | λ₊(n) | ∞ | 4 | 4 | **≤ 5/2** | **≤ 16/7** | | |

   How each entry is established:
   - λ₊ ≤ 4 for every n ≥ 2 is proved, by an exact witness.
   - λ₊(4) ≤ 2.500004 and λ₊(5) ≤ 2.285719 are certified.
   - The λ₋ lower bounds are certified, at n ≥ 4 using J with qubit old sites.
   - The remaining entries (λ₋ at n ≤ 3, λ₊ at n = 2, 3) are numerical.

   **So the slack in the vector channel closes from both sides** as n grows. A hypothesis with a fixed weight
   interval [ℓ, u] ∋ 1 (ℓ < 1 or u > 1) is false for large n (it already fails at n = 7 for ℓ < 0.6999 and at
   n = 5 for u > 2.2858). A box-type hypothesis must therefore be level-dependent, with ℓ_n ↑ 1 and u_n ↓ 1.

3. **Best hypothesis found: the vector-channel box H_n(ℓ_n, u_n) (§4).** For all J:

       s(J) + 2 ℓ_n Tr R(J)₊ − 2 u_n Tr R(J)₋ ≥ 0,

   i.e. s + 2 Tr(GR) ≥ 0 for every G with ℓ_n I ⪯ G ⪯ u_n I. It meets requirements 1–3 of the brief:
   - it is matrix-valued, since it uses the 3 × 3 ε-Gram R;
   - it is level-dependent;
   - it vanishes identically on every zero family 𝒱_ij, because s = 0 and R = 0 there (proved, §2c);
   - it implies EP_{n+1} (take G = I);
   - it fails for the Δ ⊗ id replacement.

   It is **not closed**, and §5 proves that it cannot be closed by the natural route.

4. **No-go for closure by filtered merging (proved, §5, Proposition N1).** Consider any convex hypothesis on a d-dimensional
   appended ("open") site whose weight operators have PSD partial transpose (this includes the box with u ≤ 3/2).
   If it is propagated n → n+1 by merging, filtering and separable (EP_n black-box) steps, it can survive at most
   ⌊log d / log(17/15)⌋ consecutive levels. For d = 3 that is 8 levels. An all-n induction of this kind needs an
   open site of dimension ≥ (17/15)^n, i.e. Ω(n) open qutrit sites. This is Barrier 3, recast for inductive
   hypotheses.

5. **An isolated sub-lemma in which the vector channel is genuinely non-black-box (§6).** Take the appended site
   thin, i.e. J supported in a plane at the new site. In complex form the statement becomes, for all complex
   a, b ∈ (ℂ³)^{⊗n}:

       (L_g)   q_n(a∧b) + g · q_n(Im(ab^† − ba^†)) ≥ 0.

   - g = 1 is EP_{n+1} on thin sites, i.e. thin-copy removal.
   - **L_g is proved for 0 ≤ g ≤ 2 and every n**, from EP_n, because the corresponding 2 × 2 weight is separable.
   - The true threshold g*(n) is 4 at n = 2, 3 (numerical), **g*(4) ≤ 5/2** and **g*(5) ≤ 16/7** (certified),
     apparently decreasing to the black-box value 2.
   - g > 2 is the smallest place where rank-two (non-convex) information about the vector channel is needed.

**The exact remaining gap (§7).** One would need to prove, for every n, a box statement with ℓ_n < 1 < u_n, or any
strengthening carrying the vector channel, together with a step that uses EP_n *non-convexly*, that is, beyond
filtering, merging and separable contractions. N1 excludes the convex route with a bounded open site. The numerics
show that the box's slack itself goes to zero.

## 1. The real-skew channel identity (proved)

### 1a. Setting

Take z isotropic with |z| = 1, so z = (x + iy)/√2 with x, y real orthonormal. Then
P_z − P_z̄ = −i(xyᵀ − yxᵀ) =: −iJ. D's identity Q = ¼ q(P_z − P_z̄) gives Q_n(z) = ¼ q_n(J), where
q_n(X) = Σ_K (−½)^{|K|}‖Tr_K X‖². (Checked to 1e−16 in `t1_channels.py`.)

Every real skew rank-2 operator is a multiple of such an x∧y. So the isotropic form of EP_n says exactly:
q_n(J) ≥ 0 for every real skew J of rank ≤ 2.

### 1b. Appended site

Write x = Σ_a x_a ⊗ e_a and y = Σ_a y_a ⊗ e_a, with x_a, y_a ∈ (ℝ³)^{⊗n}. Then J = Σ_{ab} J_ab ⊗ e_a e_bᵀ with
J_ab = x_a y_bᵀ − y_a x_bᵀ and J_abᵀ = −J_ba. Define:

| new-site channel | n-site operators | type |
|---|---|---|
| j = 0 (trace) | T = Σ_a J_aa = Σ_a x_a ∧ y_a ("x·y") | skew |
| j = 2 (traceless symmetric) | S⁰_ab = ½(J_ab + J_ba) − δ_ab T/3 | skew |
| j = 1 (vector, ε) | A^c = ½ Σ_{ab} ε_{cab} J_ab = ½ Σ_{ab} ε_{cab} x_a ⊙ y_b ("x × y"), u ⊙ v = uvᵀ + vuᵀ | **symmetric** |

and

    c₀ = q_n(T),   c₂ = Σ_ab q_n(S⁰_ab),   R_cd = q_n(A^c, A^d)  (3×3),   c₁ = Σ_ab q_n(½(J_ab − J_ba)) = 2 Tr R,
    s = c₂ − c₀/6.

**Lemma 1 (channel identity).** For every real x, y:

    q_{n+1}(x∧y) = s + c₁ = c₂ + 2 Tr R − c₀/6.

More generally, for last-site weights β = (β₀, β₁, β₂) on (trace, antisymmetric, traceless-symmetric):

    ⟨J, (B^{⊗n} ⊗ β) J⟩ = β₀ c₀/3 + β₁ c₁ + β₂ c₂.

Here B = (−½, 1, 1) is the per-site Werner weight, B X = X − ½ I ⊗ Tr X.

*Proof.* The one-site recursion is q_{n+1}(J) = Σ_ab q_n(J_ab) − ½ q_n(Σ_a J_aa). Split
J_ab = S⁰_ab + δ_ab T/3 + ½(J_ab − J_ba).
- The cross terms between the ab-symmetric and ab-antisymmetric parts cancel in Σ_ab.
- Σ_ab q(S⁰_ab, δ_ab T) = q(Tr S⁰, T) = 0.

So Σ_ab q_n(J_ab) = c₂ + c₀/3 + c₁, and subtracting ½c₀ gives s + c₁. The general-weight form is the same
computation. ∎ (Checked to 1e−15 in `t1_channels.py`.)

Two remarks:
- q_n(X, Y) = 0 whenever X is skew and Y is symmetric (transposition parity).
- The vector channel is a Q⁺-type object (q on symmetric operators). The symmetric channels are Q⁻-type objects
  (q on skew operators). This is the entangled analogue of D's product law Q⁻(x⊗y) = Q⁻Q⁺ + Q⁺Q⁻.

### 1c. Relation to G's letter identity

G's form, 2^{n+2}Q_{n+1} = T₀ − T₁ + T₂, decomposes the *charge-2* pair (z, z) at the new site. Lemma 1 decomposes
the *charge-0* pair (z, z̄), i.e. the row and column of J. The two decompositions are related by the partial
transpose at the new site.

G's three terms have no useful signs (`t17_zchannels.py`, numerical, isotropic z):

| | T₀ | T₁ | T₂ |
|---|---|---|---|
| min / \|z\|⁴, n + 1 = 2 | 0 | −8/3 | 0 |
| min / \|z\|⁴, n + 1 = 3 | −4/3 | −10/3 | 0 |

T₂ ≥ 0 is proved, by the isotropic twirl of §2a applied to Q⁺. The J-form has only two pieces, s and c₁, and
their failures of positivity are controlled (§3). So it is the better bookkeeping for the step.

## 2. What EP_n gives directly (proved)

### 2a. Black-box cone

For u, v ∈ ℂ³, the contraction C_uv = Σ ū_a v_b J_ab = x_ū y_vᵀ − y_ū x_vᵀ has rank ≤ 2. So EP_n (rank-two
form) gives q_n(C_uv) ≥ 0. Twirling over O(3) at the new site gives β₀c₀/3 + β₁c₁ + β₂c₂ ≥ 0 for β in the
cone generated by

    (0, 5, 3), (5, 0, 2), (0, 0, 1), (10, 5, 1),

the four extreme twirls of product vectors (|pᵀq|², |p^†q|² ∈ {0, 1}).

- Every black-box weight has β₀ ≥ 0, while the target has β₀ = −½. This is G's and H's obstruction in its
  simplest form.
- In particular **c₂ ≥ 0**: c₂ = 5 E_v q_n(Σ v_a v_b J_ab), with v uniform on the isotropic unit vectors.

### 2b. Product slices

Let z = a ⊗ w, |w| = 1, t = |wᵀw|². Then

    s = (t/2) q⁻(a),   c₁ = ((1−t)/2) q⁺(a),   R = ((1−t)/2)·q⁺(a)·m̂m̂ᵀ,

with q⁻(a) = q_n(−i(P_a − P_ā)), q⁺(a) = q_n(P_a + P_ā), and m̂ the unit axial vector of Im P_w.

*Proof.* Write P_w = R_w + i I_w (real symmetric plus real antisymmetric parts). Then
J = −i(P_a − P_ā) ⊗ R_w + (P_a + P_ā) ⊗ I_w, with ‖R_w‖² = (1+t)/2, ‖I_w‖² = (1−t)/2 and Tr R_w = 1. ∎
(Checked in `t22_product.py`.)

So on product slices s ≥ 0 and R ⪰ 0 separately, and every G ⪰ 0 is admissible. **All constraints on the
vector-channel weight come from J entangled with the new site**, in line with G §3–4c.

### 2c. Zero families (Proposition Z compatibility)

On every 𝒱_ij = {v_i ⊗ v′_j ⊗ X} (v, v′ isotropic, X real), **s = 0 and R = 0**. The same holds on w^{⊗(n+1)}
for n odd.

*Proof.*
- If the new site is v or v′, use §2b with t = 0: R ∝ q⁺(a) with a = v ⊗ X, and Q⁺(v ⊗ X) = 0 by the product
  law.
- If the new site lies inside X, then J = K ⊗ XXᵀ with K = −i(P_w − P_w̄) and w = v ⊗ v′. Every channel
  quantity factors through q_2(K) = 4Q⁻(v ⊗ v′) = 0.
- w^{⊗(n+1)}: this is §2b with a = w^{⊗n}, t = 0, and Q⁺(w^{⊗n}) ∝ Q⁺(w) = 0 for n odd. ∎

(Numerically, `t24_zeros.py`, up to n + 1 = 5. Also, at every limit point of the Dinkelbach runs of §3, which are
F's generic plane-product zeros, s → 0 and R → 0.)

Hence every form s + 2Tr(GR) vanishes on the zero families. This is required for any box with ℓ < 1 < u: at a zero
the minimum over the box must be attained at G = I, which forces R = 0.

## 3. The admissible vector-channel weights 𝒢_n

**Definition.** 𝒢_n = {G = Gᵀ ∈ M₃(ℝ) : s(J) + 2Tr(G R(J)) ≥ 0 for every real skew rank-2 J on
(ℝ³)^{⊗n} ⊗ ℝ³}.

**Proved properties.**
- 𝒢_n is convex.
- It is invariant under G ↦ OGOᵀ, because J ↦ (I⊗O)J(I⊗Oᵀ) rotates R.
- EP_{n+1} ⇔ I ∈ 𝒢_n.
- **𝒢_{n+1} ⊆ 𝒢_n.** Pad J by a real old site, J ↦ J ⊗ eeᵀ. This multiplies s and R by q₁(eeᵀ) = ½.
- Hence λ₋(n) := min{λ : λI ∈ 𝒢_n} is non-decreasing and λ₊(n) is non-increasing.

**Proposition P4 (λ₊ ≤ 4 for all n ≥ 2; proved).** Take

    z = w ⊗ e ⊗ v̄ + e^{iθ} e ⊗ w̄ ⊗ v,   w = (1, i, 0)/√2,  e = (0, 0, 1),  v = (0, 1, i)/√2  (new site last).

This is a superposition of two zero-family elements, one from 𝒱_{0,new} and one from 𝒱_{1,new}. Exact rational
arithmetic (`t20_exact_witness.py`, sympy) gives, for every θ:

    q₃(J) = 3,  s = 4,  R = diag(−½, 0, 0),  c₁ = −1.

So s + 2Tr(GR) = 4 − G₁₁ < 0 once G₁₁ > 4. Padding (above) carries this to every n ≥ 2. So **every G ∈ 𝒢_n
satisfies G ⪯ 4I** (up to rotation). Note that this witness has a thin (planar) new site.

**Data (λ₋).** `t15_dinkel.py`, `t23_dinkel_seed.py` and `t26_continue.py` use the Dinkelbach iteration
λ ← −s(J)/c₁(J), where J minimises s + λc₁. Each iterate is an explicit J, so the λ₋ values below are certified lower
bounds. Verified independently for n = 7 by `t25_verify.py`.

| n | old sites | certified λ₋(n) ≥ | behaviour |
|---|---|---|---|
| 1, 2 | qutrit | (0) | numerical: 0 is admissible at n = 1, 2 (s ≥ 0 holds) |
| 3 | qutrit | 0.249846 | → 1/4 as s, c₁ → 0: the sup is approached at a zero (F's plane-product family) |
| 4 | qubit | 0.249496 | → 1/4 |
| 5 | qubit | 0.436943 | → 0.4375 = 7/16, at a zero |
| 6 | qubit | 0.476403 | attained (s = −0.051, c₁ = 0.108) |
| 7 | qubit | **0.699998** | → 7/10, at a zero |
| 8 | qubit | 0.69985 (padding of n = 7; the search found nothing better) | |

Since 𝒢_n decreases, these are also lower bounds for qutrit old sites at the same n.

With qubit old sites EP holds for every n (iterated thin-copy removal). So λ₋^{qubit}(n) ≤ 1, and the sequence
above approaching 1 is not a sign of failure. It says that the weight on the vector channel gets pinned at its EP
value.

**Data (λ₊).**

| n | λ₊(n) | how |
|---|---|---|
| 1 | ∞ | numerical (c₁ ≥ 0) |
| 2, 3 | 4 | numerical; no J with ratio < 4 found (`t27_lplus.py`) |
| 4 | **≤ 2.500004** | certified (`t31_gdinkel.py`, `t32_verify_g.py`); → 5/2 at a zero, thin new site |
| 5 | **≤ 2.285719** | certified (`t31_g5.log`, `t32_verify_g.py`); → 16/7 at a zero, thin new site |

**Matrix section (numerical).**
- n = 2: every diagonal G with 0 ⪯ G ⪯ 4I that was tested is admissible (`t10_G.py`). Any negative eigenvalue fails
  (`t11_G2.py`). So 𝒢₂ = {0 ⪯ G ⪯ 4I} (conjectured; numerical). Equivalently, at n = 2:
  **s ≥ 8 Tr R₋ and s ≥ 0**.
- n = 3: the λ₋ witnesses have R ⪰ 0 of rank 2, with two equal eigenvalues r, and s = −r in the limit. This forces
  **λ₁(G) + λ₂(G) ≥ ½** (the two smallest eigenvalues). In particular no rank-1 G is admissible at n = 3. The
  vector channel is needed in at least two directions, matching G's finding that the 3 → 4 entanglement is in the
  pair-contraction channel.
- Random-start searches at n = 3 missed these witnesses; only the seeded and Dinkelbach runs are reliable.

**Channel-separated positivity fails early.**
- c₁ ≥ 0 fails at n = 2, by the exact witness of P4.
- s ≥ 0 fails at n = 3 (min s/‖J‖² = −1/28 numerically; certified negative values by the Dinkelbach iterates).

So at n = 3 → 4 the j = 1 channel must pay for a negative symmetric channel. This is the same localisation as
G §4c, now on the level of the statement rather than the certificate.

## 4. The best hypothesis: the vector-channel box

**H_n(ℓ, u):** for every real skew rank-2 J on (ℝ³)^{⊗n} ⊗ ℝ³,

    s(J) + 2ℓ Tr R(J)₊ − 2u Tr R(J)₋ ≥ 0   (⇔ s + 2Tr(GR) ≥ 0 for all ℓI ⪯ G ⪯ uI).

Status of the brief's requirements:
1. **Operator-valued, carrying the appended-site vector channel.** Yes: R is the 3 × 3 Gram of the ε-contracted
   symmetric operators A^c = ½ε_{cab} x_a ⊙ y_b. These are exactly G's pair contractions and H's admissible ε
   multipliers.
2. **Level-dependent.** Necessarily so: ℓ_n ≥ λ₋(n) ↑ (≥ 0.69999 at n = 7) and u_n ≤ λ₊(n) ↓ (≤ 5/2 at n = 4,
   ≤ 16/7 at n = 5).
   Any fixed box with ℓ < 1 or u > 1 fails at a finite level. This is consistent with Barrier 3 and with the ladder.
3. **Zero families.** s = R = 0 on all 𝒱_ij (§2c), so H_n is tight exactly where EP is.
4. **Strength.** H_n(ℓ, u) ⇒ EP_{n+1} (take G = I).
5. **Barrier filters.**
   - Δ ⊗ id: replacing one old site's weight B by the identity-channel weight D = 3E₀ turns the statement into
     positivity of q on a partial trace (c₀-type). That fails already at n = 2 (min c₀/‖J‖² = −1/15). So H_n uses
     that every old factor is Werner.
   - Barrier 1: H_n is a statement, not a fixed-level certificate.
   - Barrier 3: see §5.

**Status.**
- Numerical: H_1(0, ∞), H_2(0, 4) (matrix form 0 ⪯ G ⪯ 4I) and H_3(1/4, 4) (scalar G; the matrix form also needs
  λ₁(G) + λ₂(G) ≥ ½).
- Proved for all n: the thin-site and product-slice versions (§2b, §6, with 0 ≤ ℓ, u ≤ 2).
- Not proved: H_n for thick new sites at any n ≥ 3.

## 5. No-go for convex closure with a bounded open site (proved)

### Setting

Fix an open-site dimension d. For a Hermitian σ on ℂ^d ⊗ ℂ^d, indexed by (row, column) of the open site, and C on
(ℂ³)^{⊗m} ⊗ ℂ^d, put

    Q_C[(ab),(cd)] = q_m(C_ab, C_cd)   and   Φ_{m,σ}(C) = Tr(Q_C σ).

Call σ *m-valid* if Φ_{m,σ}(C) ≥ 0 for all C of rank ≤ 2. Then:
- EP_{m+1} ⇔ W = I − ½|Ω⟩⟨Ω| is m-valid (d = 3);
- σ is (m+1)-valid ⇔ W ⊗ σ is m-valid (merge site m+1 into the open site);
- m-validity is preserved by local filterings σ ↦ (K₁ ⊗ K̄₂)^† σ (K₁ ⊗ K̄₂), coming from C ↦ (I⊗K₁)C(I⊗K₂)^†;
- product functionals σ = |ū⊗v⟩⟨ū⊗v| are m-valid by EP_m (contractions).

### Proposition N1

Suppose that for k consecutive levels m = n₀, …, n₀+k−1 there are sets 𝒮_m of operators on ℂ^d ⊗ ℂ^d with:
- (i) W ∈ cone(filterings of 𝒮_m);
- (ii) σ^Γ ⪰ 0 for every σ ∈ 𝒮_m (Γ = transpose on the column factor);
- (iii) the inductive step: for every σ ∈ 𝒮_{m+1}, W ⊗ σ ∈ cone{local filterings of 𝒮_m} + Sep.

Then (17/15)^{k+1} ≤ d, i.e. k + 1 ≤ log d / log(17/15). For d = 3 this gives k + 1 ≤ 8.

*Proof.*
1. Iterate (iii), using (i) and the fact that filterings compose. This gives
   W^{⊗(k+1)} ∈ 𝒦 := cone{local filterings of 𝒮_{n₀}} + Sep.
2. Apply Γ. Each generator becomes a local filtering of a PSD operator on ℂ^d ⊗ ℂ^d. It is therefore PSD with
   Schmidt number ≤ d.
3. Separable terms stay separable.
4. For PSD τ with Schmidt number ≤ d, ‖τ^Γ‖₁ ≤ d Tr τ: for a vector of Schmidt coefficients s_j,
   (Σ s_j)² ≤ d Σ s_j².
5. Hence every ω ∈ 𝒦 has ‖ω‖₁ ≤ d Tr ω.
6. But ‖W^{⊗(k+1)}‖₁ / Tr W^{⊗(k+1)} = (8.5/7.5)^{k+1} = (17/15)^{k+1}. ∎

### Consequences

- The box weights σ_λ = E₂ + λE₁ − ½E₀ satisfy (ii) exactly for 0 ≤ λ ≤ 3/2: σ_λ^Γ = ((λ+1)/2) I − ½F + ((1−λ)/2)D.
- So no box hypothesis with u ≤ 3/2, and no other PPT-dual family on a bounded open site, can be closed for all n
  by filtered merging plus EP_n black-box steps.
- An all-n scheme of this convex type needs open dimension d_n ≥ (17/15)^{n−n₀}, i.e. at least about 0.114·n open
  qutrit sites.
- For 𝒮 = {W} this is the repository's Barrier 3 (Schmidt number 2, so 6 copies). N1 says the same budget applies to
  any inductive hypothesis of this form.
- The admissible weights with λ ∈ (3/2, 4] are valid but not PPT-dual. N1 does not cover them, but they are
  exactly the part of the box that disappears as n grows (λ₊(4) ≤ 5/2).

Together with §3, the conclusion is this. A closed H_n must use rank-two (non-convex) information in the inductive
step, or carry Ω(n) open sites. A convex statement about the 3 × 3 or 9 × 9 letter-resolved matrices at a fixed open
dimension cannot be inductive. This is consistent with the compression-notes minimax obstruction, and proved here
in a form that covers every PPT-dual weight family.

## 6. The thin new site: an isolated lemma (proved for g ≤ 2; numerical beyond)

Let J be supported on (ℝ³)^{⊗n} ⊗ P at the new site, P = span(e₁, e₂). In the basis v = (e₁+ie₂)/√2, v̄
(`t28_L4.py` derivation, checked in `t30_gstar.py`), write a = ξ̄, b = η̄, where ξ = (x₁+ix₂)/√2 and
η = (y₁+iy₂)/√2 are arbitrary complex vectors. Then:

    s = 2 q_n(a∧b),   R = diag(0, 0, q_n(Im M)),   M = ab^† − ba^†,   c₀ = 4 q_n(Re M).

So for thin new sites the box statement with weight g is

    (L_g)   q_n(a∧b) + g q_n(Im(ab^† − ba^†)) ≥ 0   for all complex a, b ∈ (ℂ³)^{⊗n}.

**Proposition L (proved, all n, given EP_n).** L_g holds for 0 ≤ g ≤ 2.

*Proof.* On ℂ² ⊗ ℂ² the open-site weight is σ_g = E₂′ + g E₁′, the O(2) sectors of the plane. Its partial transpose
has eigenvalues (2 − g)/2, g/2 and (2 + g)/2, so σ_g is PPT for 0 ≤ g ≤ 2, hence separable (2 × 2). A separable σ
is a positive sum of contractions, each ≥ 0 by EP_n. ∎ (g = 1 is thin-copy removal.)

**Numerical** (`t29_L4fast.py`, `t31_gdinkel.py`):

| n | g*(n) | status |
|---|---|---|
| 2, 3 | 4 | sharp, by P4 (a thin witness) |
| 4 | 5/2 | ≤ 2.500004 certified, approached at a zero; L₂ holds (min +4e−17), as Proposition L says |
| 5 | 16/7 | ≤ 2.285719 certified, approached at a zero |

g*(n) is non-increasing and ≥ 2, and the data 4, 4, 5/2, 16/7 suggest (**conjecture**) g*(n) → 2, i.e. whether the black-box bound is
asymptotically sharp on thin sites. L_g for g ∈ (2, g*(n)] is the smallest statement found in which the vector
channel carries information that EP_n does not give convexly. It is a natural test bed for a non-convex argument:
EP is easy here, but the deformed vector weight is not.

## 7. Second-order structure at zeros, and the exact gap

**Tangent reduction (proved, algebra).** Let a ∈ (ℂ³)^{⊗n} ⊗ P be a zero with s₀ = c₁,₀ = 0, and perturb out of the
plane: z = a + ε b ⊗ e₃. The (P, e₃) block is orthogonal to the PP and e₃e₃ blocks in every channel form. So
s(ε) = s₀ + ε²s₂ + ε⁴s₄ and c₁(ε) likewise, with

    s₂ = ½ Σ_{α=1,2} q_n(M_α − M_αᵀ) − q_n(T_a, J_b),   c₁,₂ = ½ Σ_α q_n(M_α + M_αᵀ),

where M_α = −i(a_α b^† − ā_α bᵀ), J_b = −i(bb^† − b̄bᵀ), and T_a = Tr_new J_aa. The tangent value of λ₋ is
sup −s₂/c₁,₂. The second-order form of EP_{n+1} at the zero is 2Σ_α q_n(M_α) ≥ q_n(T_a, J_b).

The λ₋ limit values above (1/4 at n = 3, 4; 7/16 at n = 5; 7/10 at n = 7) are approached as s, c₁ → 0. Where
inspected (n = 3, 5), the limit is one of F's plane-product zeros: qubit old sites, maximally mixed, all one-site
bilinear marginals 0, and a planar new site. The perturbation leaves the plane at the new site, so these are
tangent values of this kind. The λ₊ limits (5/2 at n = 4, 16/7 at n = 5) are approached at zeros inside the thin
class, with an in-plane perturbation.

**The gap, exactly.**
- H_{n+1} is the positivity of B^{⊗n} ⊗ B ⊗ β_G for G in the box at level n+1. Using H_n requires the two-open-site
  forms B^{⊗n} ⊗ β_{G′} ⊗ β_G (G′ ∈ box_n). These are not determined by one-open-site statements through filterings
  and contractions (N1).
- What is missing is a lemma of the following kind, for each n, with the step using EP_n through rank-two
  (non-convex) structure:

  *For every real skew rank-2 J on (ℝ³)^{⊗n} ⊗ ℝ³ ⊗ ℝ³, B^{⊗n} ⊗ β_{G′} ⊗ β_G ≥ 0 for G′ ∈ box_n, G ∈ box_{n+1}.*

- The thin-site lemma L_g with g > 2 is its simplest instance.
- §3 shows that the boxes shrink to {I}, so any such lemma must become sharp as n → ∞, exactly as EP itself is
  sharp on the zero families.

## Scripts

**Libraries**
- `jlib.py`: q-forms with per-site weights (qutrit), wedge, minimiser.
- `qlib.py`: mixed local dimensions, open-site channel weights, diagonal-G weights, `channels()` (s and R).

**Channel identity**
- `t1_channels.py`: Lemma 1 and Q = q/4.
- `t17_zchannels.py`: signs of G's T₀, T₁, T₂.

**Cones and weight intervals**
- `t2_cone.py`, `t3_signs.py` (log `t3_n3.log`): last-site weight cone; channel signs.
- `t4_lambda.py`, `t4b_lambda3.py`, `t6_qubit_lam.py`, `t7_lam_full.py`: bisection for λ±. These are superseded by the
  Dinkelbach runs. The bisection upper ends are not reliable.
- `t15_dinkel.py`, `t23_dinkel_seed.py`, `t26_continue.py`: certified λ₋ bounds (logs `t15_*.log`, `t23_*.log`,
  `t26_q7.log`).
- `t25_verify.py`: independent check of a λ₋ witness.
- `t5_witness.py`, `t9_exact.py`, `t13_R.py`, `t14_qwit.py`, `t18_inspect.py`, `t21_zero.py`: witness inspection.

**Exact witnesses and zeros**
- `t8_lplus.py`, `t16_lplus_exact.py`, `t20_exact_witness.py`: the λ₊ witness (exact, sympy).
- `t22_product.py`: product slices.
- `t24_zeros.py`: s, R on zero families.

**Matrix section**
- `t10_G.py`, `t11_G2.py`, `t12_G3.py`: matrix G tests. Random starts only; seeded runs are needed at n ≥ 3.

**Thin-site lemma**
- `t28_L4.py`, `t29_L4fast.py`, `t30_gstar.py`, `t31_gdinkel.py`, `t32_verify_g.py`: L_g, g*(n).

**Other**
- `t19_qubitQ.py`: a failed attempt to fit Q on qubits by bilinear marginals.
