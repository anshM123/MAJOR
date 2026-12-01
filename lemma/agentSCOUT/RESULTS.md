# Agent SCOUT: results (sector-weight / logical-swap language)

Setting: s = 2/5, r = 3/5, τ := (1+s)/(1−s) = 7/3, μ_n = r^n/3, h_J := ‖Tr_J C‖², rank C ≤ 2.
Labels: **PROVED**, **NUMERICAL**, **CONJECTURE**. All scripts are in this folder and run with `python3 -I`.

## 0. Bottom line

| Item | Status |
|---|---|
| Reformulation q = ⟨X⊗Y, [(I−sF)^{⊗n} ⊗ F_L] X⊗Y⟩, ‖C‖² = ⟨X⊗Y, [I ⊗ F_L] X⊗Y⟩ | **PROVED** (one line, §1); checked to 1e−13 at n = 1, 2, 3 in random gauges |
| (a) brief form: w_A(T) ≤ Σ_{T′⊇T} τ^{\|T′\|−\|T\|} w_S(T′) | **DEAD**, exactly, at the equality family, in every gauge and at every n |
| (a) downward transport (Hall ⟺ all down-set truncations ≥ 0) | **DEAD** at GHZ₂⁺ (value −1/3), and at GHZ₃⁻ for the q ≥ 0 weights (−7/12) |
| (a) any constant-loss (product-test / HM) comparison of A- and S-sector mass | **DEAD**: GHZ cancellation barrier, §2.4. Both masses are about (5/3)^n, while the margin is 4/3 + 2(−2/3)^n |
| (a) other domination forms (negative-shadow bound; Cauchy–Schwarz on the crossed term) | **DEAD** (tilted spectator, −10/9 < −2/3; GHZ₂, 7/9 > 2/3) |
| (b) linear inequalities on sector weights | The target is linear in the gauge-invariant g(T). The n = 2 valid cone is computed exactly and the n = 3 one numerically (§3). The answer is not a new mechanism but a **reduction**: sharp(2/5) is a positive combination of s = 1/2 endpoints on block partitions plus trace Cauchy–Schwarz (**PROVED** for n = 2, 3 by exact identities, **NUMERICAL** LP for n = 4, 5). Lifts of lower-n statements cannot do it (LP infeasible from n = 3) |
| (c) couplings / stochastic orders between A- and S-sector antisymmetric counts | **DEAD**. Every s-independent order implies TN_t for all t < 1, which is false for t > 1/2 (§4). The τ-weighted shifted-tail order is killed by GHZ_n |
| Comparability transport (Hall over comparable pairs) | Survives at n ≤ 4 (**NUMERICAL**), but its minimum is always the target itself or a trivially tight singleton, so it carries no information |
| TN (trace-norm conjecture), written in sector language | Exact sector form and crossed "orthonormal-frame" form (**PROVED** equivalences); survives every killer family at n ≤ 4 (**NUMERICAL**). Rank threshold: it fails for rank k when t > 1/k (**PROVED**) |
| NEW: FO_n: Σ_j ‖Tr_j C‖² ≤ n‖C‖² + ½\|Tr C\|² | **NUMERICAL** for n = 3, 4, 5 (adversarial search plus families). FO₁ is trace Cauchy–Schwarz and FO₂ is exactly the two-copy theorem; tight on three families at every n; false at rank 3. Not linearly implied by the endpoints. **CONJECTURE** for all n |
| NEW: n = 3 sharp margin from the three-copy endpoint | **PROVED** (conditional): if q_{3,1/2} ≥ 0 on rank 2, then R₃ ≥ μ₃. Exact rational identity in §5.2 |

So no candidate gives a new all-n mechanism. Each one either dies on a named family with an exact value, or reduces to a known
barrier or to the s = 1/2 endpoint.

## 1. Reformulation and dictionary (Task 1)

**PROVED.** We use Tr[Tr_J A · Tr_J B] = Tr[(A⊗B)F_{J^c}] and F_{J^c}F_{[n]} = F_J. Then

  ‖Tr_J C‖² = Σ_{kl} ⟨x_k⊗y_l | F_J | x_l⊗y_k⟩ = ⟨X⊗Y | F_J ⊗ F_L | X⊗Y⟩,

with X = Σ_k x_k⊗|k⟩ and Y = Σ_k y_k⊗|k⟩ (no complex conjugation on y). Summing with weights (−s)^{|J|} gives the claimed q.
Numerical check: `t_reform.py`, at n = 1, 2, 3, in random GL(2) gauges X → XG, Y → YG^{−†}; agreement to 1e−13.

Dictionary. All of the following are **PROVED**, and checked in the scripts.

- **Sector weights.** Write w_L(T) = ‖(Π_A^T Π_S^{T^c} ⊗ Π_L^L) X⊗Y‖². Then q/r^n = Σ_T τ^{|T|}(w_S(T) − w_A(T)).
- **Gauge.** Only g(T) := w_S(T) − w_A(T) is gauge invariant. Explicitly, g(T) = 2^{−n} Σ_J (−1)^{|J∩T|} h_J. The separate
  weights w_S and w_A depend on the gauge.
- **Total weight.** The total weight is ‖X‖²‖Y‖² ≥ ‖C‖₁², with equality in the balanced (SVD) gauge. In that gauge the total
  A-weight is exactly σ₁σ₂.
- **Inclusive (shadow) basis.** q/r^n = Σ_U (4/3)^{|U|} a_U, where a_U = 2^{−|U|} Σ_{J⊆U} (−1)^{|J|} h_J. In this basis GHZ_n has
  only two nonzero terms: a_∅ = 2 and a_{[n]} = 2(−1/2)^n.
- **Positive and negative parts.** In the balanced gauge,
  q/r^n − ‖C‖²/3 = (E_S − E_A) − (2/3)(σ₁−σ₂)², where
  - E_S = Σ_T (τ^{|T|} − 1) w_S(T),
  - E_A = Σ_T (τ^{|T|} − τ) w_A(T).

## 2. Candidate (a): product-test domination (`t_cand_a.py`, `t_CT.py`, `t_incl.py`)

**2.1 The brief's upward form is false. PROVED.** Take C = P ⊗ |0…0⟩⟨0…0|.
- In every gauge each spectator site carries a⊗a. So w_L(T′) = 0 whenever T′ contains a spectator.
- For T = {1}, the right-hand side is therefore just w_S({1}).
- So w_A({1}) − RHS = −g({1}) = 1 = ‖C‖²/2. This is gauge invariant, for every n.

The domination has to run downward: A-weight at {1} is paid by S-weight at ∅, exactly at ratio c₀/c₁ = 1/3, which is the
one-site rank-2 bound.

**2.2 Downward transport is false. PROVED.** By Hall's theorem, the flow "A-weight at T paid by S-weight at subsets of T"
exists if and only if every down-set 𝒟 satisfies Σ_{T∈𝒟} c_T g(T) ≥ 0, with c_T = τ^{|T|} − 1/3. This condition is gauge
invariant.
- It fails at GHZ₂⁺ with 𝒟 = {∅, {1}, {2}}: g = (5/2, −1/2, −1/2, 1/2), and the value is (2/3)(5/2) − 2 = −1/3.
- With the q ≥ 0 weights τ^{|T|} it fails at GHZ₃⁻, where 𝒟 is everything except [3]: the value is −7/12.
- Down-sets of the form 2^S do follow from the |S|-site statement, by contracting the complement with (I + Ω)/2 = Π_S^Γ. Unions
  of such cubes do not.

**2.3 Comparability transport** (A-weight at T paid by S-weight at any comparable T′). It holds at n ≤ 4 on all families and
in random gauges (**NUMERICAL**). But ∅ and [n] are comparable to everything, so the Hall minimum is always attained either at
the full family (the target itself) or at a trivially tight singleton. It is essentially a restatement.

**2.4 GHZ cancellation barrier. PROVED, exact.** Take C = GHZ_n⁺ in the projector normalisation, with c_k = τ^k − 1/3.
- A-mass: Σ_T c_T w_A(T) = (5/3)^n − (−2/3)^n − 1/3.
- S-mass excluding T = ∅: Σ_{T≠∅} c_T w_S(T) = (5/3)^n + (−2/3)^n − 1/3 − (4/3)2^{−n}.
- The margin is 4/3 + 2(−2/3)^n.
- At n = 20 both masses are 27350.8 and the margin is 1.334 (`t_incl.py`).

Consequence: an inequality A-mass ≤ κ·S-mass + β‖C‖² can feed a proof of the target only if κ ≤ 1 + O((3/5)^n). A
dimension-free product-test inequality, which always loses a constant factor such as 11/512, cannot serve as the A-versus-S
comparison step. In the inclusive basis there is no cancellation at all (the crossed term is exactly (−2/3)^n). So the sector
(exclusive) basis suggested in the brief is the wrong basis for GHZ.

**2.5 Other domination forms. PROVED dead.**
- Negative-shadow bound, Σ_{U≠∅}(4/3)^{|U|} min(a_U, 0) ≥ −(2/3)‖C‖²: at C = P⊗|0⟩⟨1| (n = 2) it equals −10/9 < −2/3. The
  positive shadow a_{{2}} = 1 is needed.
- Cauchy–Schwarz on the crossed term, then comparing with rank-one excesses: at GHZ₂ the requirement is
  (5/3)² − 1 = 7/9 ≤ 2/3, which fails. The per-site phase contraction (−2/3 against 5/3) is lost.

## 3. Candidate (b): the achievable sector-weight set (`rigidity.py`, `hull.py`, `valid_cone3*.py`, `lift_lp*.py`, `block_lp*.py`)

**3.1 Coordinates.** The target is a linear functional of the gauge-invariant g, or equivalently of the h_J. So conv(𝒢_n)
decides it, and non-convexity of the set of product states X⊗Y plays no role at this level.

**3.2 The equality face is small at s = 2/5. PROVED, plus a rank computation.**
- The zeros P⊗⊗aa span only n dimensions of the 2^n coordinates, and a single ray G* = (3, −1, 0, …)/2 in the S_n-symmetric
  coordinates G_k = Σ_{|T|=k} g(T).
- First-order (tangent) conditions at the zeros add nothing. The constraint rank is exactly n for n ≤ 4.
- Hence the facet barrier of OBSTRUCTIONS.md (proved at s = 1/2, where P⊗R is a zero for every rank-one R) does **not**
  transfer to the sharp s = 2/5 functional.
- The symmetric functionals vanishing on G* are exactly span{ℓ_s}, the sharp functionals at all s. In normalised form these are
  v(τ)_k = 2(1 + τ + … + τ^{k−1}) + 1. At τ = 1 this is the proved monogamy Σ_j h_j ≤ (n+1)h_∅; at τ = 3 it is the s = 1/2
  endpoint.

**3.3 n = 2: complete picture.** The valid cone and the identity are **PROVED**; the vertex list of the hull is **NUMERICAL**
(support-function search).
- conv(𝒢₂), normalised by ‖C‖² = 1, is a quadrilateral with four vertices:
  - the equality family;
  - P⊗|0⟩⟨1|, equivalently GHZ₂⁻;
  - the projector onto two orthogonal maximally entangled states, with h = (1, 2/3, 2/3, 2);
  - |0⟩⟨1|⊗|0⟩⟨1|.
- The valid symmetric functionals through the equality ray are exactly cone{(1,3,1), (1,3,9)}:
  - (1,3,1) is trace Cauchy–Schwarz, |Tr C|² ≤ 2‖C‖²;
  - (1,3,9) is the two-copy endpoint (BGH).
- The exact identity (rational check in §5) is

  (q_{2,2/5} − μ₂‖C‖²)/(9/25) = (20/9) q_{2,1/2}(C) + (1/9)(2‖C‖² − |Tr C|²).

**3.4 n = 3: the valid region. NUMERICAL**, with exact bounding operators. Write valid functionals as
G₀ + 3G₁ + x₂G₂ + x₃G₃ ≥ 0.
- **Exact bounding operators** (each one is an explicit C, so these bounds on the valid region are exact):
  - x₂ ≤ 9, from the tilted spectator;
  - x₂ ≥ 1, from the maximally-entangled-plane projector padded with a spectator;
  - x₃ ≤ 3x₂, from GHZ₃⁺;
  - x₃ ≥ 3x₂ − 16, from GHZ₃⁻, for x₂ ≥ 5.
- **Curved part.** For x₂ < 5 the boundary is curved. The killers there are rank-2 projectors, for example with
  G = (11/16, 5/16, −3/16, 3/16) and (13/24, 7/24, −1/24, 5/24).
- **Vertices of the polygonal part:**
  - trace Cauchy–Schwarz at (1, 3);
  - the three-copy endpoint at (9, 27);
  - FO₃ at (9, 11) (§5.1).
- **The target.** The target (23/3, 167/9) lies in the interior. The two-block BGH endpoint, symmetrised, sits at (19/3, 3) on
  the GHZ₃⁻ edge.

**3.5 Linear certificates** (HiGHS linear programs; **NUMERICAL**).
- *Site-lift LPs.* Lifts of lower-n statements through trace and identity contractions of the spare sites: the 2-site
  endpoint, trace Cauchy–Schwarz on every J, monogamy, and even the sharp 2/5 statement on fewer than n sites.
  - These do **not** certify q_{n,2/5} ≥ 0 at n = 3: the best certified value is −0.2‖C‖².
  - With the 3-site endpoint added, they fail at n = 4.
  - So no induction that is linear in the identity-count data closes (`lift_lp*.py`).
- *Block-partition LPs.* With s = 1/2 endpoints on all **block partitions**, every block grouped into one big site (which
  requires the dimension-free endpoint), plus trace Cauchy–Schwarz:
  - the sharp target **is** certified at n = 3, 4, 5 (`block_lp2.py`);
  - the certificate uses only full partitions; at n = 5 the block shapes are 1⁵, 1³2, 12², 23 (`block_lp3.py`).
- **CONJECTURE (BR).** For every n, sharp(2/5) is a positive combination of the dimension-free s = 1/2 endpoints on block
  partitions plus trace Cauchy–Schwarz.
  - If true, the sharp 2/5 margin carries no independent linear content beyond the s = 1/2 dimension-free endpoint.
  - This is a reduction to a *harder* statement. It is not progress on the s = 1/2 endpoint itself.

## 4. Candidate (c): couplings of the swap-test counts (`t_TN.py`)

- **s-independent orders are impossible. PROVED.**
  - Suppose the unnormalised balanced-gauge level masses satisfy tail dominance, A_{≥k} ≤ S_{≥k} for every k ≥ 2.
  - By Abel summation this implies TN_t for every t ∈ [0, 1): the weights τ^k − τ are increasing and zero at k = 1.
  - But TN_t is false for t > 1/2 at C = P⊗|0⟩⟨1|: the slack is t(2 − 4t) < 0.
  - Directly: A₂ = 1/2 > S₂ = 0 there.
  - Every coupling statement that does not see τ ≤ 3 dies the same way. (The normalised stochastic dominance of
    OBSTRUCTIONS dies at GHZ₅, by the documented 11/16 against 5/16.)
- **τ-weighted shifted tails, A_{≥k+1} ≤ κ·S_{≥k}. PROVED dead.**
  - This would give TN for τ ≤ 1/κ, so it needs κ ≤ 3/7.
  - At GHZ₅, A_{≥3}/S_{≥2} = (11/16)/(15/16) = 11/15.
  - As n → ∞ the ratio tends to 1 for each fixed k.
- What survives is only the exactly weighted statement, which is the inequality itself (or TN, §5.3).

## 5. What survived, and new statements

**5.1 FO_n. NUMERICAL (n ≤ 5), CONJECTURE (all n).**

  Σ_j ‖Tr_j C‖² ≤ n‖C‖² + ½|Tr C|²   (rank C ≤ 2).

- In sector form this is Σ_T (2|T| + ½(−1)^{|T|}) g(T) ≥ 0: a linear weight, instead of τ^{|T|}.
- Small cases:
  - FO₁ is trace Cauchy–Schwarz;
  - FO₂ is *exactly* the two-copy endpoint q_{2,1/2} ≥ 0 (BGH);
  - FO_n strengthens monogamy (Σ_j h_j ≤ (n+1)h_∅) whenever |Tr C|² < 2‖C‖².
- **Tight at every n** on three families: the equality family, P⊗|0⟩⟨1|⊗spectators, and GHZ_n⁻.
- Adversarial minimum 0 at n = 3, 4 and +5.5e−4 at n = 5 (`t_FO.py`).
- **False at rank 3:** C = I₃⊗|0⟩⟨1|⊗|0⟩⟨0| has slack −‖C‖².
- **Independence:** not implied by block lifts of the endpoints (the LP gives −1/3 at n = 3, even with the 3-copy endpoint).
- At n = 3 it is a vertex of the valid cone.

**5.2 Conditional n = 3 sharp margin. PROVED** (identity verified in exact rationals):

  (3/2)(q_{3,2/5}(C) − μ₃‖C‖²)/(27/125) = (2/27)(2‖C‖² − |Tr C|²) + (140/27) q_{3,1/2}(C) + (10/27) Σ_{j=1}^{3} q^{(j | rest)}_{1/2}(C),

where q^{(A|B)}_{1/2} = ‖C‖² − (‖Tr_A C‖² + ‖Tr_B C‖²)/2 + |Tr C|²/4.
- The first term is ≥ 0 for rank 2.
- The last is ≥ 0 by the dimension-free two-copy theorem on ℂ³ ⊗ ℂ⁹.
- So **if the three-copy endpoint q_{3,1/2} ≥ 0 holds** (arXiv 2611.00464 / Wu–Zou, still disputed), then **R₃ ≥ μ₃ exactly**,
  with the sharp margin.
- The n = 2 analogue (§3.3) reproduces the known 3/25.

**5.3 TN in the brief's language. PROVED equivalences, NUMERICAL survival.**
- **Sector form.** TN_t, i.e. q_t ≥ (1−t)^{n−1}(‖C‖² − t‖C‖₁²), holds if and only if, in every gauge,

  Σ_T (τ^{|T|} − 1) w_S(T) ≥ Σ_T (τ^{|T|} − τ) w_A(T).

  In words: "the logical-antisymmetric sector carries one extra antisymmetric site". The balanced gauge is the hardest case.
- **Crossed form.** Equivalently, for all orthonormal frames {u₀, u₁} and {v₀, v₁}:

  |⟨u₀v₁|M̃|u₁v₀⟩| ≤ (τ−1)/2 + √(k₀₀k₁₁),  where k_ii = ⟨u_iv_i|M̃ − I|u_iv_i⟩ and M̃ = ⊗(I + (4/3)Π_A).

  For comparison, the sharp target is |X| ≤ √((k₀₀ + 2/3)(k₁₁ + 2/3)), and q ≥ 0 is |X| ≤ √((k₀₀+1)(k₁₁+1)).
- **Survival.** TN survives every killer family at n ≤ 4, at t = 0.4 and t = 0.5. At t = 1/2 it is tight on many of them
  (tilted spectator, GHZ₃⁺, Dicke flips).
- **Rank threshold.** C = I_k⊗|0⟩⟨1| violates TN_t for t > 1/k: the slack is kt(1 − kt). So TN is not rank-free.

## 6. Summary for the program

- **Proved for all n here:**
  - exact kills of (a) (upward and downward transport, product-test comparisons with any loss) and of (c) (every
    s-independent coupling);
  - the GHZ cancellation identity;
  - the TN sector and crossed-form equivalences;
  - Λ_sym = span{ℓ_s};
  - the facet barrier does not transfer to s = 2/5.
  - Finite-n results: the exact n = 2 valid cone, and the conditional n = 3 sharp margin.
- **Single remaining gap** (unchanged): a non-linear, rank-2-using argument for the crossed term. The cleanest new form is the
  orthonormal-frame inequality |X| ≤ 2/3 + √(k₀₀k₁₁) (TN), or the q ≥ 0 version.
- **Most promising next steps:**
  - (i) Prove FO_n. It is a fixed-shape, first-order statement, tight on three families, with FO₂ = BGH, and it is a natural
    testbed for a non-convex two-copy-to-n-copy lift.
  - (ii) Find a closed-form all-n version of the block-partition identity (CONJECTURE BR). That would make
    "dimension-free endpoint ⇒ sharp 2/5 margin" a theorem and settle which statement is the real core.

## Files

| file | content |
|---|---|
| `scout.py` | core: q, partial traces, X⊗Y form, sector weights, g from h |
| `fams.py` | killer families at n = 2–4: GHZ±, GSCI, C_k, ua†+vb†, B3₂ three-branch planes, Dicke flips, tilted, near-equality, random |
| `t_reform.py` | Task 1 |
| `t_cand_a.py`, `downsets.py`, `t_CT.py`, `t_incl.py` | candidate (a) and the GHZ barrier |
| `t_TN.py`, `t_TN_rank.py`, `t_TN_thr.py` | TN / tail dominance / rank threshold (the random-start optimiser in `t_TN_rank.py` misses degenerate minimisers; the rank-k counterexample I_k⊗\|0⟩⟨1\| is exact) |
| `rigidity.py`, `hull.py`, `valid_cone3.py`, `valid_cone3b.py`, `t_misc.py` | (b): first-order rigidity, n = 2 hull, n = 3 valid region, identities |
| `lift_lp.py`, `lift_lp2.py`, `lift_lp3.py`, `lift_lp4.py`, `block_lp.py`, `block_lp2.py`, `block_lp3.py` | linear-certificate LPs |
| `t_FO.py`, `t_FO_lp.py` | FO_n tests and the n = 3 identity |
