# Agent R: the law of N (probabilistic / generating-function route), d = 3

Labels: **proved** (argument written here), **proved (exact)** (finite symbolic identity, checked with sympy),
**numerical** (nonconvex optimisation by alternating eigenproblems with random starts; "holds" means no violation
found), **conjectured**. Known results (EP₂, EP₃, M₂, M₃, Wu–Zou, Tomar, Agent M's certificates) are used as
stated and not re-verified. Nothing committed.

Notation. C on (ℂ³)^{⊗k}, rank C ≤ 2, ψ = vec C/‖C‖. Each site i carries the commuting two-outcome measurement
{P_Ω, P^⊥ = I − P_Ω} on the pair (i, i'). T ⊆ [k] is the random set of Ω-sites, with law P(T = S) = ‖Π_S ψ‖²,
and N = |T|. x = 1 − 3t, so t ∈ [0, ½] ↔ x ∈ [−½, 1]. N* = Bern(2/3) + Bin(k−1, 1/3) is the law at
C* = Π₂⊗|e⟩⟨e|^{⊗(k−1)}. P*_j is the set law with the Bern(2/3) factor at site j.

Scripts. `rlib.py` holds the law and the rank-2 maximiser. In Ω-adapted local coordinates every function of T is
diagonal. The maximiser alternates: fix the column space V and solve the eigenproblem on H⊗V, then swap sides.
Other scripts:
- `r1_tails.py`: tails, logs `r1_k*.log`.
- `r2_cone2.py`: normal cone at k = 2.
- `r3_cone.py`: normal cone at k = 3, `r3_k3.log`.
- `r4*_*.py`: Schmidt-rank-2 multiplicativity.
- `r5_upsets.py`: set-level dominance, `r5_k3.log`, `r5_k4.log`.
- `r6_factmom.py`: factorial moments and point probabilities.
- `r7*.py`: failure of the naive 2-block-positive induction.
- `r8_lp.py`: sufficiency LPs.
- `r9_M2.py`: exact M₂ identity.

## 0. The reformulation (proved; two-line check)

The vec of the map X ↦ Tr(X)·I at one site is |vec I⟩⟨vec I| = 3P_Ω. So I − tΦ = P^⊥ + (1−3t)P_Ω, and
q_k(t,C)/‖C‖² = ⟨ψ|⊗_i(P^⊥ + xP_Ω)|ψ⟩ = E_ψ[x^N]. The local projectors commute, so the set law of T is a classical
probability law. P(R ⊆ T) = ‖Tr_R C‖²/(3^{|R|}‖C‖²), so the factorial moments are
F_j = E C(N,j) = A_j/3^j. Checked numerically against the partial-trace formula (`t0.py`, 1e−16).

One more structural fact. Ω^⊥ ≅ adjoint of SU(3) is irreducible under U⊗Ū. So {P_Ω, P^⊥} is the only
local-unitarily covariant local projective measurement, and the law of T is all the U⊗Ū-invariant
"commuting-measurement" information there is.

## 1. Data, k = 2…5 (numerical)

**Tails.** a_m(k) = max over rank-2 C of P(N ≥ m), from 20 random starts (k ≤ 4) and 6 (k = 5).

| k | m=1 | m=2 | m=3 | m=4 | m=5 |
|---|-----|-----|-----|-----|-----|
| 2 | 0.777777778 | 0.222222222 | | | |
| 3 | 0.851851852 | 0.407407407 | 0.074074074 | | |
| 4 | 0.901234568 | 0.555555556 | 0.185185185 | 0.024691358 | |
| 5 | 0.934156379 | 0.670781893 | 0.308641975 | 0.078189300 | 0.008230453 |
| 6 | 0.956104252 | 0.758573388 | 0.429355281 | 0.155006859 | 0.031550051 (m=6: 0.002743484) |

Every entry equals P(N* ≥ m) to ≤ 1e−11; k = 6 is weaker evidence (2 random starts, 30 alternations; agreement 1e−8 or better). For m < k the maximiser law is exactly the law of N*. For m = k the
maximiser is not unique: any C ∝ a rank-2 projector works (P(N=k) = |Tr C|²/(3^k‖C‖²)), and the remaining law
varies. So:

**SD3 (numerical, k ≤ 6): N ≤_st N*,** i.e. P(N ≥ m) ≤ P(N* ≥ m) for all m. This is the stochastic dominance in
the same direction as Agent N's SD2 at d = 2. The reverse fails trivially: min P(N ≥ m) = 0 for every m ≥ 1,
attained by C = |0⟩⟨1|^{⊗k} with N ≡ 0.

**Recursion.** Because a_m(k) = P(N*_k ≥ m) and N*_k = N*_{k−1} + Bern(1/3), the extremal recursion
a_m(k) = (2/3)a_m(k−1) + (1/3)a_{m−1}(k−1) holds exactly for k ≤ 5. It is not a usable induction, see §3.3.

**Set-level dominance (numerical):** for every up-set 𝒜 ⊆ 2^{[k]},
max_{rank 2} P(T ∈ 𝒜) = max_j P*_j(T ∈ 𝒜). This holds for all 18 nontrivial up-sets at k = 3 and all 166 at
k = 4 (worst excess 2e−15; `r5_k3.log`, `r5_k4.log`).

**Factorial moments** (`r6_k*.log`). max F_j = F*_j = 3^{−j}(C(k,j) + C(k−1,j−1)) for all j at k ≤ 3, and j = 1 at k = 4 (the k = 4 run was stopped). This
follows from SD3, since C(n,j) is nondecreasing. min F_j = 0 for every j (traceless product C).

**Point probabilities** behave very differently. At k = 3: max P(N=0) = 1, max P(N=1) = 2/3,
max P(N=2) = 1/3, max P(N=3) = 2/27, against P* = 4/27, 12/27, 9/27, 2/27. Only n ≥ k−1 is extremal. The
n = k−1 maximiser has the different law (1/3, 1/3, 1/3, 0). At k = 2 the corresponding values are 1, 2/3, 2/9
against 2/9, 5/9, 2/9.

## 2. Which ordering suffices

### 2.1 t ∈ [0, 1/3] (x ∈ [0,1]): monotone events suffice (proved implication)

Per site x^X = x·1 + (1−x)·0^X. Hence

    E[x^N] = Σ_j x^{k−j}(1−x)^j c_j,   c_j = Σ_{|S|=j} P(T ∩ S = ∅) = E C(k−N, j),

so every coefficient is a sum of probabilities of decreasing events. Each c_j ≥ c_j* is implied by SD3
(C(k−n,j) is nonincreasing). So **SD3 ⇒ M_k on [0, 1/3] for every k**. The m = 1 tail is exactly M_k at
t = 1/3: P(N=0) ≥ (1/3)(2/3)^{k−1}.

### 2.2 t = ½: only EP_k itself works (proved no-go)

**Theorem R1.** Suppose EP_k holds. Let f_1, …, f_r be functions on 2^{[k]} (any functionals of the full record
T, not only of N) with valid bounds E_ψ f_i(T) ≤ b_i for all rank-≤2 ψ. Suppose
−(−½)^{|S|} = c_0 + Σ c_i f_i(S) with c_i > 0 and c_0 + Σ c_i b_i ≤ 0, i.e. a linear certificate of EP_k. Then
every f_i equals α_i + β_i(−½)^{|S|} with β_i ≤ 0. So any finite linear certificate of EP_k in the joint law of
the Ω-measurement record contains EP_k itself.

*Proof.* Let Z be the family Π_V^{(j)} ⊗ ⊗_{l≠j}|a_l⟩⟨b_l| (a rank-2 projector at site j, rank-1 product
elsewhere). These have rank 2.
- Site j has P(Ω) = |Tr Π_V|²/6 = 2/3. Site l has P(Ω) = p_l = |⟨b_l|a_l⟩|²/3, which takes every value in
  [0, 1/3]. ψ is a product over sites, so the set law is Bern(2/3)_j ⊗ ⊗_l Bern(p_l). The site-j factor of
  E(−½)^{|T|} is 1/3 + (2/3)(−½) = 0, so E(−½)^{|T|} = 0.
- So every element of Z is a zero. Then 0 = c_0 + Σc_i E f_i ≤ c_0 + Σc_i b_i ≤ 0, so each g_i = f_i − b_i
  vanishes in expectation on all of law(Z).
- Expand g in the per-site basis {1, e(x) = (−½)^x}, which is a basis of functions on {0,1}:
  g = Σ_U g_U Π_{l∈U} e(x_l). Since E_{Bern(2/3)} e = 0, E_{Bern(2/3)_j ⊗ ν} g = Σ_{U ∌ j} g_U E_ν Π_U e.
- Product Bernoulli laws with p_l ∈ [0, 1/3] span all measures on {0,1}^{[k]∖j}. So g_U = 0 for all U ∌ j.
  Doing this for every j leaves only U = [k].
- So f_i = b_i + β_i(−½)^{|S|}, and validity forces β_i ≤ 0 (ψ with N ≡ 0 gives E(−½)^N = 1). ∎

Consequences:
- **(a)** In N-law space the EP zero face has full dimension k − 1. It is spanned by Bern(2/3) ∗ (Poisson-binomial
  with p_l ≤ 1/3). EP_k is a facet of the law region conv(L_k), and an extreme ray of the cone of valid functionals
  at N*. Numerically confirmed:
  - k = 2: the valid cone (mod constants) is exactly cone{EP₂, 1[n≥2]} (`r2_cone2.py`).
  - k = 3: EP₃ is the edge where the facets of the competitor laws q_b = (6,15,6,0)/27 = law(Π₂⊗e⊗|0⟩⟨1|) and
    q_c = (7,15,3,2)/27 ∈ law(Z) meet (`r3_k3.log`).
- **(b)** No tail bound, Bonferroni, BK or FKG-type inequality can prove EP_k, nor can any finite family of linear
  inequalities in the law of T; each of these is a linear functional of the law. The same holds for proving
  E x^N ≥ 0 uniformly for x ↓ −½ from a fixed finite family, since finitely generated cones are closed. M's
  route shows the same thing in the Bernstein basis: b_k = EP_k. Theorem R1 shows it is unavoidable in every basis.
  A proof must use something nonlinear in the law (e.g. N's crossed Gram (CCS), Tomar's zero/induction argument)
  or non-invariant data.
- **(c) Grouped EP rows are valid but not tight on Z.** Agent M's grouped EP_m rows are the set-law functionals
  Π_groups(1 − ½·3^{|G|}·1[G ⊆ T]). They are tight at N* (every placement), but not on all of Z, which is
  consistent with (b).

### 2.3 t ∈ (1/3, ½): what has to be added (proved for T+E; numerical LP for the rest)

The cone of nondecreasing functions of n is generated by the tails 1[n ≥ m] and constants. SD3 gives every
element of it.

**Proposition R2 (proved).** For k ≥ 3 and x ∈ (−½, 0), −x^n is not in cone{tails, EP_k} + ℝ. So SD3 together
with EP_k does not imply M_k on (1/3, ½).

*Proof.* −x^n + β(−½)^n must be nondecreasing.
- The n = 1 increment gives β ≥ (4/3)(1−x)|x|.
- The n = 2 increment gives β ≤ (8/3)(1−x)x².
- These are compatible only if |x| ≥ ½. ∎

For k = 2 it does work, and this gives an exact two-line proof of M₂(d) for every d, given EP₂(d):

    1 − x^n = [(1−x)/(1−x_e)]·(1 − x_e^n) + (1−x)(x − x_e)·1[n=2],   x_e = 1 − d/2,

which with E x_e^N ≥ 0 (EP₂) and P(N=2) ≤ 2/d² gives E x^N ≥ E x^{N*}. This is **proved (exact)** (`r9_M2.py`).

**LP (`r8_lp.py`, k = 3…7; the LPs are exact feasibility problems on {0..k}).**
- The tails T alone cover x ∈ [0,1].
- T + EP_k covers {−½} ∪ [0,1].
- Agent M's Bernstein functionals b_j ≥ 0 (g_j(n) = Σ_i C(n,i)C(k−n,j−i)(−½)^i) cover everything.
- The **minimal** set of Bernstein coefficients that must be added to T + EP_k is {b_2, …, b_{k−1}}. Only b_1 is
  replaced by the tails (b_1 ≥ 0 ⟺ F_1 ≤ F_1*).

Probabilistically, E[(−½)^{N_S}] = E[(−1)^{M_S}] with M_S a 3/4-thinning of N_S. So b_j ≥ 0 says that
avg_{|S|=j} P(M_S odd) ≤ ½(1 − (1 − j/k)2^{−j}). These are parity events, not monotone ones.

**Answer.** There is a basis with monotone-event coefficients exactly on t ≤ 1/3: Bernstein in x, with
coefficients c_j = E C(k−N, j). On (1/3, ½] no such basis exists:
- Proposition R2 rules out tails plus EP_k;
- the LPs show that b_2, …, b_{k−1} (EP-with-margin on random j-subsets, which are parity statements) are needed;
- Theorem R1 shows that the endpoint coefficient must be EP_k itself.

## 3. What is proved for all k, and the candidate mechanisms

### 3.1 Proved for all k

1. **P(R ⊆ T) ≤ 2·3^{−|R|} for every R** (proved). The bound is sharp, with equality at N* when R contains the
   Π₂ site.
   - *Proof.* ‖Tr_R C‖₂ ≤ Σ_r s_r ‖Tr_R(u_r v_r†)‖₂ ≤ s₁ + s₂ ≤ √2‖C‖₂, because Tr_R|u⟩⟨v| = UV† with
     ‖U‖₂ = ‖V‖₂ = 1. ∎
   - In particular the top tail P(N = k) ≤ 2/3^k = P(N* = k) (SD3 at m = k), and F_j ≤ 2C(k,j)3^{−j}. The latter
     is not sharp for j < k.
2. **SD3 ⇒ M_k on [0, 1/3]** (§2.1); **Theorem R1** (§2.2); **Proposition R2** and the M₂(d) identity (§2.3).
3. **Rank-1 law (proved; this is the shadow bound in probabilistic form).** For C = uv†, partial transposition
   turns P_Ω into F/3 (the replica swap). Let A be the set of antisymmetric outcomes of the per-site swap test on
   u⊗v, with π(A) = ‖Π_A(u⊗v)‖². Conditionally on A, N is Bin(k − |A|, 1/3) plus a signed "Bernoulli(−1/3)" count
   on A. Hence E x^N = E_π[((2+x)/3)^{k−|A|}((4−x)/3)^{|A|}] ≥ ((2+x)/3)^k for x ∈ [−2, 1].
   - The tail version fails at the level of the signed kernel. SB(3, −1/3) has tail 11/27 > 7/27 = tail of
     Bin(3, 1/3) at j = 2. So rank-1 SD needs the constraints on π, not just positivity.

### 3.2 Schmidt-rank-2 multiplicativity for PSD operators (numerical; a candidate all-k mechanism)

Let m_r(X) be the minimum and ‖X‖_(r) the maximum of ⟨ψ|X|ψ⟩ over unit ψ of Schmidt rank ≤ r.

**Conjecture R3.** For PSD X on A₁⊗B₁ and PSD Y on A₂⊗B₂, with the cut A₁A₂|B₁B₂:

    m_2(X⊗Y) = min(m_2(X)m_1(Y), m_1(X)m_2(Y)),      ‖X⊗Y‖_(2) = max(‖X‖_(2)‖Y‖_(1), ‖X‖_(1)‖Y‖_(2)).

Product vectors give "≤" for the min and "≥" for the max, so only the other direction is at issue.

Numerical evidence, ratio exactly 1 to 1e−13, no violation found:
- random PSD X, Y of all ranks at d = 2 and d = 3;
- mixed 2|3 dimensions;
- projectors onto spans of maximally entangled or random vectors, and I − cP;
- hill-climbs maximising the violation (d = 2 and d = 3). Apparent violations at 6 starts disappeared at 30 starts.

(`r4_mult.py`, `r4b_mult.py`, `r4c.py`, `r4e_min.py`, `r4f_climb.py`, `r4g_single.py`.)

The analogous r = 1 statement for the max is **false**. For P_a (the antisymmetric projector) at d = 3,
‖P_a⊗P_a‖_(1) = 1/3 > ¼ = ‖P_a‖_(1)². Yet the r = 2 max statement holds there (½ = ½).

**Consequences (proved, given R3).** For t ≤ 1/3, W_t = I − 3tP_Ω ≥ 0 with m_1(W_t) = 1 − t and
m_2(W_t) = 1 − 2t. Also m_1(W_t^{⊗j}) = (1−t)^j, by 3.1.3. Induction on k with Y = W_t^{⊗(k−1)} ≥ 0 then gives:
- **M_k on [0, 1/3] for all k** (and the same on [0, 1/d] for every d);
- the m = 1 tail of SD3.

The max version, applied to I + 3sP_Ω, gives E z^N ≤ E z^{N*} for all z ≥ 1. Only the single-site case
X = W_t is needed for the induction; that case was hill-climbed separately over Y (`r4g_single.py`).

**The induction fails beyond PSD (numerical counterexample).** Take Y = H − m_2(H)·I on 3⊗3, with H a random
Hermitian matrix minus 8×(a random projector). Y is 2-block-positive (m_2(Y) = 0, rechecked with 400 starts), but
m_2(W_{1/2}⊗Y) = −0.153 (`r7c_verify.py`, seed 1, trial 9). So "W_{1/2} ⊗ (2-block-positive) is
2-block-positive" is false. An EP induction must use more of W^{⊗(k−1)} than its 2-block-positivity. This is
consistent with R1(b): t ∈ (1/3, ½] is exactly where W_t stops being PSD.

### 3.3 Tail induction / coupling (not achieved)

Adding a site gives Π^{(k)}_{≥m} = Π^{(k−1)}_{≥m}⊗I + Π^{(k−1)}_{=m−1}⊗P_Ω. The sum of the two maxima is tight
only at m = k. There it reproduces P(N=k) ≤ 2/3^k via ‖P_Ω^{⊗(k−1)}⊗P_Ω‖_(2) = 2/3^k. For m < k it loses,
because max P(N = m−1) is far above P(N* = m−1) (§1). The obstruction is that rank 2 is not inherited by partial
traces: Tr_k C can have rank 6, so the convolution step has no rank-2 hypothesis to use. Matrix elements C_xy do
inherit rank 2, but the Ω outcome at the split site mixes them.

A coupling N ≤ N* a.s. is equivalent to SD3 (Strassen) and was not constructed. The PPHH Ky-Fan form,
a_m = max over φ ∈ ran Π_{≥m} = {vec Σ_{|S|=m} I_S ⊗ X_S} of (μ₁² + μ₂²)(φ), is the cleanest form of the open
statement: **an operator of the form Σ_{|S|=m} I_S ⊗ X_S (identity on at least m sites in every term) has at
most a fraction P(N* ≥ m) of its HS weight in its top two singular values** (conjectured; proved for m = k).

## 4. Tomar's zero structure (Thm 6.3)

The zeros at the endpoint used in R1 (Π_V at one site ⊗ rank-1 product) have local support 2 at the Π_V site.
They are exactly the "trivial" zeros. Tomar's Theorem 6.3 says that a first failure happens at some t* < ½ with a
full-local-support zero. In law language: some x* ∈ (−½, 0) and rank-2 ψ with E x*^N = 0, where
M_k(x*) has slack μ_k(t*) > 0 at N*.

At x* the no-go of R1 does not apply, because the trivial zeros are not zeros there. So linear certificates of
E x^N ≥ 0 at fixed x > −½ are not excluded. They must degenerate to EP_k as x → −½, and §2.3 shows that tails do
not provide them on (1/3, ½). I found no further use of Thm 6.3 in this route.

## 5. Status

- Proved:
  - the reformulation;
  - P(R ⊆ T) ≤ 2·3^{−|R|} and the top tail;
  - SD3 ⇒ M_k on [0, 1/3];
  - Theorem R1 (no linear law-of-T certificate of EP_k other than EP_k);
  - Proposition R2 (tails plus EP_k do not give M_k on (1/3, ½) for k ≥ 3);
  - exact M₂(d) ⟸ EP₂(d) + |Tr C|² ≤ 2‖C‖².
- Numerical:
  - SD3 for k ≤ 6, and set-level dominance for all up-sets at k ≤ 4;
  - max F_j = F*_j;
  - the minimal sufficient family T + EP_k + b_2…b_{k−1} (k ≤ 7);
  - PSD Schmidt-rank-2 multiplicativity (R3);
  - failure of the 2-block-positive induction.
- Conjectured:
  - SD3 for all k;
  - set-level dominance;
  - R3, which would prove M_k on [0, 1/d] for all k.
- Not done: any all-k statement on (1/3, ½]. R1 shows that the probabilistic (law-of-N) route cannot reach the
  endpoint by linear inequalities.
