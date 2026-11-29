# Agent M: the margin conjecture M_k

Labels: **proved** (argument written here, checked by hand), **proved (exact certificate)** (finite rational
identity found by LP and verified in exact rational arithmetic by `exact_cert.py`; the identity is the whole proof),
**numerical** (local optimisation; "holds" means no violation found), **conjectured**. Nothing committed. Earlier
results (EP₂, EP₃, K's M₂, Tomar's lemmas) are used as stated and not re-verified.

Notation: q_k(t,C) = Σ_J (−t)^{|J|}‖Tr_J C‖², μ_k(t) = (1−2t)(1−t)^{k−1}, M_k: q_k(t,C) ≥ μ_k(t)‖C‖² on [0,½]
for rank ≤ 2 C (any complex C, nonnormal included). A_j(C) = Σ_{|J|=j}‖Tr_J C‖²/‖C‖², and Tomar's profile
a_j = A_j / C(k,j).

## 1. The Bernstein decomposition (proved)

Per copy, I − tΦ = (1−2t)I + 2t(I − ½Φ). Expanding the tensor power gives

    q_k(t,C) = Σ_{j=0}^k (2t)^j (1−2t)^{k−j} β_j(C),   β_j = Σ_{|S|=j} R_S,   R_S = Σ_{x,y} q_{|S|}(½, C_xy),

where C_xy are the matrix elements of C over the copies outside S. Equivalently, β_j = Σ_{i≤j} (−½)^i C(k−i, j−i) A_i ‖C‖².
The same expansion of the product value gives μ_k(t) = Σ_j (2t)^j(1−2t)^{k−j} C(k−1,j) 2^{−j}. Hence, with
b_j := β_j/‖C‖² − C(k−1,j)2^{−j},

    q_k(t,C) − μ_k(t)‖C‖² = ‖C‖² Σ_{j=1}^{k} (2t)^j (1−2t)^{k−j} b_j(C),     b_k = q_k(½,C)/‖C‖²,

and b_0 = 0. So **M_k ⟸ EP_k ∧ (b_1, …, b_{k−1} ≥ 0)**. At the product minimiser Π₂⊗|e⟩⟨e|^{⊗(k−1)}, every b_j
is 0 (R_S = 0 if copy 1 ∈ S, and 2^{−|S|}‖C‖² otherwise). So the decomposition is tight in every coefficient.

- b_1 ≥ 0 ⟺ Σ_i ‖Tr_i C‖² ≤ (k+1)‖C‖² (the t → 0 part of M_k).
- At k = 3, M₃ ⟺ [b₁, b₃ ≥ 0 and b₂ ≥ −2√(b₁b₃)], because D/(2t) is a quadratic form in (1−2t, 2t).

**Answer to the coordinator's question.** The decomposition reduces M_k to EP_k plus lower coefficients. The top
coefficient is exactly q_k(½,C), so EP_k is an input. This cannot be avoided: M_k implies EP_k (t → ½). Any induction
therefore needs an independent handle on the top coefficient, and §3 shows that the margin does not supply one.

**Law-of-N form (proved, a reformulation).** The projectors P_i = Φ_i/d commute. For ψ = vec C, let N be the
number of copies "in Ω", with law p_n = ‖Π_{|T|=n} ψ‖²/‖ψ‖². Then q_k(t,C) = ‖C‖² E[(1−dt)^N]. The product minimiser
has N* = Bern(2/d) + Bin(k−1, 1/d). M_k says E[x^N] ≥ E[x^{N*}] for x = 1−dt ∈ [1−d/2, 1]. Its profile is
a_j = 1 + j/k, i.e. the functional p ↦ p(1) + p′(1)/k on polynomials in the profile variable S. Every EP row below
vanishes there.

## 2. Theorem M₃ (proved, every d, given EP₃)

**Theorem.** For every d, every complex rank-≤2 C on (ℂ^d)^{⊗3} and every 0 ≤ t ≤ ½,
q₃(t,C) ≥ (1−2t)(1−t)²‖C‖². The only inputs are EP₃(d) (Tomar Thm 2.5, computer-assisted), EP₂ on ℂ^d ⊗ ℂ^{d²}
(FGP / FHPV Thm A, any local dimensions), and |Tr X|² ≤ 2‖X‖² for rank ≤ 2.

*Proof.* Put E = 1 − A₁/2 + A₂/4 − A₃/8 = q₃(½,C)/‖C‖² ≥ 0 (EP₃). Put G = Σ_{i=1}^3 [1 − ½(‖Tr_iC‖² +
‖Tr_{[3]∖i}C‖²)/‖C‖² + ¼A₃] = 3 − A₁/2 − A₂/2 + 3A₃/4. G ≥ 0 by EP₂ applied to the three bipartitions (copy i |
other two), each with the two copies grouped into one factor of dimension d². Put T = 2 − A₃ ≥ 0
(|Tr C|² ≤ ‖C‖₁² ≤ 2‖C‖²). Then, identically in (A₁, A₂, A₃),

    b₁ = 2 − A₁/2            = (2/3)E + (1/3)G + (1/6)T,
    b₂ = 11/4 − A₁ + A₂/4    = (5/3)E + (1/3)G + (1/24)T,
    b₃ = E.

(Check coefficient by coefficient: constants 2/3+1+1/3 = 2 and 5/3+1+1/12 = 11/4. A₁: −1/3−1/6 = −½ and
−5/6−1/6 = −1. A₂: 1/6−1/6 = 0 and 5/12−1/6 = ¼. A₃: −1/12+1/4−1/6 = 0 and −5/24+1/4−1/24 = 0.)
All b_j ≥ 0, and §1 gives M₃. ∎

Byproducts (proved, given EP₃). Σ_i‖Tr_iC‖² ≤ 4‖C‖² (b₁) and 3‖C‖² − Σ_i‖Tr_iC‖² + ¼Σ_{|J|=2}‖Tr_JC‖² ≥ ¼‖C‖²
(b₂), for every rank-2 C on three copies.

Equality: if q₃(t,C) = μ₃(t)‖C‖² for some t ∈ (0,½), then b₁ = b₂ = b₃ = 0, so E = G = T = 0. T = 0 forces C = λP
with P a rank-2 projector (|Tr C| = ‖C‖₁ = √2‖C‖_F). G = 0 forces equality in EP₂ across every cut (i | rest), and
E = 0 forces EP₃ equality. Combining this with Tomar's Theorem A (EP₂ equality cases) to show that C is the product
minimiser was not carried out.

Consistency with Wu–Zou's nonnormal zero (Prop. 8.1), C = E₀₁⊗E₀₁⊗I₂/√2: Lemma 2.2 gives
q₃(t,C) = 1·1·(2−4t)/2 = (1−2t)‖C‖² ≥ μ₃(t)‖C‖², strict for 0 < t < ½. M₃ is consistent there.

## 3. M_k is implied by EP_{≤k}: the margin is not an independent strengthening

The k = 3 proof is one instance of Tomar's profile LP (Sec. 9, Lemma 9.1): the rows are input inequalities on
grouped copies, averaged over placements. `plp.py` builds it with inputs I1 (|Tr X|² ≤ 2‖X‖², giving 0 ≤ a_j ≤ 2),
I2 (EP₂), I3 (Costa Rico Thm 2), EP₃, and EP_m (4 ≤ m ≤ k) on grouped systems.

**Theorem (proved, exact certificates, 3 ≤ k ≤ 7).** For 3 ≤ k ≤ 7, every b_j^{(k)} with 1 ≤ j ≤ k−1 is a
nonnegative rational combination of grouped EP_m rows (2 ≤ m ≤ k, groups covering all k copies) and 2 − a_k. Hence
EP_2, …, EP_k (with arbitrary local dimensions on the groups) imply M_k. All 20 certificates are in `exact_cert.log`.
Each was solved exactly with sympy, and each has nonnegative multipliers and zero residual. Examples:
- k = 4, b₁: (10/21)·2EP₂(1,3) + (8/7)·EP₃(1,1,2) + (4/21)·EP₄ + (3/28)(2 − a₄).
- k = 4, b₃: (2/21)·2EP₂(1,3) + (10/7)·EP₃(1,1,2) + (47/21)·EP₄ + (1/112)(2 − a₄).

Consequences:
- **M₄(d) ⟺ EP₄(d) for every d (proved).** The k = 4 certificates use only EP₄ on (d,d,d,d), EP₃ on (d,d,d²), EP₂ on
  (d,d³) and I1; EP₂ and EP₃ are known for every d. In particular M₄(3) ⟺ EP₄(3).
- For k = 5, M₅(d) ⟸ EP₅(d) ∧ EP₄(d²). For k = 6 and 7, the certificates also use EP_{k−1} and EP_{k−2} on grouped
  systems.
- **The margin carries no leverage for the induction.** M_{k−1} for all local dimensions is implied by
  EP_{≤k−1} for all local dimensions (k ≤ 8 here). So "M_{k−1} ⇒ M_k" is the same problem as
  "EP_{≤k−1} ⇒ EP_k" (all dims), and any proof of M_k contains a proof of EP_k.
- **Conjectured:** EP_{≤k} ⟹ M_k for every k (an analytic family of certificates was not found).

**Negative tests (numerical / LP).**
- Known inputs alone (I1–I3, EP₃, K's M₂(t) on a t-grid, and the now-proved M₃(t)) do **not** certify any b_j^{(4)}:
  b₁ reaches only 1.4894 against 1.5, and b₃ only 0 against 1/8 (`plp_k4_known.log`). So the profile LP cannot prove
  even the t → 0 part of M₄ (Σ_i‖Tr_iC‖² ≤ 5‖C‖²) without EP₄.
- Inductive rows (the Bernstein coefficients of M_{k−1} on groupings) plus EP_k certify the low b_j but not the top
  ones (k = 5: b₃, b₄ fail; k = 6: b₄, b₅ fail; `plp_ind.log`). The grouped EP_m rows are needed.
- t-local version: if EP_k(s′) for s′ ≤ s plus all known inputs implied M_k(s) at some s < ½, Tomar's critical zero
  would be excluded and EP_k would follow. The LP says no: at k = 4, the LP minimum of q₄(s) is 0 for s ≥ 0.4
  (`plp_local.log`). So the margin cannot exclude a first zero at t* < ½ by this route.

## 4. The lower coefficients b_j (numerical) and the cleanest unconditional piece

- **b_j ≥ 0 for all 1 ≤ j ≤ k−1, tight at the product (numerical).** Complex UV† minimisation (`b1_test.py`;
  logs `b1_d3k4.log`, `b1_d3k5.log`; other runs on screen): (d,k) = (2,3), (3,3), (2,4), (3,2) with 6–8 starts,
  (3,4) with 5 starts, (3,5) with 2 starts. Every minimum equals C(k−1,j)2^{−j} to 1e−14 and sits at the product
  profile.
- **B₁ (unconditional all-k form; conjectured, proved for k ≤ 3).** Σ_i‖Tr_iC‖² ≤ (k+1)‖C‖² for rank ≤ 2.
  - It follows from the plane inequality Σ_i λ_max(Tr_i P_V) ≤ k+1 for every plane V (Tr_i traces one copy).
    Reason: ‖Tr_iC‖² ≤ λ_max(Tr_i P_{ran C})‖C‖², by Tr_iC = 𝔽Z† with ‖𝔽‖²_op = λ_max(Tr_iP) and ‖Z‖_F = ‖C‖.
  - The plane inequality holds numerically: max = 4.0000 at (2,3) and (3,3), 5.0000 at (2,4) (`lmax_test.py`).
  - Equivalent form: λ₁+λ₂ of Σ_i I_i⊗|χ_i⟩⟨χ_i| is ≤ k+1 for unit χ_i on the other k−1 copies.
  - Exact 2-positivity form of B₁ (proved equivalence): for every pure Ψ on ℂ²⊗(ℂ^d)^{⊗k} with ρ_R = I₂,
    Σ_i ρ_{RA_i}⊗I ⪯ (k+1)·I.
  - Partial steps (proved). Write M_i = Gram((I⊗⟨χ_i|)f, (I⊗⟨χ_i|)g) for an orthonormal basis f, g of V. Then
    Tr M_i − 1 ≤ det M_i, because 1 − λ₁ − λ₂ + λ₁λ₂ ≥ 0. Also det M_i = ‖Π_i(f∧g)‖² with Π_i = P^a_{A_i}⊗|χ_iχ_i⟩⟨χ_iχ_i|.
    At k = 2 the Π_i are orthogonal, which re-proves K's ‖Tr₁C‖² + ‖Tr₂C‖² ≤ 3‖C‖² (= CRW eq. 32).
  - Dead ends (numerical). Σ_i det M_i reaches 4/3 at k = 3 and 1.5625 at (2,4) (`det_test.py`). λ₂(Σ_i G_i) ≤ 1 is
    false: it reaches 2 (`lam2_test.py`). The abstract block structure "‖V_i†V_j‖₁ ≤ 1" gives 4.15 > 4 (`gram_abs.py`).
    So the proof must use that χ_i is one vector on all the other copies.
- Literature checks. CRW Cor. 2 (p = γ = 2, r = 2) gives Σ_i ≤ (2n−1)‖M‖², and is about single-party marginals, so
  it does not reach B₁ for n ≥ 3. Wu–Zou Thm 1.1 with ‖X‖₁² ≤ 2‖X‖² gives the row 2 − S^{r₁} − S^{r₂} + S^{r₁+r₂},
  which is weaker than EP₂ (I2) in the LP. FHPV Thm A at r = 2 is exactly EP₂.

## 5. Status

- **Proved.**
  - The Bernstein decomposition (§1), the law-of-N form, and the 2-positivity form of B₁.
  - **M₃ for every d**, given EP₃ (§2), together with the two lower-coefficient inequalities.
  - **M₄(d) ⟺ EP₄(d)** for every d.
  - EP_{≤k} ⟹ M_k for k ≤ 7 (exact certificates).
- **Exact remaining gap.** The top Bernstein coefficient: b_k = q_k(½,C) ≥ 0, i.e. EP_k itself. Given EP_{≤k} the
  margin follows (k ≤ 7), so M_k adds nothing to the inductive hypothesis, and the critical-zero route cannot be
  closed by the margin (t-local test, §3). Secondary open items:
  - (i) An all-k analytic certificate for EP_{≤k} ⟹ M_k.
  - (ii) Unconditional B₁ for k ≥ 4 (Σ_i‖Tr_iC‖² ≤ (k+1)‖C‖²; numerical), via the plane inequality
    Σ_i λ_max(Tr_iP_V) ≤ k+1.

## Scripts (this folder)

- `mlib.py`: weighted partial-trace forms Σ_J w_{|J|}‖Tr_JC‖² on C = UV† (complex), with analytic gradient.
- `b1_test.py`: minimises each b_j over rank-2 C (logs `b1_d3k4.log`, `b1_d3k5.log`).
- `plp.py`: the profile LP (rows from inputs, groupings, and Lemma 9.1(b) lifts).
- `plp_k3.py`: the M₃ LP on a t-grid (log `plp_k3.log`).
- `plp_cert.py`: Bernstein objectives and LP duals.
- `exact_cert.py`: exact rational certificates for EP_{≤k} ⟹ b_j^{(k)} ≥ 0, k ≤ 7 (log `exact_cert.log`).
- `plp_epk.py`: LP with hypothetical EP_m inputs.
- `plp_k.py`: k = 4 with known inputs only (log `plp_k4_known.log`).
- `plp_ind.py`: inductive rows (log `plp_ind.log`).
- `plp_local.py`: the t-local test (log `plp_local.log`).
- `lmax_test.py`, `det_test.py`, `lam2_test.py`, `gram_abs.py`: the B₁ plane-inequality experiments.
