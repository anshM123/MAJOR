# Agent D: pure-state / shadow-inequality route to the isotropic skew endpoint

Target. For z = u + iv ∈ (ℂ³)^{⊗n} with zᵀz = 0 and |z| = 1,

    Q(z) = Σ_K (−1/2)^{n−|K|} ‖Im ρ_K‖² ≥ 0.

All scripts are in this folder. Identities were checked numerically to about 1e-15. "Exact" means rational arithmetic
(`fractions`/`sympy`). Nothing was committed.

## 1. Exact reformulations (proved; checked by `check_forms.py` and `check_qubit_form.py`)

Notation:
- X = 2F − I and Y = X^Γ = 2D − I are two-replica operators per site, with D = |Ω⟩⟨Ω|.
- E_0, E_1, E_2 are the O(3) isotypic projectors on ℂ³⊗ℂ³ (trace, antisymmetric, traceless symmetric).
- Λ = id − ½Tr(·)I.

**(1a) Tensor-power form.** For every z (no isotropy needed),

    2^{n+1} Q(z) = ⟨z⊗z| X^{⊗n} − Y^{⊗n} |z⊗z⟩,
    Q = ½(S_A − S_B),  S_A = Tr[P_z Λ^{⊗n}(P_z)],  S_B = Tr[P_z̄ Λ^{⊗n}(P_z)],

and Q = ¼ q_n(P_z − P_z̄). On sector τ ∈ {0,1,2}^n (only #1 even survives on z⊗z), X^{⊗n} − Y^{⊗n} has the eigenvalue

    λ_τ = 3^{#1} − (−1)^{#2} 5^{#0}.

Isotropy is exactly e_{0^n} = 0, where e_τ := ⟨zz|E_τ|zz⟩.

**(1b) Sector-length form.** Let p_ρ := ‖Π_ρ(|z⟩⟨z|)‖² ≥ 0, where Π_ρ projects each site's operator onto j_{ρ_s}
(real basis). Then

    Q = Σ_{ρ: #1(ρ) odd} (−½)^{#0(ρ)} p_ρ.

The pure-state (replica-swap) identity is p = M^{⊗n}p, and the z⊗z block is e = N^{⊗n}p, with

    M = [[1/3,1/3,1/3],[1,1/2,−1/2],[5/3,−5/6,1/6]],
    N = [[1/3,−1/3,1/3],[1,−1/2,−1/2],[5/3,5/6,1/6]],   M² = I.

Moreover ⟨z z̄|E_τ|z z̄⟩ = (M^{⊗n}p)_τ = p_τ. So the z⊗z̄-block positivity is exactly p ≥ 0.

**(1c) Spinor (2n-qubit) form (new).** Embed ℂ³ = Sym²ℂ² by the magic basis. Conjugation of ℂ³ becomes the spin flip
σ_y^{⊗2n}K. Let s_T = Σ_{supp P = T} ⟨P⟩² be the Pauli sector lengths of the lift, with T ⊆ [2n]. Then, for every unit z,

    Q(z) = 4^{−n} Σ_{T: |T| odd} (−1)^{#∅(T)} s_T,     |zᵀz|² = 4^{−n} Σ_T (−1)^{|T|} s_T,

where #∅(T) is the number of sites (qubit pairs) that T misses. Under isotropy Σ_{|T| odd} s_T = 4^n/2, so

    Q ≥ 0  ⇔  Σ_{|T| odd, #∅(T) odd} s_T ≤ 4^n/4.

The mechanism is Im ρ_K ↔ the spin-flip-odd part of ρ̃_K, since the reduction map acts on Paulis as (−1)^{wt}. On qubit
sites B_K is a Möbius transform of purities; on qutrits it is a genuinely new variable.

**(1d) Product law (the (Q⁺, Q⁻) pair).** Put Q^± = ½(S_A ± S_B), where Q⁺ = ¼q(P_z + P_z̄) is the real-projector
endpoint on span{u, v}. S_A and S_B are multiplicative on tensor products, so

    Q⁻(x⊗y) = Q⁻_x Q⁺_y + Q⁺_x Q⁻_y,    Q⁺(x⊗y) = Q⁺_x Q⁺_y + Q⁻_x Q⁻_y.

- Equivalently, r = S_B/S_A is multiplicative, and the union of both endpoints at all n is "|r| ≤ 1".
- Appending an isotropic site flips r ↦ −r. This is agent A's dilation, in one line.
- Zeros of block products: each block needs |r_b| = 1, with an even number of blocks having r_b = −1.
  - r = −1 blocks are projector-endpoint zeros: an isotropic site, and the isotropic odd GHZ (|0^m⟩ + i|1^m⟩)/√2.
  - r = +1 blocks are real-up-to-phase blocks.
- B's GHZ-plane zero is exactly w ⊗ (|0^m⟩ + i|1^m⟩)/√2 with w = (e₀ + ie₁)/√2: two r = −1 blocks.
- This is the Δ⊗id structure: the jointly tensor-stable statement is the pair |S_B| ≤ S_A, not Q⁻ ≥ 0 alone.

## 2. Route (a): shadow/tensor-power identities

**Proved, n = 2 (a pure shadow identity, shorter than A's proof).** For every z ∈ (ℂ³)^{⊗2},

    Q_2(z) = ¾(e_02 + e_20) + e_11 − ⅓|zᵀz|²,

so Q_2 ≥ 0 on isotropic z. This is (1a) with λ = 6, 6, 8, 0 on the sectors 02, 20, 11, 22: X^{⊗2} − Y^{⊗2} is PSD on
Sym² ∩ (Ω^{⊗2})^⊥. Equality holds iff e lives on (2,2), i.e. z = z₁⊗z₂ with both factors isotropic.

**Breaks at n = 3 at operator level.** λ_τ = 1 − 5 = −4 on the permutations of (0,2,2). In general
min λ = 1 − 5^{n−2}, on τ with two j2 sites and the rest j0. No operator of the form X^{⊗n} (or any operator) that is
PSD on the symmetric subspace and agrees with Q modulo zᵀz = 0 exists for n ≥ 3, unless the z⊗z̄ block and the
identities are added. That makes it route (c).

## 3. Route (c): weight-enumerator / shadow LP (`sector_lp.py`, `lp_ablation.py`, `exact_cert.py`)

**Equivalence (proved).** All of the following are linear in (p, e) and are exactly the constraints of one LP:
- Rains shadow inequalities, quantum MacWilliams identities, purity symmetry A_K = A_{K^c} and its cross version
  ⟨zz|D_K F_L|zz⟩ = ⟨zz|D_K F_{[n]∖(K∪L)}|zz⟩;
- B_K ≤ A_K, purity bounds, and Schmidt-rank bounds of the form A_K ≥ 3^{−min};
- every other two-copy relation, on z⊗z or on z⊗z̄.

The LP is: p ≥ 0, e = N^{⊗n}p ≥ 0, p = M^{⊗n}p, Σp = 1, e_{0^n} = 0. The O(3)^n twirl reduces any PSD Gram to
nonnegative E_τ weights, and the isotropy ideal only frees e_{0^n}. So this LP is agent A's "SOS modulo isotropy"
LP. My S_n-symmetrised values are exactly half of A's margins (normalisation).

**Results.**

| n | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|
| LP min of Q | 0 | 0 | −127/1264 | −95/1152 | −0.1356 | −0.1397 | −0.1484 | −0.1727 | −0.1741 |

- The values at n = 4 and n = 5 are exact rational pseudo-enumerators. They satisfy every relation exactly
  (`exact_cert.py`).
- At n = 4 the e-mass of the witness sits on the compositions (0,0,4), (0,2,2), (2,0,2) and (2,2,0). Its largest part
  (0.53) is the e-vector of the zero w^{⊗4}.

**Proved, n = 3 (explicit two-copy certificate).** Exact LP dual, checked numerically on random z. For every z,

    Q_3(z) = ½ Σ_{perm(1,1,2)} e_τ + ½ Σ_{perm(0,1,1)} e_τ + (9/8) Σ_{perm(0,0,2)} e_τ + p_{111} − ¼|zᵀz|².

Every term except the last is ≥ 0, so Q_3 ≥ 0 on isotropic z. Ablation (`lp_ablation.py`):
- n = 2 needs only the z⊗z block;
- n = 3 needs both blocks: dropping either gives −1/8 or −1/4;
- the constraints of A's n = 2 argument (I_K ∈ [0, A_K/2], A_K = A_{K^c} ≤ 1) give −1/4 at n = 3.

**Why it breaks: the corner.**
- For even n the zero w^{⊗n} has p_ρ > 0 for every ρ, since per site p(w) = (1/3, 1/2, 1/6). By complementary
  slackness, every two-copy certificate puts zero weight on the whole z⊗z̄ block.
- The zeros w_A ⊗ x_{A^c} (|A| even ≥ 2, x real) force zero weight on every e_τ with τ ∈ {0,2}^n and #2 ≥ 2.
- The GHZ zeros remove more sectors.
- What is left cannot represent Q, from n = 4 on.
- So the LP of (c) is dead from n = 4. Adding three-replica (HESG-type cubic) shadows is a fixed-degree relaxation,
  which is Barrier 1. It was not tested.

## 4. Route (b): induction over the subset lattice

- **Cross-marginal symmetry.** There is no B_K = B_{K^c}. B_K = ‖Z_KᵀZ_K‖² and B_{K^c} = ‖Z_K Z_Kᵀ‖² differ; for
  example Z = [[1, i], [0, 0]] gives 4 against 0. The only exact symmetry is the generalised Schmidt one above, and it
  is already in the LP. So (b) ⊆ (c): one-cut pairing dies at n = 3, and the multi-cut version dies at n = 4.
- **Inductive cuts (Barrier 3 test; `fastcut.py`, `merge_cuts.py`; cut formula checked against Monte Carlo by
  `test_cut.py`).**
  - I added to the n = 4 LP every constraint EP_3 gives on merged and filtered vectors:
    Q^∓_3((G₁⊗G₂⊗V)z) ≥ 0 for all complex 3×3 G_s and all V: ℂ⁹ → ℂ³. This includes slices V = I ⊗ φ^† (A's EB
    blocks) and both signs.
  - These are non-SOS, because Vz is not isotropic.
  - At the exact witness p*, 24 local searches give a least normalised cut of +4·10⁻⁸ (that is, 0, attained by real
    images). So **no merge/filter consequence of EP_3 cuts off the n = 4 obstruction**: the LP value stays −127/1264.
- **Schmidt/Hadamard form.** Along a cut, 4Q = Tr[(D_s(α−α′)D_s)(β+β′)ᵀ] + Tr[(D_s(α+α′)D_s)(β−β′)ᵀ].
  - α ∓ α′ and β ∓ β′ are the q-forms of Im/Re on span{a_k a_l^†}.
  - This closes if the forms are PSD. The induction only gives positivity on rank-two inputs, so this is the
    2-positivity-of-tensor-products question (Barrier 2).

## 5. Status

- **Proved:**
  - the identities in §1, for every n;
  - Q_2 ≥ 0 and Q_3 ≥ 0 on isotropic z, by explicit two-copy certificates (§2, §3);
  - no two-copy shadow/enumerator certificate exists for n = 4, 5 (exact witnesses);
  - floating-point evidence that none exists for 6 ≤ n ≤ 10.
- **Not proved:** any n ≥ 4.
- **Where every route breaks:**
  - (a) at n = 3 (operator-level);
  - (a) + (c) at n = 4 (the exact witness, forced by the zeros w^{⊗n}, w_A⊗x and GHZ);
  - (b) at n = 3 as a one-cut argument, and at n = 4 even with all EP_3-merge cuts.
- **Barrier check.** The n = 2, 3 certificates are fixed-degree SOS and use the tensor-power weights only through λ_τ,
  so they are subject to Barrier 1, which is exactly where they stop. A route that could work must use more than two
  replicas with degree growing in n, for example the rank bound rank(Z_KᵀZ_K) ≤ 3^{|K|}. That rank bound is only a
  candidate: I did not check that the n = 4 witness violates it.

## Scripts

`lib.py`, `check_forms.py`, `check_qubit_form.py`, `sector_lp.py`, `inspect_lp4.py`, `lp_ablation.py`,
`exact_cert.py`, `check_small_n.py`, `merge_lp.py` (slow reference), `fastcut.py`, `test_cut.py`, `test_fastcut.py`,
`merge_cuts.py`.
