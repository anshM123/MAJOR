# Agent CR: the cross-ratio reformulation of the endpoint

Target: the reformulation in §1 of `whole-problem-routes/README.md` (WPR below; repo = the user's clone
`/home/user/anshm123/werner-npt-research`, read only). Labels: **proved** (argument written here, or cited with its
location), **exact** (identity or rational value, checked by script), **numerical** (floating-point optimisation; "no
violation" means none found), **conjectured**. Nothing here was committed. Scripts are in this folder, logs next to them.

**Bottom line.**
- The exact target is "growth rate 1": Γ_n ≤ 1 for every n.
- No weaker growth statement exists.
- By Fekete, the growth rate γ = lim Γ_n^{1/n} is either 1 (and then Γ_n ≤ 1 for all n, i.e. EP) or > 1.
- So every subexponential bound is equivalent to EP, and so is any doubling inequality Γ_{2n} ≤ K·Γ_n, for any
  constant K (Proposition 2).
- Proved: Γ_n = 1 for n ≤ 4, and γ ∈ [1, 2]. No finite computation can push the upper bound on γ below 2 without a
  new inequality that compares different numbers of copies (§3.1).
- Numerical:
  - Γ_n = 1 for n ≤ 6 (our searches; ≤ 11 from the repo's searches);
  - the n = ∞ transfer-operator test is ≤ 1 for bond dimension D ≤ 3;
  - on the strongly balanced class, which Corollary F actually uses, sup|r| stays far below 1 up to n = 7
    (0.2, 0.418, 0.319, 0.473, 0.521 for n = 3, …, 7).

---------------------------------------------------------------------------------------------------------------

## 0. What the notes already rule out (read before §1–4; nothing below re-derives these)

**Already known about the cross ratio itself.**
- Fusion and multiplicativity: WPR §1, Proposition F and Corollary F (README lines 48–66). The free bound Γ_n ≤ 2^n
  is at lines 67–68.
- r = S_B/S_A is multiplicative over all tensor products, not only on isotropic planes:
  - agent D, `agentD/D.md` §1(d);
  - appending an isotropic site flips r ↦ −r;
  - zeros of block products need |r_b| = 1 on every block.
- The (p, e) two-replica LP for Q⁻ = ¼q(P_z − P_z̄) is exact at n = 2, 3 and dies at n = 4 (exact witness −127/1264).
  This is `agentD/D.md` §2–3.
- EP_{n−1} gives Q^±_{n−1}(x) ≥ 0 for non-isotropic x, because P_x ± P_x̄ has rank two (`agentH/H.md` §1). Slice
  localizers built on this do not move the three-replica SDP at n = 5 (same section).

**Growth and Fekete arguments of the same shape (so the dichotomy in §1 is not new in spirit).**
- Crossed Cauchy–Schwarz ratio ρ_N: ρ_{2N} ≥ ρ_N², and EP ⟺ sup_N ρ_N < ∞.
  - Repo: `support-and-projector-notes/NOTES.md` Proposition 5 and Corollary 6 (lines 225–255); OBSTRUCTIONS.md,
    Equivalent forms item 4 (line 21).
  - WORKING_NOTES.md entries 441–444 (lines 6364, 6392–6400): Fekete, and the sufficient step
    √ρ_{N+1} ≤ √ρ_N + c.
- Peeling one copy (OBSTRUCTIONS item 5, line 23; WORKING_NOTES 444, Lemma E):
  - a crossed bound with any constant c is equivalent to EP;
  - the sharp version for W_N ⊗ P^A is false at N = 0.
- "A vanishing additive error is not a weaker target" (OBSTRUCTIONS line 435), and WPR §2 (lines 70–89). Monotone
  minima and GHZ padding make μ_N ≥ −ε_N, ε_N → 0, equivalent to EP.

**Tools already shown to fail on this or an equivalent form.**
- Log-concavity / Cauchy–Schwarz in the swap geometry: ‖u⊗v‖²_K ≥ ‖u⊗u‖_K‖v⊗v‖_K fails at two and three copies
  (−1/4, −1/8; OBSTRUCTIONS line 428, the latest commit cdbaf89). Not repeated here.
- Bidegree-(2,2) sums of squares modulo xᵀx = 0, i.e. A^{⊗n} − B^{⊗n} ⪰ 0 on Sym² ⊖ Ω̂^{⊗n}: true at n = 2, false
  from n = 3 (OBSTRUCTIONS line 415; `agentD/D.md` §2). A certificate must use that z⊗z has rank one.
- Plücker-quadric certificates fail at every n ≥ 2 (OBSTRUCTIONS line 399).
- Degree-four SOS fails at every n ≥ 3 (OBSTRUCTIONS "Degree-four sums of squares").
- Two-replica and enumerator LPs:
  - fail by n = 3–4 for general planes (OBSTRUCTIONS line 693; D §3);
  - for balanced projectors they work for n ≤ 8 and fail at n = 9 (`support-and-projector-notes/NOTES.md`
    Proposition 19, lines 690–720).
- Complex continuation: the cross ratio continued to complex t is also multiplicative, and |X/D| ≤ 1 fails on the
  complex disk from four copies on (1.62 at |t| = 0.499). So no Lee–Yang / zero-free argument (OBSTRUCTIONS
  line 724). Fixed zero-free disks fail even on balanced projectors (OBSTRUCTIONS "Zero-free disks").
- Transfer matrices: the spectral inequality (SG) for matrix-product families is equivalent to EP, but only with
  unbounded bond dimension, via clock-sector markers (OBSTRUCTIONS line 339). The map-route analogue is at line 792.
  §3.3 below is the special case of (SG) adapted to r.
- The three barriers (OBSTRUCTIONS lines 48–62):
  - no fixed-level decomposable certificate;
  - nothing that also bounds Δ ⊗ id (cb-norm 17/15);
  - no finite set of building blocks.
- Theorem R1 (`agentR/R.md` §2.2): no linear certificate in the law of the Ω-measurement record other than EP_k
  itself.
- `agentH/H.md` Propositions Z and M: inductive multipliers need degree ≥ 4.
- `agentG/G.md` §3, §5: product-law recursions and black-box recursions fail.
- `agentJ/J.md` Proposition N1: convex closure with a bounded open site fails.
- WORKING_NOTES 278 (line 5320), the alignment Cauchy–Schwarz route: the inequality is tight on large zero sets, so
  lossy steps fail. This is the reason the unconstrained Γ_n is saturated (§2).

---------------------------------------------------------------------------------------------------------------

## 1. The exact statement

**Definitions (WPR §1, lines 40–46; D §1(a)).** On two replicas of each copy put A = I − F/2 and B = Ω − I/2 (F the
swap, Ω = Σ_{ij}|ii⟩⟨jj|). Both are diagonal in (Ω̂, sym₀, anti): A = (½, ½, 3/2) and B = (5/2, −½, −½). For any
unit z ∈ (ℂ³)^{⊗n}:

    Δ(z) = 4⟨z⊗z|A^{⊗n}|z⊗z⟩ = 4 q_n(zz*),
    ε(z) = 4⟨z⊗z|B^{⊗n}|z⊗z⟩ = 4 b_n(zz*, z̄zᵀ)  (real),
    r(z) = ε(z)/Δ(z).

In marginal form (exact, `check_balanced.py` item 1), with ρ_K = Tr_{K^c} zz*, p_K = Tr ρ_K²,
t_K = Tr ρ_Kρ̄_K = ‖Re ρ_K‖² − ‖Im ρ_K‖² ∈ [0, p_K] and w_K = (−½)^{n−|K|}:

    Δ/4 = Σ_K w_K p_K,   ε/4 = Σ_K w_K t_K,   (Δ ± ε)/8 = Σ_K w_K ‖Re ρ_K‖², Σ_K w_K ‖Im ρ_K‖².

The last two are D's Q⁺ and Q⁻ (`agentD/D.md` §1). Δ ≥ 4·2^{−n} > 0 (the least eigenvalue of A^{⊗n} is 2^{−n}).
For real orthonormal (u, v) and z = (u + iv)/√2, these are the Δ_n and ε_n of WPR §1. In that case
q_n(uuᵀ + vvᵀ) = (Δ + ε)/2 and q_n(uvᵀ − vuᵀ) = (Δ − ε)/2.

**Fusion and multiplicativity (WPR Proposition F; D §1(d)).** Δ(z₁⊗z₂) = Δ(z₁)Δ(z₂)/4 and ε(z₁⊗z₂) = ε(z₁)ε(z₂)/4, so
r(z₁⊗z₂) = r(z₁) r(z₂), for arbitrary z₁, z₂. Fusion of real planes is the special case where both factors are
isotropic. In that case z₁⊗z₂ is isotropic too, and it is balanced if both factors are. Checked exactly on random
inputs in `check_lib.py`.

**Proposition 1 (all vectors, not only isotropic ones; proved; the observation is H §1 and D §1(d)).** EP_n implies
|r(z)| ≤ 1 for every z ∈ (ℂ³)^{⊗n}.
*Proof.* P_z = zz* and P_z̄ = z̄zᵀ are Hermitian. So C = P_z + αP_z̄ (α real) is Hermitian of rank ≤ 2, and

    q_n(C) = (Δ/4)(1 + α²) + αε/2

(checked in `check_lib.py`). Taking α = ±1 gives Δ ± ε ≥ 0. ∎

Since C is Hermitian, the four-copy Hermitian theorem applies (`four-replica-notes/FOUR_COPY_THEOREMS.md`,
Theorem 3).

Define three suprema over unit vectors on n copies:
- Γ̃_n = max |r(z)| over all z;
- Γ^iso_n = max over isotropic z (zᵀz = 0, i.e. real planes);
- Γ_n = sup over real planes with balanced range (WPR's Γ_n).

Then Γ_n ≤ Γ^iso_n ≤ Γ̃_n. All three are maxima of continuous functions on compact sets, because Δ is bounded below.

**Proposition 2 (Fekete dichotomy and the weakest sufficient forms; proved).**
(a) Each of the three sequences is supermultiplicative: Γ_{m+n} ≥ Γ_mΓ_n, by fusion.
  - For Γ_n this holds on n ≥ 3; strongly balanced vectors first exist at n = 3 (§4).
  - Γ̃_n and Γ^iso_n are ≥ 1 and nondecreasing in n. Padding by a real unit vector e has r(e) = 1, and z⊗e stays
    isotropic when z is.
  - Hence γ̃ := lim Γ̃_n^{1/n} = sup_n Γ̃_n^{1/n} ∈ [1, 2] exists. The upper bound is part (d).
(b) The following are equivalent:
  - EP for every n;
  - Γ̃_n ≤ 1 for all n;
  - Γ^iso_n ≤ 1 for all n;
  - Γ_n ≤ 1 for all odd n;
  - γ̃ = 1;
  - sup_n Γ̃_n < ∞;
  - Γ̃_n = e^{o(n)} along some unbounded sequence;
  - (doubling) there are constants K_n = e^{o(n)} with Γ̃_{2n} ≤ K_n Γ̃_n for all n; the case K_n ≡ K is the
    simplest;
  - (additive step) Γ̃_{n+1} ≤ Γ̃_n + c for one constant c.
  Each of these can be replaced by the same statement for Γ^iso.
(c) If any of them fails, then Γ^iso_n ≥ R^{⌊n/m⌋} for some R > 1 and m. So the dichotomy is "≤ 1 for every n" versus
    "exponential growth". The problem is exactly growth rate 1. No weaker growth target exists.
(d) The free bounds, with μ_n = min{q_n(C) : rank C ≤ 2, ‖C‖ = 1} ∈ [−½, 0] (WPR Proposition P):
  - Γ^iso_n ≤ 1 + 2^n|μ_n| ≤ 1 + 2^{n−1};
  - Γ̃_n ≤ 1 + 2^{n+1}|μ_n| ≤ 1 + 2^n.
  In particular γ̃ ≤ 2.

*Proof.*
- (a) Fusion, plus r(e) = 1 for real e. For real z the forms agree term by term: t_K = p_K, since ρ_K is real when z
  is real.
- (b) EP ⇒ Γ̃ ≤ 1: Proposition 1.
- Γ_n ≤ 1 at odd n ⇒ EP: q_N(P) = (Δ + ε)/2 ≥ 0 on balanced real projectors at odd N. By
  `real-balanced-reduction/README.md` together with `support-and-projector-notes/` Theorem 14″ and Proposition 4′,
  this is the whole endpoint (WPR lines 5–7).
- Γ_n ≤ Γ^iso_n ≤ Γ̃_n gives the rest of the first block.
- Boundedness ⇒ γ̃ = 1 ⇒ Γ̃_n ≤ γ̃^n = 1, by Fekete (log Γ̃ is superadditive).
- Doubling: supermultiplicativity gives Γ̃_n² ≤ Γ̃_{2n} ≤ K_nΓ̃_n, so Γ̃_n ≤ K_n = e^{o(n)}.
- Additive step: Γ̃_n ≤ 1 + cn.
- (c) A plane with |r| = R > 1 on m copies, fused k times and padded with real copies.
- (d) Write ‖P_z ± P_z̄‖² = 2 ± 2|zᵀz|² ≤ 4 (equal to 2 if z is isotropic), so q_n(P_z ± P_z̄) ≥ 4μ_n (resp. 2μ_n).
  Then (Δ ± ε)/2 ≥ 4μ_n, so |ε| ≤ Δ + 8|μ_n|. Use Δ ≥ 2^{2−n}. ∎

**Remark (how §1 relates to §2 of WPR; proved).** By (d), the cross-ratio route follows from |μ_n| ≤ 2^{−n}e^{o(n)}.
That is an exponentially small additive error, whereas the padding route of WPR §2 needs only μ_N → 0. Both are
equivalent to EP. As targets measured against their trivial bounds:
- the padding route asks to improve |μ| ≤ ½ to o(1);
- the cross-ratio route asks to improve the free rate 2 to 1.

A bound γ̃ ≤ c with 1 < c < 2 would prove nothing, unless a failure of EP forced γ̃ = 2. Nothing in the notes gives
that. The amplification of `support-and-projector-notes/` Proposition 5 produces rate 2·B^{1/(2n)} < 2 from a witness
with Gram entry B < 1.

**Lemma 3 (products of critical points; proved).** Let G^M_z = (id ⊗ ⟨z|)M^{⊗n}|z⊗z⟩, so that d⟨zz|M|zz⟩ =
2Re⟨G^M_z, dz⟩ (A and B are replica-symmetric). On ℂ^N∖0, r is homogeneous of degree 0. Hence z is a critical point of
r on the sphere iff G^B_z = r(z)G^A_z. Since G^M_{x⊗y} = G^M_x ⊗ G^M_y, if x and y are critical then so is x⊗y, with
value r(x)r(y). So a critical point with |r| = R > 1 would generate critical points with |r| = R^k at every multiple of
its size.

Products of local maxima need not be local maxima, because the Hessian at x⊗y has entangled directions. This is the
only place where growth beyond the product rate can come from.

---------------------------------------------------------------------------------------------------------------

## 2. Best available bounds

| n | Γ̃_n (all z) | status | source |
|---|---|---|---|
| 1 | 1 | proved | one-copy q₁ ≥ 0; equality at real e (r = 1) and at isotropic (e₀ + ie₁)/√2 (r = −1) |
| 2 | 1 | proved | EP₂ (four groups, WORKING_NOTES "Literature status") + Proposition 1 |
| 3 | 1 | proved | Wu–Zou normal/Hermitian case at n = 3, or Tomar's EP₃ (STATUS.md) |
| 4 | 1 | proved, computer-assisted | `four-replica-notes/FOUR_COPY_THEOREMS.md` Theorem 3 (every Hermitian rank-two C), since P_z + αP_z̄ is Hermitian (Proposition 1) |
| 5, 6 | 1 | numerical | `search_ratio.py` (free and near-product starts, both signs), `search_n2_4.log`, `search_free_n5_6.log`: every run ends at exactly 1.000000000000 |
| ≤ 11 | 1 | numerical | top README line 18 (min q_n = 0 at d = 3 for n ≤ 11); EP_n ⇒ Γ̃_n ≤ 1 |
| ∞ | γ̃ ∈ [1, 2] | proved | Proposition 2 |

Notes on the table:
- Γ^iso_n = 1 for every n as well, by padding a one-copy isotropic vector (r = −1).
- Literature status of n = 4: STATUS.md lists EP₄ as open in the published literature. The Hermitian four-copy
  theorem is the repo's own, computer-assisted, and internally refereed. That is all Γ̃₄ ≤ 1 needs.

**Why finite-n data cannot bound γ̃ from above.** Supermultiplicativity gives γ̃ ≥ Γ̃_m^{1/m} from any finite
computation, so finite data give lower bounds. An upper bound needs an inequality between different n (§3.1). The
unconstrained maxima are saturated at every n by trivial zeros (real vectors, isotropic product vectors). So "Γ̃_n = 1
for n ≤ n₀" does not even give a margin that could be propagated. This is why the restricted classes below carry more
information.

**Transfer operator, n = ∞ (Proposition 4 below).** sup ρ(E_B)/ρ(E_A) over translation-invariant MPS:

| bond dimension D | result | log |
|---|---|---|
| 1, 2 | 1.0000000000 (15 starts each) | `mps_D1_3.log` |
| 3 | 0.9999999691 → 1 (2 random starts, 120 iterations; the near-real and near-isotropic starts were still running at write-up) | `mps_D3.log` |

Status: numerical. Every run increases monotonically to 1, which is attained at real tensors.

**Strongly balanced class (§4).** Γ_n = sup |r| over real planes with balanced range:

| n | max r | min r | Γ_n | status |
|---|---|---|---|---|
| 3 | 1/5 | 1/5 | 1/5 | proved (Proposition 6: r ≡ 1/5 on the whole class) |
| 4 | 0.41818 | 0.03920 | 0.41818 | numerical; proved ≤ 67/83, and min r ≥ −5/19 (Proposition 6) |
| 5 | 0.31915 (= 15/47 to 12 digits) | −0.20678 | 0.31915 | numerical; q₅(P) ≥ 5/8 proved (Proposition 19 of the repo; reproved in Proposition 6) |
| 6 | 0.47312 | −0.17351 | 0.47312 | numerical (4 starts) |
| 7 | 0.520958083832 (= 87/167 to 12 digits) | −0.30971 | 0.52096 | numerical (4 starts; all four + runs give the same value) |

Logs: `search_bal_n2_5.log`, `search_bal_n6.log`, `search_bal_n7.log`. In every run the penalty ends below 1e−9.

Notes on this table:
- These n ≤ 7 values are far below 1. The odd-n maxima 1/5, 15/47, 87/167 (n = 3, 5, 7) grow slowly. The minima
  −0.207 (n = 5) and −0.310 (n = 7) are on the projector side, which is the side the odd-N reduction uses.
- EP needs Γ_N ≤ 1 at every odd N. If EP holds, we expect Γ_N → 1 as N → ∞ (conjectured). The balancing
  construction of `real-balanced-reduction/` carries approximate zeros into the class with a uniform error, so the
  class cannot keep a uniform margin. We did not compute its rate.
- Γ_n is not monotone in n (0.418 at n = 4, 0.319 at n = 5). Fusion and real-GHZ padding give Γ_{n+r} ≥ Γ_n for every
  r ≥ 2 (g_r is real, so r(z⊗g_r) = r(z), and z⊗g_r stays strongly balanced). They do not order consecutive n.

---------------------------------------------------------------------------------------------------------------

## 3. Attack

### 3.1 Fekete and submultiplicativity

- Supermultiplicativity is all that fusion gives, and it yields only lower bounds on γ̃.
- An upper bound needs a submultiplicative majorant: Φ_n ≥ Γ̃_n with Φ_{m+n} ≤ Φ_mΦ_n.
- Such a Φ gives γ̃ ≤ Φ₁. So it proves EP if and only if Φ₁ = 1, and then Φ_n = Γ̃_n = 1 for every n. A
  submultiplicative majorant that is exact at one copy is therefore the theorem itself.
- The natural tensor-stable relaxations are far from exact at one copy.
  - Dropping rank one entirely: sup over symmetric two-replica w of |⟨w|B^{⊗n}|w⟩|/⟨w|A^{⊗n}|w⟩ is 5^n. This is
    the Ω̂^{⊗n} sector, where |b|/a = 5 per copy.
  - Imposing isotropy, w ⊥ Ω̂^{⊗n}, still leaves 5^{n−1}. Isotropy is not even tensor-stable as a constraint, and
    rank one is what a proof must use (OBSTRUCTIONS line 415).
  - The rank-one sup itself is ≤ 1 + 2^n (Proposition 2(d)).
- So between rate 5 (spectral) and rate 2 (free) there is no submultiplicative relaxation, and from 2 to 1 the
  problem is EP.
- This is Barrier 2 (OBSTRUCTIONS lines 48–62) in cross-ratio form. A submultiplicative majorant of a supremum over
  entangled vectors is a norm of a tensor power, and it must be exactly 1 on the Werner factor.

### 3.2 Compactness at fixed n

- At fixed n, Γ̃_n, Γ^iso_n and Γ_n are attained.
- The maximisers of Γ̃_n are zeros of q(P_z ± P_z̄). Lemma 3 shows that they form a tensor-closed family of critical
  points, with abundant trivial members:
  - every real z (r = 1);
  - isotropic products;
  - D's block products.
- The second-order structure at those zeros is covered elsewhere:
  - `support-and-projector-notes/` Section 8 shows that EP_n ⟺ every rank-two zero is a critical point;
  - agent K (`agentK/K.md` Theorem K1) gives exact tangent families at zeros.
- Compactness therefore gives existence of maximisers but no margin. There is no gap at fixed n to propagate, except
  on restricted classes such as the balanced one, where §4 does give gaps.

### 3.3 Transfer operator

**Proposition 4 (proved).** For A_i ∈ M_D(ℂ), i = 1, 2, 3, let z_n(i₁…i_n) = Tr(A_{i₁}⋯A_{i_n}) and

    E_M = Σ M_{(ii′),(jj′)} Ā_i⊗Ā_{i′}⊗A_j⊗A_{j′}     (M = A or B, a D⁴ × D⁴ matrix).

Then, for the unnormalised z_n, ⟨z_nz_n|M^{⊗n}|z_nz_n⟩ = Tr E_M^n (checked in `check_lib.py` for D ≤ 3, n ≤ 4).
So r(z_n) = Tr E_B^n / Tr E_A^n whenever z_n ≠ 0. Two consequences:

    γ̃ ≥ ρ(E_B)/ρ(E_A),   and   EP for all n ⇒ ρ(E_B) ≤ ρ(E_A) for every D and every tensor.

*Proof.*
- For every matrix E, limsup_n |Tr E^n|^{1/n} = ρ(E). The generating function Σ_n Tr(E^n)x^n = Σ_λ m_λλx/(1 − λx)
  has a pole at every 1/λ, with residue given by the positive multiplicity m_λ, so the poles cannot cancel.
- Tr E_A^n ≤ D⁴‖E_A^n‖ ≤ C n^{D⁴}ρ(E_A)^n.
- When z_n = 0 both traces vanish. Otherwise |Tr E_B^n| ≤ Γ̃_n Tr E_A^n ≤ Cn^{D⁴}Γ̃_n ρ(E_A)^n.
- Take n-th roots along a subsequence realising the limsup. ∎

Remarks:
- E_A is the transfer matrix of a completely positive map, since A > 0, so ρ(E_A) is a Perron eigenvalue.
- This is the r-version of the spectral inequality (SG) of OBSTRUCTIONS line 339, in the special case C₀ = P_z,
  C₁ = P_z̄. The converse (all D ⇒ EP) holds trivially for block MPS: a single vector on m copies is a bond-1 MPS on
  blocks of m. For single-qutrit sites the converse needs the marker construction of that entry. That construction
  uses different letters on the range and co-range legs, and here those legs coincide, so we do not claim the
  converse for single sites.
- Numerics: the maximum is exactly 1 for D ≤ 3 (§2 table). The test is asymptotic in n but low in entanglement, so it
  is evidence of the same kind as the tensor-network searches to 64 copies (OBSTRUCTIONS "What remains").

### 3.4 Convexity and log-concavity

- log|r| is exactly additive under fusion, so there is no convexity gain along the tower.
- The log-concavity attempt (rectangle inequality) fails at n = 2, 3 (OBSTRUCTIONS line 428). We did not repeat it.
- Along the sector distribution (D's e_τ), Δ and ε are linear, so Γ̃_n is a linear-fractional programme over the
  convex hull of {e(z⊗z)}. Its extreme structure is the identity-count polytope question of OBSTRUCTIONS ("The
  endpoint is a facet"), where no finite set of valid linear inequalities suffices (also Theorem R1 of agent R). Not
  pursued.

### 3.5 A cross-ratio induction step: the slice inequality S_n (numerical, weak test)

S_n states: |r(z)| ≤ max_{s, c∈ℂ³} |r(⟨c|_s z)|. Here ⟨c|_s z is the contraction of copy s with c, a vector on n − 1
copies, generally non-isotropic. By Proposition 1, S_n + EP_{n−1} ⇒ |r| ≤ 1 at n. So S_n for all n would prove EP by
induction from EP₁.

S_n is exact on products, where the slice of the w-factor is a scalar and |r(x⊗w)| = |r(x)||r(w)| ≤ |r(x)|.

Tests, each a gap Φ = |r(z)| − max_slice |r| maximised by alternating ascent:
- n = 3 (`slice_test.py`, `slice_n3.log`, two completed starts): Φ stays negative (−0.127 and −0.300 after ascent).
- At the balanced three-copy code, r = 1/5 while the best slice has |r| = 1/3, so S₃ holds there.

S_n is unrefuted, but the test is weak: two starts, a crude outer optimiser, n = 3 only. It belongs to the family of
one-copy compression statements that fail elsewhere (OBSTRUCTIONS "One-copy compressions", agent V's Lemma 6.1:
at a negative minimiser every compression raises the value). If EP failed at a minimal n with maximiser z*,
S_n would fail at z*. So S_n is at least as strong as EP_n given EP_{n−1}. We record it as an untested-at-scale
candidate (conjectured, low confidence).

---------------------------------------------------------------------------------------------------------------

## 4. The strongly balanced class: exact structure at three, four and five copies

Strong balance means ρ_s = I/3 and σ_s := Tr_{s^c}(zzᵀ) = 0 for every copy s. Then zᵀz = Tr σ_s = 0, and the real
plane span{Re z, Im z} has balanced range in the sense of `real-balanced-reduction/`: every one-copy compression is
scalar. The class is closed under fusion and under O(3)^n. It is not closed under local unitaries, because σ_s
transforms with Uᵀ on the traced copies.

**Proposition 6 (proved; exact constants checked in `check_balanced.py`).** On a strongly balanced z, the levels
|K| ∈ {0, 1, n−1, n} of the marginal form are fixed:

| level | p | t |
|---|---|---|
| K = ∅ | 1 | 1 |
| K = {s} | 1/3 | 1/3 |
| K = [n]∖s | 1/3 | 0 |
| K = [n] | 1 | 0 |

The entry t_{[n]∖s} = ‖σ_s‖² = 0 uses the identity t_{K^c} = ‖Tr_{K^c}(zzᵀ)‖², checked in `check_balanced.py`.
Consequently:

(i) **n = 3:** Δ = 5/2 and ε = 1/2 on the whole class, so r ≡ 1/5. Hence:
  - q₃(P) = 3/2, which is Proposition 19 of `support-and-projector-notes/`;
  - q₃(J) = 1;
  - Γ₃ = 1/5.

  Fused powers of three-copy balanced planes have r = 5^{−k}.

(ii) **n = 4:** with P = Σ_{pairs} p_K ∈ [2/3, 6] and T = Σ_{pairs} t_K ∈ [0, P],

    r = (12T − 5)/(12P + 11) ∈ [−5/19, 67/83].

  So both sides of the endpoint hold on the class with no input beyond 0 ≤ t ≤ p. One example is a⊗a with
  a = (diag(1, ω, ω²) ⊗ I)Ω/√3, where r(a) = −1/11 and r(a⊗a) = 1/121.

(iii) **n = 5:** with s_L := t_{L^c},

    Δ/4 = 23/96 + (1/8)Σ_{pairs} p_L,   (Δ + ε)/4 = 30/96 + Σ_{pairs L}[(p_L − t_L)/8 + s_L/4] ≥ 5/16.

  So q₅(P) ≥ 5/8 on balanced real projectors. This is the five-copy case of Proposition 19, attained on [[5,1,3]]₃
  code planes (repo, same section), reproved here in two lines. The other side (r ≤ 1) is not trivial at n = 5: the
  bound from 0 ≤ s, t ≤ p alone is 247/143.

(iv) **For n ≥ 7** the same crude bound fails even on the projector side. In the pairing (K, K^c) with |K| = k odd
  and 3 ≤ k < n/2, the worst-case coefficient 2^{−(n−k)} − 2^{1−k} is negative. This is consistent with
  Proposition 19, which needs the full MacWilliams/shadow system for n = 7, 8 and fails at n = 9.

This explains the balanced column of §2: at small n the low levels are frozen, and they keep r near 0.

---------------------------------------------------------------------------------------------------------------

## 5. The single inequality that would finish it, and the remaining gap

**The target (exact).** For one constant K, or any K_n = e^{o(n)}, and every n:

    (DBL)  |r(z)| ≤ K · max_{w ∈ (ℂ³)^{⊗n}} |r(w)|   for every unit z ∈ (ℂ³)^{⊗2n}.

By Proposition 2(b), (DBL) is equivalent to EP for every n. The variant restricted to isotropic or strongly balanced
vectors at odd n works the same way.

(DBL) is the weakest shape the cross-ratio route allows. Fusion makes the left side at least Γ̃_n², so (DBL) asks that
entangled vectors on 2n copies gain at most a constant factor over the best n-copy vector, where products already
gain the full square. Equivalent one-step forms:
- the additive step Γ̃_{n+1} ≤ Γ̃_n + c;
- the slice inequality S_n of §3.5, which is stronger.

**Proved here.**
- Proposition 1: the all-vector cross ratio, via a Hermitian rank-two C. Γ̃₄ = 1 then follows from the repo's
  four-copy Hermitian theorem.
- Proposition 2: the dichotomy, the weakest equivalent forms (doubling, additive step), and the free bounds in terms
  of μ_n.
- Lemma 3: products of critical points are critical points.
- Proposition 4: rigorous transfer-operator lower bound γ̃ ≥ ρ(E_B)/ρ(E_A), and a necessary spectral condition.
- Proposition 6: the strongly balanced class at n = 3, 4, 5 (r ≡ 1/5; |r| ≤ 67/83; q₅ ≥ 5/8).

**Numerical.**
- Γ̃_n = 1 for n ≤ 6.
- MPS spectral ratio ≤ 1 for D ≤ 3.
- Balanced Γ_n ≈ 0.2, 0.418, 0.319, 0.473, 0.521 for n = 3, …, 7. The odd-n maxima 1/5, 15/47 and 87/167 look
  rational (numerical identification).
- S₃ not refuted (weak test).

**Gap.** Nothing proves any inequality between different numbers of copies: (DBL), the additive step or S_n. Every
known tool either:
- is supermultiplicative (fusion, padding, flags: lower bounds only);
- or is a tensor-stable relaxation with one-copy rate ≥ 2 (spectral 5, free 2), or a fixed-degree certificate.
  These are Barriers 1 and 2.

A proof has to bound sup_{2n}/sup_n by a constant while using rank one (z⊗z) at every scale. In the balanced class
the low-order levels are frozen and give margins up to n ≈ 6. The open part is exactly what Proposition 19 runs
into at n = 9: middle-level purities that no fixed family of linear relations controls.

## Scripts

All runs use OMP_NUM_THREADS=2 and floating point unless marked exact.
- `crlib.py`: Δ, ε with analytic gradients (reshaping formulas), the direct definitions, the two-replica A and B,
  the MPS transfer matrices.
- `check_lib.py`: identities against the definitions; gradients; multiplicativity; MPS traces. PASS.
- `check_balanced.py`: the marginal form; Proposition 6 at n = 3, 4, 5 (exact rational constants plus random balanced
  vectors). PASS (`check_balanced.log`).
- `search_ratio.py n starts seed [lam] [modes]`: modes free, near, thick and bal, both signs.
- `mps_spectral.py D starts seed [maxiter]`: Proposition 4 numerics.
- `slice_test.py n starts seed`: §3.5.
