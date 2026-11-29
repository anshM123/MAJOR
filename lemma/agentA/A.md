# Agent A: sector / O(3) route to the real endpoint P_n^±(uuᵀ) ⪰ 0

All scripts are in this folder. Everything here is floating point (LP/SDP via HiGHS/Clarabel) except where a proof is
written out. Nothing was committed.

## 0. Setting and conventions

- f^±_n(u,v) := vᵀP_n^±(uuᵀ)v, with P_n^± = Φ^{⊗n} ± Ψ^{⊗n}, Φ = Tr(·)I − ·/2 and Ψ = id − T/2. The target is
  f^±_n ≥ 0 for all real u, v ∈ (ℝ³)^{⊗n}.
- Checked identities (`check_identities.py`, ~1e-13):
  - q(u∧v) = 2f^-;
  - q(uvᵀ + vuᵀ) = 2f^+. So f^+ is the real symmetric indefinite case q(xxᵀ − yyᵀ), with u, v = (x ± y)/√2.

## 1. Exact sector form (Lemma 1, proved)

Per site, row⊗col = ℝ³⊗ℝ³ = j0 ⊕ j1 ⊕ j2 under O(3). The projectors are:
- E0 = |Ω⟩⟨Ω|/3 (trace);
- E1 = (I − F)/2 (antisymmetric ≅ so(3) ≅ ℝ³);
- E2 = (I + F)/2 − E0 (traceless symmetric).

The maps Φ and Ψ are scalar on each irrep:

| | j0 | j1 | j2 |
|---|---|---|---|
| Φ | 5/2 | −1/2 | −1/2 |
| Ψ | 1/2 | 3/2 | 1/2 |

Hence

    2^n P_n^± = Σ_{τ∈{0,1,2}^n} (5^{#0} (−1)^{#1+#2} ± 3^{#1}) E_τ,

and only τ with #1 even contribute on symmetric inputs.

Equivalently, for C = u∧v (where #1 is odd):

    q(C) = Σ_{ρ∈{0,1,2}^n} (−1/2)^{#0(ρ)} ‖Π_ρ C‖² = Σ_K (−1/6)^{|K|} ‖D_K‖²,

with D_K the locally traceless part of Tr_K C. The proof is inclusion–exclusion over the commuting projectors Π_0.

The form decouples over sectors. All the negativity sits in the trace sectors, and positivity has to come from the
rank-two (Plücker) coupling between sectors.

## 2. Exact LP reduction of decomposability / SOS (Lemma 2, proved; `sos_lp.py`)

Twirling over O(3)^n acting on (u_i, v_i) is valid, because f is invariant and the PSD cone is invariant. So a Gram
matrix of the biquadratic form can be taken as G = Σ g_τ E_τ on ⊗(ℝ³_{u_i}⊗ℝ³_{v_i}); this algebra is commutative and
3^n-dimensional, and G ⪰ 0 ⇔ g ≥ 0.

Two G give the same quartic form iff (1 + S)G agrees, where S = s^{⊗n} is the GLOBAL swap u ↔ u′. In the {I, F, Ω}
basis S exchanges F ↔ Ω at every site simultaneously. In the E basis s = [[1/3,−1,5/3],[−1/3,1/2,5/6],[1/3,1/2,1/6]],
with s² = I.

The even-Anti freedom of the coordinator is exactly ker(1+S) on the input and on the output. So "CP after using
even-Anti", "CP + coCP" and "SOS of bilinear forms" are one and the same LP.

The LP agrees with a direct (untwirled) SDP at n = 2 (−0.3636 both ways).

**Results.** The table gives the best t with f − t|u|²|v|² SOS. The true minimum is 0, so t = 0 means a certificate
exists.

| n | f^+ | f^- |
|---|---|---|
| 1 | 1 | 0 |
| 2 | 0 (SOS) | −0.3636 (= −4/11, NOT SOS) |
| 3 | 0 (SOS, full 27-dim) | −0.2000 |
| 4 | −0.1908 | −0.4463 |
| 5 | −0.1602 | −0.3125 |
| 6 | −0.2873 | −0.4228 |
| 7 | −0.2895 | −0.3695 |

So:
- the antisymmetric endpoint is already non-decomposable at TWO copies (on ℝ³⊗ℝ² as well: −1/8);
- the symmetric indefinite one is decomposable up to three copies and fails from four.

This is Barrier 1 in sector form. The coordinator's goal "a Gram/SOS representation for all n", or "a factorisation
through a CP map after the even-Anti constraint", is dead from n = 2 (−) and n = 4 (+).

## 3. The n = 2 antisymmetric case without SOS (Lemma 3, proved), and its limit

f^- depends only on the plane u∧v and scales by det² under GL(2). So WLOG u ⊥ v and |u| = |v| = 1, i.e. z = u + iv is
isotropic (zᵀz = 0). Then C = −Im(zz*) and

    q(C) = Σ_K (−1/2)^{n−|K|} ‖Im ρ_K‖²,    ρ_K = reduced state of z on K,

with:
- ‖Im ρ_K‖² = (‖ρ_K‖² − Tr ρ_K ρ̄_K)/2 ∈ [0, ‖ρ_K‖²/2];
- Im ρ_∅ = 0;
- ‖Im ρ_{[n]}‖² = |z|⁴/2.

At n = 2, purity symmetry ‖ρ_1‖ = ‖ρ_2‖ gives

    ‖Im ρ_1‖² + ‖Im ρ_2‖² ≤ ‖ρ_1‖² ≤ |z|⁴ = 2‖Im ρ_12‖²,

so q_2(u∧v) ≥ 0. Equality forces product z = z_1⊗z_2 with both z_i isotropic. These are exactly the qubit-plane
zeros 𝓑_J.

More generally, the same two lines prove q_2(aa* − bb*) ≥ 0 for every Hermitian rank-two operator with eigenvalues
±1, using ‖ρ − σ‖² ≤ ‖ρ‖² + ‖σ‖².

This proof is not SOS, because the normalisation is a nonlinear step. It is, however, SOS MODULO THE ISOTROPY IDEAL
(u·v, |u|² − |v|²). Twirled over O(3)^n × U(1), such certificates reduce to an LP with two families of PSD Gram
coefficients (z⊗z and z⊗z̄). The ideal only frees the coefficient of E_{0…0} in the z⊗z block (`iso_lp.py`).

| n | SOS margin of f^- modulo isotropy | without the ideal (Hermitian SOS) |
|---|---|---|
| 2 | 0 (certificate) | −0.2857 |
| 3 | 0 (certificate) | −0.1667 |
| 4 | −0.2009 (fails) | −0.3183 |

**Where it breaks.** At n = 4 the normalisation trick runs out. This is consistent with the dilation below plus the
audit's result that the projector quartic is not SOS modulo the orthonormality constraints from three copies on.

## 4. Product formula and dilations (proved by direct computation, checked numerically)

**Product formula.** For unit product z = ⊗z_i with c_i = |z_iᵀz_i|²:

    q_n(u∧v) = ½[2^{−n} − Π_i (c_i − ½)].

So q_n ≥ 0 on products. Zeros occur iff every c_i ∈ {0,1} and the number of isotropic sites is even and ≥ 2.

**Dilations** (`check_identities.py`, ratios exactly 1/2):
- Antisymmetric at n+1 versus projector at n: with z = u + iv orthonormal and w = (e1 + ie2)/√2, z′ = z⊗w,
  q_{n+1}(Re z′ ∧ Im z′) = ½ q_n(uuᵀ + vvᵀ).
- Symmetric at n+1 versus projector at n: q_{n+1}((x⊗e1)(x⊗e1)ᵀ − (y⊗e2)(y⊗e2)ᵀ) = ½ q_n(xxᵀ + yyᵀ).

So either sign of the target for every n, by itself, implies the real-projector endpoint for every n, which is the full
problem by `real-balanced-reduction/`.

**Correction (I checked this and it is false).** The identity 4f^+(u,v) = b(z) − Re a(z) holds for every n, with
a(z) = (z⊗z)ᵀW^{⊗n}(z⊗z) and b(z) = ⟨z̄⊗z|W^{⊗n}|z̄⊗z⟩ (`check_pm.py`). The companion identity 4f^- = b − |a| holds
only at n = 1. So there is no "P^+ ⇔ P^-" shortcut at fixed n. What remains true is that f^+ ≥ 0 ⇔ |a(z)| ≤ b(z)
for all complex z.

## 5. Induction blocks in sector variables (`induct_lp.py`, `iso_induct.py`)

The candidate: f_n ≡ Σ (P^σ_k on k sites) ⊗ (O(3)-twirled entanglement-breaking maps on the other sites) + SOS. These
blocks are valid given EP_k.

The twirled EB cone at a site is {x Tr(·)I + y Sym(·) : −x/2 ≤ y ≤ 2x}. In irrep form this is (j0, j1, j2) =
(3x + y, 0, y): EB blocks carry NO j1 weight.

Results:
- f^-_3: plain SOS margin −0.200, with blocks −0.185.
- f^-_4: −0.446, with blocks −0.400. f^+_4 is unchanged at −0.191.
- With the isotropy ideal as well: n = 3 holds (it held already without the blocks). At n = 4 the margin is −0.2009,
  identical to the value without blocks (`iso_induct.out`). So the blocks add nothing.

**Where it breaks.** The obstruction is the j1 (antisymmetric) sector of the peeled copy. An EB map has zero j1
eigenvalue, while P_n has j1 coefficient −Φ′/2 ± (3/2)Ψ′ at that copy. This is item 5 of OBSTRUCTIONS ("slack must
move from Sym to Anti of the last copy"), seen in irrep coordinates. Replacing EB by Kraus-rank-2 maps needs real
2-positivity of P^±_{n−1} (that is, the qubit-site case of f_n), which is the QC route, not a block.

## 6. Assessment against the three barriers

- **Barrier 1.** Every certificate this route naturally produces is decomposable at a fixed level: twirled SOS,
  CP + coCP after even-Anti, SOS modulo isotropy. The exact LP shows each fails (n = 2, 4, 4 respectively).
- **Barrier 3.** The EB-peeling blocks are a fixed family; they fail.
- **Barrier 2.** The sector form does use that every factor is Φ (the scalars 5/2, −1/2, −1/2), but only linearly.
- **Overall.** The sector route reduces exactly to the known twirl/identity-count picture (WORKING_NOTES item 7;
  README "endpoint as a facet"). The only finer information is the 3-letter O(3) refinement and the global swap S,
  and that refinement is what makes the LP above exact. It does not supply the non-convex input that QC or the zeros
  route needs.
- **Non-convex input.** The only non-convex ingredient found is the GL(2)/isotropic normalisation of the plane. It
  closes n = 2 by hand and n = 3 by a degree-4 certificate, and is provably insufficient at degree 4 from n = 4 on.
