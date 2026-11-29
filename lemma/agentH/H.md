# Agent H: looking for a closed induction hypothesis past the ε-lift

Target (D's form): Q_n(z) = Σ_K (−1/2)^{n−|K|} ‖Im ρ_K‖² ≥ 0 for isotropic z ∈ (ℂ³)^{⊗n}. Q^± = ½(S_A ± S_B).
Everything is in this folder. Nothing was committed. Earlier agents' results were not re-verified.
"Proved" means a complete argument is written here. Everything numerical is floating point, with the solver named
(Clarabel 0.11 for SDPs, HiGHS through `scipy.optimize.linprog` for LPs).

## 0. Summary

**Closed induction hypothesis found?** No.

The most natural closed hypothesis is the endpoint itself, used as a black box: H_n = EP_n, with a step

    Q_{n+1}(z)|z|^{2r} = SOS(z) + Σ_i σ_i(z) g_i(z) + Re[(zᵀz) p(z)],                         (PI)

where every g_i ≥ 0 is a consequence of EP_n (or EP_{n−1}) and the σ_i are SOS multipliers. If (PI) held at a
degree independent of n, the induction would close. This is a Positivstellensatz with the inductive hypothesis as
an axiom, so the known barriers (fixed-level decomposability, Δ⊗id, finite building blocks) do not exclude it a
priori. §1–§3 test it and §4 proves why it fails below a certain degree.

- **Numerical (§1, §2).** EP-derived localizers do not lower the replica count:
  - EP_4 slices (Q^±_4 of one-site contractions) with linear multipliers, in F's three-replica n = 5 SDP: the value
    stays at −2.2045e−3, and every localizer is strictly inactive (margin ≥ 1.2e−3).
  - Thin-copy localizers (q_5(P_w C P_w) ≥ 0 from EP_4 by thin-copy removal), with linear multipliers, at n = 5:
    −2.20453e−3, again no change.
  - Two replicas plus degree-0 localizers (cutting planes over slices, merges, charge-2 / ε-type, one- and two-sided
    thin-copy and antisymmetric-pair removal): the thin-copy ones raise D's LP from −0.1005 to −1/22 (n = 4), from
    −0.0825 to −0.0230 (n = 5) and from −0.1356 to −0.0294 (n = 6). None reaches 0; all others give nothing.
- **Proved for all n (§4, Proposition Z).** The inductive hypothesis cannot enter an exact certificate with
  constant or linear multipliers. Q_n vanishes on the families 𝒱_ij = {v_i ⊗ v′_j ⊗ X : vᵀv = v′ᵀv′ = 0, X real}.
  - Any localizer g that is not identically zero on one 𝒱_ij forces all its linear multipliers to vanish.
  - Slices, thin-copy compressions and ε-type contractions are all of this kind.
  - So (PI) needs multipliers of degree ≥ 4, which means at least two replicas beyond the localizer itself.
  - At the ladder degree 2(n − 1) at n = 4, and at degree 6 for every n, (PI) collapses to pure SOS.
- **Proved for all n (§4, Proposition M): the only admissible multipliers.**
  - A holomorphic quadratic multiplier h(z) = ⟨H|z ⊗ z⟩ kills every 𝒱_ij exactly when H has no component with
    traceless-symmetric (j = 2) pair type at two or more sites.
  - So it must be built from δ-contractions (j = 0) and ε-contractions (j = 1) between two z-replicas at all sites
    but one.
  - These are exactly G's new-site j = 1 "pair-contraction" channel and the ε of G's lift, now seen as forced by the
    zeros rather than by equivariance.
- **Numerical (§3): polarised hypotheses fail.** The two-point (Waring-rank-2) version
  ⟨u|A⁻_n|u⟩ ≥ 0 on u = xy + yx with xᵀy = 0 holds at n = 2 but fails at n = 3 (normalised minimum −2.0).

**What remains open.** A step (PI) at degree ≥ 8 with the admissible multipliers of Proposition M is not excluded;
it is the smallest form an inductive certificate using EP_n can take. Its first test, n = 4 → 5 at degree 8 (four
replicas), is the four-replica n = 5 problem, which does not fit on this machine. So the gap is the same as G's,
now pinned down: the inductive information can only be carried by the ε/δ pair-contraction multipliers, and the
entanglement those multipliers produce is what G found in the j = 1 channel.

## 1. Slice localizers in the three-replica relaxation (`loc3.py`, `test_n4p.py`, `test_n5.py`)

**Localizer.** For c ∈ ℂ³ (a contraction of the last site) put x_c = Σ_k c_k z_{·k}. If EP_{n−1} holds then
Q^±_{n−1}(x_c) ≥ 0 for every z, including non-isotropic x_c, because Q⁻ = ¼q(P_x − P_x̄) and
Q⁺ = ¼q(P_x + P_x̄) both have rank two. With a linear multiplier h:

    E_L[ Q^±_{n−1}(x_c) |h(z)|² ] ≥ 0   for all h.

- **Reduction (proved).** M_c = E[Q^±_{n−1}(x_c) z z†] commutes with O(3)^{n−1} on the first n − 1 sites, which
  act irreducibly, so M_c = I ⊗ m_c with m_c a 3 × 3 matrix on the last site. The whole localizing matrix is
  therefore the 3 × 3 condition m_c ⪰ 0.
- **Normal form.** c = (cos θ, i sin θ, 0) up to O(3) and phase, with θ ∈ [0, π/4].
- **Evaluation.** The site-n slot tensor c ⊗ c ⊗ e_k ⊗ c̄ ⊗ c̄ ⊗ e_l is replaced by its O(3) twirl (Weingarten
  over the 15 matchings; exact by the first fundamental theorem).
- **Validation.** Against a Monte Carlo Haar average at n = 3: agreement 0.3%, which is the Monte Carlo error.

**Results.**

| problem | without localizers | with slice localizers |
|---|---|---|
| Q⁺_4 on isotropic z, three replicas (F: −1.12e−3), 9 θ values, both signs, plus Q_4\|z\|² ≥ 0 | −1.12149e−3 | −1.12153e−3 (no change) |
| **Q_5, three replicas (F: −2.2045e−3), 5 θ values, both signs** | −2.204474e−3 | **−2.204467e−3 (no change)** |

At the n = 5 optimum every localizing matrix is positive definite, with smallest eigenvalue between 1.2e−3 and
3.0e−3. So the localizers are not even active.

The n = 4 null result has a structural reason: the three-replica relaxation already certifies Q^±_3 on the pushed-
forward moments. The n = 5 null result is explained by §4.

A general cutting-plane search with product filters K, L at n = 4 (`cutsearch.py`, `cut_n4p.py`) was too slow and
was stopped at its time limit without output. It is superseded by §4.

## 2. Degree-0 and thin-copy localizers (`rep2.py`, `cut2.py`, `thin2.py`, `thincut2*.py`, `thin1s.py`, `anti2.py`, `thin3.py`)

`rep2.py` rebuilds D's two-replica LP in diagram form: orbits of {ID, SW, DD}^n, with sector constraints in both
blocks. It reproduces D: 0 at n = 2 and n = 3, and −127/1264 = −0.100475 at n = 4. Localizers are evaluated by
the four-slot Weingarten twirl (validated against Monte Carlo at n = 3 to 0.2%).

Localizer families tried at degree 4 (two replicas, constant weights):

| family (consequence of EP_{n−1} or EP_{n−2}) | n = 4 LP |
|---|---|
| none (D) | −0.100475 |
| charge-0 product filters q_{n−1}(KCL†) (D's merge/filter cuts), cutting planes | −0.100475 (no violated cut found) |
| charge-2 / ε-type q_{n−1}((Kz)(Lz̄)† + (K′z)(L′z̄)†), which includes q_{n−1}(x_a x_bᵀ − x_b x_aᵀ) (the new-site j = 1 channel), cutting planes | −0.100475 (no violated cut) |
| antisymmetric-pair removal (compression-notes Prop. 11), (I⊗V)Λ for three V, both signs | −0.100475 |
| **thin-copy removal: q_n(P_w C P_w) ≥ 0, P_w = I − \|w⟩⟨w\| on 1 … n sites, 9 θ, both signs** | **−0.045455 = −1/22** |
| plus one-sided thin (q_n(P_w C L†), L free product filter), cutting planes | −1/22 (no violated cut) |

Two-replica LP with thin-copy localizers at other n (`thin2.py`):

| n | 3 | 4 | 5 | 6 |
|---|---|---|---|---|
| D's LP | 0 | −0.10047 | −0.08247 | −0.13557 |
| plus thin-copy localizers | 0 | −0.04545 | −0.02300 | −0.02941 |

So thin-copy localizers carry real information, but they cannot close the gap at any n ≥ 4. §4 proves that this
is forced: at degree 0 they must have weight zero in any exact certificate.

**Three replicas plus thin-copy localizers at n = 5** (`thin3.py`). Localizer: E[q_5(P_w C P_w) ‖(I ⊗ ⟨u|)z‖²],
a 3 × 3 condition in u (same covariance argument as in §1), with 5 θ values and both signs.
Result: −2.204530e−3 (Clarabel, primal and dual agree), against −2.204474e−3 without the localizers: no change.
This is what Proposition Z (§4) predicts.

## 3. Polarised (multi-point) hypotheses (`twopoint.py`)

The cheapest polarisation of Q_n replaces z ⊗ z by a symmetric tensor of Waring rank m, u = Σ_{i≤m} z_i ⊗ z_i with
Σ z_iᵀz_i = 0. Call the resulting statement R_n(m): ⟨u|A⁻_n|u⟩ ≥ 0 on such u.
- R_n(1) is the endpoint.
- R_n(3) is the j = 0 channel ξ₀ of G's letter identity.
- R_n(m) for all m is operator positivity on Sym² ∩ (Ω^{⊗n})^⊥, which D showed fails for n ≥ 3.

Minimum of ⟨u|A⁻_n|u⟩/‖u‖² over random-restart BFGS, 20 starts each:

| n | raw two-point u = x ⊗ y, xᵀy = 0 | symmetric two-point u = xy + yx, xᵀy = 0 (that is, R_n(2)) |
|---|---|---|
| 1 | 0 | 2 |
| 2 | −2.0 | 0 (holds, consistent with D's operator-level n = 2 proof) |
| 3 | −5.0 | **−2.0** |

So the Waring-rank hierarchy collapses at once. R_3(2) is false, and no polarised hypothesis on symmetric
two-replica tensors of rank > 1 survives to n = 3. A strengthening on several points has to keep the Brauer
(replica) structure, not just polarise the two-replica form.

## 4. Why the inductive hypothesis cannot enter at low degree (proved, all n)

**Zero families (proved).** For n ≥ 2, i ≠ j, isotropic v, v′ ∈ ℂ³ and real X ∈ (ℝ³)^{⊗(n−2)}, put
z = v_i ⊗ v′_j ⊗ X (factors at sites i, j and the rest). It is isotropic and Q_n(z) = 0.

*Proof.* By D's product law with A = v ⊗ v′:
- Q⁻_A = Q⁻_v Q⁺_{v′} + Q⁺_v Q⁻_{v′} = 0, since Q⁺ of an isotropic site is 0;
- Q⁻_X = 0, since X is real.

Hence Q⁻(A ⊗ X) = Q⁻_A Q⁺_X + Q⁺_A Q⁻_X = 0. Isotropy holds because vᵀv = 0. ∎

Write 𝒱_ij for this family. It is a real-analytic family; its Zariski closure is irreducible, and its linear span is
all of (ℂ³)^{⊗n}.

**Proposition Z (no low-degree insertion of the hypothesis).** Suppose that, identically in z,

    Q_n(z)|z|^{2r} = s(z) + Σ_ρ |h_ρ(z)|² g(z) + Re[(zᵀz) p(z, z̄)],

where:
- s ≥ 0 and g ≥ 0 on isotropic z;
- each h_ρ is linear in z, or antilinear, or a constant.

If g ≢ 0 on some 𝒱_ij, then every h_ρ = 0.

*Proof.* At z ∈ 𝒱_ij the left side and the ideal term vanish. Every remaining term is ≥ 0, so h_ρ(z) = 0 wherever
g(z) > 0. That set is a nonempty, relatively open subset of 𝒱_ij, by continuity.
- For fixed (v, v′), h_ρ(v ⊗ v′ ⊗ X) is linear (or antilinear) in X and vanishes on an open set of real X. So it
  vanishes for all complex X.
- For fixed X it is linear in v and vanishes on an open subset of the isotropic cone. An open subset of this
  irreducible cone spans ℂ³, so it vanishes for all v. The same holds for v′.
- Hence h_ρ vanishes on all pure tensors, so h_ρ = 0. (If h is real-linear, split it into its z- and z̄-parts using
  the phase invariance z ↦ e^{iφ}z of 𝒱_ij.) ∎

**Corollary (every n).** None of the localizers of §1–§2 can appear with a constant or linear multiplier in an exact
certificate of Q_n. Each one is nonzero somewhere on some 𝒱_ij (checked symbolically below, and numerically at
n = 5 in `zerocheck.py`).

| localizer | point of 𝒱_ij where it is positive |
|---|---|
| Q⁻_{n−1} slice at site n | z = v_1 ⊗ X ⊗ v′_n: value \|c·v′\|⁴ · ½ Q⁺_{n−2}(X), and Q⁺ of a real vector is q(P_X) > 0 |
| Q⁺_{n−1} slice at site n (n ≥ 3) | z = v_1 ⊗ v′_2 ⊗ X: value ¼ Q⁺_{n−3}(Xc) > 0 for real c |
| thin copy P_w at site n (any plane) | z = v_1 ⊗ X ⊗ v′_n: value (κ/4)[(\|a\|² − \|b\|²)² + 4\|⟨a\|b⟩\|²], with a = P_w v′, b = P_w v̄′, κ > 0. This vanishes only if w ⊥ v′, v̄′, so it is nonzero for generic v′ |
| ε-type q_{n−1}(x_a x_bᵀ − x_b x_aᵀ) | z = v_1 ⊗ v′_2 ⊗ X: value q_2((vv′)(vv′)ᵀ) · q_{n−3}(real skew rank 2) = 1 · (> 0) |

So all three-replica (degree 6) certificates of Q_5 that use EP_4 this way reduce to pure SOS, and F showed that
pure SOS fails there.

The same argument at n = 4 (the 𝒱_ij exist for every n ≥ 2) shows that every degree-6 certificate of Q_4 that uses
EP_3 through such localizers is also pure SOS plus ideal. So G's result (no certificate is PPT across 123 | 4) covers
every inductive certificate of this kind too: black-box use of EP_3 cannot supply the entanglement across the new cut. The same holds for degree-0 weights at every n, so the thin-copy LP values above can never
reach 0. They improve only the shifted problem Q + t|z|⁴.

**Proposition M (the admissible multipliers; proved).** Let h(z) = ⟨H̄|z ⊗ z⟩ be holomorphic quadratic, with H
symmetric. Decompose H by the per-site two-replica sectors τ ∈ {0, 1, 2}^n (E₀ trace, E₁ antisymmetric, E₂
traceless symmetric). Then:
- h vanishes on 𝒱_ij ⟺ H has no component with τ_i = τ_j = 2;
- h vanishes on every 𝒱_ij ⟺ H is supported on sectors with at most one site of type 2.

*Proof.* h(v ⊗ v′ ⊗ X) = H[vv ⊗ v′v′ ⊗ XX], read site by site.
- For isotropic v, the tensor vv is symmetric and traceless, so it lies in E₂.
- The set {vv : vᵀv = 0} spans E₂. This is the harmonic quadratics, the Veronese image of the conic.
- {XX : X real} spans Sym² of the rest over ℂ.

So h vanishes on 𝒱_ij iff the E₂ ⊗ E₂ component of H at sites (i, j) vanishes. ∎

Consequences:
- **Multipliers that can carry EP_n** are exactly the bilinear self-contractions of z with δ (j = 0) or ε
  (j = 1) at every site except at most one. Examples:
  - the traceless one-site bilinear marginals Tr_{[n]∖s}(zzᵀ). F's generic n = 4 zeros have all of these equal to 0;
  - their ε-versions, with an even number of E₁ sites.
  - Constant and linear multipliers are excluded (Proposition Z).
  - Charge-0 quadratic multipliers ⟨H|z ⊗ z̄⟩ restricted to 𝒱_ij must vanish on {vv̄}, which spans all of End(ℂ³).
    So they are excluded unless they are odd under the real structure on the rest (Im-type). I did not classify
    these.
- **Degree count.** A q-localizer has degree 4 and the admissible multiplier |h|² has degree 4, so a step (PI) needs
  degree ≥ 8. At n + 1 = 5 that is exactly the ladder degree (four replicas). So EP_n can never lower the replica
  count below the ladder through (PI); at best it can make the ladder-degree certificate "inductive".
- **In the letter identity.** For the step n → n + 1, the admissible multipliers at the new site are E₀ (the
  contraction z·_{new}z = Σ_i z_i ⊗ z_i, i.e. ξ₀) and E₁ (ε at the new site, i.e. ξ₁). The E₂ channel ξ₂ is not
  admissible. This matches G §4c (the entanglement sits in the new-site j = 1 pair-contraction channel) and G §5
  (the lift needs ε). In this language both are forced by the zero families, not just by O(3)-equivariance.

## 5. Status

**Proved (all n).**
- 𝒱_ij ⊆ zeros of Q_n.
- Proposition Z: no constant or linear multiplier can carry any localizer that is nonzero on some 𝒱_ij. This
  covers EP-slices, thin-copy, ε-type and filter localizers.
- Proposition M: characterisation of the admissible holomorphic quadratic multipliers (≤ 1 traceless-symmetric
  site).
- The covariance reductions of the localizing matrices to 3 × 3 conditions.

**Numerical (floating point).**
- Clarabel: the three-replica SDP values with localizers at n = 4, 5.
- HiGHS: the two-replica LP values with localizers at n = 3–6.
- BFGS: the two-point minima.
- The cutting-plane searches are heuristic local searches (alternating Hermitian-eigenvector updates). "No violated
  cut" means none was found.

**Open.**
- The step (PI) at degree 8 with the admissible multipliers of Proposition M. Its first test, four replicas at
  n = 5, needs G's machinery at a size that does not fit here.
- Any all-n proof.

## Scripts

**Three replicas**
- `loc3.py`: F's three-replica relaxation plus slice localizers; Weingarten twirl; Clarabel driver with extra PSD
  cones.
- `genloc.py`: general product-filter localizers E[q(C′)|h|²] and their linear functionals.
- `val_loc.py`, `val_gen.py`: Monte Carlo validation.
- `test_n4p.py`, `test_n5.py` (log `test_n5.log`): §1.
- `thin3.py` (log `thin3_n5.log`): three replicas plus thin-copy at n = 5.
- `cutsearch.py`, `cut_n4p.py`: product-filter search (stopped at its time limit).

**Two replicas**
- `rep2.py`: two-replica LP in diagram form, plus degree-4 localizers.
- `val_rep2.py`: validation.
- `cut2.py`: charge-0 and charge-2 cutting planes.
- `thin2.py`, `thincut2.py`, `thincut2b.py`, `thin1s.py`: thin-copy localizers.
- `anti2.py`: antisymmetric-pair localizers.

**Other**
- `twopoint.py`: §3.
- `zerocheck.py`: localizers on the zero family at n = 5.
