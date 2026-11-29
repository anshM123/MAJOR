# Agent G: looking for a recursion n → n+1 behind the replica ladder

Target (D's form): Q_n(z) = Σ_K (−1/2)^{n−|K|} ‖Im ρ_K‖² ≥ 0 for isotropic z ∈ (ℂ³)^{⊗n}.
Q^± = ½(S_A ± S_B), Q = Q⁻. Everything is in this folder. "Exact" means rational arithmetic; everything else is
floating point with the solver named. Nothing was committed, and earlier results were not re-verified.

(This file is filled in as results come in; see §6 for the summary.)

## 1. Common language

A **level-k certificate** at n sites is a family of operators Y_β ⪰ 0 on (V^{⊗k})^{⊗n}, one per charge block
β = z^{⊗a} ⊗ z̄^{⊗b} (a + b = k). Each Y_β lies in the O(3)^n commutant ⊗_s A_k, where
A_k = End_{O(3)}(V^{⊗k}) = ⊕_j M_{m_j^{(k)}} (the image of the Brauer algebra B_k(3)), and

    Q_n(z)|z|^{2(k−2)} = Σ_β ⟨ψ_β(z)|Y_β|ψ_β(z)⟩  mod (zᵀz),   ψ_β = z^{⊗a} ⊗ z̄^{⊗b}  (replica-ordered).

Per-site multiplicities m^{(k)}:

| k | j=0 | j=1 | j=2 | j=3 | j=4 | dim A_k | Brauer faithful? |
|---|---|---|---|---|---|---|---|
| 2 | 1 | 1 | 1 | | | 3 | yes |
| 3 | 1 (ε) | 3 | 2 | 1 | | 15 | yes |
| 4 | 3 | 6 | 6 | 3 | 1 | 91 | no (105 diagrams, 14 relations from Λ⁴ℂ³ = 0) |

- **n = 3, k = 2 (D).** Y_{zz} = ½Σ_{perm(112)}E_τ + ½Σ_{perm(011)}E_τ + (9/8)Σ_{perm(002)}E_τ and Y_{zz̄} = E_{111}, plus
  −¼|zᵀz|² in the ideal. Every term is a product ⊗_s E_{τ_s} of per-site central projectors, so this certificate
  is **fully separable over the sites** (and commutative).
- **n = 4, k = 3 (F).** Only the charge-1 block Y_{zzz̄}. Its blocks have multiplicity > 1, so it is genuinely
  non-commutative. F's GT-projector LP (commutative) fails at −0.0422.

## 2. The canonical map n+1 → n (restriction), and what it forces (proved)

**Lemma R.** Let w ∈ ℂ³, |w| = 1.
- If wᵀw = 0, then z = x ⊗ w is isotropic for *every* x, and Q_{n+1}(x⊗w) = Q⁺_n(x) S_A(w) = ½ Q⁺_n(x)
  (D's product law: Q⁺_1(w) = 0, Q⁻_1(w) = S_A(w) = ½).
- If w is real, then Q_{n+1}(x⊗w) = ½ Q⁻_n(x) and z is isotropic iff x is.

Also ψ_β(x⊗w) = ψ_β(x) ⊗ ψ_β(w) up to the order of sites, and the ideal (zᵀz) restricts to 0 (isotropic w) or
to (xᵀx) (real w). So a level-k certificate of Q_{n+1} compresses, through
Y'_β = (I ⊗ ⟨ψ_β(w)|) Y_β (I ⊗ |ψ_β(w)⟩) ⪰ 0, to:
- a level-k certificate of Q⁺_n(x)|x|^{2(k−2)} valid for **all x, with no ideal**;
- a level-k certificate of Q⁻_n(x)|x|^{2(k−2)} modulo (xᵀx).

**Corollary.** F's Conjecture at n + 1 (k = n replicas) implies

    (C⁺_n)   Q⁺_n(x)|x|^{2(n−2)} ∈ Σ_{n-replica}   for all x ∈ (ℂ³)^{⊗n}  (no isotropy ideal).

F's exact n = 4 certificate therefore already contains an exact level-3 certificate of Q⁺_3|x|² on all x.
(C⁺_4) is a necessary condition for the Conjecture at n = 5 that lives at n = 4. It is about 50 times cheaper
than the n = 5 problem itself (91⁴ against 91⁵ per-site coordinates), and §4 computes it.

A recursion has to invert Lemma R: it must build Cert(Q_{n+1}) out of level-n data, namely Cert(Q⁺_n) and
Cert(Q⁻_n), plus whatever is needed off the product slices.

## 3. Product-law ("transfer") recursions are impossible at 3 → 4 (numerical, `cut3.py`)

The product law Q⁻(x⊗y) = Q⁻_x Q⁺_y + Q⁺_x Q⁻_y suggests the transfer ansatz

    Y_{n+1} = Σ_i T(G_i) ⊗ R_i,   G_i ⪰ 0 on sites 1..n,   R_i ⪰ 0 on the appended site,

with T any positive replica-extension map. Such a Y is **separable across the cut (1..n | n+1)** in the per-site
multiplicity spaces. This includes "Cert(Q⁻_n) ⊗ Cert(Q⁺_1) + Cert(Q⁺_n) ⊗ Cert(Q⁻_1) + product corrections".
I tested the weaker PPT-across-the-cut condition on the certificate itself. The test is the dual SDP with site
symmetry only inside the blocks of the cut, F's charge-1 block, and full multiplicity spaces (no replica
compression, so the PT is well defined), with Clarabel:

| n = 4, three replicas: certificate constraint | max t in Q_4|z|² − t|z|⁶ ∈ cone |
|---|---|
| Y ⪰ 0, full S₄ symmetry (reproduces F) | −6.6e−7 (= 0 at solver accuracy) |
| Y ⪰ 0, symmetry S₃ × S₁ only | −6.8e−7 (= 0) |
| Y ⪰ 0 and Y^{Γ_4} ⪰ 0 (PPT across 123 \| 4) | **−1.84e−4** |
| Y ⪰ 0 and Y^{Γ_{34}} ⪰ 0 (PPT across 12 \| 34) | **−1.08e−3** |
| Y ⪰ 0 and Y^{Γ_s} ⪰ 0 for every site s | **−5.83e−3** |

So at the ladder degree no n = 4 certificate is PPT across the 1-site cut, let alone separable. Every
product-law / transfer recursion of the form above **fails at the first step 3 → 4**. At n = 3, D's certificate
is a sum of products of per-site projectors, so the separable structure holds exactly up to n = 3 and breaks at
n = 4. That is exactly where F's commutative relaxation also breaks.

A recursion must therefore *create entanglement* between the appended site and the old sites in the Brauer
multiplicity spaces. Its natural form is matrix-valued: Y_{n+1} = Σ_{αβ} A_{αβ} ⊗ B_{αβ} with [A_{αβ}] ⪰ 0 (an
operator-valued n-site certificate) and [B_{αβ}] ⪰ 0, where the bond dimension is bounded only by the last-site
multiplicity m^{(k)} = 3, 6, … This is not a restriction at all at fixed k, so it gives no recursion by itself.

Two checks that locate the entanglement (same code, `NOISO=1` drops the isotropy ideal):

| n = 3, three replicas, certificate of | Y ⪰ 0 only | PPT across 12 \| 3 | PPT at every site |
|---|---|---|---|
| Q⁻_3 \|z\|² mod (zᵀz) | 0 | −2e−8 (= 0) | −4e−8 (= 0) |
| Q⁺_3 \|z\|² mod (zᵀz) | −8e−8 (= 0) | −8e−8 (= 0) | −2e−7 (= 0) |
| Q⁺_3 \|x\|², all x (no ideal) | −1e−7 (= 0) | −3e−7 (= 0) | −6e−7 (= 0) |

So the level-4 Q⁺ statement, which is exactly what Lemma R extracts from the n = 4 certificate on product slices,
does admit a PPT-everywhere certificate. The entanglement is forced only by the part of Q_4 that lives **off** the
product slices x ⊗ w. That part is precisely what a recursion would have to generate.

## 4. The four-replica relaxation (`site4.py`, `orbits4.py`, `rep4.py`, `fastblocks4.py`, `barrier.py`)

**Construction.**
- Per site: the 105 perfect matchings of 8 slots (a₀..a₃ = z, b₀..b₃ = z̄). For d = 3 they span only a
  91-dimensional space: there are 14 relations, the S₈-irrep (2,2,2,2) (Λ⁴ℂ³ = 0). This is the first level where
  the rank of ℂ³ enters at all.
- Moment variables: orbits of n-tuples under S_n × S₄ × S₄ × conj. There are 28, 351 and 6011 orbits at
  n = 2, 3, 4.
- Constraints:
  - L(|z|⁸) = 1;
  - the d = 3 relations L(r ⊗ t′) = 0, for r in the relation space and t′ over orbit representatives of
    (n−1)-tuples (enough by H × S_n invariance);
  - optionally the isotropy zeros.
- After the relations there are **22, 231 and 3416** free moment parameters at n = 2, 3, 4. These numbers equal
  exactly the dimension of the zzzz-block parametrisation (the replica-symmetric, Stab-invariant part of
  ⊗A_4), which is a non-trivial check that the relation set is complete.
- PSD blocks: the twirled Grams of ψ = zzzz (charge 4), zzz z̄ (charge 2) and zz z̄ z̄ (charge 0), for each sorted
  λ ∈ {0..4}^n:
  - compressed to the replica-symmetric subspace;
  - then split by Stab(λ) ⊂ S_n into Gelfand–Tsetlin first-component blocks, via joint eigenspaces of the
    Jucys–Murphy elements (dimension count checked: Σ c_ν dim ν = r);
  - at n = 4 the zzzz / zzzb / zzbb blocks have total svec size 3416 / 45143 / 100222, with maximum block sizes
    25 / 81 / 124.
- Fast assembly (`fastblocks4.py`): the matrix units are expanded over all 105 diagrams with the minimum-norm,
  hence H-equivariant, coefficients. This is legitimate because the relations are imposed. Each orbit sum then
  reduces to coset representatives of the subgroup R_β ⊂ H that acts on block β as a left/right replica
  symmetry or as transposition (|R| = 1152, 72, 32). This was checked against the direct mode-product build on
  true moments (agreement 1e−15 at n = 2, 3).
- Validation at n = 2, 3 on random z (isotropic and not):
  - normalisation, relations and isotropy all hold;
  - the objective equals Q^± to 1e−16;
  - all block eigenvalues are ≥ −1e−16.
- Solver: Clarabel at n ≤ 3. At n = 4 the coefficient matrix is dense (svec × 3416), which Clarabel's sparse KKT
  cannot hold, so `barrier.py` is used instead: a dense big-M primal barrier method whose dual certificate
  X = μF⁻¹ is reported with its residual. On n = 2, 3 it reproduces Clarabel's values to about 1e−6.

**Results at n = 3 (Clarabel, all three blocks).** Every value is 0 to 1e−9:
- Q⁻_3 mod ideal and Q⁻_3 on all z;
- Q⁺_3 mod ideal and Q⁺_3 on all z.

So four replicas certify Q⁻_3 even without the ideal, which two replicas cannot do (D's certificate needs
−¼|zᵀz|²).

`barrier.py` also contains `pdsolve`, an infeasible-start primal-dual method (HKM direction, Mehrotra
predictor-corrector, Schur complement through dsyrk). It converges in about 16 iterations, at about 45 s per
iteration at n = 4, and is what produced the n = 4 numbers below. The pure barrier `LMI.solve` was too slow.

**Results at n = 4, four replicas: (C⁺_4), Q⁺_4|x|⁴ on all x with no ideal (`solve4s.py`, primal/dual
objectives of `pdsolve`, residuals ≤ 1e−10):**

| blocks | primal | dual | verdict |
|---|---|---|---|
| zzzz + zzzb | +1.87e−6 | −3.06e−6 | 0 |
| **zzzb only** (charge 2, z⊗z⊗z⊗z̄) | +6.5e−7 | −1.87e−6 | **0** |
| (for comparison, F: three replicas, even modulo the ideal) | | | −1.12e−3 |
| zzzz only (charge 4) | −1.464 | −1.462 | fails badly (the solver stopped at a singular S near the end) |

Also at n = 4, four replicas, zzzb only: **Q⁻_4|z|⁴ on all z (no ideal): primal +4.3e−6, dual −7.9e−6, so 0.**

Reading.
- The ladder law holds at **level 5 on its Q⁺ side**. Three replicas give −1.12e−3. Four replicas give 0 (to
  about 3e−6) for Q⁺_4 on all x, without the ideal.
- So (C⁺_4), the necessary condition that Lemma R extracts from the Conjecture at n = 5, **holds numerically**.
- As at three replicas, one charge block suffices. The extension by one replica of F's essential block
  z⊗z⊗z̄ is the block z⊗z⊗z⊗z̄; the charge-4 block alone is useless.
- Q⁻_5 itself at n = 5 was not computed (§5).

### 4b. Minimal structure of the four-replica certificate at n = 4 (Q⁺_4|x|⁴, all x, zzzb block only)

| blocks kept (zzzb only) | primal | dual | verdict |
|---|---|---|---|
| all λ ∈ {0..4}⁴ | +6.5e−7 | −1.9e−6 | 0 |
| no j = 0 factor | +3.8e−6 | −7.7e−6 | 0 |
| no j = 3 factor | +5.1e−7 | −7.0e−7 | 0 |
| no j = 4 factor | +9.0e−7 | −1.9e−6 | 0 |
| **λ ∈ {1,2}⁴ only** (5 sorted λ: 1111, 2111, 2211, 2221, 2222) | +9.5e−7 | −2.2e−6 | **0** |
| λ ∈ {1,2}⁴, only the Stab(λ)-trivial (fully site-symmetric) GT components | diverges (primal → −2.7e6) | | fails |

Dropping one sorted λ inside {1,2}⁴ (zzzb, Q⁺_4, all x):

| dropped λ | result |
|---|---|
| 2222 | diverges (infeasible) |
| 2221 | diverges (infeasible) |
| 2211 | −1.54e−2 (primal = dual) |
| 2111 | −8.1e−5 (primal −8.31e−5, dual −8.10e−5, dual residual 8e−8; still iterating when stopped, but clearly below 0) |
| 1111 | 0 (+1.9e−6 / −2.0e−6) |

So the **minimal pattern** is: the zzzb block, with λ ∈ {2222, 2221, 2211, 2111} (every site j ∈ {1,2}, at least one
site j = 2), and with the non-trivial S_n-isotypic GT components. It is only numerical: I did no exact rounding.
The n = 4 zzzb block formulas were also validated on the exact moments of a random generic z (relations residual
1e−15, objectives exact, minimum block eigenvalue −3e−20; `mom4.py`, `val4_zzzb.log`).

**The same language for F's certificate.** F's three-replica certificate of Q_4 (n = 4, block zz z̄) needs:
- the j = 0 (ε) sectors: dropping them gives −1.24e−2;
- j = 3: dropping it gives −6.4e−4;
- λ outside {1,2}⁴: keeping only {1,2}⁴ gives −1.5e−2.

The four-replica certificate of Q⁺_4 needs none of these. It lives entirely on the per-site sectors j = 1
(multiplicity 6) and j = 2 (multiplicity 6) of A_4, but it needs the non-symmetric S₄-isotypic parts. So the
ε / Λ³ sectors that are essential at the minimal level are not essential one replica higher. The extra replica
replaces them: the four-replica j ∈ {1,2} multiplicity spaces contain the ε⊗ε contractions, since for even k the
O(3) and SO(3) commutants coincide.

Side fact used for the slices: for an isotropic site w, ψ_zzzb(w) = w⊗w⊗w⊗w̄ has no j = 1 (or j = 0) component
(weights j = 2, 3, 4: 0.714, 0.25, 0.036). For a real site the weights are j = 0, 2, 4: 0.2, 0.571, 0.229.

### 4c. Where the new site has to be entangled (3 → 4, three replicas; `cut3.py` with `PPTJ`)

The PPT-across-(123 | 4) constraint was imposed only on the blocks whose appended-site sector is j₄:

| PPT imposed on blocks with | max t |
|---|---|
| j₄ = 1 only (multiplicity 3: the pair contractions K12, K13, K23 of F's §2) | **−1.87e−4** (the whole obstruction) |
| j₄ = 2 only (multiplicity 2: the pseudo-tensor maps T1, T2) | −2.6e−7 (= 0) |
| j₄ = 0, 3 | multiplicity 1, so PPT is automatic |

So **the entanglement a recursion must create sits exactly in the vector (j = 1) channel of the appended site.**
That channel is the 3-dimensional space spanned by the three ways of contracting two of the three replicas at
the new site and passing the third one through. Everything else can be a separable (product-law-like) transfer.

## 5. Why a recursion that uses the n-copy certificate as a black box cannot work, and where it breaks

Write z = Σ_{i=1}^{3} z_i ⊗ e_i (the appended site). Then

    2^{n+2} Q_{n+1}(z) = ⟨ξ₀|3A⁻ − 2A⁺|ξ₀⟩ − ⟨ξ₁|2A⁻ + A⁺|ξ₁⟩ + ⟨ξ₂|A⁺|ξ₂⟩,    ξ_j = (I ⊗ E_j)|z z⟩,

with A^± = X^{⊗n} ± Y^{⊗n} the n-site two-replica operators (from (1a) with X = 2F − I, Y = 2D − I, per site (x ± y)/2 = (3, −2, 0) and
(−2, −1, 1) on E₀, E₁, E₂; checked to 1e−15 at n + 1 = 2, 3, 4 by `check_letters.py`). Equivalently Q_{n+1} is a linear functional of the
9 × 9 letter-resolved matrices ⟨z_a z_b|A^±|z_c z_d⟩, the compression-notes object.

A recursion that uses the level-n certificate Y_n only through letter-resolved evaluations ⟨Ψ_I|Y_n|Ψ_J⟩,
Ψ_I = z_{i₁} ⊗ z_{i₂} ⊗ z̄_{i₃} ⊗ ⋯, contracted against a weight W_{IJ} coming from the new site, produces
exactly Y_{n+1} = Y_n ⊗ W. Any sum of such terms with PSD weights is separable across the cut. Allowing positive
maps L_m on the old sites (Y_{n+1} = Σ L_m(Y_n) ⊗ R_m) keeps it separable. §3 / §4c show that **every certificate
at 3 → 4 is non-PPT across the new cut, with the defect in the j = 1 channel**. Hence:
- (i) no product-law / transfer / black-box recursion exists at the minimal degree;
- (ii) a working map must be genuinely entangling, Y_{n+1} = Σ_r V_r (Y_n ⊗ R_r) V_r† with V_r = Σ_m A_m ⊗ B_m
  coupling old sites and the new one;
- (iii) such a V must lift k replicas to k + 1 on the old sites.

Point (iii) is the obstruction I could not get past. An O(3)-equivariant per-site map V^{⊗k} → V^{⊗(k+1)} has an
odd number of strands, so it exists only through ε (SO(3); −I is a global phase here, so that is allowed). Worse,
V†ψ_{k+1}(z) is then **not** of the form ψ_k(x) for any x. The level-n certificate is only known to be
nonnegative on vectors ψ_k(x), not on these lifted vectors. So positivity of the appended blocks is not
inherited, and the identity in n would have to be proved from scratch at each level. This is the same
phenomenon as the compression-notes minimax obstruction (a fixed convex statement about the 9 × 9 matrix cannot
work), seen from the certificate side.

I did not find an explicit entangling formula reproducing 3 → 4 exactly, so step 3 (an all-n proof) was not
reached.

## 6. Summary

**Recursion found?** No. The natural candidates are excluded at the first step, and the obstruction is
localised.
- **Product-law / transfer recursions** Y_{n+1} = Σ L_m(Y_n) ⊗ R_m are separable across the new cut. At 3 → 4
  (minimal degree, three replicas) no certificate is even PPT across 123 | 4: margin −1.84e−4. Across 12 | 34 the
  margin is −1.08e−3, and with PPT at every site −5.8e−3.
- **Where the entanglement sits.** The whole defect is in the j = 1 (pair-contraction K12/K13/K23) channel of the
  appended site (−1.87e−4). PPT on the j = 2 channel costs nothing.
- At n ≤ 3 the certificates are product-separable (D's is a sum of products of per-site projectors). Q⁺_3, the
  Lemma-R shadow of Q_4, also has a PPT-everywhere certificate.
- **Black-box recursions** that feed letter-resolved evaluations of Y_n into a PSD weight are separable by
  construction, so they are excluded too.
- An entangling recursion needs an O(3)-equivariant replica lift V^{⊗k} → V^{⊗(k+1)} on the old sites. Such a lift
  exists only through ε, and it maps ψ_{k+1}(z) out of the set {ψ_k(x)} on which Y_n is known to be nonnegative.
  So positivity of the appended blocks is not inherited. This is where the attempt breaks.

**n = 5.** I did not solve Q⁻_5 itself.
- Estimated size: about 6×10⁴ free moment parameters, a dense Schur complement of 20–40 GB, against 15 GB of RAM.
  The coordinator dropped it.
- Its affordable necessary condition (C⁺_4) holds: by Lemma R, four replicas must certify Q⁺_4|x|⁴ on all x with
  no ideal. They do: value 0 to about 3e−6 (primal/dual), with the zzzb block alone. Three replicas give
  −1.12e−3 (F).
- Four replicas also certify Q⁻_4|z|⁴ on all z without the ideal (0 to 8e−6).
- So the ladder law holds through level 5 on the Q⁺ side.
- By the product law and the two one-site Gram forms Q⁺_1|y|⁴ = ½⟨ψ|D₁₂⊗I|ψ⟩ and
  Q⁻_1|y|⁴ = ¼⟨ψ|I − F₃₄|ψ⟩ (both charge 2), the n = 5 Conjecture therefore holds on every product slice
  x ⊗ y (1 | 4 cuts). That is the product law only, not the entangled part.

**Proved (exact or elementary).**
- Lemma R and its corollary: the Conjecture at n + 1 implies (C⁺_n), a ladder-level certificate of
  Q⁺_n|x|^{2(n−2)} on all x with no ideal. Hence F's exact n = 4 certificate contains an exact level-3 certificate
  of Q⁺_3|x|² by compression. This was not extracted explicitly.
- The letter identity 2^{n+2}Q_{n+1} = ⟨ξ₀|3A⁻−2A⁺|ξ₀⟩ − ⟨ξ₁|2A⁻+A⁺|ξ₁⟩ + ⟨ξ₂|A⁺|ξ₂⟩, checked numerically to
  1e−15.
- D's n = 3 certificate is product-separable.

**Numerical (floating point, primal and dual reported).** Everything else:
- the PPT tests (Clarabel);
- the four-replica n = 3 values (Clarabel);
- the four-replica n = 4 values and ablations (`pdsolve`).

**Not done.**
- Exact rounding of the four-replica n = 4 certificate.
- PPT tests with more replicas than the minimum. A separable transfer at higher degree is not excluded.
- An all-n proof.

## Scripts
- `cut3.py`: three-replica certificates with partial site symmetry, with PPT across cuts (`NOISO`, `PPTJ`).
- `site4.py`: per-site four-replica data (105 matchings, 14 relations, A_4 matrix units).
- `orbits4.py`, `save_orb4.py`: orbits; `orb4_n4.npz`.
- `rep4.py`: four-replica relaxation (relations, isotropy, objectives Q^±|z|⁴, GT block splitting, validation).
  Caches `lin4_n4.npz`, `site4_data.pkl`.
- `fastblocks4.py`, `build4.py`: coset-sum block assembly. `blk4_n4_zzzb_p*.pkl` is kept (2.2 GB). The zzzz and
  zzbb pickles were deleted for disk space; `build4.py` rebuilds them.
- `barrier.py`: dense LMI solvers (`LMI.solve` barrier, `pdsolve` primal-dual).
- `solve4s.py`: n = 4 driver with block filters.
- `solve4b.py`, `run4.py`: n ≤ 3 drivers.
- `mom4.py`, `val4.py`: validation on true moments. `check_letters.py`: the letter identity.
- `anal_dual.py`: dual block ranks. `gtsizes.py`, `sizes4.py`: block sizes.
- Logs: `pd4_*.log`, `cut3_*.log`, `mom4.log`, `val4_zzzb.log`.
