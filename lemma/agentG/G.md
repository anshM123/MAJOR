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
