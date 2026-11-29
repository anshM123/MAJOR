# Agent F: three replicas at the isotropic skew endpoint

Target (agent D's form): for z ∈ (ℂ³)^{⊗n} with |z| = 1 and zᵀz = 0,

    Q_n(z) = Σ_K (−1/2)^{n−|K|} ‖Im ρ_K‖² ≥ 0.

All scripts are in this folder. "Exact" means rational arithmetic. Everything else is floating point (Clarabel or
HiGHS), with the solver status given. Nothing was committed. I did not re-verify earlier agents' results.

## 0. Summary

| statement | n = 3 | n = 4 | n = 5 |
|---|---|---|---|
| two-replica LP (D), min Q_n | 0 | −127/1264 | −95/1152 |
| three-replica commutative (Gelfand–Tsetlin) sector LP, min Q_n | 0 | −0.0422 | not run |
| **three-replica SDP**, min Q_n | 0 | **0** (±2e−8) | **−2.2045e−3** |
| three-replica SDP, charge-1 block z⊗z⊗z̄ only | 0 | 0 (±6e−9) | −3.6228e−3 |
| three-replica SDP, min Q⁺_n (real-projector side) | 0 | −1.12e−3 | not run |

- **Proved (computer-assisted, exact rational):** Q_4 ≥ 0 for every isotropic z. The proof is a degree-6 sum of
  squares of cubic O(3)-covariant vectors of z⊗z⊗z̄, modulo the isotropy ideal (§3).
- **D's n = 4 witness is excluded** by the three-replica positivity. It takes PSD-ness of two specific Gram matrices
  of cubic vectors together; neither one alone excludes it. It is not excluded by any rank bound, because none is
  visible at degree 6 for qutrits (§2).
- **Three replicas fail at n = 5.** The pattern over two and three replicas is: k replicas certify Q⁻_n exactly for
  n ≤ k + 1 and Q⁺_n for n ≤ k. Q⁺_n(z)·S_A(w) = Q⁻_{n+1}(z⊗w) links the two sides (§4). So in this family the
  certificate degree must grow like 2(n − 1). This is a sharper, concrete form of Barrier 1.
- **The cut (Schmidt) route for the pair |S_B| ≤ S_A**, done through Schur products, closes only when the cut has
  Schmidt rank one, which is D's product law. It fails numerically for every other cut tested: generic cuts already
  at n = 2, and Schmidt rank two even with real local spans (§5). No every-n statement is proved.

## 1. The degree-6 relaxation (`rep3.py`, `rep3_clar.py`)

**Moment variables.** For each site s, take a perfect matching m_s of six slots: a0, a1, a2 (three copies of z) and
b0, b1, b2 (three copies of z̄). Let L(t) be the full δ-contraction of z⊗z⊗z⊗z̄⊗z̄⊗z̄ along t = (m_1, …, m_n).
These are identified under:
- S₃ × S₃ relabelling of the replicas;
- conjugation a ↔ b (L becomes real after averaging z ↦ z̄, which fixes Q and isotropy);
- site permutations S_n.

This leaves 8, 27, 89 and 269 variables at n = 2, 3, 4 and 5.

**Constraints.**
- Normalisation: L(|z|⁶) = 1.
- Isotropy: L(t) = 0 whenever one same-type pair (a_i a_j or b_i b_j) is matched at every site.
- PSD of the O(3)^n-twirled Grams of the two charge sectors, ψ₃ = z⊗z⊗z and ψ₂₁ = z⊗z⊗z̄.

**Block structure.** Per site, the commutant of O(3) on (ℂ³)^{⊗3} is the Brauer algebra
B₃(3) ≅ ℂ ⊕ M₂ ⊕ M₃ ⊕ ℂ, for the irreps j = 3, 2, 1, 0 with multiplicities 1, 2, 3, 1. Here j = 0 is the
pseudoscalar Λ³ = ε. So:
- the blocks are indexed by λ ∈ {0, 1, 2, 3}^n (sorted, by S_n symmetry), and have size ∏ m_{λ_s};
- they are further reduced by the global replica symmetry of ψ: S₂ for ψ₂₁ and S₃ for ψ₃;
- the reduction loses nothing, because the orbit identification already enforces that symmetry.

**What it contains.** The relaxation contains agent D's whole two-replica LP: trace out replica 3, and use
z = (contraction)·ψ₂₁ with |z| = 1. Purity relations of every order up to degree 6 (Tr ρ_K³ = Tr ρ_{K^c}³ and so on)
hold automatically, since the variables are moments of one pure z.

**Validation.** At n = 2, 3, 4, random isotropic z give moments that satisfy every constraint, with block eigenvalues
≥ −3e−16. The objective equals Q_def to 2e−16.

**Results.** Final solves (`rep3_clar.py`):

| n | all blocks | charge-1 block z⊗z⊗z̄ only |
|---|---|---|
| 3 | +1.5e−8 | not run |
| 4 | −1.6e−8 | −5.7e−9 |
| 5 | −2.2045e−3 (primal = dual) | −3.6228e−3 (primal = dual) |

The dual at n = 4 is attained, with bounded norm (`attain4.py`). The ψ₃ block alone is unbounded.

**Ablations at n = 4** (charge-1 block, `ablate4.py`). Dropping any of the following makes the value negative:

| dropped | min Q |
|---|---|
| blocks with a j = 0 (ε) factor | −1.24e−2 |
| blocks with a j = 3 factor | −6.4e−4 |
| everything outside λ ∈ {1,2}⁴ | −1.5e−2 |
| blocks with more than 3 sites at j = 1 | −2.7e−3 |

The commutative relaxation is also too weak. Use the Gelfand–Tsetlin projectors (pair irrep j′ inside total j), for
all three chains and any chain per site (`rep3_lp.py`). This gives −0.0422 at n = 4. So the multiplicity
(non-commutative) coupling is essential.

## 2. What excludes D's n = 4 witness (`witness_clar.py`, `witness_fam*.py`, `explicit4.py`)

**Pinning the witness.** D's exact pseudo-enumerator fixes every degree-4 moment:
- each two-replica tuple O ∈ {I, F, D}⁴ is given by I = E₀ + E₁ + E₂, F = E₀ − E₁ + E₂, D = 3E₀ applied to e;
- these give 9 orbit values, consistent with the orbit identification (checked);
- Q recomputed from them is −0.100475 = −127/1264.

I then maximised the common smallest-eigenvalue margin of sets of degree-6 blocks.

**Which blocks exclude it:**
- All blocks: margin −1.9e−3, so it is excluded.
- ψ₂₁ blocks with λ ∈ {1,2}⁴: −1.5e−3.
- A minimal subset: the two ψ₂₁ blocks λ = (1,1,1,1) and (2,1,1,1) together give −1.1e−3.
- Each of these alone, and every other single block, gives margin 0. Single blocks do not suffice.
- The ε (j = 0) blocks and the ψ₃ blocks do not exclude it.

**In explicit terms.** At each site, the three O(3)-equivariant maps V^{⊗3} → V are the pair contractions K12, K13
and K23. Let φ_c = (⊗_s K_{c_s})(z⊗z⊗z̄) for c ∈ {12, 13, 23}⁴. Examples:
- K13 at every site gives z itself;
- K13 on S and K23 on S^c gives Z_S Z_S^† Z_S;
- K12 contracts z with z at that site.

Let τ = (T1, T2) be the two pseudo-tensor maps V^{⊗3} → Sym²₀V, sym₀[x⊗(y×w)] and sym₀[y⊗(x×w)].

**The excluding constraint is the joint statement:**

    Gram(φ_c : c ∈ {12,13,23}⁴) ⪰ 0   and   Gram((τ ⊗ K^{⊗3})(z⊗z⊗z̄)) ⪰ 0,

an 81- and a 54-vector Gram, of degree 6. The second Gram involves one ε, so it is a 3×3-minor (Plücker-type)
invariant at one site.
- Either Gram alone has margin about 0, so it does not exclude the witness.
- Together they give margin −4.3e−2 in this basis.
- The z·z contractions K12 are needed in both. Dropping them gives +2.6e−9.

The mechanism is not linear in the degree-4 data. Through Schur complements, PSD-ness of these Grams gives quadratic
constraints on the degree-4 moments. An example is L(|z|²Tr ρ_S²)² ≤ L(|z|⁶) L(Tr ρ_S³), the 2×2 minor on {z, φ_S}.
The witness, a fake mixture of zero-like enumerators (mostly that of w^{⊗4}), cannot satisfy them all at once.

**Candidates the task named:**
- **Rank and Schmidt-rank bounds.** These are invisible at degree 6 for qutrits. Λ⁴ℂ³ = 0 first appears with four
  replicas, so they first constrain at degree 8. The single-site dimension enters at degree 6 only through δ = 3 and
  dim Λ³ = 1.
- **Three-replica purity.** This is built in, and is not by itself enough: the LP of moment equalities plus
  degree-4 PSD is exactly D's LP.
- **What does it.** The cheapest exclusion is the two non-commutative cubic Gram conditions above.

## 3. Exact degree-6 certificate for n = 4 (computer-assisted)

**Theorem (F, n = 4).** For every z ∈ (ℂ³)^{⊗4} with zᵀz = 0,

    Q_4(z) |z|² = Σ_k ⟨Y_k, G_k(z)⟩ ≥ 0,

where:
- G_k(z) is the S₄-averaged Gram matrix (real part) of the vectors ((⊗_s M_{t_s})(z⊗z⊗z̄))_t;
- t ranges over the family tuples of the sorted type λ_k, reduced by the replica-1↔2 swap;
- per-site maps:
  - j=3: P₃, the projector onto Sym³₀;
  - j=2: T1, T2;
  - j=1: K12, K13, K23;
  - j=0: ε;
- Y_k = N_k Z_k N_kᵀ, with N_k and Z_k ⪰ 0 rational, and κ = 0.

So Q_4 ≥ 0 on isotropic z, the isotropic skew endpoint at four copies.

**Construction.**
- `exact4.py`: the rational formulation (33 blocks), with all per-site coefficients exact (denominators 30, 6, 1).
- Facial reduction:
  - the exact zeros are w^{⊗4}, w⊗w⊗X (X real), and GHZ₃⊗w, with w = e₀ + ie₁ (`exact4_zeros.py`);
  - numerical descent found a further generic family of zeros (`zero_search4.py`, `zero_analyze4.py`; every
    random start converged to one): z in a product of real planes ⊗_s span_ℝ{·,·} ⊗ ℂ, i.e. a real-qubit subspace,
    with all one-site bilinear marginals Tr_{rest}(zzᵀ) = 0 and Schmidt ranks 2 on 1|3 cuts and 4 on 2|2 cuts;
  - their ranges give exactly the numerical dual kernels, block by block;
  - 22 blocks keep free directions; the largest has free dimension 25 (inside λ = 1111, size 41).
- `exact4_cert.py` and `red_cvx.py`: the reduced dual is strictly feasible, with common minimum eigenvalue 1.13e−3
  and κ = 0.
- `exact4_round.py`: rounding and exact checking.
  - Round to denominators ≤ 10⁶; the residual is 3.6e−7.
  - Make the exact min-norm correction on 78 independent rows.
  - The identity holds exactly on all 85 non-isotropy coefficients.
  - All 22 Z_k are exactly PSD (rational LDLᵀ).
  - The certificate is saved in `exact4_certificate.pkl`.
- `verify4.py`, independent numerical checks:
  - certificate value = Q_4(z) to 4e−15 on random isotropic z;
  - the orbit-form G_k equals the directly computed explicit-vector Gram to 4e−15, with no orbit bookkeeping;
  - G_k is PSD.

**Remark.** n = 4 was already covered, for Hermitian rank-two C, by the four-replica certificate in
`four-replica-notes/`. What is new is that degree 6 (three replicas) suffices for the isotropic skew case, using only
the charge-1 block.

## 4. Replica-level law and the Q⁺ / Q⁻ shift (`pair_rep2.py`, `pair_rep3.py`)

| relaxation | Q⁻_n = Q_n exact for | Q⁺_n exact for | first failure |
|---|---|---|---|
| 2 replicas (D's LP) | n ≤ 3 | n ≤ 2 | Q⁺_3 = −0.115, Q⁻_4 = −0.100 |
| 3 replicas (SDP) | n ≤ 4 | n ≤ 3 | Q⁺_4 = −1.12e−3, Q⁻_5 = −2.20e−3 |

Here Q⁺_n means Q⁺ on isotropic z, i.e. the real rank-two projector endpoint. The table is explained by the dilation
(D's product law with an isotropic site w, where r_w = −1):

    Q⁻_{n+1}(z⊗w) = Q⁺_n(z) S_A(w).

So Q⁺_n has the difficulty of Q⁻_{n+1}. Put the level of Q⁻_n at n and the level of Q⁺_n at n + 1. Then **k replicas
certify exactly up to level k + 1** (checked for k = 2, 3).

- **Consequence.** Within the O(3)-twirled pure-state replica hierarchy, the degree must be at least 2(n − 1) at n
  copies. A certificate whose degree grows linearly is forced. Bounded degree, and even degree o(n), cannot work if
  the law persists.
- **Not tested.** Four replicas, which would test the law at n = 5. The per-site Brauer algebra B₄(3) has 105
  diagrams and is no longer faithful for d = 3, and enumerating 105⁵ tuples is out of reach for this code.

## 5. Item 2: the pair statement along a cut (`cut_schur.py`)

**Exact identity (checked to 1e−15).** Take a cut A|B and the Schmidt form z = Σ s_k a_k⊗b_k. Put X_kl = a_k a_l^†
and c_kl = s_k s_l. Then

    S_A = cᵀ(G^A ∘ G^B)c,   S_B = cᵀ(H^A ∘ H^B)c,
    G[(kl),(mp)] = ⟨X_kl, X_mp⟩_q,   H[(kl),(mp)] = ⟨X_kl, X̄_mp⟩_q,

with ⟨X,Y⟩_q = Σ_{K⊆A} (−½)^{|A∖K|}⟨Tr_{A∖K}X, Tr_{A∖K}Y⟩. Hence

    S_A ± S_B = ½cᵀ[(G^A+H^A)∘(G^B±H^B) + (G^A−H^A)∘(G^B∓H^B)]c.

So the pair follows by Schur if G^X ± H^X ⪰ 0 on both sides X = A, B.

**Which operator space is involved.**
- G is the q-Gram on End(𝒜), with 𝒜 = span{a_k}. For r ≤ 2 every element has rank ≤ 2, so G ⪰ 0 by EP.
- H pairs X_kl with the conjugate basis X̄_mp. So G ± H are not q-forms on any fixed operator space. They mix 𝒜 and
  𝒜̄: the coefficients are not conjugated, the basis is.

So:

- **Proved (identity plus induction).** If r = 1 on the cut, then G ± H = 2Q^±(a) and the pair propagates. This is
  exactly D's product law. No larger class follows from this splitting.
- **Where it breaks (numerical, `cut_schur.py`).** Smallest eigenvalues of G ± H:

  | case | smallest eigenvalue of G ± H |
  |---|---|
  | random isotropic, n = 2, cut 1\|1 | −1.000 (q_1 is not PSD on End(ℂ³)) |
  | random isotropic, n = 4, cut 2\|2 | about −0.9 |
  | complex rank-2 sum, after isotropisation (Schmidt rank 4) | −0.26 |
  | Schmidt rank 2, real local spans | −0.04 on one side, −0.005 on the other |
  | rank one | ≥ 0 |

  Restricting to rank ≤ 2 operators is not preserved by the cut. The cut images of a rank-two C are Σ_m M_m φ N_m^†,
  two-Kraus images, which have rank > 2 for generic φ. Only the rank-one φ slice is controlled, and that slice is
  exactly the block-positivity of κ_A(φ) = q_A(Γ_A φ).
- **Conclusion.** I found no restricted operator space that the cut preserves and on which EP induces positivity,
  other than the Schmidt-rank-one / products-of-planes class.

**What is left.** A cut certificate must pair two block-positive forms: q(C) = ⟨K_A, ξ^{⊗|B|}⟩, with K_A
block-positive by EP_{|A|}, and ξ = I − ½|I⟩⟨I| = W^Γ. That pairing is not ≥ 0 for general block-positive K_A (take
K = |Ω⟩⟨Ω|, value −3/2). So the structure of K_A(C) must enter. This is Barrier 2 in cut form, and I did not get past
it.

## 6. Item 3: precise statements

1. **Proved:** Q_4 ≥ 0 on isotropic z, by an exact degree-6 certificate (§3).
2. **Proved:** D's two-replica n = 4 witness is not realisable. It violates the joint PSD-ness of the two cubic
   Gram families of §2 (exclusion found numerically, margin −1.1e−3). That is the cheapest exclusion found. No
   rank-type or determinantal identity is involved below degree 8.
3. **Numerical, robust (primal = dual):** three replicas fail at n = 5 (−2.2045e−3), and for Q⁺ at n = 4.
4. **Conjecture (replica ladder; the cleanest every-n statement this route yields).** For every n ≥ 3,

       Q_n(z)|z|^{2(n−3)} ∈ Σ_{(n−1)-replica} + (zᵀz),

   where the first term is the cone of O(3)^n-twirled Gram forms of z^{⊗a}⊗z̄^{⊗b}, a + b = n − 1. For n = 3 this
   is D's two-block certificate; for n = 4 it is §3, where the single block z⊗z⊗z̄ suffices.
   - Proving it for all n would prove the endpoint.
   - It is a family of certificates whose degree grows with n, so it is consistent with Barrier 1.
   - It is not a single lemma: I found no recursion linking the n = 3 and n = 4 certificates. The product law does
     not transport them, because it applies only to product states.
   - Tested only at n = 3 and n = 4.

## Scripts

**Relaxations**
- `rep3.py`: relaxation builder, with validation and the cvxpy solve.
- `rep3_clar.py`: direct Clarabel solve; needed at n = 5.
- `rep3_lp.py`: the Gelfand–Tsetlin sector LP.

**Witness exclusion**
- `witness_clar.py`, `witness_fam.py`, `witness_fam2.py`: block-by-block and family tests against D's pinned witness.
- `explicit4.py`: the same tests with explicit vector families.

**Ablations and the dual at n = 4**
- `ablate4.py`: block ablations.
- `dual4.py`: dual weights.
- `attain4.py`: dual attainment.

**Exact certificate pipeline** (run in this order)
1. `exact4.py`
2. `exact4_zeros.py`
3. `zero_search4.py`
4. `zero_analyze4.py`
5. `exact4_cert.py`
6. `red_cvx.py`
7. `exact4_round.py`
8. `verify4.py`

**Pair and cut**
- `pair_rep2.py`, `pair_rep3.py`: the Q⁺ side.
- `cut_schur.py`: §5.

**Logs:** `*.log`.
