# Agent RI: positivity on real strongly balanced rank-two projectors (RI_N), N = 9 first

Target (from `agentZR/ZR.md` §6): (RI_N) q_N(Π) > 0 for every real rank-two projector Π whose range is a 1-uniform
2-dim subspace (a ((N,2,2))₃ code), at odd N. Dual form: q_N = 2(5/6)^N Σ_j (−1/5)^j B_j, B_j = ½Σ_{wt E=j}‖ΠEΠ‖²_F.

Labels: **[repo]** already in the user's repo or the notes (with citation); **[proved]**; **[exact]** (exact rational
arithmetic or an identity checked to machine precision); **[numerical]** (floating-point SDP/LP; solver and tolerance
stated); **[conjectured]**. Nothing here is committed; the user's repo was only read.

(Sections are filled in below as results come in; see §6 for the summary and the remaining gap.)

## 0. What is already known / ruled out (do not re-derive)

- **Prop 19** [repo] (`support-and-projector-notes/NOTES.md` l. 690–710; certificates `code/global_reductions/check_enumerator_lp.py`):
  the two-replica enumerator relations (A_0 = B_0 = 1, ΣA_j = 3^N/2, B_j ≥ A_j ≥ 0, MacWilliams
  B(x,y) = (2/3^N)A(x+8y, x−y), shadow coefficients of A(4x+2y, x−y) ≥ 0, A_1 = B_1 = 0) give q_3 = 3/2, q_4 ≥ 11/12,
  q_5 ≥ 5/8, q_6 ≥ 9/16, q_7 ≥ 1239/5344, q_8 ≥ 6487/45408, and at N = 9 the LP optimum is −5515759/22425216 (an
  explicit rational enumerator). This LP is exactly the qudit LP of Huber–Eltschka–Siewert–Gühne (arXiv:1708.06298,
  Thm 4, with the shadow inequality) at D = 3, K = 2, d = 2 (`transfers/QCODE_SDP.md` §2b).
- **2-uniformity does not rescue it** [repo] (NOTES l. 998): with A_2 = B_2 = 0 as well the LP is negative at N = 10, 11.
- **t-uniformity needed grows linearly** [repo] (`OBSTRUCTIONS.md` l. 116–122): least t with positive LP optimum is
  1 (N ≤ 8), 2 (N = 9), 3 (10–16), …, 8 (N = 33), ≈ N/4.3.
- **Three-replica U(3) relaxation** [repo] (OBSTRUCTIONS l. 123–125; WORKING_NOTES entry 520(b)): equal to the LP for
  N ≤ 8 except N = 7 (0.252 vs 0.232); Clarabel failed at N = 9 (never computed there).
- **Two-replica real (O(3)) relaxation on real balanced projectors** [repo] (OBSTRUCTIONS l. 700–703,
  `two_replica_balanced.py`): reproduces Prop 19 at t = ½ (negative at N = 9).
- **Facet obstruction** [repo] (OBSTRUCTIONS l. 260): in identity-count coordinates the endpoint is a facet, so no
  finite LP certificate in Pauli weights avoids the endpoint inequality itself. (This concerns general rank-two C; on
  the balanced class Prop 19 shows finite certificates do exist for N ≤ 8.)
- **Fixed-degree certificates modulo balance fail** [repo] (OBSTRUCTIONS l. 707–722) for odd N ≥ 63.
- **CR** [notes] (`agentCR/CR.md` §4): r ≡ 1/5 on the strongly balanced class at n = 3; q_5 ≥ 5/8 reproved; the
  middle-level purities that a fixed family of linear relations cannot control appear at n = 9 (CR.md l. 416–418).
- **ZR** [notes] (`agentZR/ZR.md` §5c): numerical minima on the strongly balanced class 3/2, 0.6316, 0.3927 (N = 3, 5, 7)
  and 0.3106 at N = 9 (cyclically invariant search, not converged). RM₃(2,2)-encoded operators at N = 9 give
  q ≥ 0.1497‖C‖² (NOTES l. 736–743). No balanced zero is known at any N.
- **Four-replica relaxation** [repo] (`four-replica-notes/NOTES.md` §1): exact for all rank-two projectors at n ≤ 4,
  −7.47·10⁻³ at n = 5; its copy-symmetric variable space at N = 9 has C(31, 9) ≈ 2·10⁷ coordinates (C[S_4] is
  23-dimensional per copy), so it is out of reach here.

---

## 1. The baseline LP, and how it fails (numerical unless stated)

`enum_lp.py` rebuilds the Prop 19 LP (A_0 = 1, A_1 = B_1 = 0, ΣA = 3^N/2, B ≥ A ≥ 0, shadow ≥ 0). It reproduces
3/2, 11/12, 5/8, 9/16, 0.231849 (= 1239/5344), 0.142860 (= 6487/45408) for N = 3…8 and −0.245962 at N = 9
[exact: `exact_lp_vertex.py 9 1/2` recomputes the vertex −5515759/22425216 in rationals and checks feasibility].

**The N = 9 vertex** (A_j; B_j = MacWilliams):
A = (1, 0, 14.01, 90.05, 439.5, 0, 0, 0, 6996.5, 2300.4), B = (1, 0, 14.01, 319.5, 439.5, 794.3, 158.3, 9546.6, …).
- A_2 = B_2: every weight-2 Weyl operator acts on the code as a scalar (Knill–Laflamme to weight 2: a ((9,2,3))₃-type
  impure point);
- the dual-form terms are (1, 0, +0.560, **−2.556**, +0.703, −0.254, +0.010, −0.122, +0.032, −0.008): the failure is
  entirely B_3/125 = 2.56 > 1 + B_2/25 + B_4/625. Large B_3 means many nearly pure 3-site marginals (each triple T
  contributes 27‖Tr_TΠ‖² = 2[1 + …] to the B-sums); the LP does not see the monogamy that forbids this for overlapping
  triples (for products of GHZ triples, only 3 of the 84 triples are pure);
- A_5 = A_6 = A_7 = 0.

**Werner-parameter threshold of the LP** (`lp_t.py`, objective q_N(t) = (4/3^N)Σ(1−3t)^{N−j}A_j, rescaled HiGHS):

| N | 5–8 | 9 | 10 | 11 | 12 | 13 | 14 … 40 |
|---|---|---|---|---|---|---|---|
| largest t with LP ≥ 0 | ½ | 0.44285 | 0.42235 | 0.37258 | 0.34983 | 0.33613 | 1/3 (fails for every t > 1/3) |

[numerical] So from N = 14 on the enumerator LP certifies nothing beyond the trivial PPT point t = 1/3. (An exact
rational confirmation at N = 14 was attempted, `exact_lp_point.py`; it needs the implicit equalities of the LP treated
exactly and was not finished.) This is the precise sense in which two-replica enumerator data are useless for an
infinite family, at the endpoint or below it (consistent with OBSTRUCTIONS l. 116–122 and agentPS).

## 2. Clifford-symmetrised Gram SDP: equals the LP (numerical)

`sitealg.py`, `gramsdp.py`, `solve_gram.py`. Variables: orbit averages of H_{ab} = conj(f_a)f_b, f_a = Tr(ΠD_a), over
SL(2,3)^N ⋊ S_N (for odd d the Weil representation acts on symmetric Weyl operators without phases, checked). Per site
there are 7 pair orbits; the per-site commutant is M_2 ⊕ C ⊕ C ⊕ C (checked); the copy-symmetric algebra has
C(N+6,6) dims (5005 at N = 9), block-diagonalised with GL(2) Schur–Weyl. Constraints, all valid for rank-two
projectors and checked on random projectors at N = 2, 3 (spectra to 1e−15):
H ⪰ 0; G = Gram(ΠD_aΠ) = 3^{−N}Σ_c(phase)H_{a−c,b−c} ⪰ 0; G − H/2 ⪰ 0; 3^N I − G ⪰ 0 (G/3^N is a rank-4 projector);
3^N I − (G − H/2) ⪰ 0 (rank 3); projector rows f_a = Tr(Π²D_a) (linear in H); ΠEΠ = 0 at weight one; shadow.

Result: 3/2, 11/12, 5/8, 9/16, 0.231849 at N = 3…7 (Clarabel, optimal), i.e. **exactly the LP**. This is the
quantum analogue of "symmetrised Lovász θ = Delsarte"; it agrees with agentPS's proof that every two-replica
(pure-state-decomposition) relaxation collapses to LP + shadow.

## 3. Three-replica U(3) relaxation (= Rains' k = 3 generalised shadow): equals the LP through N = 9 (numerical)

`rep3.py`, `solve_rep3.py`. T(τ) = Tr[Π^{⊗3}⊗_ν τ_ν], τ ∈ S_3^N, copy-symmetrised (C(N+5,5) = 2002 coordinates at
N = 9); Z = twirl(Π^{⊗3}) ⪰ 0 in C[S_3]^{⊗N}. Z ⪰ 0 is exactly Rains' Theorem 3 (quant-ph/9704042) with k = 3,
M₁ = M₂ = M₃ = Π and all Hermitian idempotents. Added: Λ³ ran Π = 0, Π^{⊗2}⊗(I − Π) ⪰ 0, the moments, the
three-replica strong-balance identities (§4.2), and the LP through the two-replica marginal.
Block formulas validated against the explicit twirled operator at N = 2 (spectrum to 1e−16).

| N | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|
| value (SCS 1e−7) | 3/2 | 11/12 | 5/8 | 9/16 | 0.231849 | 0.142860 | **−0.245962** |

So the generalised shadow at k = 3 adds nothing (the repo's 0.252 at N = 7 was presumably a solver artefact or a
different constraint set). The N = 9 value had never been computed (Clarabel failed there in the repo run).

## 4. What bites: the partial-transpose and covariance blocks (new)

### 4.1 Two more PSD objects in the same variables T [proved]
For Hermitian Π and per-site partial transpose PT₂ on replica 3:
- **PT**: Tr[(Π⊗Π⊗Π̄)·⊗PT₂(σ_ν)] = T(σ), and Π⊗Π⊗Π̄ ⪰ 0; its U⊗U⊗Ū twirl lies in the walled Brauer algebra
  B_{2,1}(3)^{⊗N} (irreps of dims 1, 1, 2) and is PSD. **PTcap**: Π⊗Π⊗(I − Π̄) ⪰ 0.
- **COV** (the covariance block, the three-replica analogue of the one that made the four-replica relaxation exact at
  n ≤ 4): Y = Π ⊗ |vec Π⟩⟨vec Π| ⪰ 0, vec Π ∈ H ⊗ H̄. Per site, Tr[(A ⊗ |vec B⟩⟨vec C|)PT₂(σ)] =
  Tr[(A⊗B⊗C)κ(σ)] with κ = (e,(01),(02),(12),c,c²) ↦ ((12),c²,c,e,(02),(01)) (`walled.py`, generic matrices), and
  the identity tensorises over sites, so the moments of Y are T∘κ. **COVcap**: (I − Π)⊗|vecΠ⟩⟨vecΠ| ⪰ 0.
- **Λ³** [proved]: Σ_σ sgn(σ) T(σ^{⊗N}τ) = 0 for all τ.
- **Strong balance at three replicas** [proved]: if every vector of ran Π has one-site marginals I/3, then for every
  site s, τ ∈ S_3 and σ ∈ S_3, T(τ at s, σ elsewhere) is the same for all strongly balanced planes and all N
  (each "other-sites" contraction is an entry of Tr_{s^c}|v⟩⟨u| = δ_{uv}I/3). Values computed exactly on span{g, h}
  (N = 3) and checked on a random complex plane of [[3,1,2]]₃ and of the [[4,2,2]]₃ code (stabilisers XXXX,
  ZZZ²Z², N = 4) to 1e−14 (`check_bal3.py`, `check_bal4.py`).
- **Whole relaxation on genuine points** [exact to 1e−14]: `check_genuine.py` evaluates every equality, inequality
  and PSD block of the exact relaxation on genuine strongly balanced complex planes (N = 3 in [[3,1,2]]₃, N = 4 in
  [[4,2,2]]₃): all residuals ≤ 1e−14, all blocks PSD to 1e−16 relative, objective = q_N by partial traces.

### 4.2 Exact block data
`exact_blocks.py` builds every PSD block with rational data (python-flint polynomials): irreps on rational
highest-weight spaces (Gram Q), and for the 2-dim irrep with k copies and spin component i (m = k − 2i)
R = diag(1/C(m,r))·Sym^m(Q)·Sym^m(X′(z))·det(X′(z))^i, congruent to the orthonormal block (Appendix A).
Inertia of every block agrees with the float construction on random symmetric data (`test_exact_blocks.py`).

### 4.3 Results

General (not balanced) rank-two projectors, N = 3 (true minimum 0): LP −0.705882; + Z ⪰ 0: −0.705882; + PT:
−0.568056; + COV: **−0.086195** [numerical]. So COV carries most of the strength.

Strongly balanced, all families (`cert_rep3.py`: exact data, Clarabel, then rational dual rounding):

| N | LP (Prop 19) | this relaxation | status |
|---|---|---|---|
| 3 | 3/2 | 3/2 | certificate: q_3 ≥ 1.500000 (exact rational bound) |
| 5 | 5/8 | 5/8 | certificate: q_5 ≥ 0.624998 |
| 6 | 9/16 | 9/16 | numerical (SCS) |
| 7 | 0.231849 | 0.298212 | **certificate: q_7 ≥ 0.297967** [exact, computer-assisted] |
| 9 | −0.245962 | **+0.1276 … +0.1548** | numerical only. Float data (`solve_rep3.py 9 pt cov`): 0.154780. Exact data (`cert_rep3.py 9`): 0.127580. Both Clarabel "optimal_inaccurate". Rounded dual: dual value 0.132199, but residual penalty 0.157, so the rigorous bound is only q_9 ≥ −0.0246, which is **not a certificate**. See §6. |

The certificate is a rational dual (λ free, μ ≥ 0, Y_b ⪰ 0 checked by exact LDLᵀ with positive pivots) and the
exact residual r = c − Eᵀλ − Gᵀμ − ΣF_b*(Y_b); for every genuine projector q_N ≥ λ·e − Σ|r_i|u_i with
|T| ≤ 8 and 0 ≤ A_j ≤ C(N,j)8^j. At N = 7 the residual penalty is 2.2e−4.
For comparison: numerical minima on the class are 0.3927 (N = 7) and about 0.31 (N = 9, ZR §5c).

**Ablation at N = 7** (rigorous bounds from the same pipeline; the LP, moments and A-link always included):

| families | bound |
|---|---|
| Z, PT (no COV) | 0.231847 (= LP) |
| COV only | 0.294044 |
| COV, no Λ³ | 0.277614 |
| COV, no three-replica balance | 0.294048 |
| COV, no Λ³, no balance | 0.277666 |
| Z, PT, COV | 0.295556–0.295938 |
| all six | 0.297967 |

So the covariance block Π ⊗ |vecΠ⟩⟨vecΠ| ⪰ 0 is what separates the relaxation from the LP; Λ³ adds ~0.016,
the three-replica balance identities nothing beyond the LP's A_1 = B_1 = 0.

## 5. What distinguishes N ≤ 8 from N = 9 (answer to Task 1/2's structural question)

- The LP certificates for N ≤ 8 (Prop 19) use only the gaps B_2 − A_2, B_4 − A_4, A_5, A_6 and one shadow
  coefficient. At N = 9 the LP can put B_3 ≈ 320 with A_2 = B_2 (weight-2 KL degeneracy), A_5 = A_6 = A_7 = 0,
  and B_3/125 alone exceeds 1 + B_2/25 + B_4/625.
- Every two-replica relaxation (Clifford Gram SDP §2; agentPS's pure-state decomposition) and the U(3) three-replica
  generalised shadow with Λ³ (§3) give exactly the LP value at N = 9.
- The constraint that excludes the fake point is the three-replica covariance block COV (§4): with it the N = 9 value
  becomes +0.155 numerically.
- The LP's Werner threshold t_c(N) collapses to 1/3 at N = 14 (§1), so no enumerator-level argument can give an
  infinite family; three-replica (covariance-type) data are necessary.

## 6. Summary and remaining gap

- [exact] RI_7 with margin 0.297967 (vs Prop 19's 0.2318), by a rational dual certificate of the three-replica
  relaxation with covariance block.
- [numerical] RI_9: the same relaxation gives a positive value, 0.128–0.155 (two Clarabel runs, both flagged
  inaccurate).
  - The full exact pipeline did finish (`run_cert.log`, 15 min).
  - The rounded dual has value 0.132 but an exact residual penalty of 0.157, so the rigorous bound is
    q_9 ≥ −0.0246. This is not yet a certificate.
  - The penalty is dominated by the box bounds u(A_j) ≤ C(9,j)8^j on the enumerator coordinates.
  - **Fix, not run (stopped by the coordinator):**
    - eliminate A through the two-replica link (A is a triangular function of T), so that only |T| ≤ 8 enters;
    - solve to higher accuracy (Clarabel tolerances, or SCS at eps 1e−9);
    - shift the dual PSD blocks by a margin before rounding.

    The margin of 0.13 against a penalty of order 1e−3 at N = 7 suggests that this will succeed.
- [numerical] Two-replica and U(3)-three-replica (Rains k = 3) relaxations equal the LP at N ≤ 9; the LP fails at every
  t > 1/3 for N ≥ 14.
- No all-N or infinite-family result. The relaxation's size grows like C(N+5,5); whether its value stays positive for
  large N is untested (N = 11 has 4368 coordinates and should be feasible on the cluster).

## Appendix A. Congruence for the 2-dim irrep

Let S be a real 2×2 matrix with SᵀS = Q (rational) mapping the rational basis to an orthonormal one, X′ the per-site
map in the rational basis and X = SX′S⁻¹ the orthonormal one. With π^m the monomial-basis representation on Sym^m and
D = diag(√C(m,r)), the orthonormal-basis representation is π^on = D⁻¹π^mD, and π^on(Sᵀ) = π^on(S)ᵀ gives
π^m(S)ᵀD⁻²π^m(S) = D⁻²π^m(Q) =: K (symmetric PD). With W = Dπ^m(S)^{−T}, Wᵀπ^on(X)W = π^m(X′)K⁻¹ and
K(π^m(X′)K⁻¹)K = Kπ^m(X′). Hence π^on(X)·det^i ⪰ 0 ⟺ D⁻²π^m(Q)π^m(X′)det(X′)^i ⪰ 0, a rational symmetric matrix.

## Files

`enum_lp.py`, `lp_t.py`, `exact_lp_vertex.py`, `exact_lp_point.py` (LP); `sitealg.py`, `polys.py`, `gramsdp.py`,
`solve_gram.py` (Clifford Gram SDP); `rep3.py`, `solve_rep3.py`, `test_rep3.py`, `test_cap.py` (U(3) three-replica);
`walled.py`, `algblocks.py`, `test_walled.py`, `test_fams.py` (PT/COV); `exact_blocks.py`, `test_exact_blocks.py`,
`cert_rep3.py`, `check_bal3.py`, `check_bal4.py`, `check_genuine.py` (exact pipeline and checks);
`ice/` (N = 9 certificate job). Logs: `run_ptcov*.log`, `run_cert.log`.

## 7. Retarget (30 Nov): hybrid extraction

The N = 9 certificate run finished, with a bound that does not certify (§6). The coordinator stopped further N = 9
work. The extraction work for the all-N target is in `HYBRID.md`.
- Theorem H1 [proved, given Brandão–Harrow Lemma 19]: an exact, interference-free branch decomposition by conditioning
  on o(N) sites. It moves any negative margin onto a low-click-density rank-two residual.
- Lemmas H2 and H3 [proved]: orthogonal-support collapse and cheap removal.
- Gaps H4 and H5 [conjectured]. H5 asks for low-density weight < 2/3; the proved bound is 5/6.
