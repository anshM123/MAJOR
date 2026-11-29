# Agent O: higher-degree relaxation for EP₄(3). Sizes, pipeline, compute plan

Labels: **exact** (exact count or identity), **numerical** (floating point, with the solver named),
**conjectured**. Nothing was committed. The run was stopped early by the coordinator.

## 0. Bottom line

- **EP₄(3) is not proved here.** No exact certificate was produced, and no relaxation value at k = 4 was obtained.
- The six-replica (degree-6) relaxation is far too large for this machine (§1). As a full interior-point SDP it is
  also out of reach on a 128 GB node.
- Built and validated: a generic r-replica moment-relaxation engine in Schur–Weyl block coordinates (§2–3). It
  reproduces value 0 at k = 1, 2, d = 3, t = ½ (Clarabel).
- At k = 4 the bottleneck is the solver, not memory. A single Kronecker mode-product sweep on the
  (23,23,23,23,14) coordinate tensor takes 0.4–0.5 s. ADMM converges slowly, and an explicit interior-point
  model has about 2.4·10⁵ variables before site reduction.
- Best k = 4 relaxation value: still Tomar's −1.31e−3 (complete four-replica relaxation). Not reproduced here.

## 1. Exact sizes (`sizes.py`; exact, by characters of S_r)

Setting: V = (ℂ³)^{⊗4} ⊗ Q, Q = ℂ². A moment X_f, with letter string f = a^p b^q on r replicas, lies in
⊗_l A_l(r), where A_l = span of S_r on (ℂ^{n_l})^{⊗r}. It is left- and right-invariant under G_f = S_p × S_q.
Its PSD blocks are indexed by λ = (λ¹..λ⁴ ⊢ r with ≤ 3 rows; μ ⊢ r with ≤ 2 rows) and have size
m(λ) = dim[⊗_l S^{λ_l}]^{G_f}.

dim A(ℂ³) / dim A(ℂ²) / full commutant: r=4: 23 / 14 / 3.92e6. r=5: 103 / 42 / 4.73e9. r=6: 513 / 132 / 9.14e12.

| family | blocks | max block m | Σ m(m+1)/2 | site-reduced (≤) |
|---|---|---|---|---|
| r=4 X40 | 603 | 10 | 4.3e3 | 8.3e2 |
| r=4 X31 | 759 | 41 | 5.8e4 | 1.1e4 |
| r=4 X22 | 764 | 61 | 1.3e5 | 2.5e4 |
| r=5 X14 (one-sided a b⁴) | 1846 | 272 | 4.1e6 | 6.1e5 |
| r=5 X23 | 1867 | 544 | 1.7e7 | 2.4e6 |
| r=6 X33 | 9576 | **16384** | 3.5e9 | 6.9e8 |
| r=6 X24 = X42 | 9543 | 12288 | 2.0e9 | 3.9e8 |
| r=6 X15 = X51 | 9446 | 4915 | 3.2e8 | 6.2e7 |
| r=6 X60 = X06 | 8629 | 819 | 8.9e6 | 1.7e6 |

- Six replicas in total: about 1.6e9 real coordinates after site reduction, which agrees with Tomar's "10⁹"
  (exact count).
- The largest block, λ = ((321)⁴, (42)), splits under the S₄ site action into isotypic pieces of about
  16384·dim ρ/24, so up to about 2–2.7k (estimate).
- These counts are for the X_f PSD blocks only. The partial-transpose and coupled Gram classes have blocks of
  comparable size in walled-Brauer bases. Those were computed per factor (`rep.py`) but not tabulated.
- The reduced sizes measured by the engine at r = 4 agree with the table: for (3,3,3,3,2), X31 has 57 717 and
  X22 has 127 823 upper-triangular variables, with max blocks 41 and 61.

## 2. Formulation (exact; implemented)

- Physical pair (Tomar §3): a, b ∈ V with Tr_H|a⟩⟨a| = I_Q/2 and |b| = 1, and C = Σ_r a_r b_r^*, so ‖C‖² = ½.
  Then q_k(t,C) = ⟨a⊗b|F_Q∏_i(I − tF_i)|a⊗b⟩.
  - Equivalent forms: q = ⟨b⊗a|∏_i(F_i − ½)|a⊗b⟩, or ⟨x_s|R|x_s⟩ − ⟨x_a|R|x_a⟩ with R = ⊗(F_i − ½)
    (exact, trivial).
- Families X_f for f ∈ {aaaa, aaab, aabb, abbb, bbbb}, stored in HS-orthonormal Schur–Weyl coordinates. The basis
  comes from highest-weight spaces of each factor, real and orthogonal. Mixed patterns (conjugate slots F) use the
  highest weights of U^{⊗(r−|F|)} ⊗ Ū^{⊗|F|}, which gives walled-Brauer blocks with no explicit Brauer algebra.
- Constraints:
  - G_f invariance, imposed exactly through reduced coordinates X_λ = B_λ Y_λ B_λᵀ.
  - Marginal equalities Tr_s X_f = Tr_{s′} X_{f′}, Stiefel equalities at a-replicas, and τ = 1.
  - Gram classes (F, s) of Lemma 3.2, with every row string of each charge, or Tomar's subsets
    (`admm.tomar_classes`).
- Each Gram entry (V_p X_f V_qᵀ)^{Γ_F} is a Kronecker product of per-factor orthogonal 23×23 or 14×14 matrices.
  So Σ_c M_cᵀM_c is diagonal in scaled coordinates, and every ADMM step is a sequence of mode products and block
  eigendecompositions.

## 3. Validation and values (numerical)

- `test_phys.py`, k = 1, 2, d = 3, random physical pairs:
  - the objective equals q_k(½, C) to 1e−15;
  - all marginal and Stiefel equalities hold to 1e−16;
  - all invariances hold to 1e−15;
  - every Gram class (F ∈ {∅, {4}, {3,4}}, all charges) has min eigenvalue ≥ −2e−16.
- `sdp_explicit.py` (explicit SDP, Clarabel), t = ½, Tomar's classes:

  | k | value | status | variables | PSD blocks | equalities (rank) | time |
  |---|---|---|---|---|---|---|
  | 1 | +1.5e−9 | optimal | 42 | 176 | 30 | 0.4 s |
  | 2 | −3.1e−9 | optimal | 599 | 803, max size 96 | 172 | 151 s |

  So the relaxation is exact (value 0) at k = 1 and 2, as it should be.
- `admm.py` (k = 2) reaches about −1.5e−3 (dual) and −5.9e−3 (primal) after 400 iterations. This is slow
  convergence to the Clarabel value 0, not a gap. ADMM is not yet reliable as a bounding tool. It needs better
  scaling or acceleration, or should be replaced by an interior-point solver on site-reduced coordinates.
- Not run: k = 3, and k = 4 at any dimensions.
  - k = 3 has 11.4k variables before site reduction.
  - k = 4 (3,3,3,3) has 2.4e5 variables; (3,2,2,2) has 5.6e4.

## 4. What blocks progress

1. **Degree 6 is too large.** About 1.6e9 coordinates, with blocks up to about 2–3k even after the site-isotypic
   split. Partial-transpose classes add blocks in other bases, so the linking maps cannot be formed as matrices.
   They have to be applied matrix-free as Kronecker products, which for r = 6 act on a 9e12-dimensional full space.
   So the r = 6 relaxation must be written directly in G_f × S₄-reduced coordinates, with Gelfand–Tsetlin bases
   for the partially transposed permutations (Grinko–Burchardt–Ozols 2310.02252). That is not written.
2. **Even r = 4 at k = 4 needs a serious solver.** About 2.4e5 variables, reducible to about 1e4 with site
   symmetry. Tomar solved it, so it is feasible with the right reduction. Here, the explicit construction (dense
   columns) and ADMM (0.4 s per Kronecker sweep, slow convergence) were both too slow in the time available.
3. **Exactness at t = ½.** Any certificate must be exact at the zero families: product planes, qubit-supported
   planes, and Wu–Zou-type zeros. The first-failure route (Theorem 6.3) does not avoid this. Bernstein expansion:
   q₄(½−ε) ≈ (1−8ε)q₄(½) + 2εβ₃ with β₃ ≥ 0, so a first zero at t* < ½ is equivalent to q₄(½,C) < 0, and the
   relaxation must still be tight near ½ (exact, elementary).
4. Cheap strengthenings proposed but **not tested**. Both are localizing constraints that fit inside four replicas
   and are valid by proved theorems:
   - EP₃ applied to matrix elements C_xy at a copy, with x, y fixed at |⟨x|y⟩| = c;
   - Tomar's EP₄(0.4979), multiplied by degree-1 or degree-2 Gram multipliers.

## 5. Compute plan (≥128 GB node, 8-hour jobs)

- **Job A: reproduce Tomar at r = 4, k = 4 (one job).**
  - Add site-symmetry reduction: an orthonormal basis of the S₄-invariant part of each reduced family, made from
    sorted λ-tuples, with symmetry-adapted bases inside equal-λ blocks.
  - Build explicit sparse constraint matrices (about 1e4 variables) and solve with MOSEK or Clarabel.
  - Targets: −2.61e−3 (three families plus Tomar's cuts and the first coupled block), −1.87e−3, and −1.31e−3
    (complete).
  - Memory estimate: the Schur complement is 1e4² doubles, under 1 GB. Constraint nonzeros are estimated at
    1e8–1e9, so 10–80 GB.
- **Job B: test the localizing constraints at r = 4.** Add the two families of §4.4 to Job A. One 8-hour job per
  variant. Decision rule:
  - value ≥ −1e−7: go to facial reduction at the zero families and exact rounding, using Tomar's Lemma 3.6 slack
    form;
  - otherwise: Job C.
- **Job C: five replicas, one-sided.** Families X14 (a b⁴, about 6.1e5 site-reduced coordinates, max block 272) and
  X41, coupled to the r = 4 families by marginals. Add the PT at the single a-replica and Stiefel at the b-replicas
  (co-range orthonormal gauge).
  - This needs reduced coordinates (the full space is 4.7e9).
  - Solver: first-order (SCS or ADMM with matrix-free Kronecker maps), estimated at 40–60 GB.
- **Job D (only if C helps and still has a gap): six replicas, restricted.**
  - X15/X51 + X60/X06 (6.2e7 coordinates, max block 4915, about 1k after the site split), not X33.
  - Or block-restricted X33 on the λ sectors that agent F's ablations single out (charge-1, low-j).
  - Full X33 (6.9e8 coordinates) is not a feasible 8-hour job.

## Files (all in this folder)

- `sizes.py`: the exact block and coordinate counts of §1.
- `rep.py`: per-factor highest-weight and walled-Brauer block data, HS-orthonormal commutant bases, and maps
  (permutations, partial transpose, partial trace, identity insertion).
- `relax.py`: families, invariances, equalities, Gram classes (with all charges), the objective, and physical
  moments.
- `test_phys.py`: validation on physical pairs.
- `admm.py`: reduced-coordinate families, the ADMM solver, the dual bound, and Tomar's class subsets.
- `sdp_explicit.py`: explicit Clarabel SDP, usable up to k = 2.
