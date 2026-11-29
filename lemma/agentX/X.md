# Agent X: single-product Faisal certificates with NPT 3⊗3 output

Labels: **[proved]** proof given here; **[exact]** checked in exact arithmetic; **[num]** numerical;
**[heur]** numerical and non-convex, so a local optimum only; **[conj]** conjecture.

## 0. Verdict

- **No NPT point found.** Over every run, **min λ_min(σ^Γ) ≥ 0**. The infimum of Tr(Fσ) over certified σ is 0.
  - It is approached only as the certificate margins go to 0, and only by degenerate, near-separable σ.
  - Typical limit: λ_min(σ^Γ) = 0 together with λ_min(σ) = 0. Best value: Tr(Fσ) = 8.5e−6 with λ_min(σ^Γ) = 0.0000.
- **Nothing for the verifier.** No feasible point with λ_min(σ^Γ) < 0 exists in any run, so no exact certificate was built.
- **No obstruction proved for all single products.** §2 gives the reductions that are proved. §4 explains why a
  convex (one-copy) proof cannot work.
- **Conjecture [conj]:** every single-product certified state on 3⊗3 is PPT. The numerics fit this at middle
  dimension D = 3 and 4 (real and complex). They are weaker at D = 6 and 8, where the optimiser struggles.

## 1. Formulation **[proved]**

Ordering: (A_in, A_out, B_in, B_out), with J = J_L ⊗ J_M.

**Q = J − P form.**
- (2b) and (2d) together say exactly that P := J − Q ⪰ 0 and P is supported on u^⊥ ⊗ ℂ⁹_out.
  - Reason: a PSD matrix that vanishes on u ⊗ I_out is supported on the complement.
- So a certificate is exactly a P with:
  - P ⪰ 0, supported on u^⊥ ⊗ out;
  - 2J − P ⪰ 0, which is (2a);
  - (J − P)^{Γin} ⪰ 0, which is (2c).
- This removes (2d) and is the parametrisation used in the search (`nlopt.py`).
- Xiong (Zenodo 24627728, Prop. 8.1(i) and Thm 2.3) states the same thing in his language. It is a strong CP
  completion of C∘T at the anchor u: B = W − J(K)^τ with W = J and B = P.

**Q = J always satisfies (2a), (2b) and (2d).**
- So (2c) is the only obstruction.
- If J_L^Γ ⪰ 0 (L∘T is CP), then σ^Γ = (L∘T ⊗ T∘M∘T)(uu†) ⪰ 0, so σ is PPT. The same holds with J_M in place of J_L.
- **So an NPT σ needs both L∘T and M∘T to be non-CP, and P^{Γin} must absorb the negativity of J^{Γin}.**

**The normalised target can be Tr(Fσ) < 0.**
- Let 𝒮 be the set of single-product-certified σ.
- 𝒮 is closed under local CP post-processing Φ_A ⊗ Φ_B. Take
  (J, Q) → ((id ⊗ Φ_A ⊗ id ⊗ Φ_B)(J), same map applied to Q).
  All four conditions survive, because the map is CP, commutes with Γ_in, and fixes u ⊗ I.
- If σ ∈ 𝒮 is NPT, a negative eigenvector ψ of σ^Γ has Schmidt rank 3. Otherwise σ would be 1-distillable,
  which contradicts Faisal's theorem.
- An invertible local filter then maps ψ to Φ. That gives σ' ∈ 𝒮 with Tr(Fσ') = 3⟨Φ|σ'^Γ|Φ⟩ < 0.
- **Hence 𝒮 ⊄ PPT ⟺ inf_{σ∈𝒮} Tr(Fσ)/Tr σ < 0.** This is the linear objective used below.
- It avoids the stationary points of the ψ-alternation. The λ_min objective collapses at once to σ with a kernel:
  `t3.py` reached λ_min(σ^Γ) = 0 with σ of rank 6.

**Twirl reduction.**
- If σ ∈ 𝒮, its U⊗U-twirl is certified by a per-term certificate, and hence by a single flagged product (agentL S3).
- Take a finite 2-design for the twirl, such as the qutrit Clifford group. The flagged product is then G-covariant:
  - the output carries U_g ⊗ U_g;
  - the middle space carries the regular representation ⊗ ℂ^D.
- So 𝒮 ⊄ PPT ⟺ some G-covariant single product, with *some* middle representation π, certifies a Werner state with
  α < −1/3.
- The covariant family of agentL, Eriksson and Pullagurla is the special case π = 3̄ (Alice) and π = 3 (Bob).
  Reps such as 3 ⊕ 1, 3 ⊕ 3̄, 6 and 8 are not covered by Thm 8.2 of Xiong or by Eriksson–Pullagurla. They are
  contained in the general searches below at D ≥ 4 and 6.

**Covariant families of the "same type".**
- Both factors in span{Tr·I, id}, or both in span{Tr·I, T}, give isotropic σ. NPT isotropic states are distillable,
  so no certificate exists.
- Only the mixed type (L.md's family) can give Werner outputs.

**Separable states are trivially in 𝒮.**
- Example: L = Tr(·)|0⟩⟨0| and M = Tr(·)|1⟩⟨1|, with Q = J (J^Γ = J). This gives σ ∝ |01⟩⟨01|, with Tr(Fσ) = 0.
- So per-term (flagged) certificates certify *every* separable Werner state, down to α = −1/3, through the twirl of |01⟩.
- The "flagged route reaches only ≈ −0.183" in L.md S4 is therefore an artefact of the covariant flag grid.
  Non-covariant flags reach the PPT boundary at once. They give nothing NPT.

## 2. Searches

**Method.**
- `nlopt.py` runs all variables jointly:
  - J_L = AA†, J_M = BB†, P = Π RR† Π, with Ĵ = J/Tr σ;
  - objective Tr(Fσ̂)/3, plus a penalty μ Σ(δ − eig)₊² on the eigenvalues of N(2Ĵ − P) and N(Ĵ − P)^{Γin}, where N is the matrix size;
  - optionally a penalty forcing σ̂ ⪰ η I/9;
  - L-BFGS with μ-continuation from 1 or 10 up to 10⁵ or 10⁶.
- Gradients were checked by finite differences (`t2.py`), real and complex.
- Each D = 3 run takes about 1 minute. U's cvxpy version took 3–5 minutes per block step. My direct-Clarabel
  `xlib.step2` / `margin2` take about 2 minutes per solve at D = 3, real.
- **Exact cross-check [exact]:** `f8start.py` maps Faisal's d = 8 certificate through output filters V ⊗ V (V of size 3×8).
  The result is an exactly feasible 3⊗3 point with middle dimension D = 8. Checks: (2d) residual 3e−18; J + Q margin 1.96;
  Q^Γ margin 0.0059 (scaled). This confirms the conventions of `nlopt.Model`. The output is Werner, α = −3/23, with Tr F = 0.212.

**Results [heur].** Tr F means the normalised Tr(Fσ). Margins δ are in units of 1/N. Each run ends feasible within
the stated margins, except where the table says otherwise.

| run | D | field | margin δ | σ ⪰ ηI/9 | seeds | best Tr F | best λ_min(σ^Γ) |
|---|---|---|---|---|---|---|---|
| covariant optimum (L.md) | 3 | ℝ | (8e−3) | 0.87 | – | 0.160 | 0.053 |
| `t4` (from covariant ± noise, random) | 3 | ℝ / ℂ | 0 | – | 5 | **8.5e−6** (degenerate) | **0.0000** |
| `t5` | 3 | ℝ | 0.1 / 0.03 / 0.01 | – | 3 each | 0.075 / 0.042 / 0.026 | 0.004 / 0.0015 / 0.0011 |
| `t5` | 3 | ℂ | 0.01 | – | 2 | 0.027 | 0.0008 |
| `t5` | 4 | ℝ | 0.01 | – | 2 | 0.033 | 0.008 |
| `t5` | 6 | ℝ | 0.01 | – | 1 | 0.137 (not converged) | 0.045 |
| `t7` | 3 | ℝ | 1e−3, 1e−4 | 0.5 | 8 | 0.045 | 0.015 |
| `t7` | 3 | ℝ / ℂ | 1e−3 | 0.2 | 3 | 0.0155 / 0.0168 | 0.005 |
| `t7` | 4 | ℝ | 1e−3 | 0.2 | 2 | 0.043 | 0.014 |
| `t6` (Faisal d = 8 filtered start) | 8 | ℝ | 5e−4 | – | 1 | 0.182 after the μ = 1 stage, still slightly infeasible (min H2 = −5.5e−4); stopped, too slow | 0.061 |

**Observations.**
- **Square-root law [heur].** At D = 3, min Tr F ≈ 0.25 √δ. The PPT boundary is reached only tangentially, as the
  margins vanish.
- **Degenerate limits.** The δ = 0 limits have J_L and J_M of rank about 3 (six eigenvalues near 0), and
  spec(σ) = spec(σ^Γ). The negative-direction eigenvector of σ^Γ is almost a product vector: Schmidt coefficients
  (0.999, 0.044, 0.0001) at δ = 0.01. The optimiser runs into near-classical, near-product states. That is the
  separable boundary Tr F = 0 of §1, not an NPT region.
- **With σ ⪰ 0.5 I/9.** This allows Werner-like NPT states: ρ(3, −0.4) has 9λ_min = 0.69. Even so, min Tr F stays
  at or above 0.045 over 8 seeds.
- **Non-covariant products beat covariant ones inside PPT.** They reach Tr F = 0.045 at η = 0.5, against 0.160.
  After the twirl this is a per-term-certified Werner α ≈ −0.293, against −0.183. But it is still PPT, and
  separable states already give −1/3.
- **The exact-SDP alternation could not be used for refinement.** `alt_exact.py` uses Clarabel and runs from a `t7` point.
  It returned "AlmostSolved" with σ having a negative eigenvalue −0.008. That output is numerical garbage on this
  ill-conditioned instance at 4–9 load, and I discarded it. Exact refinement would need better scaling or a
  symmetry-reduced formulation.

## 3. Use of Xiong, Thm 3.1 (anchor duality)

- For a **fixed** (L, M), Xiong's Thm 3.1 says the following, with M_F = C∘T and Γ_u = M_F − Ψ_u the anchored
  Schur remainder (Ψ_u has Choi H A D⁻¹ A† H, where D = σ/D_mid):
  - an ordinary completion exists iff Γ_u ∈ CP + coCP (g_o = c);
  - the strong version adds the cap J + Q ⪰ 0;
  - Γ_u is positive iff the anchored-plane condition G(z) ⪰ 0 holds for all z (L.md §3; Xiong (2.10)).
- So for one fixed point, infeasibility comes either from a non-positive Γ_u (a separable dual witness) or from a
  PPT-entangled dual witness R (Thm 3.1(iii)).
- **Why this does not settle "all single products".**
  - The dual is per J. The feasible set over (J_L, J_M) is not convex, and its convex relaxations are useless here.
  - Replace J_L ⊗ J_M by "J separable (or PPT) across (A_in A_out) | (B_in B_out), with a common Q". That relaxation
    contains U's unflagged twirl sums, which certify the distillable ρ(3, −1) at the same D = 3.
  - So **no one-copy convex dual certificate can prove an obstruction** [proved, by U's counterexample]. Any proof must
    use the product structure non-convexly, or the multi-copy content of Lemma 5.
- What Thm 3.1 does give: for a candidate (L, M), check positivity of Γ_u first. It is cheap, and it is G(z) ⪰ 0
  over z ⊥ u. Then check decomposability. At the optimum of each search, both margins vanish together. That fits
  the cap/coCP part binding, not positivity alone, but I did not separate the two.

## 4. Status of an obstruction

- **Proved:** the reductions of §1.
  - Q = J − P form; only (2c) obstructs.
  - NPT needs both L∘T and M∘T to be non-CP.
  - 𝒮 is closed under local operations, contains all separable states, and the target is WLOG Tr F < 0.
  - Twirl to G-covariant products with arbitrary middle representation.
  - Same-type covariant pairs are impossible. 2⊗N outputs are impossible (U).
- **Not proved:** 𝒮 ⊂ PPT on 3⊗3.
  - I found no dimension-counting argument. The obstruction cannot be one-copy convex (§3), and Faisal's d = 8 shows
    it must depend on dimension.
  - The natural next step is a non-convex local analysis at the degenerate boundary points: why does Tr F grow
    like √δ? Another is a symmetry-reduced exact SDP for the G-covariant products with π ∈ {3 ⊕ 1, 3 ⊕ 3̄, 6, 8}.
    Both are small block SDPs and were not done.

## Scripts

| file | purpose |
|---|---|
| `xlib.py` | conventions; `step`/`feas_margin` (cvxpy, slow: about 3 min per solve); `step2`/`margin2` (direct Clarabel, about 2 min, real) |
| `sdpkit.py` | minimal LMI → Clarabel builder (complex realified) |
| `nlopt.py` | joint penalty search (the workhorse); options δ, η, real or complex, D_A, D_B |
| `t2.py` | gradient finite-difference check |
| `t3.py` (λ_min objective), `t4.py`, `t5.py`, `t7.py` | runs in §2; logs `t4*.log`, `t5_*.log`, `t7_*.log` |
| `f8start.py`, `t6.py` | Faisal d = 8 certificate filtered to 3⊗3 (exact feasible start, D = 8); log `t6_proj.log` |
| `alt_exact.py` | exact-SDP alternation (numerically unreliable here, see §2) |
| `insp*.py` | inspect a saved point (spectra, Schmidt coefficients) |
| `runbg*.sh` | background launchers |
