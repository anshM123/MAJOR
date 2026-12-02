# Agent SLT: the spectator lemma SL_t for all m. Results

Labels:
- **PROVED**: in PROOF.md, with every step checked numerically in `chk_proof.out`.
- **NUMERICAL**: adversarial or structured numerics only.
- **CONJECTURE**.

Definitions are as in `lemma/agentTWB/PROOF.md`.

## Main result (PROVED)

**Theorem 1.** For every m, every local dimension d, every pair of pure states φ, χ on m sites, and every t ∈ (0, 1/√2]:

  (1−t)·e/t ≥ 1 − √(s_∅ s′_∅) ≥ 1 − Σ_E t^{|E|}√(s_E s′_E).

- So SL_t holds for all m at t ≤ 1/√2. In particular it holds at t = 2/3.
- The stronger form ST_t, which keeps only the E = ∅ term, also holds.
- **Sharp:** SL_t fails for t > 1/√2 on (|0^m⟩, W_m) once m > 1/(2t²−1). This is agentTWB's F1-W family.
- Hence **SL_t holds for every m iff t ≤ 1/√2**. This settles agentTWB's conjecture.

**Corollary 2.** Combine Theorem 1 with agentTWB Theorem A. At every t ≤ 1/√2 (e.g. t = 2/3) and for every n, the t-weighted budget holds in both CGSL_tw and AH_tw form on every frame that is a product across a common cut, U_c⊗φ and V_c⊗χ, whose core satisfies it.
- The covered cores are: one-site cores (any d), two-site cores at d = 2, 3, GHZ cores, and iterations of these.
- The spectator may now be of any size. Before, it was limited to ≤ 8 qubits.
- So the product-cut case (P) of the budget is closed at t = 2/3 for all n.
- What remains open is the entangled-across-every-cut case (E), as before.

## How the proof works (details in PROOF.md)

Let X = |T| be the size of the cross pattern T ~ q_T = ⟨φχ|Π_T|φχ⟩. The proof reduces SL_t to a statement about the law of X, using five facts:

1. **e = E(1+2t)^X − 1.** This is the pattern identity.
2. **P(X odd) = (1 − |⟨φ|χ⟩|²)/2 ≤ ½.** It holds because ⊗_jF_j = F_{[m]}.
3. **E X = ½ Σ_j c_j,** with c_j = 1 − Tr ρ_jρ′_j.
4. **√(s_∅s′_∅) ≥ P(X=0).** This is agentTWB Theorem B, a Cauchy–Schwarz on purities.
5. **√(s_∅s′_∅) ≥ √(1 − E X).** Three ingredients give this:
   - s_∅ ≥ 1 − ¼Σ(1−P_j), from the even self-patterns (agentTWB Theorem C, step 1);
   - the same for s′_∅;
   - c_j ≥ ½[(1−P_j) + (1−P′_j)], which is ‖ρ_j − ρ′_j‖² ≥ 0.

**Lemma R.** For t ≤ 1/√2 and any law on {0, 1, 2, …} with P(odd) ≤ ½:

  ((1−t)/t)(E(1+2t)^X − 1) ≥ 1 − max(P(X=0), √((1−E X)₊)).

**Proof of Lemma R.**
- By convexity of k ↦ (1+2t)^k, the left side is at least a linear function of s = P(X≥1) and μ = E X.
- The constraint P(odd) ≤ ½ gives μ ≥ max(s, 2s − ½).
- What remains is two concavity arguments on a 2-parameter region. Their endpoint conditions reduce exactly to t ≤ 1/√2:
  - G(½) = 1/√2 − t ≥ 0;
  - ρ(t) ≤ 1 − 1/√2.

**Tightness.** At t = 1/√2, Lemma R is tight at the law (½, ½, 0) of (|0^m⟩, W_∞), and at (1 − 1/√2, ½, 1/√2 − ½). For any t > 1/√2 it fails. So no loss occurs in the threshold.

## Numerical verification (chk_proof.out)

**Test pairs.**
- Random pairs: qubits at m ≤ 6 and m = 8, 10; qutrits at m ≤ 3; ququarts at m = 2. Sparse and perturbed-product pairs are included.
- W_m vs |0^m⟩ and W_m vs W_m, for m ≤ 10.
- GHZ±, |0^m⟩ vs GHZ, Bell pairs, and deformed F1.
- Values of t: 0.3, 0.5, 0.6, 2/3, 0.7 and 1/√2.

**Results.**
- Each of the steps [S1]–[S8] holds to ≤ 3·10⁻¹³.
- Lemma R on the true law of X: max(R − L) ≈ 10⁻¹⁵.
- The SL and ST gaps: max ≤ 3·10⁻¹⁶. Equality holds only for φ = χ product.
- W_m rows reproduce t − √((m+1)/(2m)) exactly.

**Lemma R alone.**
- Random laws for t ∈ (0, 1/√2]: max(R − L) = 10⁻¹⁶.
- The reduced (s, μ) inequality on a 400×400 grid has minimum 0 for t ≤ 1/√2. It fails at t = 0.71 (−0.0059) and t = 0.72 (−0.028), at the second tight point (s, μ) ≈ (0.708, 0.915).

**Implementation cross-check.** slt.py agrees with agentTWB/sl.py to 4·10⁻¹⁵.

## Side results from the search

- **NUMERICAL: adversarial SL ratio at t = 1/√2.** The ratio is (1 − B)/(e/t), and SL_t is equivalent to ratio ≤ 1 − t.
  - The maximum for m = 2, 3, 4 (d = 2) is 0.184, 0.183, 0.209.
  - With product φ fixed, the maximum is 0.185, 0.185, 0.209.
  - The ST form has maximum 0.25: it is attained perturbatively by φ = |00⟩ + ε|11⟩, χ = |00⟩ − ε|11⟩.
  - All of these are below 1 − 1/√2 = 0.293, which is reached only as m → ∞.
- **NUMERICAL: a one-state bound.** 1 − √s_∅(χ) ≤ (1 − 1/√2)·Σ_j(1 − λ_max(ρ_j)).
  - The maximum ratio is ¼ for m ≤ 6 (perturbative), and W_m → 1 − 1/√2.
  - It is not needed any more.
- **NUMERICAL, open: s_∅ ≥ 2^{−A}, with A = Σ_j(1 − λ_max(ρ_j)).** No violation was found for m ≤ 6.
  - However, max(−log₂ s_∅ / A) increases with m: 0.72 for m ≤ 4, then 0.74 at m = 5, then 0.80 at m = 6.
  - At m = 6 the maximiser is a|1⟩|0⁵⟩ + b|0⟩⊗(phased weight-2 state on 5 qubits).
  - It may fail for large m. It is not needed.
- **REFUTED (hand computation): the mixed-state route.** Permutation-averaging the spectator does not work: the dephased W state violates the mixed analogue already at t > ½. The gap is ≈ p/2 − (1−t)p for large m.
- **REFUTED: the "averaging" bound e(φ,χ) ≥ θ[e(φ,φ) + e(χ,χ)].** No fixed θ works. Bell^{⊗k} against an orthogonal Bell^{⊗k} gives a ratio → 0. The minimum is 0.257 at m = 4, t = 2/3.
- **An earlier, simpler proof (superseded).** For product φ at t = 2/3 there is a shorter argument via Jensen on the computational weight and √s′ ≥ max(√(1 − A/2), 2^{−A}). It only reaches t ≈ 0.67 and only covers product φ.

## Files (run `python3 -I <script>` from lemma/agentSLT/)

- **slt.py:** library for e, s, s′, q, B_spec and the gap, via purities and a Walsh transform. It works in numpy and torch.
- **chk_proof.py → chk_proof.out:** numerical check of every step of PROOF.md, plus the cross-check against agentTWB.
- **relax.py:** a numerical search for Lemma R's minimum. It shows the minimum is 0 for t ≤ 1/√2 and becomes negative above.
- **adv.py:** adversarial SL, ST and product-φ ratio searches. best_*.npy hold the maximisers (small).
- **r2.py and blocksym.py:** one-state purity bounds (R) and (R2), and a block-symmetric evaluator. r2best_*.npy hold the maximisers.
- **mtest.py:** the refuted averaging inequality. mbest_*.npy hold the minimisers.
