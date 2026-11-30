# TRANSFERS51: all-n mechanisms for Werner tensor powers at s = 2/5

**Mapping (checked).** (|Ω⟩⟨Ω|)^Γ = F, so W = (ρ_α)^Γ with ρ_α ∝ I + αF and **α = −s**. Our point is α = −2/5. The endpoint α = −1/2 is s = 1/2. Costa Rico's criterion, as restated by Tomar Thm 2.1: ρ(d,α) is k-copy undistillable iff Σ_J α^{|J|}‖Tr_J C‖² ≥ 0 for all rank-≤2 C.

**Verdict.** No source proves ⟨ψ|W^{⊗n}|ψ⟩ ≥ 0 for all n, all SR≤2 ψ, at s = 2/5. The closest is Tomar (item 9), but it is restricted and endpoint-only. Faisal et al. (item 12) is all-n but near the PPT boundary.

**Reformulation.** Via the Clarisse 0403073 Thm 2 discussion, our problem is 2-positivity of M^{⊗n}, where M has Choi operator W. I did not verify the conventions.

## Sources

Bib status: "in bib" means the key is in refs_npt.bib.

1. **Rains, quant-ph/9809078** (not in bib). Thm 3: the two definitions of distillable entanglement are equivalent. No undistillability result. Does not transfer.
2. **Rains, quant-ph/9809082** (not in bib). Improved bound on 2-locally distillable entanglement; not additive. Does not transfer.
3. **Clarisse, quant-ph/0403073** (not in bib). Thm 1: ρ distillable iff ∃n and 2-dim projectors with (P⊗Q)ρ^{⊗n}(P⊗Q) NPT. Thm 3: ρ 1-undistillable iff (1⊗Λ)(ρ) ≥ 0 for all 2-decomposable Λ. Only 1-copy. Its k-positive ↔ Schmidt-number-k link supplies the reformulation above, which is the useful part.
4. **Clarisse, quant-ph/0510035** (not in bib). Reformulates distillability as a separability/Schmidt-number problem. Numerics only: all 1-copy-undistillable Werner states are 4-copy undistillable. No all-n result.
5. **Vianna–Doherty, quant-ph/0608095** (vianna2006). Numerical 2-undistillability on −1/2 ≤ β ≤ −1/3. Computations are limited to N = 2. The claim that the eigenvalues of W_N tend to 0 as N → ∞ is stated, not proved. Stops at N = 2. Does not transfer.
6. **Pankowski–Piani–M. Horodecki–P. Horodecki, 0711.2613** (pankowski2010). Thm 2 (d=4, normal-operator case): the half-property sup⟨φ|Q|φ⟩ ≤ 1/2 over SR2 φ. Prop 2: for every n, rank-one maximisers of Q_n are ⊗|ψ_i⟩|ψ_i*⟩. The authors state that the all-n bound is trivial (≤ 1) and that the undistillable subsets shrink to empty. Open conjecture: inf ⟨φ|ϱ^{Γ⊗n}|φ⟩ ≥ 0 for all n. Prop 2 is the only reusable all-n piece, and it is product-restricted.
7. **Müller-Hermes–Reeb–Wolf, 1502.05630** (mullerhermes2016). Thm 1: for each n a nontrivial n-tensor-stable positive map exists. Thm 2: none for d = 2 with all n. Thm 3: nontrivial all-n candidates lie in the Werner family P_p, p ∈ [−1,0); an affirmative answer implies NPPT bound entanglement. Covers full positivity (all inputs), not SR≤2. Partial transfer only.
8. **Song–Chen, 2607.23416** (song2026). Prop 8: for rank-one C, q^{(n)}_{−1/2}(C) ≥ 2^{−n}‖C‖² > 0 for every n. All-n, but rank-one only, so trivial. Thm 1 converts the k-copy problem into partial-trace inequalities.
9. **Tomar, Zenodo 23816344** (tomar2026equality; full PDF read). Thm B (Thm 4.7): for all k ≥ 2, all f0 ∈ V0, f1 ∈ V1, every rank-≤2 C with ran C ⊆ span{f0,f1} and arbitrary co-range has q_k(1/2, C) ≥ 0. Also Thm 2.5 (k = 3, all d, computer-assisted, companion record) and Thm C (k = 4, ran C + ran C* in a plane). Sec. 9: the full endpoint is open from k = 4. Mechanism: Schur complement to a quadratic form, then induction on copies. Transfer: endpoint only. Lemma 2.3(b) (monotonicity in t) needs the all-C statement, so it does not reach t = 2/5 for the restricted class. This is the best all-n template.
10. **Bharti–Gajjala–Haug, 2607.24479** (bharti2026). k = 2 only. Its open problem is q_k(−1/2, C) ≥ 0 for unrestricted rank-two C with k ≥ 3. Does not transfer.
11. **Fu–Gao–Park, 2607.21367** (fu2026). k = 2 only; r ≥ 3 stated open. Does not transfer.
12. **Faisal et al., 2611.34921** (faisal2026; unrefereed, full PDF read). Thm 1: ρ = (23I − 3SWAP)/1448 on ℂ⁸⊗ℂ⁸ (α = −3/23, NPT since the PPT threshold is −1/8) has zero LOCC distillable entanglement for every n. Mechanism: Lemma 2 writes ρ^{⊗n} via one-copy maps L, M. Lemma 4: C_n is completely positive. Lemma 5: a coherence bound, specific to d = 8. Transfer: the tensor structure is reusable, but the point is near-PPT and I did not check Lemma 5. Treat as unverified.
13. **Dür–Cirac–Lewenstein–Bruß, quant-ph/9910022** (dur2000). N-copy section on a depolarised family: λ_{d^N} = (1 − (1 − 2λ_d)^N)/2 ≤ λ_d for all N. Projecting onto a k-dim subspace gives positivity iff β ≤ d/k − 1. Combinatorial but not a 2-positivity argument, and not the Werner family at s. Does not transfer.

Also read, not in bib, not all-n: 2502.17697 (state-witness contraction, k-copy detection), 2606.03561 and 2411.09527 (2-copy 4×4 matrix conjecture only).

## BLOCKED

- Tomar 3-copy companion, doi:10.5281/zenodo.23604343. Not fetched. Its Thm 2.5 is cited from the PDF.
- Qi et al., Phys. Rev. A 110, 012406 (2024). Cited by Song–Chen. Not fetched.
- Wu–Zou copy-removal lemma. Only the arXiv abstract of 2608.02647 was read.
