# Størmer, "Tensor powers of 2-positive maps", J. Math. Phys. 51, 102203 (2010)

Read in full from a PDF the user supplied. The PDF is not stored in the repo. 5 pages.

## Results
- **Lemma 2.** φ is k-positive ⟺ (p⊗q)C_φ(p⊗q) ≥ 0 for all k-dim projections p, q ⟺ Ad_q∘φ∘Ad_p is CP for all such p, q.
- **Lemma 3.** For 2-positive φ, every 2×2 compression (p⊗q)C_φ(p⊗q) is separable ⟺ t∘φ is 2-positive.
- **Theorem 4.** Suppose φ^{⊗n} is 2-positive for all n. Then C_φ is undistillable ⟺ (t∘φ)^{⊗n} is 2-positive for all n. This extends DiVincenzo et al., Thm 4, from CP φ.
- **Lemma 5 / Theorem 6.** Suppose (i) φ^{⊗n} is 2-positive for all n, and (ii) for some k there are 2-dim p, q with Ad_q∘φ^{⊗k}∘Ad_p = Ad_w, rank w = 2. Then φ is CP. The proof is an induction: φ⊗ι_{2^n} is 2-positive for every n.
- **Proposition 7.** For CP maps of M_2 into itself, rank C_φ = 1 ⟺ φ = Ad_v. Moreover C_φ is entangled ⟺ rank v = 2.

## Relevance to our problem
- Take ψ(X) = Tr(X)I − ½X. Its Choi matrix is W_{1/2} = I − ½Φ_unnorm, so q_k(½,C) = ⟨vec C|W^{⊗k}|vec C⟩ with Schmidt rank ≤ 2. That is exactly 2-block positivity of C_{ψ^{⊗k}}.
- So **EP_k ⟺ ψ^{⊗k} is 2-positive**. Φ = t∘ψ is BGH's map. Theorem 4 is the equivalence between these two forms. It proves no new case.
- **Theorem 6 gives a necessary condition.** ψ is not CP at d=3, since its Choi matrix has eigenvalue 1 − 3/2 < 0. So if EP_k holds for all k, there is no k and no pair of 2-dim p, q with (p⊗q)C_{ψ^{⊗k}}(p⊗q) of rank 1.
- Equivalently, no 4×4 compression can have three zero eigenvalues. The known zeros of q_k give compressions with at least one zero eigenvalue, i.e. rank ≤ 3. Finding a rank-1 compression would DISPROVE the conjecture. This is a cheap structural test, and the likely outcome is that none exist.
- No theorem in the paper covers ψ or Φ directly. The question "φ^{⊗n} 2-positive for all n ⇒ φ CP?" is stated as open.
