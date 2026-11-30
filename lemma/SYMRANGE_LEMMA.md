# Lemma S: symmetric range, arbitrary co-range, at s = 2/5. Brief for the user

## Statement
Let C be an operator on (ℂ³)^{⊗n} with rank C ≤ 2 and ran C ⊆ Sym^n(ℂ³). The co-range is ARBITRARY. Then

    q_{n,2/5}(C) = Σ_{J⊆[n]} (−2/5)^{|J|} ‖Tr_J C‖²_F ≥ 0.

## What is already proved
These are in lemma/agentSYM/SYM.md and the user's audit in user_notes/SYM_AUDIT.md.
1. **The symmetric co-range case.** This is the bosonic theorem: q = Σ_k γ_{n,k}‖Π_kC‖² with γ_{n,k}(2/5) ≥ 0, valid at any rank for n ∉ {1, 3}.
2. **Exact reduction (SYM.md §5).**
   - Fix the range frame x₁, x₂ ∈ Sym^n. Then q = Σ_{a,b} ⟨y_b| G_{ba} |y_a⟩, where G is a 2×2 block operator on (ℂ³)^{⊗n} ⊗ ℂ² acting on the co-range vectors (y₁, y₂).
   - G commutes with the diagonal S_n action, so G = ⊕_λ G_λ ⊗ 1 over S_n-irreps λ with at most 3 rows.
   - The minimum over all co-ranges is therefore min_λ λ_min(G_λ).
   - The minimum is attained within Sym^{n₁} ⊗ Sym^{n₂} ⊗ Sym^{n₃} with (n₁, n₂, n₃) balanced, by Kostka numbers.
3. **Numerics** (n ≤ 8, alternating minimisation). The minimum over all co-ranges EQUALS the bosonic minimum, which comes from the λ = (n) block. The minimiser lies in End(span{|0^n⟩, W_n}), with value λ_min(M_n)·(0.6)^{n−2}, where
   M_n = [[0.36, −0.24], [−0.24, (0.36 + 1.16(n−1))/n]].

## The precise sub-lemma (sufficient)
**Lemma S′.** For every S_n-irrep λ with at most 3 rows and every symmetric range frame,

    λ_min(G_λ) ≥ λ_min(G_{(n)}),

i.e. the trivial irrep is the worst. Combined with fact 1, this gives Lemma S, and in fact gives it at any rank.

## Suggested attack
1. **Compute G_λ explicitly.**
   - Partial traces of x_a y_b† with x_a symmetric: Tr_J(x_a y_b†) = Σ (contractions of the symmetric tensor x_a against y_b on J).
   - Because x_a is symmetric, only the multiset of letters on J matters on the x side.
   - Decompose y_b by Schur–Weyl: (ℂ³)^{⊗n} = ⊕_λ V_λ^{SU(3)} ⊗ S_λ.
   - Show G_λ acts on V_λ ⊗ ℂ² (the SU(3) irrep times the logical qubit) with a formula like the bosonic one. Expect Beta-moment-type coefficients γ^{(λ)}_{n,k}, where k indexes SU(3) components of Hom(V_λ, Sym^n).
2. **Compare coefficients.** Try to show γ^{(λ)}_{n,k}(2/5) ≥ γ^{((n))}_{n,k'}(2/5) for matching components, or that each γ^{(λ)} is a positive combination of bosonic γ's. A natural mechanism: Hom(V_λ, Sym^n) ⊆ Hom(Sym^{n₁}⊗Sym^{n₂}⊗Sym^{n₃}, Sym^n), and the Werner form on a tensor product of symmetric blocks factorises across blocks into bosonic pieces, one per block.
3. **Factorisation check.** If the co-range lies in Sym^{n₁}⊗Sym^{n₂}⊗Sym^{n₃}, does q factorise into block-wise bosonic forms? Tr_J acts on each block separately because J splits as J₁ ⊔ J₂ ⊔ J₃. If it does, Lemma S might reduce to positivity of a tensor product of bosonic Werner forms restricted to Hom(Sym ⊗ Sym ⊗ Sym, Sym^n). Watch the n = 1, 3 exceptional blocks (γ_{1,0} = −1/5, γ_{3,0} = −1/25); rank ≤ 2 may be needed there.
4. **Small cases.** n = 2 and n = 3 by hand. The co-range splits into Sym ⊕ (antisym or mixed) parts, and those cases are where the exceptions live.

## Deliverable
Either a proof of Lemma S′ (or Lemma S), or the smallest (n, λ) where λ_min(G_λ) < λ_min(G_{(n)}). In the second case, also report whether q itself still stays ≥ 0 there.
