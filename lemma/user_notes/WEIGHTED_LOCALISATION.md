# User's results, 30 Nov 2026 (8): weighted localisation, first-counterexample bound (taken as given)

Setting: s = 2/5, r = 1/5, W = Q − rP with P = |Ω⟩⟨Ω|/3 and Q = 8∫|Ua⟩⟨Ua| ⊗ |conj(Ub)⟩⟨conj(Ub)| dU (separable, a ⊥ b). S is the random click set and K = |S|.

1. GHZ padding. C ⊗ G_m with G_m = |g_m⟩⟨g_m| has q(G_m) = 2/3 + (1/3)(1−s)^m + (2/3)(−s)^m ≥ 2/3 for m even. The added sites are thick with p_i = 1/9. So the raw budget lemma for all witnesses is equivalent to the conjecture itself.
2. Exact no-click reduction. F_A(C) = E[(−r)^K 1_{S⊆A}] = ∫ w_ν q_{|A|}(C_ν) dν, with w_ν ≥ 0 and rank C_ν ≤ 2. Hence F_A < 0 gives a negative witness on |A| sites.
   - Sufficient condition: E[r^K 1_{K odd, S⊄A}] < δ with |A| ≤ 7.   (WL)
3. Near-minimisers. If ℓ = −δ_* and q ≤ −δ_* + ε, then Σp_i ≤ (1/5 + nε)/δ_*.
4. **First-counterexample bound.** If n is the smallest copy count with a negative witness at s = 2/5, then 0 < −q_n(C)/‖C‖² ≤ 1/(6n−1). (Pointwise: (−r)^k ≥ (1+b)(1 − k/n)(−r)^k − b with b = 1/(6n−1).)
5. Delocalised single-click formal law: P(∅) = (r−δ)/(1+r) and P({i}) = (1+δ)/(n(1+r)). It has score −δ, yet F_A > 0 for |A| = 7 at large n.

Status:
- Proved: the exact no-click removal; the sufficiency of (WL); the near-minimiser budget; the first-counterexample margin.
- Open: excluding delocalised single clicks physically.

## Coordinator's note
- The §5 law has P(K=1) = (1+δ)/(1+r) = (1+δ)/1.2 > 5/6 > 2/3, so it VIOLATES FO1 (repo four-replica-notes §5: P(K=1) ≤ 2/3 for every rank-2 C).
- On any K ≤ 1 law the score is 1 − (1+r)P₁ ≥ 1 − (6/5)(2/3) = 1/5 > 0. So FO1 excludes every single-click obstruction, with margin 1/5 at s = 2/5.
- The other two formal laws (NOCLICK_DESCENT §5, TRACE_NORM_TRIMMING §6) satisfy FO1. They need bounded-click EP at M = 2 and M = 3.
