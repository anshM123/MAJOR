# Agent SLT: proof of the spectator lemma SL_t for all m at t ≤ 1/√2

Conventions and definitions are those of `lemma/agentTWB/PROOF.md` (Theorem A and the pattern form of SL_t).
Every step below is checked numerically in `chk_proof.py` → `chk_proof.out`. Run it with `python3 -I chk_proof.py` from `lemma/agentSLT/`. The tag [..] after a step names the line of `chk_proof.out` that checks it.

## Statement

**Theorem 1 (SL_t, all m).** Fix m ≥ 1 and d ≥ 2, unit vectors φ, χ ∈ (C^d)^{⊗m}, and t ∈ (0, 1/√2]. Then

  (1−t)·e/t ≥ 1 − √(s_∅ s′_∅) ≥ 1 − B_spec.

So SL_t holds, and so does the stronger form ST_t that keeps only the E = ∅ term of B_spec.

**Sharpness.** For t > 1/√2, SL_t fails for (φ, χ) = (|0^m⟩, W_m) once m > 1/(2t² − 1). Its gap is t − √((m+1)/(2m)) (agentTWB Proposition E1). [W_m rows]

So **SL_t holds for every m iff t ≤ 1/√2.**

## Notation

Write ρ_R and ρ′_R for the reduced states of φ and χ, with P_j = Tr ρ_j² and P′_j = Tr ρ′_j².

**Cross pattern distribution.** q_T = ⟨φχ|Π_T|φχ⟩ is a probability distribution on subsets T ⊆ [m]. Let X := |T| for T ~ q, and p_k := P(X = k).

**Constants.**
- λ := 1 + 2t and κ := (1−t)/t.
- c_j := 1 − Tr ρ_jρ′_j = c({j}).
- μ := E X.

## Step 1: express everything through the law of X and single-site data

**[S7] e = E λ^X − 1.** This is the pattern identity Σ_Q t^{|Q|}L_Q = ⊗_j(1 + 2tP^a_j) = Σ_T λ^{|T|}Π_T (agentTWB).

**[S6] P(X odd) = (1 − |⟨φ|χ⟩|²)/2 ≤ ½.**
- Σ_T (−1)^{|T|}Π_T = ⊗_j(P^s_j − P^a_j) = ⊗_j F_j = F_{[m]}.
- ⟨φχ|F_{[m]}|φχ⟩ = |⟨φ|χ⟩|².
- So P(X even) − P(X odd) = |⟨φ|χ⟩|² ≥ 0.

**[S5] μ = E X = ½ Σ_j c_j.**
- |T| = Σ_j 1[j ∈ T], and Σ_{T∋j}Π_T = P^a_j.
- So μ = Σ_j⟨φχ|P^a_j|φχ⟩ = Σ_j (1 − ⟨φχ|F_j|φχ⟩)/2 = Σ_j (1 − Tr ρ_jρ′_j)/2.

## Step 2: two lower bounds on √(s_∅ s′_∅)

**[S1]** B_spec = Σ_E t^{|E|}√(s_E s′_E) ≥ √(s_∅ s′_∅), since every term is ≥ 0.

**[S2] (agentTWB Theorem B) √(s_∅ s′_∅) ≥ q_∅ = p_0.**
- q_∅ = 2^{−m}Σ_R Tr ρ_Rρ′_R.
- Apply Cauchy–Schwarz in Hilbert–Schmidt, then over R.

**[S3] (agentTWB Theorem C, step 1) s_∅ ≥ 1 − a, with a := ¼Σ_j(1 − P_j).** Likewise s′_∅ ≥ 1 − b, with b := ¼Σ_j(1 − P′_j).
- s_E = 0 for odd E (φ⊗φ is F_{[m]}-invariant), so nonempty E with s_E ≠ 0 have |E| ≥ 2.
- Hence 1 − s_∅ ≤ ½Σ_E|E|s_E = ½Σ_j⟨φφ|P^a_j|φφ⟩ = ¼Σ_j(1 − P_j).

**[S4] c_j ≥ ½[(1 − P_j) + (1 − P′_j)].** This holds because 2 Tr ρ_jρ′_j ≤ Tr ρ_j² + Tr ρ′_j², which is ‖ρ_j − ρ′_j‖²_HS ≥ 0.

**[S8] If μ ≤ 1, then s_∅ s′_∅ ≥ 1 − μ.**
- By [S4] and [S5], a + b ≤ ½Σ_j c_j = μ ≤ 1, so a, b ∈ [0, 1].
- By [S3], s_∅ s′_∅ ≥ (1 − a)(1 − b) = 1 − a − b + ab ≥ 1 − μ.

**Combining.**

  √(s_∅ s′_∅) ≥ max( p_0 , √((1 − μ)₊) ).   (★)

## Step 3: a one-dimensional probability lemma

**Lemma R.** Let t ∈ (0, 1/√2], λ = 1 + 2t and κ = (1−t)/t. Let X be a random variable on {0, 1, 2, …} with P(X odd) ≤ ½. Put p_0 = P(X = 0) and μ = E X. Then

  L := κ(E λ^X − 1) ≥ R := 1 − max( p_0, √((1 − μ)₊) ) = min( R₁, R₂ ),

where R₁ := 1 − p_0 and R₂ := 1 − √((1 − μ)₊). [LR-grid: max(R − L) ≤ 10⁻¹⁶ over random laws, t ∈ (0, 1/√2]]

**Proof.**

1. **Setup.** Let h_k := κ(λ^k − 1). Then h_0 = 0, h_1 = 2(1−t), h_2 = 4(1−t²), and D := h_2 − h_1 = 2(1−t)(1+2t) > 0.

2. **[LR0] Linear minorant.** Because k ↦ λ^k is convex, h_k ≥ h_1 + D(k − 1) for every integer k ≥ 1. It is an equality at k = 1 and k = 2.

3. **[LR1] Reduction to two parameters.** Put s := 1 − p_0. Summing step 2 against p_k over k ≥ 1 gives

   L = Σ_{k≥1} p_k h_k ≥ h_1 s + D(μ − s) =: Λ(s, μ).

   Also P(X = 1) ≤ P(X odd) ≤ ½. So P(X ≥ 2) ≥ s − ½, and

   μ ≥ s + P(X ≥ 2) ≥ μ_min(s) := max(s, 2s − ½).

   It therefore suffices to show Λ(s, μ) ≥ min(R₁, R₂) on the region μ ≥ μ_min(s), where R₁ = s and R₂ = 1 − √((1−μ)₊). [LR2: grid check; this reduced inequality fails for every t > 1/√2]

4. **Case A: Λ ≥ s.** Then L ≥ s = R₁ ≥ R.
   - If t ≤ ½, then h_1 ≥ 1, so Λ ≥ h_1 s ≥ s always, and Case A always applies.

5. **Case B: t ∈ (½, 1/√2] and Λ < s.**
   - **The interval.** Λ < s is equivalent to μ < μ_up := (1 + ρ)s, where

     ρ := (1 − h_1)/D = (2t − 1)/(2(1−t)(1+2t)).

   - **The range of ρ.** ρ is increasing in t: the derivative has the sign of 3 − 4t + 4t² > 0. Its value at t = 1/√2 is 1 − 1/√2. So 0 < ρ ≤ 1 − 1/√2 < ⅓.
   - **When Case B is nonempty.** For s ≥ ½, μ_min(s) = 2s − ½ < μ_up exactly when s < s* := 1/(2(1−ρ)). So Case B is nonempty only for s < max(½, s*) = s* ≤ 1/√2.
   - **μ < 1 in Case B.** μ < μ_up ≤ (1+ρ)s* = (1+ρ)/(2(1−ρ)) ≤ 1, because ρ ≤ ⅓. So R₂ = 1 − √(1 − μ) there.
   - **Concavity.** For fixed s, F(μ) := Λ(s, μ) − R₂(μ) is concave in μ: it is linear minus convex. So on [μ_min(s), μ_up) it is at least min(F(μ_min), F(μ_up)).
   - **Upper end.** Λ(s, μ_up) = h_1 s + (1 − h_1)s = s. So F(μ_up) = s − 1 + √(1 − (1+ρ)s), and F(μ_up) ≥ 0 iff s ≤ 1 − ρ. This holds:
     - if s ≤ ½, because 1 − ρ ≥ 1/√2 > ½;
     - if s ≥ ½, because s < s* ≤ 1 − ρ. Here s* ≤ 1 − ρ is equivalent to 2(1−ρ)² ≥ 1, i.e. ρ ≤ 1 − 1/√2. [LR3]
   - **Lower end.** Put G(s) := F(μ_min(s)).
     - **s ∈ [0, ½].** G(s) = h_1 s − 1 + √(1 − s). This is concave, with G(0) = 0 and G(½) = (1−t) − 1 + 1/√2 = 1/√2 − t ≥ 0. [LR3: h_1/2 ≥ 1 − 1/√2]
     - **s ∈ [½, s*].** G(s) = h_1 s + D(s − ½) − 1 + √(3/2 − 2s). This is concave (s* < ¾), with G(½) = 1/√2 − t ≥ 0. At s*, μ_min(s*) = μ_up(s*), so G(s*) = F(μ_up) ≥ 0 by the upper-end bound.
     - So G ≥ 0 on both pieces.
   - **Conclusion.** F ≥ 0 on the whole Case-B interval. Hence L ≥ Λ ≥ R₂ ≥ R. ∎

**Tightness of Lemma R at t = 1/√2.** Lemma R has two equality points with p_0 < 1:
- p = (½, ½, 0). This is the law of X for (|0^m⟩, W_m) as m → ∞.
- p = (1 − 1/√2, ½, 1/√2 − ½), where s = s* = 1/√2 and μ = 2s − ½.

For t > 1/√2 the lemma fails, since G(½) = 1/√2 − t < 0. [LR2 at t = 0.71 and 0.72]

## Step 4: proof of Theorem 1

1. By [S7], (1−t)e/t = κ(E λ^X − 1) = L.
2. By [S6], X satisfies the hypothesis of Lemma R.
3. So L ≥ 1 − max(p_0, √((1−μ)₊)).
4. By (★) and [S1], this is ≥ 1 − √(s_∅ s′_∅) ≥ 1 − B_spec. ∎

[LR: Lemma R on the true q; LRchain; gap and gapST: max ≤ 3·10⁻¹⁶, i.e. equality only at φ = χ product]

**Remarks.**
- Nothing depends on m or d. The only inputs are:
  - two Cauchy–Schwarz inequalities ([S2] and [S4]);
  - the parity fact |E| ≥ 2 for the self-patterns ([S3]);
  - the parity fact P(odd) ≤ ½ for the cross pattern ([S6]).
- The (|0^m⟩, W_m) family is asymptotically tight in every step:
  - [S2] p_0 = ½;
  - [S8] μ = ½, with s′_∅ = (m+1)/(2m) → ½;
  - Lemma R at its first equality point.

  This is why the threshold is exactly 1/√2.

## Corollary 2 (agentTWB Theorem A + Theorem 1)

Let t ≤ 1/√2; in particular t = 2/3. Take any n and any frame that is a product across a common cut, U = U_c⊗φ and V = V_c⊗χ, with a spectator of **any** size m. Then CGSL_tw(t) and AH_tw(t) hold whenever the core (U_c, V_c) satisfies the statement.

The core satisfies the statement in these cases (agentTWB Corollary D (i)):
- a one-site core (any d);
- a two-site core at d ∈ {2, 3} (agentT23 Proposition 2);
- a GHZ_k core;
- any frame already covered, since the reduction iterates.

The identity used is the one from agentTWB Theorem A:

  F + 2B_t = (1+e)(F_c + 2B^c_t) + 2[e/t − B^c_t(1 + e − B_spec)].

Its last bracket is ≥ (1−t)e/t − (1 − B_spec) ≥ 0 by Theorem 1, using B^c_t ≤ 1 and 1 + e − B_spec ≥ 0.

This removes the restriction "spectator ≤ 8 qubits (≤ 4d/(d−1) qudits)" from agentTWB Corollary D, at every t ≤ 1/√2. By the F1-W family, 1/√2 is the largest t for which the product-cut case can hold for every n.
