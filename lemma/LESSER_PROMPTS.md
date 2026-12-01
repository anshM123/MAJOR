# Three narrower tasks for the smaller chats
For each chat: paste the full SUPER_PROMPT.md text first, then ONE task below. The task replaces section 6 (Plan).

## Task L1: the H₂ pair term (numerical first, then small proofs)
Setting: range in H₂ (exactly two excitations over the vacuum |0…0⟩), rank-2 range frame X, arbitrary co-range. Use identity 11 with k = 2:
  Q̃ = F_∅†F_∅ + Σ_i F_i†N_iF_i + Σ_{i<j} F_ij†(N_i⊗N_j)F_ij,  N = N₊ − (1/3)P  (P = Bell direction).
1. Compute λ_min(Q̃)/μ_n-equivalent for random and adversarial H₂ frames at n = 3…8, sector by sector in the co-range excitation number c. Find the worst sector and the worst frame.
2. Split the negative terms:
   - single-site: −(1/3)Σ F_i†P_iF_i;
   - pair: −(1/3)Σ F_ij†(P_i⊗N₊_j + N₊_i⊗P_j)F_ij.
   Measure numerically what fraction of the positive terms they consume at the worst frames.
3. Find the strongest inequality of the form
     Σ_{i<j}(pair negatives) ≤ α·F_∅†F_∅ + β·Σ_i F_i†N₊_iF_i + γ·Σ F_ij†(N₊⊗N₊)F_ij
   that holds numerically, then try to prove it. Use the fact that the excited conditional frames are H₁ frames, for which item 7 is a theorem.
4. Prove the sharp margin for H₂ at n = 3 and 4 exactly, if you can.

## Task L2: trace charging (keeps the Haar average)
From identity 12, exactly:
  q_n(C) − μ_n‖C‖² = 8·E_U[exc(C_U)] + ‖C‖²·[μ_{n−1}(2/5 − p_i/3) − b_i/15],
where C_U = ⟨Ux|_i C|Uy⟩_i, exc(D) = q_{n−1}(D) − μ_{n−1}‖D‖² ≥ 0 by induction, and b_i = q_{n−1}(Tr_i C)/‖C‖².
The bracket is negative on hard cases (e.g. GHZ₃). So the AVERAGE excess of the contractions must pay for it.
1. At n = 3, compute the ratio
     ρ_i(C) = 8·E_U[exc(C_U)] / (‖C‖²·max(0, b_i/15 − μ₂(2/5 − p_i/3)))
   by Monte Carlo over U (exc at n = 2 is computable exactly). The conjecture is equivalent to max_i ρ_i ≥ 1 whenever the bracket is negative.
   Test GHZ₃, GSCI, C_k (k = 5, 10, 20), and the certificate-killer C = ua† + vb† from §3; then adversarially optimise C.
2. Find a STABILITY lower bound exc(D) ≥ Φ(D) at level n − 1 (e.g. in terms of the distance of D from the equality set, the leakage, or ‖Tr D‖) that:
   - (a) is provable at n − 1 = 2;
   - (b) when averaged over U, makes max_i ρ_i ≥ 1 provable at n = 3.
3. Check whether the same Φ propagates (n − 1 → n). This would be an induction carrying (margin + stability) instead of the margin alone.

## Task L3: distance-constrained counterexample hunt and stability curve
1. Minimise R_n/μ_n over rank-2 C subject to: distance from the equality cone {c·P⊗(rank-one product)} ≥ δ.
   - δ = 0.02, 0.05, 0.1, 0.2, 0.3; n = 3, 4, 5 with full search, and n = 6–8 with structured families.
   - Use many random starts plus starts from GHZ₃, GSCI, C_k, the §3 certificate-killer, H₂ frames and mixed GHZ/H₁ planes.
2. Report the curve δ ↦ min R/μ for each n. Does it look like 1 + cδ² with c independent of n? Fit c(n).
3. Separately: on the tilted-spectator and near-equality families, compute the exact second-order expansion of R/μ around the equality set (Hessian in the normal directions). Is it uniformly positive definite in n? Report its smallest eigenvalue for n = 2…8, exactly if possible.
4. Any value below 1 must be verified in exact arithmetic, with rank checked.
