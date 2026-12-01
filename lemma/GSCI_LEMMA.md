# Lemma GSCI (generalised site contraction): brief for the user

## Setting
- s = 2/5. For an operator C on (ℂ³)^{⊗n}, put q_n(C) = Σ_{J⊆[n]} (−s)^{|J|} ‖Tr_J C‖²_F and R_n(C) = q_n(C)/‖C‖²_F.
- μ_n = (1−2s)(1−s)^{n−1} = 0.2·0.6^{n−1}.
- **Sharp conjecture:** R_n(C) ≥ μ_n for every C of rank ≤ 2. Equality holds exactly on M_n = {c·P_G ⊗ ⊗_j |a_j⟩⟨a_j|}, where P_G is a rank-2 projector on one site. This is the repo's sharp-margin conjecture, and it is equivalent to the full problem.

## Logical-site contraction
- Write C = Y Z†, with Y = Σ_k y_k ⊗ ⟨k|_L and Z = Σ_k z_k ⊗ ⟨k|_L. Here y_k, z_k ∈ (ℂ³)^{⊗n} and L ≅ ℂ² is the logical qubit, so C = Σ_k y_k z_k†.
- Fix a site i. Let A, B : ℂ²_L ⊗ ℂ³_i → ℂ²_{L'} be linear maps.
- Applying A to (L, site i) of Y gives AY = Σ_m (AY)_m ⊗ ⟨m|_{L'}, with (AY)_m ∈ (ℂ³)^{⊗(n−1)}. Do the same with B on Z.
- Define C' = Σ_{m=1,2} (AY)_m (BZ)_m† on (ℂ³)^{⊗(n−1)}.

Facts [proved, agentREM]:
- rank C' ≤ 2 for every A and B.
- C' depends only on the 6×6 matrix Aᵀ B̄ (rank ≤ 2).
- Ordinary site contractions ⟨x|_i C |y⟩_i are the special case A = I₂ ⊗ ⟨x|, B = I₂ ⊗ ⟨y|.

## Lemma GSCI
For every n ≥ 3 and every C of rank ≤ 2 on (ℂ³)^{⊗n}, there exist a site i and maps A, B with C' ≠ 0 such that

    R_n(C) ≥ (1 − s) · R_{n−1}(C').

## Why it matters
- **It implies the whole problem.** By induction, R_{n−1}(C') ≥ μ_{n−1}, so R_n(C) ≥ (1−s)μ_{n−1} = μ_n. The base case is n ≤ 3 (EP₃, or directly). This gives the sharp conjecture for every n, and hence NPT bound entanglement at d = 3.
- **It is weaker than the dead site-contraction inequality SCI**, which only allows A = I ⊗ ⟨x|. SCI fails at n = 2, 3, 4, with worst ratios 0.899, 0.944, 0.966. All of SCI's counterexamples are qubit-supported.
- **At n = 2 it is just the conjecture.** The six vectors ⟨a|_i y_k span ℂ³, so the lemma carries no mechanism there. The real content starts at n = 3.

## Evidence [numerical, agentREM]
- n = 3: worst ratio found 1.0107, attained near M₃. The adversarial search was weak.
- At SCI's counterexamples: 1.41 (n = 3) and 1.71 (n = 4). There the minimum over C' is ≈ (5/3)μ_{n−1}, coming from the spin-flip Λ₂ family.
- Tight on M_n, at a spectator site, with min R(C') = μ_{n−1}.
- On the tilted-spectator curve P_G ⊗ |a⟩⟨b_θ|, the slack is exactly (2/3)sin²θ·μ_n, the full slack of q.

## Suggested route to a proof: a single-site cone identity
- **Write it as a quadratic form.** The Werner form on n sites is W^{⊗n}, with W = I − s|Ω⟩⟨Ω| on (row_i ⊗ col_i). Splitting off site i gives q_n(C) = ⟨vec(Y,Z), (F_L ⊗ W_i ⊗ W^{⊗(n−1)}) vec(Y,Z)⟩, where F_L pairs the logical indices of Y and Z.
- **Contractions are compressions.** q_{n−1}(C') = ⟨vec(Y,Z), ((A⊗B̄)† F_{L'} (A⊗B̄) ⊗ W^{⊗(n−1)}) vec(Y,Z)⟩.
- **What would suffice.** An exact decomposition on the single doubled site plus the logical qubit:

      F_L ⊗ W_i  =  Σ_α c_α (A_α ⊗ B̄_α)† F_{L'} (A_α ⊗ B̄_α)  +  N,   c_α ≥ 0,

  where:
  - Σ_α c_α‖C'_α‖² ≥ (1−s)‖C‖² holds after compression; this is the normalisation that feeds the induction;
  - N is an operator such that ⟨·, (N ⊗ W^{⊗(n−1)}) ·⟩ ≥ 0 on rank-2 inputs. For example, N could be separable across the two labs, so that it gives a positive combination of q_{n−1}'s of rank-2 pieces again.
- **Why it's plausible.** This is a finite problem on (ℂ²⊗ℂ³) ⊗ (ℂ²⊗ℂ³)‾, the same kind of object as the exact Q₂/Q₅ separable decompositions (user_notes/SEPARABILITY_AND_TYPICAL.md). Twirl by U(3) on site i and by U(2) on L to reduce it to a few parameters, then search with an LP and rationalise the result.
- **Watch out.** The decomposition has to be tight on M_n (P_G on site i, or i a product spectator), and its slack on the tilted-spectator curve must be exactly (2/3)sin²θ·μ_n.

## Deliverable
Either an exact single-site certificate, which proves GSCI for every n and hence the whole problem, or a counterexample C at n = 3 or 4 with ratio < 1, i.e. one where every (i, A, B) gives R_n(C) < (1−s)R_{n−1}(C').

An agent is running a strong adversarial search and the cone-identity test in parallel; see lemma/agentGS/.
