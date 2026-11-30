# User's results, 30 Nov 2026 (3): lossless flag collapse at s = 2/5, extraction theorem, rank-preserving descent (taken as given)

Notation: q_{N,s}(C) = Σ_J (−s)^{|J|}‖Tr_J C‖², 𝒲(X) = X − ½Tr(X)I₃, q_N(C) = ⟨C, 𝒲^{⊗N}(C)⟩.

## 1. Lossless computational-flag collapse (0 < s < ½)
- **Hypotheses.** ran C is supported on M computational-basis flag words on m sites (tensored with arbitrary residual sites); the co-range is arbitrary. D is the minimum Hamming distance between the flag words.
- **Statement.** If (M−1)(s/(1−s))^D ≤ 1, then q_{N,s}(C) = Σ_ν w_ν q_{N−m,s}(C_R^{(ν)}) with w_ν ≥ 0 and rank C_R^{(ν)} ≤ 2. So positivity at N − m implies positivity at N.
- **Proof idea.** Each flag-kernel off-diagonal entry is produced by a three-phase average of product projectors, allocating |z| to each of the four corners. The diagonal entries are g_ab = (1−s)^{m−d(a,b)}, and the corner ratio is (s/(1−s))^h.
- **At s = 2/5** the condition is (M−1)(2/3)^D ≤ 1. It does not extend to s = ½, where the distance factor is 1.

## 2. Pairwise extraction (any rank-2 projector, no balance needed)
- **A. Correlation rounding.**
  - Use the 4-MUB informationally complete measurement and the chain rule over random conditioning sets.
  - Result: k = o(N) sites with at most 2·3^k conditional vectors, satisfying ½Σ p D(ψ) ≤ 25√(2 log 12 / k).
- **B. Overlapping pairs vanish.**
  - Moments of the dyad's click count K: E K = (m/3)·o(ψ,φ) and Var K ≤ m/4 + (m(m−1)/9)(D(ψ)+D(φ)).
  - So ‖|ψ⟩⟨φ|‖²_𝒲 ≤ 9/(mτ²) + 4(D+D)/τ² + r^{mτ/6} when o ≥ τ, and the overlapping part G satisfies ‖G‖_𝒲 = o(1).
  - Taking k = ⌊√N⌋ and τ = k^{−1/8}, the error |q(Π) − q(B)| is o(1).
- **C. Typical-subspace separation.**
  - Escaped weight: 1 − ⟨ψ|T_ψ|ψ⟩ ≤ 3τ^{1/8}.
  - Pairwise overlap: ‖T_ψT_φ‖ ≤ exp[−(d/16) log(1/τ)] with d = Θ(N).
  - Obstruction: masking B by pairs need not preserve rank 2, and the typical subspaces can have exponential dimension.

## 3. Extraction theorem (any rank-≤2 C, ‖C‖_F = 1)
- **Statement.** There are b_N → ∞ disjoint flag blocks covering o(N) sites in total, and orthogonal label projections P_α = ⊗_j P_α^{(j)} ⊗ I with at most L_N = 2^{h_N} labels (h_N = o(b_N)). They satisfy:
  - P_α^{(j)}P_β^{(j)} = 0 for α ≠ β;
  - ‖C − PCP‖_F ≤ √(2ℓ_N) with ℓ_N = o(1);
  - ‖𝒲^{⊗N}(Σ_α P_αCP_α)‖_F = o(1).
- **(ET)** q_N(C) = Σ_{α≠β} q_N(P_αCP_β) + o(1), uniformly over C. Every branch has rank ≤ 2.
- **Proof ingredients:**
  - an entropy potential H(t) = E H(Y_i | Y_S), with H(t) − H(t+1) = E I(Y_i;Y_j | Y_S);
  - a plateau at geometric scales, ε_N = O(log log N / log N);
  - redundant block predictions, (5): E (1/|R₀|)Σ‖p_i^{(j)} − p_i^F‖₁ ≤ √(2ε_N);
  - random profile hashing, with Pr(equal hash) = (1−d)^h;
  - same-label branches: either large overlap, which gives a vanishing Werner norm by Chebyshev on K, or small overlap, which gives distinct hashes w.h.p.;
  - interference ‖E𝒲^{⊗m}E′‖ ≤ ¾ for orthogonal E, E′, so the total over label pairs is ≤ 4^h(¾)^b = o(1);
  - total error (15): 2√(2ℓ_N) + 2e_N + 4^h(¾)^b.

## 4. Site-level orthogonality and rank-preserving descent
- **Construction.**
  - Quantised informationally complete profiles on d = ⌊(log N)^{1/64}⌋ probe sites, with width η = (log N)^{−1/16}.
  - Spectral projections R_{αβ,i}: the eigenvalues ≥ √η of the prototype ρ_{α,i}.
  - Ĉ_αβ = R_αβ P_αCP_β S_αβ, with leakage o(1) by (16).
- **Exact properties.** Tr_i Ĉ_αβ = 0 for every i ∈ D, so q_N(Ĉ_αβ) = Σ_{x,y} q_{N−d}(Ĉ_{αβ;xy}), losslessly, with every residual of rank ≤ 2.
- **(19) Descent.** If q_N(C) ≤ −δ‖C‖², there is C′ on N − d(N) sites with q(C′) ≤ −(δ − o(1))‖C′‖². No balancing is needed.

## 5. Limits and accounting
- Only d(N) ~ (log N)^{1/64} sites are removed per step.
- Obstruction to removing a fraction of all sites: x = |0^N⟩, y = N^{−1/2}Σ_i |1…0_i…1⟩. The mean overlap is 1/N, yet orthogonal-support projections on a fraction a of the sites destroy a fraction a of ‖y‖². So negativity must be used to exclude distributed defects.
- Accounting without rebalancing: δ_J ≥ δ₀ − Σ E_j.
- Accounting with rebalancing: δ_J/p_J ≥ δ₀ − Σ(E_j/p_j + ε_j/p_{j+1}), where p_j = ∏ s_k is the retained fraction.
- RI certificates for N ≤ 8 apply only to balanced projectors, not to general rank-2 residuals.

## Status
- Proved: the entropy potential; subexponential extraction; vanishing escaped weight; random-branch suppression; exponential interference bound; rank preservation; exact site removal; extraction without rebalancing.
- Open: a large-fraction collapse with controlled error; the finite-copy endgame; the full endpoint.
