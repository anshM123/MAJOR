# agentGS: GSCI at s = 2/5 (stopped early at the coordinator's request)

Labels: [proved], [numerical], [conjecture]. Only this directory was written. Nothing was committed. No jobs are left running.
GSCI (REM §4, V4c): R_n(C) ≥ (1−s)·min_{i,A,B} R_{n−1}(C′), where C′ = Σ_m (AY)_m (BZ)_m†.

## 1. GSCI is FALSE at n = 3: the user's counterexample, verified
- **Point.** C = |aaa⟩⟨aaa| + |bbb⟩⟨bbb| with a = e₀ and b = ½e₀ + (√3/2)e₁, so ⟨a|b⟩ = ½. Script: `t_user_ce.py`, log: `user_ce.log`.
- **R₃(C) = 1701/8125** [proved: exact sympy]. R₃/μ₃ = 2.908.
- **Every site has V_Y = V_Z = span{aa, bb} (dimension 2).**
  - So the pieces are exactly X = Σ N_kl |kk⟩⟨ll|, for all 2×2 matrices N; rank ≤ 2 holds automatically.
  - Then R₂(X) = N†G^{∘2}N / N†B^{∘2}N. Here G_{(kl),(k′l′)} = ⟨k|k′⟩⟨l′|l⟩ − s·conj⟨l|k⟩⟨l′|k′⟩, B is the same without the s-term, and ∘ is the Hadamard power.
  - Exact generalised eigenvalues: {9/25, 21/25, 113/125}. Hence **min_{i,A,B} R₂(C′) = 9/25** [proved].
  - Numerical cross-check: λ_min(Q) = 0.36 at all 3 sites, and the 3000-start alternating minimiser also gives 0.36.
- **GSCI ratio = R₃/((1−s)·9/25) = 63/65 ≈ 0.96923 < 1** [proved].
- **Same point for SCI.** The ordinary-contraction minimum is also m = 9/25 (= 3μ₂). So the SCI ratio is 63/65 as well.
- **SCI_κ at this point.** It needs κ ≤ (R₃ − μ₃)/((1−s)(m − μ₂)) = **62/65 ≈ 0.9538** [proved: exact arithmetic, numerically 0.953846]. So **SCI_κ with κ = 0.8 holds here**, with margin.
- **Why the search missed it.** My Adam search never reached this family: its 2-dimensional slice spaces form a measure-zero stratum, and g jumps UP there because there are fewer pieces. Points that come close to this stratum are not enough; the search has to land exactly on it.
- **Closed form for the whole family C = Σ M_kl |u_k^{⊗n}⟩⟨v_l^{⊗n}|** (`t_ghz.py`): q_m = M†G^{∘m}M. The GSCI ratio is λ_min(G^{∘n}, B^{∘n}) / ((1−s)·λ_min(G^{∘(n−1)}, B^{∘(n−1)})). This makes scans over any n cheap; the scan was killed before it finished.

## 2. The "exact cone identity" is impossible for s > 1/3 [proved]
- **Crossed picture** (verified numerically in `t_cone.py`):
  - q_n(C) = Tr[(F_L ⊗ W^{⊗n})(ρ_Y ⊗ σ_Z)], with W = I − sF, ρ_Y = |ỹ⟩⟨ỹ| and ỹ = Σ_k e_k ⊗ y_k.
  - The piece operators are X_N = (A⊗B)†F_{L′}(A⊗B), with N = AᵀB̄ of rank ≤ 2.
  - Their sector traces depend only on ‖N‖², ‖Tr_L N‖², ‖Tr_i N‖² and |Tr N|².
- **Twirl.** T = F_L ⊗ W_i, the cone K, and the PSD cone are all invariant under U(2) × U(3) acting as U⊗U. So any decomposition T = ΣwX + R can be twirled into the 4 sectors (±_L, ±_i).
- **Sector bound.** ‖Tr_L N‖² ≤ 2‖N‖². Hence every piece has (L-antisymmetric trace) ≥ −⅓·(L-symmetric trace).
  - T attains −⅓ exactly: 7.8/23.4.
  - So R must vanish, and only ordinary contractions N = I ⊗ |x⟩⟨y| can appear.
  - That would require W_i to be separable, which is false for s > 1/3.
- **Numbers.** Sector LP: max λ = −1/15 for T − ΣwX ⪰ λI.
- **More general remainders.** Any remainder certified site-locally twirls to F_L ⊗ (Werner operator). That only reduces the problem to mixed-s problems, not to fewer sites.
- **Consequence.** No C-independent cone or SOS identity on (ℂ²⊗ℂ³)^{⊗2} can prove GSCI. GSCI is now false anyway.

## 3. Adversarial search (partial, before the stop) [numerical]
- **Set-up** (`gs_adv.py`, `gslib.py`): Adam on (Y, Z). The inner problem is solved exactly as a rank-2 Rayleigh quotient on the ≤ 36-dimensional slice space.
- **Coverage.** About 26 seeds at n = 3 and 33 at n = 4.
- **Worst true ratio on generic strata:**
  - n = 3: → 1⁺ near M₃ (1.00002). Other n = 3 seeds were ≥ 1.29.
  - n = 4: **1.0303** at the polished REM SCI point. All 4 sites are equivalent there, with R/μ₄ = 2.302 and g/μ₃ = 2.234 (`pts/gs_n4_worst_sci_n4_s6.npy_s11_pol.npy`). 3000 inner starts plus LBFGS agree on the inner minimum.
- **Lesson.** GSCI fails on low-dimensional-slice strata (GHZ-type, 2-dimensional V_Y), not on generic points.
