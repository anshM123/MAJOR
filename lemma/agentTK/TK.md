# agentTK: thick charge vs S_B in the integrated single-click identity

Labels: **[proved]** (argument here; the user's notes are taken as TRUE), **[exact]** (rational arithmetic, or floats that agree with a rational to 1e-12), **[numerical]** (float optimisation), **[conjecture]**.
Only this directory was written. Nothing was committed. All background jobs were killed at the end.

**Notation** (as in ABSORPTION.md):
- C = s₁D₁ + s₂D₂ is an SVD, with D₁ = x₁y₁† and D₂ = x₂y₂†.
- E = s₁D₁ − s₂D₂ (the user's D = R − T), T_i = Tr_i E, and S = s₁² + s₂² = ‖C‖².
- I(τ) = ∫₀¹ ∏_j (1 − xτ_j) dx.
- **Click sectors.** At each site, Π = |I⟩⟨I|/3 projects onto the trace direction. For K ⊆ [n], X_K is the part of X that is in the trace direction exactly on K. Write H_K = ‖E_K‖² and H_k = Σ_{|K|=k} H_K.

## 0. Verdict

1. **Closed form, sign pattern and sharp constants c_k** [proved] (§1). c_k ~ 2^{k+1}/(3k), and c_k ≤ 2^{k+1}/(3k) for every k ≥ 1.
2. **Exact sector form of the identity** [proved] (§2):
   **S₁(C) = 2S − 2S_B − Σ_{k≥1} (1 − (−2)^k) H_k(E)**,
   i.e. Σ_i ∫q(T_i) = 3H₁ − 3H₂ + 9H₃ − 15H₄ + 33H₅ − 63H₆ + ….
   - Full EP is equivalent to 2S_B + 3H₁ + 9H₃ + 33H₅ + … ≥ 3H₂ + 15H₄ + 63H₆ + ….
   - With no traces over three or more sites this reduces to the user's (TF).
3. **"S_B controls the thick charge" is FALSE, and so is the (TF-budget) of Addendum 16.** Even the s = 2/5 versions fail (§3, §4).
   - The best constant is **κ = 0** [numerical]: S_B ≈ 0 while the thick charge stays of order S.
   - The obstruction is the no-click weight 3H₁ (and the odd sectors), which the charge discards. Near the user's §1 example, H₁ = H₂ exactly and S_B = 0.
4. **All of the user's explicit examples are PQ-thin at the level of the T_i** (τ ≤ 2 at every site) [exact]. This covers the n = 8 "fully thick" example, the λ, μ thick perturbation and the K₄ family. So their thick charge is 0 and the thin theorem already covers them.

## 1. The coefficients I(k, ℓ) [proved]

Only these τ values occur: τ = Tr(PQ) ≤ min(rk P, rk Q). So τ > 2 forces P = Q = I and τ = 3, and every τ lies in [0,2] ∪ {3}.

**(1a) No thin factors.**
I(k,0) = Σ_m C(k,m)(−3)^m/(m+1) = (1 − (−2)^{k+1})/(3(k+1)).
- It is > 0 for k even and < 0 for k odd.
- Values for k = 0…7: 1, −1/2, 1, −5/4, 11/5, −7/2, 43/7, −85/8.

**(1b) Reduction to vertices.** I is affine in each thin τ_j ∈ [0,2]. So its minimum over thin patterns is min_{ℓ′≤ℓ} F(k,ℓ′), where F(k,ℓ) = ∫(1−3x)^k(1−2x)^ℓ dx.

**(1c) Pairing lemma.** Pairing x with 1 − x gives
F(k,ℓ) = ∫₀^{1/2} (1−2x)^ℓ [(1−3x)^k + (−1)^{k+ℓ}(2−3x)^k] dx.
- On [0, ½) we have 2 − 3x > |1 − 3x|, so **sign F(k,ℓ) = (−1)^{k+ℓ}**.
- Within a fixed parity of ℓ, |F| decreases strictly in ℓ, because the bracket is unchanged and (1−2x)² ≤ 1.
- Hence the most negative coefficient is at ℓ = 0 for k odd and at ℓ = 1 for k even:
  - k odd: c_k = (2^{k+1} − 1)/(3(k+1)); this needs no thin factor.
  - k even ≥ 2, with at least one thin site of τ = 2: c_k = −F(k,1) = [2^{k+1}(3k+2) − (3k+4)] / (9(k+1)(k+2)).
  - k even with no thin factor: I > 0.
  - Values for k = 1…8: 1/2, 1/2, 5/4, 8/5, 7/2, 141/28, 85/8, 82/5. These are confirmed by exact enumeration over ℓ < 80 (`task1.py`).
- **Clean bound.** I ≥ −c_k ≥ −2^{k+1}/(3k) for k ≥ 1, and I ≥ 0 for k = 0 (the user's theorem). The ratio c_k/(2^{k+1}/(3k)) tends to 1, so the exponential growth is genuine.

## 2. Spectral / sector decomposition [proved; checked numerically]

**(2a) Site-by-site decomposition.**
- Setup: take any local spaces W_j ⊇ (local operator support of T at j), for example the user's P_jM₃Q_j or M₃ itself. Let ω_j be the projection of vec I onto W_j, τ_j = ‖ω_j‖², and π_j = ω̂_jω̂_j†. Then T = Σ_A T_A, where T_A has π_j at the sites j ∈ A and (1 − π_j) at the other sites.
- Formula: ‖Tr_J T‖² = τ^J Σ_{A⊇J} w_A, with w_A = ‖T_A‖². Hence
  **∫₀¹ q_{m,x}(T) dx = Σ_A w_A I(τ_A)**, exactly.
- Checked against direct Gauss–Legendre evaluation of ⟨T, ⊗(1 − x|I⟩⟨I|)T⟩ at n = 4–8 (`tklib.analyse_T`).
- Thick weight: w_k(T_i) = Σ{w_A : A contains exactly k sites with τ = 3}. Thick charge (PQ supports): Θ = Σ_i Σ_A w_A c_{k(A)}. Then Σ_i ∫q(T_i) ≥ −Θ.
- The sharper charge N_PQ = Σ_i Σ_A w_A (−I(τ_A))₊ is also reported.

**(2b) Sector identity (take W_j = M₃, so τ ≡ 3).**
- Local fact: if i ∈ K, then Tr_i E_K lies in the (n−1)-site sector K∖i and has norm² 3H_K. If i ∉ K, then Tr_i E_K = 0.
- Hence w_A(T_i) = 3H_{A∪i} and Σ_i ∫q(T_i) = Σ_K 3|K| I(3^{|K|−1}) H_K = **Σ_K (1 − (−2)^{|K|}) H_K**. This step does not use the slice.
- By the same argument: Σ_i‖T_i‖² = Σ 3k H_k, and **4t = Σ_k (3k − 1 + (−2)^k) H_k**. The k-coefficients are 0, 9, 0, 27, −18, ….
  - With no traces over three or more sites, this gives the user's 4t = 9H₂ and Δ = 3H₁ + 6H₂.
- On the slice, H_K(E) = 4s₁²‖(D₁)_K‖² for |K| ≥ 2. Also E_{{i}} = (2s₁D₁ − C)_{{i}}.
- Both identities were verified numerically to 1e-15 at n = 4, 5, 8 (`check4t.py`, `sect_test.py`, `a_signs.py`).
- **Reading.** The user's thick charge is exactly the same identity with the k = 1 term (3H₁ ≥ 0) and all odd sectors (+9H₃, +33H₅, …) dropped:
  - When every T_i is PQ-thick: Θ = Σ_{k≥2} 3k c_{k−1} H_k = 3H₂ + 4.5H₃ + 15H₄ + 24H₅ + ….
  - Its sharp part is N = Σ_{k even} (2^k − 1) H_k.
- **Discontinuity.** τ_j depends on exact supports, so Θ is discontinuous. On PQ-thin T_i it can be 0, while an arbitrarily small thickening sends it to the full sector value.

## 3. Tests of 2S_B ≥ κ·Θ

**Units.** Full EP needs Σ∫q ≥ −2S_B, i.e. it suffices that 2S_B ≥ Θ. At s = 2/5 it suffices that 2S_B + S/2 ≥ Θ, i.e. κ ≥ 1 − S/(2Θ). In the budget normalisation of Addendum 16 (budget = Θ/2 in the TF class) this is the coordinator's 1 − S/(4·budget).

| case | S | 2S_B | Θ_PQ | sector charge N | κ = 2S_B/Θ_PQ | (2S_B + S/2 − Θ_PQ)/S |
|---|---|---|---|---|---|---|
| (a) n=8, α=√3/2, β=½, signs (z,a,b,v) = (e⁺,e⁻,h⁺,h⁻) [exact] | 2 | 13/32 | 0 (τ ∈ {1,2}) | 9/16 (=3H₂) | ∞ | +0.70 |
| (a′) same, all signs + [exact] | 2 | 13/32 | 0 (τ ∈ {0, 25/16}) | 9/16 | ∞ | +0.70 |
| (b) §1 + (λ,μ) = (½,½) [exact] | 41/16 | 5/8 | 0 (τ ∈ {0,1,2}) | 4/3 | ∞ | +0.62 |
| User's §1 point (λ=μ=0) [exact] | 2 | 0 | 0 (τ ∈ {0,2}) | 4/3 | — | +0.5 |
| K₄ family, 10 values of (λ,μ) ∈ [0,5]² [exact] | — | λ² + μ²/4 (pattern) | 0 (τ = 2 everywhere) | 2/3 | ∞ | > 0 |
| random slice points, n = 4 (2), n = 5 (3), n = 6 (1; residual 3e-7) [numerical] | — | 1.0–1.62 S | 0.001–0.02 S | | 50–1600 (n = 6: 256) | +1.5 to +2.1 |
| near-§1 slice points (ε = 1e-3 … 5e-2), all 12 sites PQ-thick [numerical] | ≈2 | ≈1e-5 S | → (4/3)t, up to 0.667 S | | **≈1e-5** | **−0.167** (for the aligned frame) |
| maximise Θ − 2S_B, n = 4 (4 starts) [numerical] | | ≤ 6e-4 S | 1.34–1.43 S | | ≤ 5e-4 | −0.84 to −0.93 |
| maximise Θ − 2S_B, n = 5 (2 starts) [numerical] | | ≤ 4e-4 S | 2.31–2.48 S | | ≤ 2e-4 | −1.8 to −2.0 |
| maximise Θ − 2S_B with s₂/s₁ ≤ 0.8 (non-degenerate SVD), n = 4 [numerical] | | **0** (B₁, B₂ ~ 1e-11) | **1.20 S**; N_PQ = 0.90 S | | **~1e-11** | **−0.70** |
| same with s₂/s₁ ≤ 0.8, n = 5 [numerical] | | 0 | 1.94 S at tol 1e-9; **0 at tol 1e-4** (local s.v. ~3e-7: a thin point thickened at noise level) | | — | not robust |
| maximisers of S₁/S, n = 4 (R = 2.000000) [numerical] | | 0 | 0.25 S at tol 1e-9; 0 at tol 1e-5 (local s.v. ~1e-7) | | 0 | — |

Notes on the table:
- **(a) and (b).** In both, Θ_PQ = 0 because every T_i is thin: the user's "fully thick" C has thin traced pieces. Their EP follows from the thin theorem.
  - The user's q_{8,2/5} = 7/8 identifies the sign pattern (e⁺, e⁻, h⁺, h⁻). There S₁ = 45/16, H₁ = 43/96, H₂ = 3/16 and Σ∫q = 25/32.
  - (b): H₁ = 19/36, H₂ = 4/9, Σ∫q = 1/4.
  - Even the τ ≡ 3 sector charge N obeys κ_N = 13/18 in (a) and 15/32 in (b), both < 1.
- **K₄ (Addendum 14).** Every T_i has τ = 2 at all three other sites, for every (λ,μ). H₂ = 2/9 is constant, and H₁ = 2/9 + (growing in λ, μ). Θ_PQ = 0, so the test holds trivially (`k4.py`, `k4sect.py`).
- **Robustness checks for the negative rows.**
  - `checkthick.py`: the smallest relative local singular value of T_i is about 2e-3, against a slice residual of about 3e-5 in amplitude.
  - `tolcheck.py`: the margins are unchanged with support tolerance up to 1e-3.
  - The non-degenerate s₂/s₁ = 0.8 point fixes the SVD frame. Its sectors are H/S = (0.43, 0.20, 0.067, 0.019) for k = 1–4, and R = 1.000.
- **Frame dependence when s₁ = s₂** (`rotmin.py`). Near §1, t ranges over [½, 1] as the frame rotates, and S_B stays ≈ 0. So κ ≈ 0 in **every** frame. The s = 2/5 margin ranges over [−1/6, +1/6], so the best frame rescues the s = 2/5 version there.
  - The degenerate random-start optima can be rescued by rotation even for the full version.
  - The non-degenerate rows cannot be rescued.
- **Verdict.**
  - κ ≥ 1 fails [numerical, robust].
  - κ ≥ 1 − S/(2Θ) (the s = 2/5 case) also fails, with margin −0.70 S at s₂/s₁ = 0.8 [numerical, robust].

## 4. (TF-budget) of Addendum 16: S_B ≥ 2Σ_edges t_ij (1 − 1/τ_{i→j} − 1/τ_{j→i})₊

The test ran in the TF class: a triple-trace penalty Σ_{|J|=3}‖Tr_J R‖², with converged residual ≤ 1e-9 relative (`opt_budget.py`, `tklib.budget`).
- **Near §1** (TF class, every τ_{i→j} = 3):
  - budget = (2/3)t → 2/3·S/2 and S_B ≈ 1e-5 S, so **κ_budget ≈ 1e-5** [numerical]. This holds in every frame, since t ≥ ½.
  - The s = 2/5 form (S_B + S/4 ≥ budget) has margin −S/12 in the aligned frame and +S/12 in the best frame.
- **Non-degenerate TF optima** (constraint s₂/s₁ ≤ g):
  - The optimiser always lands on **S_B = 0, all overlaps 3, and t = min(s₁², s₂²)**. That is, it saturates the user's (BP)/(WC) bound, and budget/S = (2/3)g²/(1+g²).
  - Values: g = 0.5 → 0.1333; g = 0.8 → 0.2602; g = 0.9 → 0.2983 [numerical; these match the formula to 4 digits].
  - So the full budget fails with κ = 0.
  - The s = 2/5 budget holds iff (2/3)g²/(1+g²) ≤ ¼, i.e. **g ≤ √(3/5)**. This is exactly the user's item-6 threshold. It is violated at g = 0.8, with margin −0.010 S.
  - **g = 0.9 is robust.** At n = 4 the s = 2/5 margin is −0.048 S, with S_B/S ≤ 3e-5. It is unchanged up to support tolerance 1e-3 (`tolcheck.py`, point `g0.9_ob_budget_4_44_rand_0.npy`). The full budget still fails at tolerance 1e-2.
  - The g = 0.8 TF optima are only marginally thick: local singular values 1e-5 to 1e-7, so the violation disappears at tolerance 1e-3. They also contain a product vector in ran C*, so their EP holds anyway.
- **[conjecture]** In the TF class, sup (budget − S_B)/S = (2/3)·min(s₁²,s₂²)/S, attained with S_B = 0 and t = min s_k².

## 5. Why "S_B controls the thick charge" cannot be proved, and what replaces it [proved + numerical]

- **Obstruction.**
  - The configuration is the user's §1 point C₀: TF class, cross pairs only, H₁ = H₂ = 4/9, S_B = 0, every T_i with τ = (0,2,2), and EP tight (3H₁ − 3H₂ + 2S_B = 0).
  - Generic slice perturbations C_ε → C₀ in the TF class exist [numerical; residual 1e-9, ε down to 1e-3]. Along them every τ_{i→j} jumps to 3 while all of H_k, S_B and t move continuously.
  - Then Θ_PQ(C_ε) → 3H₂(C₀) = (4/3)t ≥ 2/3, while 2S_B → 0 and S → 2.
  - What pays is the discarded no-click weight 3H₁(C₀) = 4/3. Equivalently, it is the PSD remainder ⟨D_i, ⊗(I − |ω⟩⟨ω|/τ)D_i⟩ that the compensation step of Addendum 16 throws away. At C₀ this remainder is 0 with τ = 2. At C_ε it is ≈ (1/2 − 1/3)‖Tr_jD_i‖² per edge, with τ = 3.
- **Hence** no inequality S_B ≥ Σ t_ij c(τ_{i→j}, τ_{j→i}) with c(3,3) > 0 can hold. More generally, no bound by S_B alone of any charge that is discontinuous in the supports can hold.
- **A second, non-degenerate family.** S_B = 0 with t = min s_k² (bipartite-saturated, all thick) breaks the s = 2/5 budget once s₂/s₁ > √(3/5).
- **The correct target** is the full sector inequality (§2b):
  **(SEC)** 3H₂ + 15H₄ + 63H₆ + … ≤ 2S_B + 3H₁ + 9H₃ + 33H₅ + …
  In the TF class this is the user's (TF′). In every numerical point, EP holds with H₁ (not S_B) carrying the slack.
- **[conjecture] Next lemma: a continuous replacement of 1/τ.** Use approximate supports (cut at a tolerance δ) and charge the off-support mass explicitly. This would make the compensation inequality stable under the thickening above. Proving it requires showing that ‖Π_∅ D_i‖² is controlled by the near-thin structure.

## 6. Files

- **Libraries.**
  - `tklib.py`: decomposition, I(τ), c_k, analyse_T, budget, S_B.
  - `sectors.py`: H_K for rank-2 operators via marginals.
  - `tkopt.py`: torch searches with modes rand / max / theta / budget / tf.
- **Examples.** `examples.py` (§1, (b)), `thick8.py`, `run_a.py`, `a_signs.py` (n = 8), `k4.py`, `k4sect.py`.
- **Searches.** `near1.py`, `near1b.py`, `opt_theta.py`, `opt_budget.py`.
- **Checks.** `checkthick.py`, `tolcheck.py`, `rotmin.py`, `check4t.py`, `task1.py`, `sect_test.py`.
- **Data.** Logs `*.log`; points `*.npy` as (X, Y, s).
