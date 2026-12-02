# agentAUDIT4: hostile audit of MON2 (Theorem OS, Cor OS1), O1 (W, Prop 1, T, P, A, Cor T, C, S, OVR Prop 5), TPA (Lemmas 1–3, Thms 1–2, Cors 1.1, 1.2, 2.1, counterexample), O1B (Theorem M, Cors M.1, M.2)

**Remit.** Find errors in four groups of new claims.

**Method.**
- Every step was re-derived by hand. The derivations are summarised under (b) below.
- Every identity and inequality was re-implemented from the definitions in SUPER_PROMPT_O1 and NOTES. My library is
  `a4lib.py`: two-copy tensors, F_j as axis swaps, Π_E, G, pattern laws, B_t, B′_t, (O1)/(Pk)/(P1) gaps. Nothing
  is imported from any agent's code. The only foreign inputs are agentTPA's `.npy` point files, which are read as
  data (allow_pickle=False) and evaluated with my code.
- Targeted adversarial searches were run against each theorem (L-BFGS, and an alternating eigen-ascent for Theorem OS).
  Each family was searched at small m, at d = 2 and 3, at the ends of its t-range, on both U and V sides, and on
  degenerate configurations.
- All scripts run with `python3 -I <script>` from `lemma/agentAUDIT4/`. Outputs are in the matching `.out` files.

| script | what it checks |
|---|---|
| `a4lib.py` | independent library (no imports from other agents) |
| `a1_os.py`, `a1b_os.py`, `a1c_os.py` | MON2 Theorem OS: steps (i)–(v), adversarial λ_max M(φ), sharpness, sanity controls. Cor OS1 against q_3 computed **directly from partial traces**, for d = 2, 3, 4. Adversarial STAR / T1_3. |
| `a2_o1.py` | O1: Lemma W, Prop 1, weight lemma, Thm P, Prop A, Thm T / Cor T, Lemma C, Prop S. OVR Prop 5, with g computed as a direct inf over det M = 1. |
| `a3_tpa.py` | TPA: Lemma 2 vector form, Lemma 1 certificate, Lemma 3, Thm 2 (with the [S1] expansion), Cor 1.1, Cor 1.2, Thm 1(a), Cor 2.1 (both mirrors, m = 3, 4), the counterexample. |
| `a4_o1b.py` | O1B: Cor M.1 items 1–3 on both U and V sides at the range ends, probes outside the ranges, Step 2/3 bounds [ME0], [ME1], [MB1], [MZ], Cor M.2. |
| `a5_extra.py` | TPA threshold points from agentTPA's `.npy` data; Lemma 1 away from b ≈ c; OVR Prop 5 diagonal; equality, zero-energy, phase and LU edge cases. |
| `a6_sym.py` | sympy: c1(k), T1_3 and MON_{3,d} identities, Prop 1 [S], β ≤ t², (1+β)/2 = t, ω_x, Bernoulli step of Thm M, Clifford square, TPA [OP] eigenvalue cases, TPA Lemma 1 t < ½ slack. |

## Verdict table

| # | Claim | VERDICT |
|---|---|---|
| 1a | MON2 Theorem OS (Σ_k(2φ_kL − φ_k − φ_L) ⪯ 0, m ≥ 3, any dims, mixed φ) | **PROVED** |
| 1b | MON2 Cor OS1 (STAR_d, T1_3, MON_{3,d} for all d; the identities) | **PROVED**. Scope: PSD rank-2 C only (see §1(a)). |
| 2a | O1 Lemma W, Prop 1, Theorem T (a), (b), weight lemma, Theorem P, Prop A, Cor T | **PROVED** |
| 2b | O1 Lemma C, Prop S | **PROVED** |
| 2c | (O1) ⟺ AH_tw on orthogonal-site frames (agentOVR Prop 5) | **PROVED**. Cosmetic misstatement of the 4×4 diagonal; it does not affect the reduction (§2(a)). |
| 3a | TPA Lemma 2, Lemma 1, Lemma A′, Theorem 1 (a)–(c), Cor 1.1, Cor 1.2 | **PROVED** |
| 3b | TPA Lemma 3 (energy–Ptolemy), Theorem 2, Cor 2.1 | **PROVED** |
| 3c | TPA counterexample near t = 1 | **CONFIRMED.** At t = 1 it is an explicit point with gap +3.533·10⁻³. On [0.985, 1) it is confirmed through the optimised data points: +2.9·10⁻⁴ at 0.985, +1.33·10⁻³ at 0.99. The printed rounded vector alone fails only near t = 1; "exact" applies only to t = 1. |
| 4 | O1B Theorem M, Cor M.1 (items 1–3, U ↔ V), Cor M.2 | **PROVED** |

**No mathematical error was found.** No counterexample was found to any theorem: every adversarial maximum gap is ≤ 0
to round-off (worst +1.3·10⁻¹⁵, in Lemma W at d = 2, where equality is attained). The searches were sensitive: the
same code reproduces every stated refutation exactly (Bell⁴ (P1) gap 2/9; half-spectator t = 1 gap 1 − √3/2; m = 2
operator star +½; TPA point +3.533·10⁻³).

Errors and imprecisions found, all minor:
1. agentOVR Prop 5 says A_Y = diag(e₀₀, e₀₁, e₁₀, e₁₁). The (01),(01) and (10),(10) entries are actually
   (1+t)(1+e_kl) − 1, because the core site contributes ⟨01|g_c|01⟩ = 1+t. The reduction is unaffected (§2(a)).
2. agentMON2's sharpness remark "λ_max(M) = 0 exactly at GHZ₃ ⊗ L" must be read as the 4-party GHZ on the three sites
   and L. GHZ₃ on the sites ⊗ |0⟩_L gives λ_max = −3/2.
3. agentTPA labels the refutation on t ∈ [0.985, 1] "exact". Only the t = 1 point is an explicit printed vector. Below
   t ≈ 0.99 the refutation rests on optimised floating-point points. I confirm them: their gaps are 10⁻⁴ to 10⁻³,
   far above round-off.
4. Scope reminder for MON2: Cor OS1 is the sharp bound for **PSD** rank-2 C at n = 3. The distillability target
   needs general (non-Hermitian) rank-2 C, via the SV/AH route. Cor OS1 does not by itself close n = 3 for general C.

---

## 1. agentMON2 Theorem OS and Corollary OS1 — PROVED

### (a) Statement versus the chain

- M(φ) acts on H₁⊗…⊗H_m⊗C²_L, with every reduced operator padded by identities. The claim M ⪯ 0 is exactly what
  Cor OS1 uses: Tr[ΨΨ† M(ΨΨ†)] = Σ_k(2f(kL) − f(k) − f(L)), so P₂ − 3P₃ = −¼Tr[Ψ M(ΨΨ†)] ≥ 0.
- T1_3 is the SHD pattern form of SV₃ for PSD C. With c1(k) = (−1)^k(λ^k − 1) + 2t[k odd], λ = 7/3, t = 2/3:
  - c1(0) = c1(1) = 0, c1(2) = 40/9, c1(3) = −280/27 (sympy);
  - so T1_3 = (40/9)(P₂ − (7/3)P₃) = (40/9)[(P₂ − 3P₃) + (2/3)P₃], and MON_{3,d} = (40/9)[(3d+1)(P₂ − 3P₃) + (2d − 4)P₃]
    (sympy, `a6_sym.out`);
  - P₃ ≥ 0 because Π_T ⪰ 0 and C⊗C ⪰ 0.
- **Direct check, not via agentSHD:** for random rank-2 PSD C on (C^d)^{⊗3}, d = 2, 3, 4 (including rank 1),
  (5/3)³[q₃(C) − (3/5)³(σ₁² + σ₂² − (4/3)σ₁σ₂)] = Σ_T c1(|T|)p_T = (40/9)[(P₂ − 3P₃) + (2/3)P₃].
  - Here q₃ = Σ_J(−2/5)^{|J|}‖Tr_J C‖²_F is computed from partial traces.
  - Residuals ≤ 3·10⁻¹⁵. The identity P₂ − 3P₃ = −¼Tr[Ψ M(ΨΨ†)] holds to 3·10⁻¹⁶ (Ψ = purification onto a qubit L), and
    MON_{3,d} to 1·10⁻¹⁴.
  - So the corollary is exactly the sharp Werner-type bound q₃(C) ≥ (3/5)³(σ₁² + σ₂² − (4/3)σ₁σ₂) for **PSD** rank-≤2 C
    on three sites of any dimension.
- **Scope.** The underlying problem (Schmidt-rank-2 vectors) has general, non-Hermitian rank-2 C. The PSD case is a
  sub-case, as MON2's own §4 says ("PSD rank-2 case"). Nothing in the chain is overstated, but n = 3 for general C still
  goes through AH/(O1).

### (b) Steps verified

- **(i) Bloch form.** Write 2φ_kL = φ_k⊗1 + Σ_bX^b_k⊗σ_b and φ_L = ½(1 + Σr_bσ_b). Summing over k gives
  M = Σ_bσ_b⊗(Σ_kX^b_k − (m/2)r_b) − m/2. Residual 1.8·10⁻¹⁵ on dims (3,3,3), (2,3,4), (2,2,3,2).
- **(ii) Latin rectangle.** κ_j(b) = b + j mod m covers each (b, k) exactly once. For m ≥ 3 the three sites in one Ω_j
  are distinct.
- **(iii) Clifford square.** Ω_j² = 1⊗Σ_bO_b² holds because the O's commute and {σ_b, σ_c} = 2δ_bc (sympy; numerically
  3·10⁻¹⁷). The O_b² are PSD on different factors, so ‖Σ_b O_b²‖ = Σ_b‖O_b‖².
- **(iv) Reflections.** ⟨x|O_b|x⟩ = ½Tr[φ(σ_b⊗R_x)] (residual 3·10⁻¹⁶). The three A_b anticommute because the σ's
  anticommute and the R's sit on different sites.
  - Then Σ_b⟨A_b⟩² ≤ 1: with c_b = ⟨A_b⟩, |c|² = ⟨Σc_bA_b⟩ ≤ ‖Σc_bA_b‖ = |c|. This holds for mixed φ too.
  - Observed max ‖Ω_j‖ = 0.41 ≤ ½.
- **(v)** Ω ⪯ Σ_j‖Ω_j‖ ≤ m/2.
- I found no gap. The proof uses only that the sites are distinct tensor factors and that L is a qubit (the Pauli
  anticommutation in (iii)–(iv)), so the "blocks of sites" extension (Cor OS2) is also sound.

### (c) Adversarial

- **λ_max M(φ).** Max over pure φ by alternating eigen-ascent. This is exact for the bilinear form, because M is
  self-adjoint as a map, so ⟨ψ|M(φ)|ψ⟩ = ⟨φ|M(ψψ†)|φ⟩.
  - Results: ≤ 8.5·10⁻¹⁶ for dims (2,2,2), (3,3,3), (2,3,4), (4,2,3) with m = 3; ≤ −4.7·10⁻¹⁵ for (2,3,2,3), (2,2,2,2)
    with m = 4.
  - Random mixed rank-3 states on (3,3,3): max λ_max = −0.95.
  - Mixed states need no separate search: λ_max(M(φ)) is convex in φ, so its maximum is at a pure state.
- **Sharpness.** λ_max = 0 exactly at the 4-qubit GHZ (sites + L) and at Bell(1, L) ⊗ |00⟩. (GHZ₃ ⊗ |0⟩_L gives −3/2.)
- **Controls** (hypotheses violated, so violations are expected):
  - m = 2: +0.5000, exactly as claimed.
  - qutrit L: +0.6667 with qutrit sites (agentMON's search reported +0.444; mine finds a larger violation) and +0.1429
    with qubit sites.
  - So the search is not blind.
- **STAR and T1_3** (direct q₃), adversarial over rank-2 PSD C:
  - min(P₂ − 3P₃) = 1.6·10⁻⁹ (d = 2) and 3.3·10⁻⁹ (d = 3); min T1_3 = 2.2·10⁻¹⁰ and 1.6·10⁻⁹. d = 4 is in `a1_os.out`.
  - Starts near the GHZ plane approach 0; T1_3 also approaches 0 toward rank-one products.
  - `a1b_os.py` restricts to equal weights σ₁ = σ₂ (no collapse to rank 1). See `a1b_os.out`.

---

## 2. agentO1 — PROVED (all items)

### (a) Statement versus the chain

**agentOVR Prop 5.** I re-derived the 4×4 compression A = (U⊗V)†(G_n − 1)(U⊗V) for u_k = |k⟩_c⊗φ_k, v_k = |k⟩_c⊗χ_k,
with G_n = g_c⊗G and ⟨kl|g_c|k′l′⟩ = (1+t)δ_kk′δ_ll′ − tδ_kl′δ_lk′.
- A is an X-state: A_{00,11} = 0, and A_{01,10} = −tZ.
- The diagonal is A_{00,00} = e₀₀ and A_{11,11} = e₁₁. But A_{01,01} = (1+t)(1+e₀₁) − 1, not e₀₁ as stated
  (`a5_extra.out`: 1.5306 vs e₀₁ = 0.5184).
- For a PSD X-state, g(A) = 2 min(√(A_{00,00}A_{11,11}) − |A_{01,10}|, √(A_{01,01}A_{10,10}) − |A_{00,11}|). My derivation:
  ⟨m|A^Γ|m⟩ is linear in X = |m₀₀m₁₁| and Y = |m₀₁m₁₀| on {X + Y ≥ 1, |X − Y| ≤ 1}. It is bounded below because
  |A_{01,10}| ≤ √(A_{01,01}A_{10,10}) by PSD.
  - The second branch is ≥ 0 whatever the diagonal is. So AH_tw ⟺ √(e₀₀e₁₁) − t|Z| ≥ −tB_t ⟺ (O1). The misstatement
    is harmless.
- **Budget.** σ^U_K = 2⟨u₀u₁|Π_K|u₀u₁⟩ = π^U_{K∖c}. For K ∋ c the weight t^{|K|−1} is t^{|E|} on even E; for K ∌ c it
  is t^{|E|−1} on odd E. This is B_t exactly.
- **Numerically**, with g computed as a direct inf over det M = 1 (Nelder–Mead + BFGS, not the Wootters formula), on
  24 frames (m = 1, 2, d = 2, 3, t ∈ {0.4, 2/3, 1/√2, 1}): |AH_tw excess − (O1 gap)/t|, |B_frame − B_t| and
  |A_{01,10} + tZ| are all ≤ 1.3·10⁻¹⁵.

**Factors.** (P1) ⇒ (Pk) ⇒ (O1) for t ≤ 1 uses B′_t ≤ B_t (β^k ≤ w_k) and 1 ≤ 1/t. Theorem T(b) uses (O1) for Q₁ in
the form |Z₁| ≤ B₁ + ε₁/t. B_t, not B′_t, is the budget in (O1). Everything is consistent.

### (b) Steps verified

- **Lemma W.** I checked x − yr = −γ, y − xr̄ = β, v₁ ⊥ c, v₂ ⊥ b, ‖v₁‖ = |⟨P_b^⊥a|P_b^⊥c⟩|/‖b∧c‖ ≤ ‖a∧b‖, and
  ⟨f|v₁⟩ = ⟨P_c^⊥f|v₁⟩.
  - Adversarial max: +1.3·10⁻¹⁵ (d = 2; equality is attained), −7·10⁻¹⁴ (d = 3), −2·10⁻¹³ (d = 5).
  - Away from |⟨b|c⟩| ≈ 1, ‖v_i‖ minus its bound is ≤ 2·10⁻¹⁴.
- **Prop 1.** I checked Z = O + tW, e₀₀ = t‖a∧c‖² and B′ = σ + βα at m = 1, and [S] via (u − v)² (sympy).
  - Adversarial max (P1) gap ≤ −4·10⁻¹⁵ for d = 2, 3 and t ∈ {0.05, 0.3, 0.5, 2/3, 1/√2, 0.9, 1}. Tight (≈ 0) at
    every t.
- **Lemma 0, weight lemma, Theorem T.**
  - (✱) is Cauchy–Schwarz on (√x₁, √x₂, √(x₁x₂))·(√y₁, √y₂, √(y₁y₂)).
  - The weight lemma's four parity cases use β ≤ t and β ≤ t² ⟺ (t − 1)² ≥ 0 (sympy). Exhaustive grid, k₁, k₂ ≤ 13,
    400 values of t: max violation 0.
- **Theorem P.** Adversarial (P1) over all-product quadruples: max ≤ −10⁻¹⁰, for m = 2, 3 (d = 2) and m = 2 (d = 3),
  at t ∈ {0.3, ½, 2/3, 1/√2, 1}.
- **Prop A.** I checked the per-site matrix elements ⟨0y|g|x0⟩ = (1+t)δ_x0δ_y0 − tδ_xy, the orthogonality of the
  Π_E|0x⟩, and Σ_{E⊆S}β^{|E|}2^{−|S|} = ((1+β)/2)^{|S|} ≥ t^{|S|}.
  - Adversarial (P1) with entangled φ₁, χ₁: max ≤ −1.6·10⁻¹¹ (m = 2, 3, d = 2; m = 2, d = 3; t ∈ {0.3, ½, 2/3, 1}).
  - The relabelled φ₁ = χ₁ = z case passes as well.
- **Cor T.**
  - Half-spectator (m = 2, φ₀ = φ₁ entangled) ⊗ one-site: max (O1) gap −6·10⁻¹⁰ (t = 2/3), −8·10⁻¹⁰ (1/√2).
  - Anchored (m = 2) ⊗ one-site: max (P1) gap −1.5·10⁻⁹.
- **Lemma C, Prop S.**
  - Π_∅ = 2^{−m}Σ_RF_R, and the S1/S2/S3 algebra: ‖Ψ±‖² difference = 4ab·o, Â ⪰ 2t(1 − Π_∅) since λ^k − 1 ≥ 2t, and
    the AM–GM optimum.
  - The rephasing of χ₁ multiplies o, w and c₀ by the same phase.
  - Adversarial: Lemma C max ≤ −4·10⁻¹⁰ (both forms). Prop S max ≤ −10⁻⁹, for m = 2, 3, d = 2, 3, t ∈ {0.3, ½, 2/3, 1}.

### (c) Adversarial edge cases

All of the following were checked:
- b = c in Lemma W;
- e₀₀ = e₁₁ = 0 (χ_k = φ_k entangled; (O1), (Pk), (P1) all hold);
- φ₀ = φ₁ and χ₀ = χ₁ products: (P1) is an equality, B′ = 1;
- invariance of the gap under global phases and local unitaries (≤ 4·10⁻¹⁶);
- t → 0 (t = 0.05).

---

## 3. agentTPA — PROVED; counterexample CONFIRMED

### (a) Statement versus the chain

**Conventions.** Lemma 2's v, N_E, Ĥ reproduce Z, π^V_E and e₁₁ exactly. Also N_E ⪰ 0, Σ_EN_E = 1 and Ĥ ⪰ 0 (residual
4·10⁻¹⁶). The membership classes 𝒯^{P1}, 𝒯^{Pk}, 𝒯^{O1} use (β, 1), (β, 1/t) and (w, 1/t). Those are exactly (P1),
(Pk) and (O1) with budgets B′_t, B′_t and B_t.

**Theorem 1(c)** needs w_{E₁}β^{|E₂|} ≤ w_E, which is the weight lemma, and κ₁ = 1/t ≥ 1. Both hold.

**Cor 1.2** uses (φ, φ, χ) ∈ 𝒯^{O1} at t ≤ 1/√2. This is S1 Theorem 2 plus OVR Prop 5.3, both audited in AUDIT3:
|Z| ≤ |⟨χ₀|χ₁⟩| + √(e₀e₁) ≤ B_ν + (κ + 1)√(e₀e₁), and κ + 1 = 1/t.

**Cor 2.1.** Global phases of anchored c_i leave C_τ invariant (C_τ is balanced, v is linear in χ₀, and N_E, Ĥ are
phase-free). The φ ↔ χ symmetry conjugates Z and fixes e₀₀, e₁₁ and {π^U, π^V}, so the mirrored statement is
legitimate.

### (b) Steps verified

- **Lemma 2.** C_τ is compact, convex and balanced, and the separation argument is standard. The "Fact" ‖x‖ ≤ 1 is
  Cauchy–Schwarz with Σπ^U = 1 = ΣN_E.
- **Lemma 1 certificate.**
  - Explicitly rebuilt: v = x + y; y ⊥ b; ‖y‖ ≤ t‖a∧c‖; N_∅ = (1 + cc†)/2; reconstruction of x from w₀, w₁ for t ≥ ½;
    w₀ alone for t < ½, with slack (1 − 4t²)(1 − u²)/2 ≥ 0 (sympy).
  - Over 3000 triples, the norm excesses are ≤ 5·10⁻⁷. All of that excess comes from the near-collinear b ≈ c instances
    (the 1/(1 − |r|²) division). For |⟨b|c⟩| ≤ 0.99 it is ≤ 2·10⁻¹⁴.
- **Lemma A′.** ρ = 2t/(1+β) ≤ 1, ‖W_E‖² = Σ|f_x|²ρ^{2|x|}w_E(x)/π_E ≤ 1, and the reconstruction
  Σ_Eβ^{|E|}w_E(x) = ((1+β)/2)^{|x|} all check by hand.
- **Theorem 1.**
  - Factorisation: v = v₁⊗v₂, N_E = N¹⊗N², Ĥ = Ĥ₁⊗1 + 1⊗Ĥ₂ + Ĥ₁⊗Ĥ₂.
  - The three energy cross terms bound as κ₁√e₁q₁, √e₂q₂ ≤ κ₁√e₂q₂ and κ₁√(e₁e₂)q₁₂.
  - Three-term Cauchy–Schwarz with q₁² + q₂² + q₁₂² = ⟨g|Ĥ|g⟩.
  - All hand-checked. There is no hidden requirement that χ₁ factorise.
- **Lemma 3.**
  - [PT]: the chordal metric is ‖xx† − yy†‖_HS/√2, Ptolemy holds in a real inner-product space, and it is homogeneous
    of degree 1 in each vector.
  - [PI]: the difference of squares (u‖R‖‖S‖ − w‖P‖‖Q‖)², AM–GM, and uw ≥ Re(⟨P|Q⟩⟨S|R⟩).
  - [XI]: both identities re-derived. The diagonal y = z terms cancel.
  - [OP]: all eigenvalue cases checked; the sympy minimum of the slack over t ∈ [0, 1] is 0 for ℓ ∈ {0, 1}, k ≤ 8.
  - Adversarial over f, g and a random unitary basis of H_R: max ≤ −3·10⁻¹⁰ for (m, d) = (2, 2), (2, 3), (3, 2) at
    t ∈ {0.3, 2/3, 1}.
- **Theorem 2.**
  - [S1] expansion Z = Σ_y(−t)^{|y|}Z₁(f_y, g_y) in a z-adapted basis: residual in `a3_tpa.out`.
  - Budget: the y-diagonality of Π_{E_R} on |z⟩|y⟩ is agentOVR [A3], and Cauchy–Schwarz in y.
  - Energy: e₀₀ = t‖a∧c‖², and Lemma 3 with t^{|y|} ≤ 1.
  - Adversarial (P1), φ₁ and χ₁ both entangled: max ≤ −5·10⁻¹⁰ (m = 2, d = 2, t from 0.05 to 1). For m = 3 (d = 2) and
    m = 2 (d = 3), see `a3_tpa.out`; all values are negative.
- **Cor 1.1, Cor 1.2, Thm 1(a) with χ₁ entangled across the cut, Cor 2.1** (m = 3: blocks {0,1}{2}, site 1 anchored;
  m = 4: blocks {0,1}{2,3}, sites 1 and 3 anchored; both mirrors): see `a3_tpa.out`. No positive gap.

### (c) The counterexample (independent recomputation)

**Printed vector.** From the printed vector (c = (cos 1.18, sin 1.18), φ₀ = |00⟩, χ₀ = c⊗c, φ₁ ∝ (1, −.36, −.36, .33),
χ₁ ∝ (−.13, .05, .05, 1)):

| t | (P1) gap | (Pk) gap | (O1) gap |
|---|---|---|---|
| 1 | +3.533·10⁻³ | +3.533·10⁻³ | +3.533·10⁻³ |
| 2/3 | −0.577 | | |

At t = 1, |Z| = 3.41, B′ = 0.99 and √(e₀₀e₁₁) = 2.42. φ₀ and χ₀ are exact products; φ₁ and χ₁ are entangled (Schmidt
coefficients 0.15, 0.13).

**Variants.**
- Padding with |0⟩ (m = 3) leaves the gap unchanged.
- Embedding into d = 3 leaves the gap unchanged.

**agentTPA's optimised points, evaluated with my code:**

| point | t | (P1) gap |
|---|---|---|
| `cx_..._t1.000` | 1 | +3.678·10⁻³ |
| `cx_..._t1.000` | 0.99 | +1.179·10⁻³ |
| `thr_..._0.9900` | 0.99 | +1.329·10⁻³ |
| `thr_..._0.9850` | 0.985 | +2.906·10⁻⁴ |
| `thr_..._0.9850` | 0.98 | −6.7·10⁻⁴ |

At those points (Pk) and (O1) are negative for t < 1. φ₀ and χ₀ are products to 10⁻¹⁷.

So "TPA fails on [0.985, 1]" is confirmed, for (P1) only. The label "exact" is accurate only at t = 1. The consequence
drawn (all-t (P1) mechanisms cannot prove TPA) is correct. As NOTES already records, "(O1) false at t = 1" was known
before (half-spectator gap 1 − √3/2, reproduced here).

---

## 4. agentO1B Theorem M, Corollaries M.1, M.2 — PROVED

### (a) Statement versus the chain

**c-good.** The definition is homogeneous of degree (1, 1) in (ξ₀, ξ₁), with B′_R[W] a seminorm and
B′_R[ξ₀⊗ξ₁] ≤ ‖ξ₀‖‖ξ₁‖. Theorem M's conclusion is (Pk) (c = 1/t) or (P1) (c = 1, t ≥ ½) with the true B′_t of the
(K ∪ R)-quadruple. This plugs into (O1) via (P1) ⇒ (Pk) ⇒ (O1).

**Base B2** (φ′₀ = φ′₁ = φ′, (1/t)-good for t ≤ 1/√2). It is S1 in homogeneous form. Its √(s_∅)‖Π_∅(ξ₀⊗ξ₁)‖ is the
E = ∅ term of B′_R, and |⟨ξ₁|Ê′|ξ₀⟩| ≤ √(E′E′). This is consistent with AUDIT3.

**Symmetry.** The map (φ₀, φ₁, χ₀, χ₁) ↦ (χ₁, χ₀, φ₁, φ₀) fixes Z, swaps e₀₀ ↔ e₁₁ and swaps π^U ↔ π^V. I checked this
by the copy swap.

### (b) Steps verified

- **Step 1.** Tr₁[(|b⟩⟨a|⊗1)((1+t) − tF)] = (1+t)⟨a|b⟩ − t|b⟩⟨a|, using Tr₁[(X⊗1)F] = X. [MZ] residual 4.6·10⁻¹⁶.
- **Step 2.** The block decomposition D₀ − 1 = Σ_y|y⟩⟨y|⊗(λ_yD′₀ − 1) has every block ⪰ 0 because λ_y ≥ 1 and D′₀ ⪰ 1.
  [ME0], [ME1]: lower bound minus true value ≤ 1.1·10⁻¹⁵.
- **Step 3.**
  - S_K = span{|x⟩|x̄⟩}⊗(H_R⊗H_R) is invariant under every Π_E, so ‖Π_Ew‖ ≥ ‖Π_EP_Sw‖.
  - Π^K_{E′}|x⟩|x̄⟩ = (−1)^{|x∩E′|}v_{E′} with ‖v_{E′}‖² = 2^{−|K|}.
  - 2^{−|K|}Σ_{E′}β^{|E′|}(−1)^{|x∩E′|} = ω_x (sympy: (1−β)/2 = 1 − t).
  - [MB1]: lower bound minus B′_t ≤ −1.4·10⁻³ on 60 random configurations, including d = 3 and |K| = 2.
- **Step 5.**
  - ω₀ ≥ t^{|K|}.
  - c = 1/t: tω_x ≤ t ≤ (1+t)^k − 1 (Bernoulli, sympy).
  - c = 1, t ≥ ½: ω_x ≤ (1−β)/2 = 1 − t ≤ t ≤ (1+t)^k − 1.
  - The final Cauchy–Schwarz over x is against e₀₀ ≥ ΣA_x and e₁₁ ≥ ΣC_x.
  - All correct.

### (c) Adversarial

Every search was run with the structure on the U side and on the V side. All maxima are ≤ 0:
- **Item 1, (Pk).** Ranges from −2.5·10⁻⁴ to −1.6·10⁻¹⁰. Cases: (K, |R|, d) = (1,1,2), (1,2,2), (2,1,2), (1,1,3), at
  t ∈ {0.1, 0.3, ½, 2/3, 1/√2}.
- **Item 2, (P1).** At most −4·10⁻¹¹. Cases: K = 1, 2 (d = 2) and K = 1 (d = 3), at t ∈ {½, 2/3, 0.9, 1}. Its (Pk)
  form at t ∈ {0.05, 0.2, 0.4, 1} also passes.
- **Item 3, (P1).** At most −6·10⁻¹¹. Cases: K = 2, 3 (d = 2) and K = 2 (d = 3), at t ∈ {½, 2/3, 0.9, 1}.
- **Cor M.2** (item 1 ⊗ one-site): max (Pk) gap −2.8·10⁻⁸ (t = 2/3), −8·10⁻⁸ (t = 1/√2).

**Probes outside the stated ranges** (not claims; consistency only):
- (P1) for items 2 and 3 at t < ½ was also never violated (≤ −0.047). The restriction t ≥ ½ in Theorem M's c = 1 case
  is a proof artefact, not a sign of falsity.
- Item 1 with an entangled two-site φ′ violates (O1) at t = 1 (+0.134), as it must: it contains the entangled
  half-spectator.

---

## 5. Bottom line

All audited theorems are correct as stated. No counterexample was found, and no step needs repair. The only
corrections are presentational (findings 1–3 above) and a scope reminder (finding 4).

(O1) itself remains open. The proved classes after this round are:
- 𝒫 and (O1-class) ⊗ 𝒫;
- TPA Cor 2.1;
- O1B Cor M.1 (and its ⊗𝒫 closure);
- half-spectator.

The gap, as NOTES states it, is the product U-pair with intermediate overlaps at ≥ 2 sites (CONJECTURE P), and TPA with
φ₁ and χ₁ both entangled across two non-anchored sites. Every mechanism audited here (Lemma W, Lemma 3, Theorem 1,
Theorem M) is valid for all t ≤ 1, except the B2 base, which needs t ≤ 1/√2 through S1. TPA's counterexample shows that
this is insufficient for the remaining TPA gap.
