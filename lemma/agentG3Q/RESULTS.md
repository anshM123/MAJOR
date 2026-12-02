# Agent G3Q: G₃ = CGSL₃(1) at qubit sites, results

Labels: **PROVED** (in PROOF.md, every step checked numerically), **NUMERICAL** (adversarial search), **CONJECTURE**, **REFUTED** (explicit counterexample).

## Verdict

**G₃ is NOT proved.** Full qubit CGSL₃ therefore remains open.

The main gains are a set of exact reformulations, a few proved pieces, and one new structural fact.

**The new structural fact (NUMERICAL):**
- G₃ does not need the product structure ψ⊗φ, nor decomposable 2-vectors.
- It appears to hold on the whole linear space Λ²H⊗Λ²H (the "linear form", §3).
- There it becomes a pure norm inequality, and it has an exact convex-dual certificate characterisation.
- This rules out every proof route that relies on rank-2 or Wootters structure alone. It points to a "capacity" (Minkowski-sum) argument.

## 1. Reformulations (PROVED, PROOF.md §1–3)

Notation:
- H = (C²)^{⊗3} with sites 1, 2, 3;
- U = (u₀,u₁), V = (v₀,v₁) are the two frames;
- L_S = Π_{j∈S}(I − F_j), and P_S = (U⊗V)†L_S(U⊗V);
- g(P) = r₂ + r₃ + r₄ − r₁ is the signed Wootters concurrence;
- L is the logical qubit, with ψ = Σ_k u_k⊗|k⟩ and φ = Σ_l v_l⊗|l⟩ in H⊗L;
- D_U = ‖u₀∧u₁‖.

1. **Homogeneous form.**
   - g(P_∅) = 2D_UD_V, and g is SL(2)×SL(2)-covariant.
   - So **G₃ ⟺ Σ_{S⊆[3]} g(P_S) ≥ 0 for all frames.**
2. **Bell-pattern (Pauli) form.**
   - Let K_β = Uᵀσ_βV and T_{ββ′} = TrK_β TrK_β′ − Tr(K_βK_β′), a 64×64 matrix of rank 4 with Takagi values 8.
   - Then g(P_S) = 2^{|S|−3}(‖T_S‖₁ − 2‖T_S‖), where T_S is the principal block with σ_y on every site of S.
   - At one site, y ↔ singlet and {0, x, z} ↔ triplets.
3. **Reduction-map form.**
   - g(P_S) = inf_{|det A|=1} Tr[ρ^A_{SL}·(𝓡^{⊗S}⊗id_L)(σ_{SL})].
   - Here 𝓡(X) = Tr(X)·I − X is the reduction map, ρ^A = (I⊗A)ψψ†(I⊗A)†, and σ = φφ†.
   - With one common A for all sectors, the sector sum is (Σ_{a=x,y,z} Ad_{σ_a})^{⊗3} applied to σ, which is completely positive. So G₃ is trivially true then.
   - **The entire content of G₃ is that the eight sectors choose independent SL(2) maps.**

## 2. Proved pieces (PROOF.md §4, §5, §7)

1. **Mixed-state extension (PROVED, any n and d).** If CGSL holds for pure ψ, φ, it holds for all PSD ρ, σ on H⊗L.
   - Reason: for fixed (M_S) the sector sum is bilinear in (ρ,σ).
   - Corollary: **CGSL₂ with a passive ancilla site holds.** This is conditional only on agentP1X's proved and audited CGSL₂ at d = 2.
   - So G₃ = A(12) + B(12|3), with A(12) = Σ_{S⊆{1,2}} g(P_S) ≥ 0.
   - The other part B(12|3) = Σ_{S⊆{1,2}} g(P_{S∪3}) can be negative (−2 at GHZ).
2. **(∅, 123) pair (PROVED).**
   - g(P_{123}) = −2|det(Uᵀε^{⊗3}V)| ≥ −2D_UD_V, so g(P_∅) + g(P_{123}) ≥ 0.
   - Hence G₃ ⟺ the six middle sectors satisfy Σ_{1≤|S|≤2} g(P_S) ≥ −2(D_UD_V − |det Uᵀε^{⊗3}V|).
3. **Factorisation (PROVED; elementary, already implicit in CG3).**
   - Suppose u_k = x_k⊗a and v_l = y_l⊗b, with a, b arbitrary on a block B of sites.
   - Then g(P_S) = c(S∩B)·g(P^core_{S∖B}), with c(R) = ⟨ab|L_R|ab⟩ ≥ 0.
   - So Σ_S g(P_S) = (Σ_R c(R))·(core sum), and CGSL on the core implies CGSL on the extension.
   - Every G₃ minimiser found (§4) is of this type or complement-paired.
4. **Single parity-component cases of the linear form (PROVED, §7).** If Ψ = (ε⊗ε)_j⊗Ψ′ with Ψ′ ∈ Sym²⊗Sym², then F(Ψ) = 6Σ 2^{|S′|}(‖Ψ′_{S′}‖₁ − ‖Ψ′_{S′}‖) ≥ 0.

## 3. The linear form of G₃ (NUMERICAL, CONJECTURE) and its dual (PROVED)

Read Ψ ∈ 𝒱 := Λ²H⊗Λ²H, after realignment, as a symmetric bilinear form on H_u⊗H_v. Define

  F(Ψ) = Σ_{S⊆[3]} 2^{|S|}(‖Ψ|_{W_S}‖₁ − 2‖Ψ|_{W_S}‖_op),

where W_S is the space that is a singlet on the site pairs in S.

- **G₃ is F ≥ 0 at Ψ = ω_U⊗ω_V** (PROVED; ω_U = u₀∧u₁).
- **CONJECTURE G₃-Lin: F ≥ 0 on all of 𝒱.** The evidence (NUMERICAL):

| test | script | result |
|---|---|---|
| general Ψ ∈ 𝒱, n = 3 | t11.py, t12.py (lin3_a.out) | 12 L-BFGS starts, min +2·10⁻⁵ … +4·10⁻⁴; no negative value |
| Ψ = ω_U⊗ω_V with ω non-decomposable (rank 4–8) | t8.py | min > 0; optimiser drifts to decomposable ω |
| sums of k = 2, 4 products | t10.py | min +2·10⁻⁴ … +1.6·10⁻² |
| local test at the tight points (onesite, GHZ, F1, F2, recombination, Bell): min over δ ∈ 𝒱 of [F(Ψ₀+tδ) − F(Ψ₀)]/t, t = 10⁻², 10⁻³ | t15.py (t15.out) | all positive (≥ 1.6·10⁻⁴) |
| sub-statements in linear form: (∅,123) pair; CGSL₂ with ancilla; G₁ | t14.py | all hold (min ≥ +2·10⁻⁶) |
| n = 2 analogue (CGSL₂-Lin) | t12.py, t17.py | holds; **tight at many non-product Ψ** (F = 10⁻¹⁵, full Plücker rank) |
| n = 4 analogue (G₄-Lin), one lean run | lin4.out | 2 starts, min +0.0096 (not converged) |

- **The linear form is sharp beyond products.**
  - At n = 2, exact zeros occur at Ψ with full Plücker rank (t17.py–t20.py). F grows quadratically away from them.
  - At n = 3, near-zeros occur at non-product Ψ (gen_best.npy: F = 6.7·10⁻⁵, full Plücker rank). There the sector values are (7.64 | 0.56, 1.91, 1.61 | −1.84, −2.01, −2.53 | −5.34).
- **Antisymmetry is the essential structure, not decomposability:**
  - F fails on Sym²⊗Sym² (min ≈ −8, t9.py);
  - F fails for arbitrary symmetric rank-4 Ψ with unit Takagi values (exact −24.000: Takagi vectors s^{⊗3}, t₁^{⊗3}, t₂^{⊗3}, t₃^{⊗3}; t23.py).
- **Dual characterisation (PROVED, PROOF.md §6).** G₃-Lin holds if and only if, for every tuple of unit x_S ∈ W_S, there are symmetric contractions Z_S on W_S with Π_{Λ²⊗Λ²}[Σ_S 2^{|S|}(Z_S − 2x_Sx_Sᵀ)] = 0.
  - Equivalently: 2Σ2^{|S|}Λ²(X_S) must lie in the Minkowski sum of the sector "capacities" 2^{|S|}{Σ c_iΛ²(Y_i): {Y_i} ⊂ W_S orthonormal, |c_i| ≤ 1}.
  - Checked by SDP (dualcert.py):
    - n = 2: random x-tuples give t* ≈ 0.71–0.75; tight-point tuples give t* = 1.0000000 (t21.py);
    - n = 3: a random tuple gives t* = 0.574 (t22.out).
  - **This is the recommended route to a proof:** construct the Z_S explicitly. G₃-Lin would imply G₃.

## 4. Adversarial checks of G₃ itself (NUMERICAL)

- Exact-g adversarial search (adv.py, t1.py, t5.py): min Σ_S g(P_S) = 1.7·10⁻⁹. There is no violation.
- The 12 minimisers (g3_minimisers.npy) fall into three kinds:
  - a one-site core ⊗ spectator;
  - a two-site CGSL₂-tight core ⊗ a spectator. The spectator is a product, possibly different for u and v; e.g. a factor c = 0.0745 multiplies the core values exactly;
  - a complement-paired three-site type, g(P_S) = −g(P_{S^c}) for all S (e.g. 2, .01, 1.31, .66 | −.66, −1.31, −.01, −2). GHZ and F2 are of this type.
- Exact sector values on the brief's families are reproduced (t0.py): onesite, GHZ, F1, F2, recombination, Bell. Every family has total 0.

## 5. Refuted routes (each tested on the tight families, then adversarially)

| candidate | result |
|---|---|
| **Pauli-diagonal relaxation** ‖T_S‖₁ → Σ_{β∈S-block}\|T_ββ\| (standard Bell basis) | tight on all 6 families, but **FALSE**: random frames give −2.82 (93 % negative). t3.py |
| **Pattern pinching (PIN)** ‖T_S‖₁ → Σ_{T⊇S}‖T^{exact}_T‖₁ (exact Bell-pattern blocks; the best adapted basis) | tight on all 6 families and positive on 300 random frames, but **FALSE adversarially**: −4.48 at frames where G₃ = +3.7. t6.py, t7.py. The positive parts need coherence between pattern blocks |
| **Merge inequality** g(P_2)+g(P_3)+g(P_{23}) ≥ g(P_B), with B = the merged site 23 (L_B = I − F_2F_3); it would reduce G₃ to CGSL₂ at (2,4) | **FALSE**: −4.0, with or without a singlet on site 1. t4.py. (CGSL₂ at (2,4) itself holds numerically, min 10⁻⁸) |
| Linear form with **symmetric** factors, or general factors | **FALSE**: ≈ −8 (t9.py) |
| Abstract compression form (any symmetric rank-4 Ψ with unit Takagi values) | **FALSE**: exact −24 (t23.py) |
| Pairing along one site, E_j(S) = g(P_S) + g(P_{S∪j}) ≥ 0 termwise; complement pairing (S, S^c) termwise | **FALSE** on the families (F1: (1,23) = −2; GHZ: (23,123) = −2) |

The earlier refutations (agentCG3 §4, agentAH3) stand: negative-only roofs, submodularity, uniform monogamy, CKW with a 4-tangle term, and component-diagonal budgets.

## 6. What a proof must do (lessons)

- Concavity of Φ(Ξ) = Σ_S g(Tr[L_SΞ]) in the two-copy operator Ξ runs the wrong way for every decomposition route; superadditivity only gives lower bounds through negative-only pieces. A proof must lower-bound the trace-norm parts ‖τ_S‖₁ coherently across Bell-pattern blocks; PIN shows that block-diagonal bounds fail.
- G₃-Lin suggests a proof that never uses ψ⊗φ or Wootters' rank-2 structure. It would bound Σ2^{|S|+1}‖Ψ_S‖_op by Σ2^{|S|}‖Ψ_S‖₁ for **every** Ψ ∈ Λ²⊗Λ². The dual certificate (§3) is the concrete target, and n = 2 is a 36-dimensional test bed where tight points are plentiful.
- Corollary 3′: the sector sum is a CP map when all sectors share one A. So a proof could also bound how much the optimal A_S of different sectors can gain over a common A. The positive single sectors (F1, F2) are where the gain is paid for.

## Files (run `python3 -I <script>` from lemma/agentG3Q/)

- **Libraries.**
  - lib.py: numpy P_S, g and the families;
  - tlib.py, adv.py: torch and the adversarial driver;
  - pauli.py, tpauli.py: Pauli/T form;
  - linlib.py: linear form, any n;
  - dualcert.py: dual certificate SDP (cvxpy/SCS).
- **Checks of the proofs.** checks.py ([R1] [R2] [P1] [P2] [P4]); t13.py (linear form = G₃ on products); t21.py (duality at tight points).
- **Searches and refutations.** t0–t12, t14–t20, t22.py.
- **Outputs.** lin3_a.out, lin4.out, t15.out, t22.out.
- **Saved points.**
  - g3_minimisers.npy: 12 G₃ minimisers (frame parameters, as in tlib.frame_from);
  - gen_best.npy: a non-product near-tight point of the linear form;
  - n2_tight.npy: exact non-product tight points at n = 2;
  - pin_best.npy: the PIN counterexample.
