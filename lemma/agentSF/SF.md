# agentSF: the spin-flip route to the single-click slice bound (SC) at d = 3

Labels: **[proved]** (argument given here), **[numerical]** (float optimisation; "min" or "max" means the best value found), **[conjecture]**.
Inputs taken as TRUE: the user's notes SLICE_COMMON_SUPPORT, SLICE_PRODUCT_VECTOR, SLICE_QUANTITATIVE and ABSORPTION (including its Addendum).
Only this directory was written. Nothing was committed.

Notation:
- C = XY† = Σ_k s_k x_k y_k†, with orthonormal x_k, y_k;
- S = ‖C‖²;
- D(C) = Σ_J (−1)^{|J|}‖Tr_J C‖², which equals S − S₁ on the slice;
- B(x,y) = ε^{⊗n}(x⊗y) is the sitewise cross product;
- p_K is the click law, and P_K is the sector projector (identity part on exactly the sites in K).

## 0. Verdict
- **SC is neither proved nor refuted.** Every search gives max S₁/S = 2 [numerical]: n = 4 (4 runs), n = 5 (3 runs).
- **The spin-flip identity alone cannot prove SC.** It is linear in the click law and carries no rank information (§1). Its natural LP/Rains completion provably gives only S₁ ≤ 3S (§2).
- **New strengthened conjecture (CP) with strong numerics (§3).** For a rank-2 slice operator C, the form Q(C′) = D(C′) + ‖C′‖² is positive semidefinite on the whole 4-dimensional corner space {XLY† : L ∈ M₂}.
  - Equivalently, a 2-qubit operator Ω built from C is PPT, hence separable.
  - SC is the single evaluation L = diag(s).
  - CP turns SC into a statement about a 4×4 matrix and holds in every test.

## 1. Spin-flip identity: what it is [proved]
1. **Per-site form.** Σ_k ε_k c ε_k = cᵀ − (Tr c)·1 (Levi-Civita contraction). Hence D(C) = ⟨Cᵀ, Φ(C)⟩ with Φ = ⊗(T − Tr·1), and
   D(C) = Σ_K (−2)^{|K|} ‖P_K C‖².
2. **Compression form.** ⟨N_a, N_aᵀ⟩ = D_q(Π_a C Π_a). Here Π_a projects site i onto e_{a_i}^⊥, the same projector on both sides, and D_q is the qubit alternating sum. So
   D(C) = Σ_{a∈[3]^n} D_q(Π_a C Π_a) = 3^n E_U D_q(Π U C U† Π),
   which holds only with the same U on the left and right.
3. **The two norm counts.**
   - Σ_a ‖N_a‖² = 2^n‖C‖², as stated (Σ_k ε_kᵀε_k = 2·1).
   - The sharper count is Σ_a ‖Π_aCΠ_a‖² = Σ_{ij} |C_ij|² 2^{#{s : i_s = j_s}}.
   - Averaged over U this becomes Σ_K (5/4)^{n−|K|} 2^{|K|} ‖P_K C‖².
4. **The qubit theorem is trivial in click language.** D_q = Σ_K (−1)^{|K|} p_K ≥ −1. So bounding the compressions termwise loses a factor (5/4)^n. Every averaging of the identity reproduces it exactly, so no rank information enters.
5. **Lemma A.** If, in some local basis, every entry of C has i_s ≠ j_s at every site s, then termwise bounding is exact. But such a C has S₁ = 0, so the lemma is vacuous.
6. **Rank 3.** C = 1 ⊗ |0^{n−1}⟩⟨1^{n−1}| is a rank-3 slice operator with S₁ = 3S [proved]. So constant 2 needs rank ≤ 2, and rank r ⇒ constant r is sharp at r = 3 (trivially, since P₁ ≤ 1).

## 2. No-go for linear (Rains / PPT-twirl) certificates [proved]
- **Setup.** Adjoin a qubit ancilla A: C = Tr_A(uv†). Then
  - ‖Tr_J C‖² = ⟨u⊗v, F_J F_A u⊗v⟩;
  - D + S = ⟨u⊗v, (1 + 2^nΠ⁻)⊗F_A u⊗v⟩.
- **The LP.** Rains' shadow inequalities for (uu†, vv†) on [n]∪{A}, with every T, are exactly μ ≥ 0, the antisymmetric-pattern law on n+1 sites. The LP in f(k,b) uses μ ≥ 0, the click law λ ≥ 0 and the slice (`lp_aux.py`).
- **Result.** The LP optimum is **S₁ ≤ 3S for every n = 2..9**, i.e. only the trivial bound. An explicit feasible point is f(0,0) = 3.5, f(0,1) = 1, f(1,1) = 3/n.
- **Sanity check.** The same LP without the ancilla gives the exact rank-one bound S₁ ≤ S (`lp_rank1.py`).
- **Consequence.** A Rains-type ancilla argument (TRANSFERS47) cannot give SC; a genuinely nonlinear rank-2 input is required. Twirling shows that any certificate symmetric under U^{⊗n} has this form.

## 3. Ω-reformulation and the corner conjecture CP
- **Definition.** Let K_a = Xᵀε_aY ∈ M₂ (a ∈ [3]^n) and set
  Ω = Σ_a |vec K_a⟩⟨vec K_a| + X†X ⊗ Y†Y   (a 4×4 PSD matrix on aux ⊗ aux).
- **[proved]** D(C) + S = Tr[ΩF], with F the swap. So SC ⟺ ⟨ψ⁻|Ω|ψ⁻⟩ ≤ TrΩ/2 (singlet fraction ≤ ½). This is verified to 1e-15 in `omega.py`.
- **[proved]** Ω separable ⇒ SC. Ω is gauge-covariant under X→XA, Y→YA^{−†} (a local GL filter), so PPT(Ω) is gauge invariant.
- **[proved]** Ω^Γ ⪰ 0 ⟺ for every L ∈ M₂, D(XLY†) + ‖XLY†‖² ≥ 0, where D is the full alternating sum. Equivalently, the 4×4 Gram form G of Q on the dyads x_k y_l† is PSD (`gram4.py`). This is **(CP)**.
- **Off the slice CP fails,** since D(C) = −(4/3)S is possible at L = diag(s).
- **Numerics [numerical].** Minimising λ_min(G)/TrG on the rank-2 slice:
  - n = 3: 5 runs. Every run converges to exactly 0⁺; min 4e-11.
  - n = 4: 4 runs, the same.
  - **No negative value appeared.** The minimum 0 is attained with spectrum (0, ⅓, ⅓, ⅓)·TrG, also at points where SC is slack (S₁/S = 0, 0.2, 1.56).
  - At every SC maximiser, G ∝ (0, 2, 2, 2). In those coordinates D restricted to the corner is the qubit transpose form (+1 on symmetric L, −1 on antisymmetric L), and C is the antisymmetric direction. This gives a precise "antisymmetric-type" equality mechanism.
- **[conjecture] CP.** It implies SC and is a strictly stronger, rigid statement.

## 4. Absorption targets (user notes) [proved / numerical]
- **(1) 2t ≤ S_B is not the natural spin-flip form.**
  - Exactly, Σ_a⟨N_a, N_aᵀ⟩ = S_B + 2s₁s₂ Re⟨B(x₁,y₂), B(x₂,y₁)⟩.
  - By the slice, the cross term is −2t − Σ_k s_k² S₁(D_k) + Δ.
  - Hence **2t ≤ S_B ⟺ Σ_k s_k² S₁(D_k) ≤ S**, which is rank-one splitting along the SVD. It discards Δ = S₁(E) and is false.
  - Numerics: ρ = Σ s_k²S₁(D_k)/S reaches 2.5 at n = 4 with s₁ = s₂ (`dyad.py`). With equal singular values, min over U(2) frames ≈ 1.
- **The integrated target is SC itself.** By (C) and (D), Σ_i ∫₀¹ q_{n−1,x}(T_i) dx + 2S_B ≡ 2S − S₁(C) (= S₁(E) − 4t + 2S_B) identically [proved]. So its numerics are SC numerics:
  - min 0 at n = 4 and n = 5 (every maximiser);
  - user's n = 4 example: 0 exactly;
  - fully thick family: n = 4 gives 1.375 or 1.0, n = 6 gives 1.25 or 1.0 (both sign choices) (`exact_ex.py`);
  - n = 8 (sign choice (1,−1), which reproduces the user's t = 27/64 and S_B = 13/64): target = 1.1875 > 0. CP and TF also hold there (G min eigenvalue 0.594; TF slack 0.396). The second sign choice was not run; `exact8.log`.
- **Identity check.** The identity S₁ = 2S + 4t − 2S_B − Δ is confirmed to 1e-9 at every point.
- **Structure of all maximisers found [numerical].** S_B = 0, s₁ = s₂, 4t = Δ, and Ω^Γ has an exact zero eigenvalue. These are the same necessary conditions as the product-case bound 2S − S₁ ≥ (s₁−s₂)² + S_B.
- **(TF) sanity checks [numerical].**
  - No violation: the user's n = 4 example is tight (slack 0); the thick families have slack 0.33–0.46.
  - **The click-only form P₂(E) ≤ P₁(E) is FALSE.** E = projector onto span{Φ, Φ_ω} on ℂ³⊗ℂ³, with Φ_ω = Σω^k|kk⟩/√3, gives H₁ = 0 and H₂ = (2/9)‖E‖² (n = 2; padding with ⊗|0⟩⟨1| works for any n; `tf.py` finds the same maximum at n = 2, 3).
  - So (TF) cannot follow from a 2-slice click bound on E alone (and BC₂ is an upper bound on P₁ + P₂/2, so it cannot help); S_B must enter.
- **τ = 3 pairing.** A single fully thick factor has ∫₀¹(1 − 3x)dx = −½. The x ↔ 1−x pairing therefore cannot extend termwise; any extension must use relations between different T_i. This was not pursued further (out of scope).

## 5. FO1 at d = 3 (side result) [numerical]
- **Numerics.** sup over all rank-2 C (no slice) of p₁ = ‖P_{V₁}C‖²/S is 2/3 at n = 2, 3, 4 (`kyfan.py`). At d = 5, n = 2 it is 0.44 > 0.4.
- **Implication.** FO1 at d = 3 implies SC, and is a Ky-Fan statement on the linear space V₁:
  σ₁² + σ₂² of Σ_i 1_i⊗Q_i ≤ 2Σ_i‖Q_i‖².
- **Why the cheap proof fails.** The rank-one input it would need is false: p₁(|00⟩⟨00|) = 4/9 > 1/3.

## Files
- Identities: `omega.py`, `kyfan.py`.
- LPs: `lp_aux.py`, `lp_rank1.py`.
- Tests of the dyad and SVD-splitting forms: `dyad.py`, `dyadr.py`, `u2min.py`. `dyadr.py` did not converge to the slice; its runs are discarded.
- SC and absorption components: `comp.py` (logs `cp_*.log`).
- CP search and check: `gram4.py` (logs `g4_*.log`), `chk_ppt.py`.
- User's examples: `exact_ex.py`. TF′ test: `tf.py`.
- Library: `s22lib.py`, copied from agentS22.
