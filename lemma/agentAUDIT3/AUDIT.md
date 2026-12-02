# agentAUDIT3: hostile audit of SLT, TWB (A, B, C), OVR, S1, SHD and POL

**Remit.** Find errors in five groups of new claims.

**Method.**
- Every step was re-derived by hand.
- Every identity and inequality was re-implemented from the definitions in NOTES / agentTWB conventions. Nothing was imported from any agent's code; my library is `audlib.py`.
- Targeted adversarial searches (L-BFGS, LP) were run against each theorem.
- All scripts run with `python3 -I <script>` from `lemma/agentAUDIT3/`. Outputs are in the matching `.out` files.

| script | what it checks |
|---|---|
| `audlib.py` | Independent library. Two-copy tensors and swaps F_j; Π_T by recursion; L_S; P_S, Q_T, A, B_t, σ_K; Wootters g; and g as a *direct* inf over det M = 1. |
| `a0_foundations.py` | Wootters g = inf_{det M=1}⟨M\|P^Γ\|M⟩, including singular P. P_S computed two independent ways. OVR Prop 0 (a)–(f). LU invariance and superadditivity of g. |
| `a1_slt.py` | SLT steps [S2]–[S8], the pattern identity, Lemma R by LP, families, and adversarial ST gap. TWB Theorems A, B, C. SLT Cor 2 checked end to end on product-cut frames. |
| `a2_ovr.py` | OVR Lemma 1 (identity and equality), Theorem 1 closed forms, the equality manifold, adversarial search, Cor 2. Prop 5 X-state structure and Prop 5.3 (used by S1 Cor 2.1). |
| `a3_s1.py` | S1 Theorem 2: (★) and the three forms (S1⁺) ⇒ (S1e) ⇒ (S1), plus adversarial search and sharpness. Theorem 4: M-expansion identity, bound, adversarial search, U↔V swap, rotated core basis. Cor 2.1. |
| `a4_shd.py` | SHD Prop 1.1 against q_n computed **directly from partial traces**. Lemma 3.1. Theorem P: PSD, indefinite, the κ = 0 branch, named frames, adversarial search. Theorem Sp identities. |
| `a5_pol.py` | POL Theorem 1(b) closed form against Wootters g(P_j), including rank-deficient frames. Lemma 0 by direct SL(2) minimisation. Theorem 1(a) for general (non-frame) ρ. Klein-group LP. MID split identity (S). Adversarial MID. |
| `a6_extras.py` | SLT at d = 4. Scan of all Dicke pairs (D_k, D_l) at m = 8. Fine LP near the Lemma R equality points. OVR Prop 2 basis form. CGSL₂ with sitewise budget at d = 2, 3. S1 edge cases. Control run of AH_tw on generic frames. |
| `a7_sym.py` | sympy checks: Lemma R constants (ρ(t), dρ/dt, ρ(1/√2), G(½), s*); TWB Thm A algebra; OVR [A5] sum; SHD thinning closed forms and Sp shift identities; POL Klein pair identity. |

## Verdict table

| # | Claim | VERDICT |
|---|---|---|
| 1 | agentSLT Thm 1 (SL_t and ST_t, all m, d, t ≤ 1/√2), Lemma R, Cor 2; agentTWB Thms A, B, C | **PROVED** |
| 2 | agentOVR Prop 0, Lemma 1, Theorem 1 (common product anchor ⇒ CGSL_tw, AH_tw, all n, t ∈ (0,1]), Cor 2 | **PROVED** |
| 3 | agentS1 Thm 2 (S1⁺), Thm 4 (one-site-core one-sided product, V arbitrary), Cor 2.1 (via OVR Prop 5.3) | **PROVED** |
| 4 | agentSHD §1 pattern identity, §3 thinning lemma, §4 Theorem P, §5 Theorem Sp | **PROVED** |
| 5 | agentPOL Thm 1 (g_j(U,U) = 2F − 4Tr ρρ̃; Klein LP; density), Thm 2 (MID, split identity) | **PROVED**. The density step leans on agentRS/agentFOS identities; a self-contained replacement is given (§5). |

**No mathematical error was found.** No counterexample was found in any adversarial search: every maximum gap is ≤ 0 to round-off. Each theorem is tight exactly where its authors say. The remarks below are about scope and presentation only.

---

## 1. agentSLT Theorem 1, Lemma R, Corollary 2; agentTWB Theorems A, B, C — PROVED

### (a) Statement versus the chain

**Theorem A plugs in correctly.** TWB Theorem A gives

  F + 2B_t = (1+e)(F_c + 2B^c_t) + 2[e/t − B^c_t(1+e−B_spec)].

The bracket is ≥ (1−t)e/t − (1−B_spec), using B^c_t ≤ 1 and 1+e−B_spec ≥ 0. So SL_t, in the form SLT proves, is exactly what Theorem A needs. The conventions check out:
- the weights t^{|S|−1} for F and t^{|K|−1} for B_t;
- the budget is B_t, not D_UD_V;
- g is the Wootters / det-M inf g on orthonormal frames, with g(I₄) = 2 by homogeneity.

**AH part.** Superadditivity is used in the correct direction: g(xI + (1+e)P^c_tot) ≥ 2x + (1+e)g(P^c_tot).

**Necessity.** For a one-site core with a = b, the CGSL excess, the AH excess and the SL gap are equal. This holds numerically to 2·10⁻⁸.

**The chain into AH.** CGSL_tw ⇒ AH_tw ⇒ AH uses B_t ≤ D_UD_V (t ≤ 1, Cauchy–Schwarz). This is fine.

### (b) Steps verified

**Pattern identity.**
- 1 + e = E λ^X. It agrees with a direct Σ_Q t^{|Q|}⟨φχ|L_Q|φχ⟩ to 2·10⁻¹⁵.
- P(X odd) = (1−|⟨φ|χ⟩|²)/2 and μ = ½Σc_j, both exact.

**[S2] √(s_∅s′_∅) ≥ q_∅.** This is Cauchy–Schwarz in Hilbert–Schmidt, then over the subsets R.

**[S3] s_∅ ≥ 1 − ¼Σ(1−P_j).** Self-laws vanish on odd E, so every nonempty E carrying weight has |E| ≥ 2. Also Σ_E|E|s_E = Σ_j⟨φφ|P^a_j|φφ⟩.

**[S4] and [S8].**
- [S4]: c_j ≥ ½[(1−P_j)+(1−P′_j)].
- [S8]: a + b ≤ μ, and a, b ∈ [0,1] once μ ≤ 1, so (1−a)(1−b) ≥ 1 − μ.
- All hold on 300 random pairs with d ∈ {2,3}, m ≤ 4, and product and entangled χ. Worst violations: [S3] +7·10⁻¹⁶; [S2], [S4], [S8] strictly ≤ 0.

**Lemma R by hand.** I re-derived every step:
- the linear minorant h_k ≥ h₁ + D(k−1), by convexity of λ^k and the secant through k = 1, 2;
- μ ≥ max(s, 2s−½), using p₁ ≤ P(odd) ≤ ½;
- Case B ⟺ μ < (1+ρ)s;
- concavity of F(μ) = Λ − 1 + √(1−μ);
- both endpoint conditions.

**Lemma R symbolically (sympy, `a7_sym.out`).**
- ρ = (2t−1)/(2(1−t)(1+2t)).
- The numerator of dρ/dt is 4t² − 4t + 3 > 0.
- ρ(1/√2) = 1 − 1/√2 exactly.
- G(½) = 1/√2 − t.
- s*(1/√2) = 1/√2, and (1+ρ)s* = √2 − ½ ≤ 1.

**Lemma R by LP (independent of the hand proof).** For each (p₀, μ) on a grid I minimised the linear functional L over all laws on {0, …, 30} with P(odd) ≤ ½.
- min(L − R) = 0 for t ∈ {0.3, 0.5, 0.6, 2/3, 0.7, 1/√2}.
- min(L − R) < 0 for t = 0.72 (−0.020) and t = 0.75 (−0.086).
- A fine LP grid around both claimed equality laws, (½, ½, 0) and (1−1/√2, ½, 1/√2−½), gives min margin +1·10⁻¹⁶. Both laws are exact equality points.

**TWB Theorem A.**
- The factorisation P_S = c(S∩R)P^c_{S∩C} is right.
- Odd self-patterns vanish, so only K with K∩C odd and K∩R even contribute, and B_t = B^c_t·B_spec.
- Identity errors are ≤ 4·10⁻⁸, which is round-off of the Wootters square roots. The identity is exact in sympy.

**TWB Theorem B.** (1−t)((1+2t)^k−1)/t ≥ 2k(1−t) ≥ 1 for t ≤ ½. Max SL gap at t = ½ is −0.32 on random pairs.

**TWB Theorem C.**
- The qudit shift is X = κ₀ + ¼Σ‖Δ_j‖², and Cauchy–Schwarz applies with the vectors (√κ₀, ½‖Δ_j‖).
- ⟨I/d, Δ′⟩ = 0, so Tr ρρ′ = 1/d + ⟨Δ, Δ′⟩.
- Max SL gap at t = ¾ for m ≤ 4d/(d−1) is −0.13.
- Sharpness: F1-W_8 at t = ¾ gives gap exactly 0, and F1-W_9 gives +0.0046.

### (c) Counterexample hunt

**Families.**
- (|0^m⟩, W_m), m = 1..8: the gap equals t − √((m+1)/(2m)) exactly at t = 2/3, 1/√2 and ¾. It is < 0 for t ≤ 1/√2, and for t = ¾ it reaches 0 at m = 8.
- GHZ±, (0, GHZ), (W, D_{m−1}), (D₁, D₂), (0, D₂), (W, 0) for m ≤ 6: max gap −0.043.
- All 81 Dicke pairs (D_k, D_l) and GHZ variants at m = 8, t = 1/√2: max gap 0. It is attained only at (D₀, D₀) = a product, which is the stated equality case.

**Adversarial search** for the stronger ST gap (L-BFGS, free φ and χ), at t = 2/3 and 1/√2:
- d = 2, m = 1..5;
- d = 3, m = 1..3;
- d = 4, m = 1, 2.

Max gap ≤ +4·10⁻¹⁷, i.e. 0. The optimiser always ends at φ = χ = product, which is equality.

**Corollary 2 end to end.** CGSL_tw and AH_tw were computed from scratch on product-cut frames.
- 1-site and 2-site cores, d = 2, 3, spectators with m ≤ 4, t ∈ {½, 2/3, 1/√2}: min slack +0.17.
- Adversarial over all of (1-site qubit core) × (3-qubit spectator) and (2-site qubit core) × (2-qubit spectator), at t = 2/3 and 1/√2: min slack ≥ +5·10⁻³.

**Remark (scope).** Corollary 2 lists "two-site core at d ∈ {2, 3}" via agentT23 Prop 2. That proposition needs CGSL₂ with the sitewise budget: P1 at t = 0 and GSL′ at t = 1. GSL′ is audited only for d ≤ 3, so the restriction is correct. An adversarial re-check of CGSL₂(t) with sitewise budget (`a6_extras.out`) gives these min slacks, all ≥ 0 and approaching 0 only at the known tight product frames:
- d = 3: +1.3·10⁻³ at t = 2/3, +1.3·10⁻³ at t = 1/√2, +1.4·10⁻⁴ at t = 1;
- d = 2: +4.9·10⁻³ at t = 2/3.

---

## 2. agentOVR Prop 0, Lemma 1, Theorem 1, Corollary 2 — PROVED

### (a) Statement versus the chain

**Prop 0 (d), (e).** A := Σ_{S≠∅}t^{|S|}P_S = t·Σt^{|S|−1}P_S. Hence AH_tw ⟺ g(A) ≥ −2tB_t, by homogeneity. The factor of t is correct.

**Theorem 1** proves CGSL_tw, which is the strongest form in the chain. AH_tw follows by superadditivity, used in the correct direction.

**The anchor hypothesis.** "span U ∩ span V ∋ product" is equivalent to "WLOG u₀ = v₀ = z". This uses only that g(P_S), g(A) and B_t are invariant under unitary changes of basis inside span U and span V. That is checked:
- g is LU-invariant, error 10⁻¹¹ (`a0`);
- σ_K changes by |det W|² = 1.

**OVR's claim "contains SHD Theorem P (U = V)".** It holds in this sense:
- CGSL_tw ⇒ T2: take the common diagonal M; then ℓ_S(C) ≥ |det M|·g(P_S).
- T2 ⇒ T1.
- T3 follows from AH ⇒ SV.

### (b) Steps verified

**Prop 0 (a)–(f).** All exact to ≤ 9·10⁻¹⁶ (`a0_foundations.out`). In particular Σ(−1)^{|T|}Q_T = (O⊗O†)·SWAP, with SWAP: (k,l) ↦ (l,k), matches the direct ⟨u_k|v_{l′}⟩⟨v_l|u_{k′}⟩.

**Lemma 1, the identity.** I re-derived the term matching by hand. The c-term of ⟨w|P|w⟩ is 2Re(c m̄₀₁m̄₁₀e^{2iθ}), and the remainder is 2Re(c e^{2iθ}·conj det M). The identity holds numerically to 4·10⁻¹⁴ for random M.

**Lemma 1, the value.** g = −2|c| holds to 2·10⁻⁷ on 3000 P of rank 1–3. This includes P with zero 11-row, and P with zero 01-row (c = 0). It also holds against the direct det-M inf, which does not use Wootters.

**Theorem 1.**
- **[A2], per-site factors.** ⟨0y|(1−F)|x0⟩ = δ_{x0}δ_{y0} − δ_{xy}, which vanishes at x = y = 0. So only supp x = S survives, with sign (−1)^{|S|}.
- **[A3].** Π_K|0x⟩ = 0 unless K ⊆ supp x. The vectors for different x are orthogonal, since at a differing site the factors lie in span{|0a⟩, |a0⟩} ⊥ span{|0a′⟩, |a′0⟩}.
- **[A5].** The odd-subset sum ((1+t)^k − (1−t)^k)/(2t) is exact in sympy, and (1+t)^k − (1−t)^k ≥ (2t)^k.
- **Closed forms.** Every sector value and the AH value match to 5·10⁻⁸ on 90 random anchored frames: d = 2, n ≤ 5; d = 3, n ≤ 3; random local anchor bases; dense and sparse u₁, v₁; t ∈ {0.2, ½, 2/3, 1/√2, 0.9, 1}. On the same frames min(B_t − Σ|c_xd_x|t^{|x|−1}) = +0.057.

### (c) Counterexample hunt

**Random frames.** Min CGSL_tw slack +0.11 and min AH_tw slack +0.24.

**Equality manifold.** On single-excitation frames, F + 2B_t = 0 to 2·10⁻⁸ for n = 2..5 and t ∈ {½, 2/3, 0.9}. The AH slack equals 2t(Σ|c_j||d_j| − |⟨v₁|u₁⟩|) to 6 digits.

**Adversarial search.** Over anchored frames with free anchors, at t = 2/3 and t = 1 (the endpoint of the claimed range):
- d = 2, n = 2..4: min CGSL_tw slack ≥ +5·10⁻³;
- d = 3, n = 2: same bound;
- min AH_tw slack ≥ +0.03.

**Corollary 2.** Anchored core of 2–3 sites × spectator of 1–3 sites, including (|0⟩, W): min slack +0.67.

**Prop 5 (used by S1 Cor 2.1).**
- On orthogonal-site frames A is an X-state with A_{00,11} = 0. The off-X entries are ≤ 2·10⁻¹⁵.
- g(A) = min(2√(e₀₀e₁₁) − 2t|⟨p|G|q⟩|, 2√(A_{01,01}A_{10,10})). The second branch is ≥ 0, so AH_tw ⟺ (O1) is right.
- Prop 5.3: O1-gap ≤ t·(S1-gap) on all tested half-spectator frames (max difference −4·10⁻⁶). B_t = B_ν exactly.

---

## 3. agentS1 Theorem 2 (S1⁺), Theorem 4, Corollary 2.1 — PROVED

### (a) Statement versus the chain

**Theorem 4.** It proves AH_tw, not CGSL_tw, and claims only AH_tw. The budget is the single term K = {c} with weight t⁰, and this is ≤ B_t.

**The U ↔ V exchange.** It is legitimate: A(V,U) = SWAP·A(U,V)·SWAP, and g is invariant under the logical swap (Σ_y⊗Σ_y is swap-symmetric). Numerically, both orders give slack ≥ +0.22.

**Corollary 2.1** uses OVR Prop 5.3, which I re-checked (§2).

### (b) Steps verified, Theorem 2

**Phase step.** χ₁ → e^{−i arg o}χ₁ leaves ν, e₁ and B_ν unchanged. It makes o = |o|, and turns Re w into Re ŵ.

**Polarisation.** ψ₊⊗ψ₊ − ψ₋⊗ψ₋ = 2αβ(χ₀χ₁ + χ₁χ₀), with no complex conjugation. Then Π_∅F_{[m]} = Π_∅.

**Combination.** n₊ − n₋ = 4αβ|o|, and n₊ > 0. ST_t applies to the normalised ψ₊ and requires t ≤ 1/√2. The exact quadratic energy is α²e₀ + β²e₁ + 2αβRe ŵ.

**(★) chain.** Both inequalities hold numerically for random α/β (max violation 1·10⁻¹⁴).

**Ordering.** gap(S1⁺) ≥ gap(S1e) ≥ gap(S1) holds, with |w| ≤ √(e₀e₁) since Â ⪰ 0. Max gaps over 600 structured triples (random, near-equal, relative-sign GHZ, W/Dicke, χ₀ = χ₁) are −2.2·10⁻³.

**Edge cases.** All give S1⁺ gaps ≤ 0:
- o = 0;
- n₋ = 0 (χ₁ = e^{iθ}χ₀);
- e₀ = 0 (φ = χ₀ product);
- all three equal to a product (gap 0, the stated equality);
- φ product with χ = GHZ±.

### (b) Steps verified, Theorem 4

**Expansion.** The exact M-expansion is ⟨M|A^Γ|M⟩ = tΣ‖η‖² − t‖ζ‖² + (1+t)ΣE(η) − tE(ζ). It holds to 3·10⁻¹⁴ on 120 (frame, M) pairs, including d = 3 with |2⟩_c components. I re-derived it from ⟨ki|g_c|k′i′⟩ = (1+t)δδ − tδ_{ki′}δ_{ik′}.

**Dropping terms and AM–GM.** Collecting terms gives E₀₀ + E₁₁ − 2t√(E₀₀E₁₁) ≥ 2(1−t)√(E₀₀E₁₁) = 2tκ√(E₀₀E₁₁).

**Homogeneous (S1e).** |⟨x|y⟩| ≤ √s_∅‖Π_∅(x⊗y)‖ + κ√(E(x)E(y)).

**The determinant step.**
- The l = l′ terms are antisymmetric.
- The (1,0) term is −F·D, and Π_∅F = Π_∅, so Π_∅(η₀₀η₁₁ − η₀₁η₁₀) = conj(det M)·Π_∅D.
- With s_∅ ≤ 1, a² + b² − 2√s_∅ ab ≥ 0.

**The budget.** σ^U_{c} = s_∅. Also σ^V_{c} = Σ_{i<i′}‖Π_∅(χ_{0i}χ_{1i′} − χ_{0i′}χ_{1i})‖² ≥ ‖Π_∅D‖².

**WLOG a_k = |k⟩.** I also tested a random unitary on site c: it holds.

### (c) Counterexample hunt

**(S1⁺), adversarial** with free φ, χ₀, χ₁: d = 2, m ≤ 4 and d = 3, m ≤ 2, at t = 2/3 and 1/√2. Max gap −1·10⁻¹¹, approaching 0 only at the product equality point.

**(S1) sharpness.** (|0^m⟩, W, W) at t = ¾ gives gap −0.0138, 0 and +0.0084 at m = 6, 8, 10. This is exactly t − √((m+1)/(2m)).

**Theorem 4, adversarial** over φ and an arbitrary V: d = 2, m ≤ 3 and d = 3, m = 1, at t = 2/3 and 1/√2. min[g(A) + 2t√(σ^U_cσ^V_c)] ≥ +3·10⁻⁶, which is 0 to optimiser tolerance. The minimisers are product / one-site frames, where the bound is tight.

**Cor 2.1.** Direct AH_tw slack on half-spectator frames: min +0.17.

---

## 4. agentSHD §1, §3, §4 (Theorem P), §5 (Theorem Sp) — PROVED

### (a) Statement versus the chain

**SV_n is computed from its definition**, as q_n(C) = Σ_J(−2/5)^{|J|}‖Tr_J C‖² via explicit partial traces, not via the pattern machinery.

**§1 checks.** The identity (5/3)^n[q_n − (3/5)^n(α²+β²−(4/3)αβ)] = Φ_{c1}(C) for PSD C, and = Φ_{c3}(C) for indefinite Hermitian C, holds to relative error 3·10⁻¹⁵. This covers d = 2, 3 and n ≤ 4. It also equals (5/3)^n × (the SV slack), with ‖C‖_* = α + β, in both cases.

**Scope.** The statements about Φ_{c1,c2,c3} are claimed for all t ∈ [0,1]. Their equivalence to SV_n holds only at t = 2/3 (s = 2/5), and SHD says so. Theorem P therefore gives SV_n for every Hermitian rank-2 C whose range contains a product vector.

### (b) Steps verified

**§1.**
- Per site, F − s = (3/5)(P^s − (7/3)P^a).
- Σ(−1)^{|T|}p_T = Tr C².
- Σ_odd p_T = ((Tr C)² − Tr C²)/2, which is αβ or −αβ.

**§2 (used by Theorem P).**
- The three-law expansion is right, since FΠ_TF = Π_T.
- Corollary 2.2: α²S + β²S′ ± 2αβQ ≥ 0 for all α, β ≥ 0 iff ∓Q ≤ √(SS′).

**§3, thinning.**
- The per-site compressions ½(1 ± |0⟩⟨0|) are diagonal, so q(π,w)_T = Σ|w_x|²2^{−|E(x)|}[T ⊆ E(x)]. The law and Φ agree to 3·10⁻¹⁵, d = 2, 3.
- The closed forms g_{c1} = t + (−t)^m, g_{c2} and g_{c3} = (−t)^m − t are symbolic in sympy for m ≤ 8.
- The signs hold for m ≤ 11 at t = 2/3, and by hand for all m and t ∈ [0,1].

**§4, PSD case.** The rank drop C − ππ†/⟨π|C⁺|π⟩ ⪰ 0 is standard. Then:
- the self-term vanishes, since s(π) = δ_∅ and c(0) = 0;
- the cross term is ≥ 0 by thinning;
- the w-term is ≥ 0, since self-laws live on even T where c ≥ 0.

**§4, indefinite case.**
- C − ππ†/κ kills C⁺π, and CC⁺π = π because π ∈ range C. So it has rank ≤ 1.
- Inertia (1,1) then forces C = ±(γππ† − ww†), and g_{c3} ≤ 0.
- κ = 0: π must have a nonzero component on the positive eigenvector, so the perturbation gives κ_ε ≠ 0, and continuity closes the case.

**§5, Theorem Sp.**
- The shift identities c(k+m) − λ^m c(k), for even m, are symbolic for c1, c2, c3.
- The three decompositions [SP1]/[SP4] hold numerically to 2·10⁻¹⁴.
- Φ_{c2}(C) − E[λ^M]Φ_{c2}(C_c) − 2σ₁σ₂E h(M) ≥ −4·10⁻¹⁵.
- (1−t)λ² − 1 = −t(4t² − 3), so h ≥ 0 iff t ≤ √3/2. This is exactly as claimed.

### (c) Counterexample hunt

**Direct SV slack, random.** Over 30 random C of each kind (PSD, indefinite, and the κ = 0 branch C = πy† + yπ†), d = 2, 3 and n ≤ 4: min slack/‖C‖² is +0.022, +0.093 and +0.36 respectively.

**Named frames.** GHZ±, W-core and |0ⁿ⟩ ± W, both signs, n = 3..5: all slacks are positive.

**Adversarial search** over (product π, y, arbitrary 2×2 Hermitian or PSD H): d = 2, n = 3, 4 and d = 3, n = 2, 3. Min SV slack/‖C‖²:
- PSD: ≥ +5·10⁻¹⁵;
- any sign: ≥ +4·10⁻¹⁰.

Both reach 0 only at rank-one product C, where SV is an identity.

---

## 5. agentPOL Theorem 1 and Theorem 2 (MID) — PROVED

### (a) Statement versus the chain

**g_j is the CGSL first-order sector value.** POL defines g_j(U,V) = inf_{A∈SL(2)}[2Tr ρ^A − 4Tr(ρ^Aσ)], with ρ = ρ_jL(U) and σ = ρ_jL(V) (Lemma 0). I checked that this equals the Wootters value g(P_{{j}}(U,V)) of agentTWB/CGSL. I minimised over SL(2) directly, for 12 pairs including rank-deficient ones, and the two agree to 3·10⁻⁸ in both orders (ρ_U, σ_V) and (ρ_V, σ_U). So Theorems 1 and 2 are statements about the CGSL sector function.

**Scope.** Both theorems are about 3-qubit frames (n = 3, d = 2, logical qubit L), as stated.

### (b) Steps verified

**Theorem 1(a), Step 1 (invariance).** R_j(BXB†) = B^{−†}R_j(X)B^{−1} for B ∈ SL(2), because σ_yB^Tσ_y = B^{−1}. The L-part maps A ↦ C†AC, a bijection of SL(2). I re-derived the trace cycling.

**Step 2 (normal form).**
- Coercivity: f ≥ λ_min·TrB†B·TrC†C.
- Stationarity: Tr[(X+X†)ρ′_j] = 0 for all traceless X, so ρ′_j ∝ I.
- A T-state is brought to Bell-diagonal form by local unitaries.
- Bell-diagonal ⇒ ρ̃′ = ρ′, so λ = μ.

**Step 3.**
- ⟨Φ_k|(I⊗A)|Φ_i⟩ = ½Tr(σ_kAσ_i), of modulus |a_{k⊕i}|.
- Tr ρ′^A = sS.
- R(ρ′) = (s/2)I − ρ′.
- ΣQ_m = s².
- The identity Tr[ρ′^AR(ρ′)] = Σx_mw_m holds to 4·10⁻¹⁵, and ΣQ = s² is symbolic.

**Step 4 (LP).**
- 𝒫 constraints: |a₀² − Σa_i²| = 1 gives S ≥ 1 and x_m ≤ 1 + Σ_{n≠m}x_n.
- w_n + w_M = Q_k + Q_l ≥ 0, symbolic in sympy.
- Both cases of the sign of w_M are right.
- Q₀ − Q_m = (μ₀−μ_m)² + (μ_k−μ_l)² ≥ 0, so the minimum is w₀, at A = I.
- Numerically, value − w₀ ≥ +1·10⁻⁵ over 300 random (μ, A).

**Step 6.** h is upper semicontinuous, so h(ρ) ≥ limsup h(ρ_n). This is the correct direction for the "≥" claim.

**Claim (a) for general full-rank ρ** (ρ_L ≠ I/2, not frame states), by direct SL(2) minimisation: error 2·10⁻⁹. For singular ρ: h_num − formula ≥ −1·10⁻⁸, consistent with "≥".

**Theorem 1(b), closed form.** g(P_j(U,U)) = 2F(ρ_jL, ρ̃_jL) − 4Tr ρρ̃ holds:
- on 200 random frames to 2·10⁻¹³;
- on 120 rank-deficient frames (ρ_{0L} of rank 1, 2, 3) to 7·10⁻⁸;
- on the named frames (GHZ, one-site, W-core, (D₁, D₂), product-product, Bell, a perturbed GHZ⁻), at every site, to 2·10⁻¹⁵. Several of these have rank 1 or 2.

**Theorem 2 (MID).**
- Polar decomposition C = WQ with det W = det Q = 1.
- A₂†A₁ = C.
- Tr(ρ^Cσ) = Tr(XY).
- TrX² = Tr(ρ^Qρ) and TrY² = Tr(σ′^Qσ′).
- 2Tr ρ^C = TrQ², using ρ_L = σ′_L = I/2.
- Y = σ′^{A₁}.
- Unitary invariance val_{σ′σ′}(Q) = val_{σσ}(WQW†).

All re-derived. The split identity (S) holds to relative error 2·10⁻¹⁵ on 200 (frame pair, C), including boosts of size 30.

### (c) Counterexample hunt

**MID.** min β_j = +0.032 over 300 random, rank-deficient and named pairs. The adversarial minimum of β₀ (8 L-BFGS starts on free U, V) is +4·10⁻¹¹, i.e. 0, which is attained at V = LU-image of U as Cor 2b predicts.

**Remark: a GAP in presentation, fixable.** Theorem 1(b) moves equality from full-rank ρ_jL to all frames (steps 2–4). It does so through agentRS Step 1 and agentFOS Prop B identities, which were outside this audit, together with "A* is a pure boost, hence an O = I candidate". The conclusion is right: numerically exact on rank-deficient frames. A self-contained replacement:
1. g_j(U,U) = g(P_j(U,U)) (Lemma 0) is the Wootters expression, which is continuous in U.
2. 2F(ρ,ρ̃) − 4Tr ρρ̃ is continuous in U.
3. Frames with full-rank ρ_jL are dense: the complement of j and L is 2 qubits, so generic rank is 4.
4. So the full-rank equality from (a) extends to every frame.

This avoids the FOS rapidity parametrisation. The (D1)/"attainment at O = I" corollaries still need the FOS route. I did not re-verify the FOS (2.1) parametrisation itself.

---

## Summary of things that are NOT errors but deserve a line in the write-up

1. **SLT Cor 2 / TWB Cor D.** The two-site core needs CGSL₂ with the sitewise budget, from P1 + GSL′. That is audited only for d ≤ 3, and the restriction is stated correctly. For AH_tw alone, AMAH₂ (agentAUDIT2) may give all d. I did not check that extension.
2. **OVR "contains SHD Theorem P".** True via CGSL_tw ⇒ T2 ⇒ T1, and AH ⇒ SV for T3. It is not a statement-level containment of the Φ_{c3} form.
3. **POL Thm 1(b).** Use the continuity/density closing above. Lemma 0 (g_j = Wootters g(P_j)) is confirmed numerically here; its proof sits in agentFOS Lemma 1.
4. **All five results are tight exactly where claimed:**
   - SLT, S1 and S1 Theorem 4 at t = 1/√2, through F1-W;
   - OVR on the single-excitation parallel-amplitude manifold;
   - SHD on rank-one products;
   - MID on LU-related pairs.

**Control.** AH_tw on random generic frames, outside every proved class, gives min slack +3.6. Generic frames are far from tight. The evidence that the harness is not biased towards positive values is that it reaches exactly 0, to round-off, on every claimed tight family: the product equality point, F1-W at m = 8 and t = ¾, the OVR single-excitation manifold, and LU-related MID pairs. It also produces the expected violations for t > 1/√2: Lemma R LP −0.020 at t = 0.72; F1-W at m = 10, t = ¾: +0.0084.
