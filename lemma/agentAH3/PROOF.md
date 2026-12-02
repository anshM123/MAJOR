# Agent AH3: proofs

These are the statements this agent proved. They are structural lemmas and explicit counterexamples. **None of them proves AH₃.**

Every step was checked numerically by `chk_lemmas.py` (run `python3 -I chk_lemmas.py` from this folder). The tag [A]–[F3] after a step names the line of that script's output that checks it.

## Notation

- Sites are 1, …, n, each of dimension d, so H = (C^d)^{⊗n}. Two copies are used; F_K swaps the copies on the sites in K.
- L_S = Π_{j∈S}(1 − F_j).
- The pattern projectors are Π_T = Π_{j∈T}P^a_j · Π_{j∉T}P^s_j, where P^{s/a} = (1 ± F)/2.
- For C = Σ_k x_k y_k† (rank ≤ 2), ℓ_S(C) = Σ_{K⊆S}(−1)^{|K|}‖Tr_K C‖² = Σ_{k,l}⟨x_k y_l|L_S|x_l y_k⟩.
- For a frame (u0, u1, v0, v1):
  - ζ_S = ⟨u0v1|L_S|u1v0⟩,
  - E^S_a = ⟨u_a v_a|L_S|u_a v_a⟩ ≥ 0,
  - δ_S = |ζ_S| − √(E^S_0 E^S_1).
- **Components.** For odd K, (D^K_U)² = 2⟨u0u1|Π_K|u0u1⟩.
  - Σ_{K odd}(D^K)² = D_U² = ‖u0∧u1‖², because u0∧u1 lies in the antisymmetric subspace, Σ_{K odd}Π_K = P^a_total, and ‖P^a(u0⊗u1)‖² = D²/2.
  - The component norm is D^K = ‖ω^K‖, where ω = x0∧x1 ∈ Λ²H is split into its orthogonal pattern components.
- **Budgets.** "DK" denotes Σ_K D^K_U D^K_V. "Dc" denotes Σ_j D^j D^j + c·D^{ABC}D^{ABC}.

---

## Lemma A: the t-structure of AH_n (all n, all d)

Fix the frame, α, β and the sector phases λ_S, and set C_S = αu0v0† + λ_Sβu1v1†. Define

  F(t) := Σ_{S≠∅} t^{|S|−1} ℓ_S(C_S) + 2σ₁σ₂,

so that AH_n(t) ⟺ F(t) ≥ 0 for every choice of (α, β, λ) (agentAH2 Lemma 1.1, divided by t).

**(i) F is a polynomial of degree n − 1.** At n = 3 its t² coefficient is ℓ_{123}(C_{123}), which takes both signs. So F is in general neither convex nor concave in t [A: both signs observed].

**(ii) Decomposition into truncations.** Set p_k(t) = t^{k−1} − t^k for k < n, and p_n(t) = t^{n−1}. On [0,1] these satisfy p_k ≥ 0 and Σ_k p_k = 1, and

  F(t) = Σ_k p_k(t)·T_k,  with T_k := Σ_{1≤|S|≤k} ℓ_S(C_S) + 2σ₁σ₂.

*Proof.* Σ_{k≥|S|} p_k(t) = t^{|S|−1}, by telescoping. [A: residual 7·10⁻¹²]

So the n truncated statements T_k ≥ 0 together imply AH_n(t) for every t ∈ [0,1]. T_1 is the t → 0 limit of AH_n(t)/t, so it is also necessary. T_n is AH_n(1).

**(iii) Bernstein vertices (n = 3).** Write the level weights of F as (w₁, w₂, w₃), where w_j is the weight on the sectors with |S| = j. Then

  (1, t, t²) = (1−t)²·(1,0,0) + 2t(1−t)·(1,½,0) + t²·(1,1,1).

These three vertices are the coordinator's Bernstein profiles G₁, G₂, G₃. (1,½,0) is where the tangents to the curve at t = 0 and t = 1 meet, and it is the midpoint of T₁ and T₂.

**(iv) Finitely many on-curve t-values never suffice for n ≥ 3.** The validity of a level-weight vector is a linear condition, so the valid weights form a convex set. But (1, t, t²) is a convex combination of points (1, t_i, t_i²) only if every t_i = t: Jensen's inequality, Σμ_i t_i² ≥ (Σμ_i t_i)², is an equality only in that case. Any interpolation argument therefore needs off-curve vertices such as T₂ or (1,½,0). At n = 2 the curve is a line, which is why AH₂ only needed the endpoints t = 0 and t = 1. ∎

---

## Lemma B: weight-distribution form of ℓ_S (all n, all d)

Write C = Σ_R C_R, where C_R is traceless on each site in R and proportional to the identity on each site of R^c. The pieces are mutually orthogonal. Set c_R = ‖C_R‖². Then

  ℓ_S(C) = Σ_R (1−d)^{|S∖R|} c_R.

*Proof.*
1. If R ∩ K ≠ ∅, then Tr_K C_R = 0.
2. If R ∩ K = ∅, then ‖Tr_K C_R‖² = d^{|K|}c_R. Distinct R stay orthogonal after Tr_K.
3. Hence ℓ_S(C) = Σ_R c_R Σ_{K⊆S∖R}(−d)^{|K|} = Σ_R c_R(1−d)^{|S∖R|}. ∎ [B: relative error 9·10⁻¹⁵]

**Consequences.**
- Σ_{S≠∅} t^{|S|}ℓ_S(C) = Σ_R c_R[(1+t)^{|R|}(1+t−td)^{n−|R|} − 1].
- At d = 2, ℓ_S(C) = (−1)^{|S|}⟨C, 𝒜_S C⟩, where 𝒜_S applies the adjugate M ↦ εMᵀεᵀ on the sites of S.

---

## Lemma C: the top sector at d = 2 (all n)

Let E = ε^{⊗n} and N = XᵀEY, a 2×2 matrix. For every W ∈ SL(2),

  ℓ_{[n]}(XWY†) ≥ −2|det N|,  and  det N = Σ_{K odd} π_K,  where π_K := (ω^K_X)ᵀ(Λ²E)ω^K_Y and |π_K| ≤ D^K_X D^K_Y.

In particular δ_{[n]} ≤ |det N| ≤ Σ_K D^K_U D^K_V.

*Proof.*
1. **Rank-one sector operator.** At d = 2, 1 − F_j = |ε_j⟩⟨ε_j|, so L_{[n]} = |E⟩⟨E|. Hence ℓ_{[n]}(C) = Σ_{kl} N̄_{kl}N_{lk} = ⟨N, Nᵀ⟩.
2. **Bound for one 2×2 matrix (P1X Lemma 7.1).** Write N = N_s + mε. Then ⟨N, Nᵀ⟩ = ‖N_s‖² − 2|m|² ≥ −2|det N|, using det N = det N_s + m² and 2|det N_s| ≤ ‖N_s‖².
3. **SL(2) invariance.** Under W, N ↦ WᵀN, so det N is unchanged when det W = 1.
4. **Cauchy–Binet.** det(XᵀEY) = (Λ²X)ᵀ(Λ²E)(Λ²Y), and the column 01 of Λ²X is ω_X = x0∧x1.
5. **Λ²E respects the components.** E⊗E commutes with every local swap F_j, so Λ²E preserves the pattern decomposition of Λ²H. E is real orthogonal, so Λ²E is unitary.
6. **Component norms.** ‖ω^K‖² = (D^K)², which the script asserts directly.
7. **Diagonal-W case.** δ_{[n]} = |N₀₁N₁₀| − |N₀₀N₁₁| ≤ |det N|. ∎

[C: min of (ℓ + 2|det N|) is +0.037 ≥ 0 over random SL(2); the det-identity error is 2·10⁻¹⁵; min of (D^KD^K − |π_K|) is −3·10⁻¹⁴. Checked at n = 3 and n = 4.]

This extends P1X Lemma 7.1 to every n. It shows that the top sector draws on **every** component.

---

## Lemma D: twirled Ptolemy for singleton patterns (all n, all d)

For pattern projectors Π_T define

- χ_T = ⟨u0v1|Π_T|u1v0⟩,
- e_{a,T} = ⟨u_a v_a|Π_T|u_a v_a⟩,
- d^U_T = ⟨u0u1|Π_T|u0u1⟩.

Then for every site j,

  |χ_{j}| ≤ √(e_{0,j} e_{1,j}) + √(d^U_j d^V_j).

More generally, the same inequality holds for every operator M in the "Ptolemy cone"

  𝒦 = cone{(K⊗K)† P^a (K⊗K) : K a linear map from H to C^m},

with the M-weighted quantities in place of the Π_T-weighted ones.

*Proof.*
1. **AH₁ for one compression.** For a single K, the inequality reads |⟨Ku0∧Kv1, Ku1∧Kv0⟩| ≤ ‖Ku0∧Kv0‖‖Ku1∧Kv1‖ + ‖Ku0∧Ku1‖‖Kv0∧Kv1‖. This is AH₁ (Ptolemy), equivalently |Tr C| ≤ ‖C‖₁ at rank 2 (agentAH2 P1, Step 3).
2. **Cone elements.** Sum over the cone generators with the triangle inequality, then apply Cauchy–Schwarz: Σ_i w_i√(a_i b_i) ≤ √(Σw_i a_i · Σw_i b_i).
3. **Π_{j} lies in 𝒦.** Write P^s = (dim Sym)·𝔼_β|ββ⟩⟨ββ| (a 2-design twirl). Then Π_{j} = P^a_j ⊗ ⊗_{k≠j}P^s_k is a positive combination of (K⊗K)†P^a_j(K⊗K), with K = 1_j ⊗ ⟨β_rest|. ∎

[D: the twirl identity holds exactly with mutually unbiased bases (MUB) 2-designs at d = 2 and d = 3, error 3·10⁻¹⁵. patt.py runs an adversarial search: max ratio 1 − 2·10⁻⁹.]

**What the lemma cannot do: P^a_A P^a_B P^a_C ∉ 𝒦.**
- 𝒦 lives on the antisymmetric subspace. At d = 2 its extreme rays have Schmidt rank 2, whereas |εεε⟩ has rank 8.
- Even patterns (|T| = 2) lie on the symmetric subspace. They are unbounded by their own pattern energies: patt.py gives a ratio of 10⁸.

So any proof must cancel between patterns. The frame u = v = (|000⟩, |111⟩) shows this: χ_j = −1/8 exactly cancels χ_{jk} + χ_{jl} + χ_{123} = +1/8 inside each ζ_j.

---

## Explicit counterexamples (exact families)

These are rigorous: each is an explicit frame, evaluated in closed form and checked in floating point.

### F1, Bell-spectator family

Take any d. Let φ ∈ BC be maximally entangled and b = b_B⊗b_C a product vector with ⟨φ, b⟩ = 0. Set

  u_k = |k⟩_A⊗φ,  v_k = |k⟩_A⊗b,  k = 0, 1.

**Sector data.** For T ⊆ {B, C}, put g_T = ⟨φ⊗b|L_T|φ⊗b⟩. Then g_∅ = 1, g_B = g_C = 1 − 1/d, and g_{BC} = 1 − 2/d. The sectors are:

- ζ_{A∪T} = −g_T for every T ⊆ {B, C};
- ζ_S = 0 when A ∉ S;
- E^S_a = g_S when A ∉ S, and E^S_a = 0 otherwise.

**Components.**
- D_U = D_V = 1.
- (D^A_V)² = 1.
- (D^A_U)² = (1 + 1/d)/2 and (D^{ABC}_U)² = (1 − 1/d)/2, because ‖P^a_B P^a_C(φ⊗φ)‖² = (1 − 1/d)/2.

**AH₃(t) on this family.** With a := 1 − 2/d and b := 1 − 1/d:

  Σ|z_S| − (t·DD + √(e₀e₁)) = t(t−1)(ta + 2b) ≤ 0.

This is tight at t = 1, so **AH₃(1) is attained on an entangled frame.**

**With the component budget.** Replace DD by DK = √((1+1/d)/2). The excess becomes

  t(t−1)(ta + 2b) + t(1 − DK),

which is positive iff (1−t)(ta + 2b) < 1 − DK.

- At d = 2 this means t > √3/2. At t = 1 the ratio is 2/(1 + √3/2) = 1.0718.
- At d = 3 the threshold is t > 0.887, and the ratio at t = 1 is 1.0739.
- [F1: ratio exactly 1.000000 at t = √3/2, and 1.071797 at t = 1.]

**Consequence.** No bound whose budget is component-diagonal (any R ≤ Σ_K D^K_U D^K_V) proves AH₃(t) for t > √3/2 at d = 2, and in particular it cannot prove AH₃(1) = T₃ = G₃. This holds even in the pooled AH form, and a fortiori for GSL/CGSL. This is the coordinator's refutation 5a, written with explicit qudit formulas.

### F2, single-site sharpened P1 fails

Take u_k = v_k = |k⟩_A⊗Φ⁺_{BC}. Then:

- δ_A = 1 and D^A D^A = 3/4, a ratio of 4/3. P1 with ancilla BC is an equality here, because (D^{A|BC})² = (D^A)² + (D^{ABC})² = 1.
- δ_B = δ_C = −1/2.
- Σ_j δ_j = 0 = Σ_j D^jD^j − 3D^{ABC}D^{ABC}.

So the sitewise single-site bound is false, while the three-site sum is exactly tight at c = −3. [F2]

### F3, the GHZ-type frame

Take u = v = (|000⟩, |111⟩). Then:

- δ_j = 0 for every j;
- every (D^K)² = 1/4.

So Σ_j D^jD^j + c·D^{ABC}D^{ABC} ≥ 0 forces c ≥ −3. [F3]

---

## Identity: the U = V, no-phase case of FO♯ at d = 2

Take u_a = v_a and no phases, so C = XX† ⪰ 0 has rank 2.

**Step 1 (pattern form).** The sharp first-order statement FO♯,

  Σ_j ℓ_j(C) ≥ −2Σ_j D^jD^j + 6D^{ABC}D^{ABC},

is equivalent to

  Tr[(Σ_{j<k}Π_{jk} − 3Π_{123})(C⊗C)] ≥ 0.

*Proof.* Use L_jF = 2Σ_{T∋j}(−1)^{|T|}Π_T and (D^K)² = Tr[Π_K(C⊗C)] for odd K.

**Step 2 (purity form).** Writing P_K = Tr C_K², the same statement reads

  Σ_j P_j − 2Σ_{j<k}P_{jk} + 3P_{123} ≥ 0.

**Step 3 (monogamy form).** Purify C by the logical qubit L. This turns the inequality into one about pure states Ψ on four qubits A, B, C, L:

  Σ_{j∈{A,B,C}} ‖T_{jL}‖² ≤ 3,

where T_{jL} is the 2-qubit correlation matrix of Ψ on sites j and L. The algebra: P_j = ½(1 + a_j) and P_{jL} = ¼(1 + a_j + a_L + a_{jL}) give Q = 3/2 − ½Σ_j a_{jL}.

**Status.** The identity is PROVED (algebra). The inequality itself is NUMERICAL:
- mono4.py finds a maximum of 2.99999999998 over pure 4-qubit states;
- purity.py finds that it holds at rank ≤ 2 for d = 2 and d = 3, holds at rank 3 for d = 2, and fails at rank 3 for d = 3 (−0.44).

Equality holds for |0000⟩, GHZ₄ and Bell_{AL}⊗|00⟩.

A first attempt at a proof was wrong: it treated a_{jL} as the pattern sign s_j s_L, but the correct value on a pattern is (2s_j − 1)(2s_L − 1). So the monogamy inequality is genuinely nontrivial. It is a necessary sub-case of FO♯, and therefore also of G₁.
