# Agent TWB: proofs

These are partial results. **None of them proves the t-weighted component budget for general frames.**

What is proved:
- the budget is admissible: it is at most D_UD_V, so it implies CGSL and AH (Proposition 0);
- GHZ_n passes for every n and every t (Proposition 1);
- an exact reduction: on every frame that is a product across a common cut (core ⊗ spectators), the statement reduces to a two-state inequality SL_t about the spectator pair. SL_t is also necessary (Theorem A);
- SL_t holds:
  - for t ≤ ½, at every m and d (Theorem B);
  - for t ≤ ¾ when the spectator has m ≤ 4d/(d−1) sites (Theorem C). This range of m is sharp at d = 2;
- exact counterexamples (Proposition E):
  - the budget fails for t > √((n)/(2(n−1))) at every n (family F1-W);
  - at n = 3 it fails for t > (√7−1)/2.

  So 3/4 fails for n ≥ 10, and no component-diagonal budget can work for general n above 1/√2;
- for general n, the u = v common-M shadow reduces to a pattern inequality (Proposition F, identity only).

Every step was checked numerically:
- `chk_proofs.py` → `chk_proofs.out`;
- `f1w.py` → `f1w.out`;
- `pf1.py` → `pf1.out`;
- `shadow.py`.

Run them from `lemma/agentTWB/` with `python3 -I <script>`. The tag [..] after a step names the line of `chk_proofs.out` that checks it.

## Conventions (agentAH3 / agentCG3 / agentT23)

**Space and operators.**
- Sites 1..n, each C^d. F_R swaps the two copies on the sites R.
- L_S = Π_{j∈S}(1 − F_j).
- Π_T = Π_{j∈T}P^a_j Π_{j∉T}P^s_j, with P^{s/a} = (1 ± F)/2.

**Sectors and g.**
- For orthonormal 2-frames U = (u₀, u₁) and V = (v₀, v₁): P_S = (U⊗V)†L_S(U⊗V), a 4×4 PSD matrix.
- g(P) = r₂ + r₃ + r₄ − r₁ = inf_{|det M|=1}⟨M|P^Γ|M⟩. It is concave and positively homogeneous, hence superadditive, and g(I₄) = 2.

**Components.**
- (D^K_U)² = 2⟨u₀u₁|Π_K|u₀u₁⟩ for odd K.
- Σ_K (D^K_U)² = D_U² = 1.

**The candidate (t ∈ (0, 1]).**
- Budget: B_t(U, V) := Σ_{K odd} t^{|K|−1} D^K_U D^K_V.
- Weighted sector sum: F(t) := Σ_{S≠∅} t^{|S|−1} g(P_S).
- **CGSL_tw(t):** F(t) ≥ −2B_t.
- **AH_tw(t):** g(Σ_{S≠∅} t^{|S|−1}P_S) ≥ −2B_t. This is the AH form with one shared M.
- **Excess** := −F/2 − B_t. The statement holds iff the excess is ≤ 0.

**Pattern form of the weights.**

  Σ_{Q} t^{|Q|} L_Q = ⊗_j(1 + 2tP^a_j) = Σ_T (1+2t)^{|T|} Π_T.

---

## Proposition 0: admissibility

1. **Budget bound.** B_t ≤ Σ_K D^K_U D^K_V ≤ (Σ_K(D^K_U)²)^{1/2}(Σ_K(D^K_V)²)^{1/2} = D_UD_V, using t ≤ 1 and Cauchy–Schwarz. [B0]
2. **CGSL.** Hence CGSL_tw(t) ⇒ CGSL(t), the version with budget D_UD_V.
3. **AH.** Since g is superadditive and homogeneous, g(Σ_S w_S P_S) ≥ Σ_S w_S g(P_S). So CGSL_tw ⇒ AH_tw ⇒ AH. ∎

## Proposition 1: GHZ_n (any n, any t ∈ [0, 1])

**Setting.** u = v = (|0ⁿ⟩, |1ⁿ⟩).

**Values (agentT23 Proposition 5).**
- F = −2t^{n−1}.
- Every odd K has (D^K)² = 2^{1−n}. Hence

  B_t = 2^{1−n}Σ_{k odd}C(n,k)t^{k−1} = ((1+t)ⁿ − (1−t)ⁿ)/(2ⁿt).

**Claim.** CGSL_tw holds on GHZ_n.

**Proof.** The statement is equivalent to (2t)ⁿ ≤ (1+t)ⁿ − (1−t)ⁿ. This is superadditivity of x ↦ xⁿ on [0,∞): (a+b)ⁿ ≥ aⁿ + bⁿ with a = 1−t and b = 2t. ∎ [GHZ: n = 3..7, three values of t, exact]

The slack at t = 2/3 is 0.83, 0.85, 0.81, 0.74, 0.66 for n = 3..7. It tends to 0 only as t → 1.

---

## Theorem A: spectator reduction (any n, d, t ∈ (0, 1])

**Setting.**
- (U_c, V_c) are orthonormal 2-frames on a set C of sites.
- φ and χ are unit vectors on the disjoint set R of m sites. They may be entangled and may differ.
- U = U_c⊗φ and V = V_c⊗χ.

**Spectator data.**
- c(Q) := ⟨φχ|L_Q|φχ⟩ for Q ⊆ R.
- e := Σ_{∅≠Q⊆R} t^{|Q|}c(Q).
- s_E := ⟨φφ|Π_E|φφ⟩ and s′_E := ⟨χχ|Π_E|χχ⟩.
- B_spec := Σ_{E⊆R} t^{|E|}√(s_E s′_E).

**Claim.**

  F(t) = 2e/t + (1+e)F_c(t),  B_t = B_t^c · B_spec,

and

  F + 2B_t = (1+e)(F_c + 2B^c_t) + 2[e/t − B^c_t(1 + e − B_spec)].

**Consequences.**
- If the core satisfies CGSL_tw(t) and the spectator pair satisfies

  **SL_t:** (1−t)e/t ≥ 1 − B_spec,

  then U, V satisfy CGSL_tw(t). The same holds for AH_tw.
- Conversely, for a one-site core with a = b, the CGSL excess, the AH excess and the SL gap 1 − B_spec − (1−t)e/t are equal. So SL_t is **necessary**.

**Proof.**
1. **Factorisation.** |u_k v_l⟩ = |c_k d_l⟩ ⊗ |φχ⟩ after reordering, and L_S = L_{S∩C} ⊗ L_{S∩R}. So P_S = c(S∩R) · P^c_{S∩C}, with c(Q) ≥ 0 because L_Q ⪰ 0. Also P^c_∅ = I₄, so g(P^c_∅) = 2.
2. **Sector sum.** By homogeneity of g, split the sectors by whether S∩C is empty:
   F = Σ_{Q≠∅}t^{|Q|−1}c(Q)·2 + Σ_Q t^{|Q|}c(Q)·F_c = 2e/t + (1+e)F_c.
   [A: |F − formula| ≤ 5·10⁻⁸, i.e. the round-off of g]
3. **Budget.**
   - u₀⊗u₁ = (c₀c₁)⊗(φφ) after reordering, and Π_K = Π_{K∩C} ⊗ Π_{K∩R}.
   - φ⊗φ is invariant under the total swap of R, and that swap acts on Π_E as (−1)^{|E|}. So s_E = 0 for odd E.
   - Hence (D^K_U)² = (D^{K∩C}_{U_c})² s_{K∩R}. Only K with K∩C odd and K∩R even contribute.
   - Since t^{|K|−1} = t^{|K∩C|−1}t^{|K∩R|}, B_t = B^c_t B_spec. [A: |B − formula| ≤ 10⁻¹⁵]
4. **Identity.** The identity is algebra from steps 2 and 3. [A: |identity| ≤ 5·10⁻⁸]
5. **Sign.**
   - B^c_t ≤ 1 and B_spec ≤ Σ_E√(s_Es′_E) ≤ 1, both by Proposition 0 / Cauchy–Schwarz. [A, SL1]
   - Hence 1 + e − B_spec ≥ 0.
   - So e/t − B^c_t(1+e−B_spec) ≥ e/t − (1+e−B_spec) = (1−t)e/t − (1 − B_spec) ≥ 0 under SL_t.
6. **AH.** Σ_S t^{|S|−1}P_S = (e/t)I₄ + (1+e)Σ_{S′} t^{|S′|−1}P^c_{S′}. Superadditivity then gives g(·) ≥ 2e/t + (1+e)g(P^c_tot), and the same algebra applies. [A: AH-bound slack ≥ 0 up to round-off]
7. **Necessity.**
   - For a = b, P^c_A = 2|ε⟩⟨ε| (the singlet projector). Then P_tot = xI + 2y|ε⟩⟨ε| with x = e/t and y = 1 + e.
   - Its r-values are (x+2y, x, x, x), so g = 2x − 2y. This is the CGSL value.
   - B_t = B_spec because B^c = 1. [A-nec: the three excesses agree to 10⁻⁸] ∎

**Pattern form of SL_t.** Let q_T := ⟨φχ|Π_T|φχ⟩, a probability distribution on subsets of R. The pattern identity gives

  1 + e = Σ_T q_T (1+2t)^{|T|}. [SL1, exact]

So SL_t reads

  Σ_T q_T (1−t)((1+2t)^{|T|} − 1)/t ≥ 1 − Σ_E t^{|E|}√(s_E s′_E).

It involves three pattern distributions:
- q, the cross distribution of φ⊗χ;
- s and s′, the self distributions of φ⊗φ and χ⊗χ, which are supported on even E.

**Special case φ = χ, every t ∈ (0, 1].**
- Here q = s and 1 − B_spec = Σ_E(1 − t^{|E|})s_E.
- Each E carries |E| = k ≥ 2, and

  (1−t)((1+2t)^k − 1)/t ≥ 2k(1−t) ≥ k(1−t) ≥ 1 − t^k.

- So SL_t holds with a factor-2 margin. The only obstruction is the mismatch between φ and χ.

---

## Theorem B: SL_t for t ≤ ½ (every m, every d)

**Proof.**
1. **Purity form.** Π_∅ = 2^{−m}Σ_R F_R, and ⟨φχ|F_R|φχ⟩ = Tr(ρ_Rρ′_R) = ⟨ρ_R, ρ′_R⟩_HS. Hence:
   - s_∅ = 2^{−m}Σ_R‖ρ_R‖²;
   - s′_∅ = 2^{−m}Σ_R‖ρ′_R‖²;
   - q_∅ = 2^{−m}Σ_R⟨ρ_R, ρ′_R⟩.
2. **Cauchy–Schwarz,** used twice (inside each R, then over R):

   q_∅ ≤ √(s_∅ s′_∅) ≤ B_spec. [SL-1/2: max(q_∅ − √(s_∅s′_∅)) = −0.03]

3. **Bounding the deficit.** 1 − B_spec ≤ 1 − q_∅ = Σ_{T≠∅} q_T.
4. **Bounding the left side.** (1−t)((1+2t)^k − 1)/t ≥ 2k(1−t) ≥ 1 for k ≥ 1 when t ≤ ½. So (1−t)e/t ≥ Σ_{T≠∅}q_T. ∎ [SL-1/2: chain violation ≤ 10⁻¹⁵]

**Why the constant stops at ½.** Only the singleton patterns |T| = 1 force the constant ½, through 2(1−t) ≥ 1. The sharper bound √(s_∅s′_∅) ≥ q_∅ + κΣ_j q_{{j}} with any fixed κ > 0 is false for general m: the pair (GHZ_m⁺, GHZ_m⁻) in the X basis forces κ ≤ 1/m (`star.py`, `starinsp.py`).

## Theorem C: SL_t for t ≤ ¾ when m ≤ 4d/(d−1) (all qudit dimensions d)

This is agentT23's Proposition 1 chain with the qudit shift, which extends its range from m ≤ 4 to m ≤ 4d/(d−1).

**Proof.**
1. **Pure-state bound on s_∅.**
   - s_E = 0 for odd E, so every nonempty E carrying weight has |E| ≥ 2.
   - Hence 1 − s_∅ ≤ ½Σ_E|E|s_E = ½Σ_j⟨φφ|P^a_j|φφ⟩ = ¼Σ_j(1 − P_j), where P_j = Trρ_j².
   - So s_∅ ≥ X := 1 − ¼Σ_j(1−P_j), and s′_∅ ≥ Y likewise. [SL-3/4: max(X − s_∅) ≤ 2·10⁻¹⁶, equality on W]
2. **Qudit shift.**
   - Write ρ_j = I/d + Δ_j, so that P_j = 1/d + ‖Δ_j‖².
   - Then X = κ₀ + ¼Σ_j‖Δ_j‖², with κ₀ := 1 − m(d−1)/(4d).
   - For m ≤ 4d/(d−1), κ₀ ≥ 0. Cauchy–Schwarz on the vectors (√κ₀, ½‖Δ_j‖)_j and (√κ₀, ½‖Δ′_j‖)_j gives

     √(XY) ≥ κ₀ + ¼Σ_j‖Δ_j‖‖Δ′_j‖.

3. **Deficit bound.**

   1 − √(XY) ≤ ¼Σ_j[(1−1/d) − ‖Δ_j‖‖Δ′_j‖] ≤ ¼Σ_j[(1−1/d) − ⟨Δ_j,Δ′_j⟩] = ¼Σ_j c_j,

   where c_j := 1 − Trρ_jρ′_j = c({j}). [SL-3/4: max ≤ 0]
4. **Left side.**
   - e/t ≥ Σ_j c_j, because c(Q) ≥ 0. [SL-3/4]
   - So (1−t)e/t ≥ (1−t)Σ_jc_j ≥ ¼Σ_jc_j ≥ 1 − √(s_∅s′_∅) ≥ 1 − B_spec, for t ≤ ¾. ∎

**Sharpness.**
- At d = 2 the range is m ≤ 8.
- F1-W₉ (m = 9) violates SL at t = ¾ (Proposition E). So the range of m is sharp for qubits, and so is the constant ¾ (agentT23's F4).

## Corollary D: CGSL_tw / AH_tw on frames that are a product across a common cut

CGSL_tw(t) and AH_tw(t) hold for U = U_c⊗φ, V = V_c⊗χ whenever both conditions below hold.

**(i) The core satisfies the statement.** This is so in three cases:
- the core has one site (Ptolemy: g ≥ −2 = −2D^AD^A, any d);
- the core has two sites at d ∈ {2, 3}. At n = 2 the t-weighted budget is the sitewise one, and CGSL₂(t) with the sitewise budget is agentT23 Proposition 2, step 3 (P1 at t = 0, GSL′ at t = 1, affine in t);
- the core is GHZ_k (Proposition 1), or any frame already covered. The reduction iterates.

**(ii) The spectator pair satisfies SL_t.** This is so in two cases:
- t ≤ ½, for any spectator;
- t ≤ ¾ (so in particular t = 2/3), when the spectator has at most 8 qubits, or at most 4d/(d−1) qudits.

So, at t = 2/3: every frame of the form (core on ≤ 2 sites) ⊗ (spectator on ≤ 8 qubits) satisfies the t-weighted budget, at any n ≤ 10 (d = 2), in CGSL and AH form. **PROVED.**

---

## Proposition E: exact counterexamples (rule out t near 1 and pin the general-n threshold)

**(E1) F1-W_m.** Take n = m + 1, u_k = |k⟩⊗W_m and v_k = |k⟩⊗|0^m⟩.

Values:
- Because the V-spectator is a product, c(Q) = Pr_W(every site of Q is excited) (inclusion–exclusion). That is 1/m for |Q| = 1 and 0 otherwise. Hence e = t and F = −2t.
- s′ = δ_∅, so only E = ∅ survives in the budget, and B_t = √(s_∅(W_m)).
- ρ_R(W) = (r/m)|W_R⟩⟨W_R| + (1−r/m)|0⟩⟨0|, with r = |R|. Since E r = m/2 and E r² = m(m+1)/4 under the uniform average over R:

  s_∅(W_m) = E_R[(r/m)² + (1−r/m)²] = (m+1)/(2m).

So

  **excess = t − √((m+1)/(2m)).** [f1w.out: direct evaluation n = 3..10 agrees to 10⁻⁶]

Consequences:
- V's only nonzero component is K = {A}. So **every** component-diagonal budget with coefficient ≤ 1 on single-site components gives the same B. These are B_site, B_t, DK and the line budgets.
- Hence every such budget fails at n = m + 1 for t > √((m+1)/(2m)).
- The table of these thresholds is in RESULTS.md. In short, at t = 3/4 every such budget **fails for n ≥ 10** (excess +0.00464 at n = 10), and as n → ∞ the threshold decreases to 1/√2 = 0.7071.
- At t = 2/3 the excess is negative for every m, tending to 2/3 − 1/√2 = −0.040.

**(E2) Deformed F1 at n = 3.** Take u_k = |k⟩|00⟩ and v_k = |k⟩(√(1−x)|00⟩ + √x|11⟩).

Values:
- c_B = c_C = c_BC = x, so e = (2t + t²)x.
- s′_∅ = 1 − x + x².
- excess = 1 − √(1 − x + x²) − (1−t)(2+t)x.
- Its slope at x = 0 is ½ − (1−t)(2+t).

So the statement fails for small x iff t² + t > 3/2, i.e. **t > (√7 − 1)/2 = 0.8229**, for every component-diagonal budget. [pf1.out: closed form = direct evaluation, also with the DK budget]

This is below agentAH3's F1 value √3/2.

---

## Proposition F: the u = v, common diagonal M shadow for general n

**Setting.** Take u = v, with one M = diag(α, β) shared by every sector. So C = αu₀u₀† + βu₁u₁† ⪰ 0, and let p_T := Tr[Π_T(C⊗C)] ≥ 0.

**Identity (PROVED).** Write ℓ_S(C) = Tr[(C⊗C)FL_S] = 2^{|S|}Σ_{T⊇S}(−1)^{|T|}p_T, and use p_K = αβ(D^K)² for odd K. Then

  t·[Σ_{S≠∅}t^{|S|−1}ℓ_S(C) + 2αβB_t] = Σ_T c_t(|T|) p_T,

with c_t(k) = (−1)^k((1+2t)^k − 1) + 2t^k[k odd]. [shadow.py: identity exact to 10⁻¹⁰, n = 3, 4, 5]

**Coefficient values.**
- c_t(1) = 0: the singles cancel exactly.
- c_t(2) = 4t(1+t).
- c_t(3) = −6t(1+t)².
- c_t(even) > 0 and c_t(odd ≥ 3) < 0.

**n = 3 (PROVED).** The inequality is Σ_{jk}p_jk ≥ (3/2)(1+t)p₁₂₃. This follows from the star inequality Σ_{jk}p_jk ≥ 3p₁₂₃ (agentT23 Corollary 4′), since (3/2)(1+t) ≤ 3.

**n = 4, 5 (NUMERICAL).** Σ_T c_t(|T|)p_T ≥ 0 at t = 2/3: the adversarial minimum is 2·10⁻⁹ at n = 4 and 3·10⁻⁸ at n = 5, tight only at product-type frames.

**General n (CONJECTURE).** This needs a multi-site star monogamy for C⊗C pattern weights.
