# Agent O1B: the four-state inequality (O1). Orthogonal-flip lifting, a new class, and what the real-Plücker route gives

**Summary.** (O1) is **not** proved for all quadruples. The new results here hold for **all m, all d ≥ 2**.

- **Theorem M (orthogonal-flip lifting, PROVED).** Call a U-pair (φ′₀, φ′₁) *good* if (Pk), respectively (P1), holds for it
  against **every** V-pair. Then (z₀⊗φ′₀, z₁⊗φ′₁) is again good, whenever z₀ = ⊗_{j∈K}a_j and z₁ = ⊗_{j∈K}b_j are product
  vectors on new sites K with a_j ⊥ b_j at **every** site. The V-pair (χ₀, χ₁) may be entangled across K|R in any way.
- **Corollary M.1 (new classes for (O1), PROVED).** (O1) holds for every quadruple of the following three forms, with χ₀, χ₁
  arbitrary, entangled across every cut:
  1. φ₀ = z₀⊗φ′ and φ₁ = z₁⊗φ′, with φ′ an arbitrary entangled common state on the remaining sites. (Pk) holds, for every
     t ≤ 1/√2.
  2. φ₀ = z₀⊗a and φ₁ = z₁⊗b, with a, b an arbitrary one-site pair. (P1) holds, for t ∈ [½, 1].
  3. φ₀ = z₀ and φ₁ = z₁, a fully orthogonal product pair. (P1) holds, for t ∈ [½, 1].

  The same holds with the roles of U and V exchanged. In frame language these are the AH_tw instances with
  U = (|0⟩z₀, |1⟩z₁) ⊗ φ′, a GHZ-type core times an arbitrary spectator, and V **any** orthogonal-site (O1) frame.
- **Corollary M.2 (PROVED).** (Pk) ⊗ (P1) ⊆ (Pk) across product cuts. So M.1 is closed under tensoring with agentO1's class 𝒫
  (products and anchored quadruples).
- **Framework identities (PROVED, §3).**
  - The partial-transpose form Z = ⟨Ã₀|G^{T₂}|Ã₁⟩, with Ã_k = φ_k⊗χ̄_k, and e_kk = ⟨Ã_k|G^{T₂}|Ã_k⟩ − 1.
  - The multi-site Plücker expansion Z = Σ_C t^{|C|}Y_C. It is a bilinear identity, so it holds for complex qubits too, evaluated
    on (φ̄₀, φ₁, χ₀, χ̄₁).
  - The exact complex obstruction: the U/V wedge bonds of Z are measured by the pattern law of (φ̄₀, φ₁), not by π^U. The two
    coincide for real states only.
- **Refutations (exact, §4).**
  - The real-Plücker split "UV part ≤ budget, complementary part ≤ energies" fails: ψ⁺/Φ⁺ quadruple, gap 1/9, for every
    choice of constants.
  - (O1) at t = 1 already fails on a **half-spectator** quadruple at m = 2, with gap 1 − √3/2. This is consistent with the
    coordinator's t = 1 fact and with agentSLT's sharpness 1/√2.
- **CONJECTURE P (product U-pair).** (Pk) holds whenever φ₀ and φ₁ are both products and χ₀, χ₁ are arbitrary.
  - NUMERICAL: m = 2, 3, 4 at d = 2, m = 2 at d = 3, t = 2/3; m = 3 at t = 1/√2.
  - It fails for t ≥ 0.9, because it contains the half-spectator class.
  - Theorem M proves it whenever every site is "equal" (a_j = b_j) or "orthogonal" (a_j ⊥ b_j), with at most one exceptional
    site if no site is equal.

Checks (run from `lemma/agentO1B/` as `python3 -I <script>`; every number is max(lhs − rhs) over the instances):

| script | output | checks |
|---|---|---|
| `chk_M.py` | `chk_M.out` | Theorem M, steps [MZ] [ME0] [ME1] [MB1] [MB2] [MU] [MZc] [MC1] [MC2], conclusions [PK] [P1] [O1]; Corollary M.2 [TPK] |
| `advM.py` | RESULTS.md §2 | adversarial (L-BFGS) bug check of Corollary M.1, including at t = 1 for the (P1) forms |
| `chk_R.py` | `chk_R.out` | [PT], [PL], [TL], [NU], [REF-Y], [REF-t1] |
| `run3.py` / `blib.py` | RESULTS.md §3 | adversarial tests of the candidate statements (prodphi, real mode, splits) |

---

## 0. Conventions

These are agentO1's (lemma/agentO1/PROOF.md §0).
- G = ⊗_j((1+t) − tF_j) = Σ_E λ^{|E|}Π_E and Â = G − 1.
- Z = ⟨φ₀χ₁|G|φ₁χ₀⟩, e_kl = ⟨φ_kχ_l|Â|φ_kχ_l⟩.
- π^U = law(φ₀⊗φ₁) and π^V = law(χ₀⊗χ₁), where law(x⊗y)_E = ⟨xy|Π_E|xy⟩.
- β = (2t−1)₊ (with 0⁰ = 1), B′_t = Σ_E β^{|E|}√(π^U_Eπ^V_E) ≤ B_t.
- The statements:
  - (O1) t|Z| ≤ tB_t + √(e₀₀e₁₁);
  - (Pk) |Z| ≤ B′_t + √(e₀₀e₁₁)/t;
  - (P1) |Z| ≤ B′_t + √(e₀₀e₁₁).
- Implications: (P1) ⇒ (Pk) ⇒ (O1), for t ≤ 1, since B′_t ≤ B_t.
- **Symmetry.** All three statements are invariant under (φ₀, φ₁, χ₀, χ₁) ↦ (χ₁, χ₀, φ₁, φ₀): swap the two copies, Z ↦ Z,
  e₀₀ ↔ e₁₁, π^U ↔ π^V.

**Fixed-U-pair form.** Put M := Tr₁[(|φ₁⟩⟨φ₀| ⊗ 1)G], an operator on one copy, and D_k := Tr₁[(|φ_k⟩⟨φ_k| ⊗ 1)G].
- Then Z = ⟨χ₁|M|χ₀⟩, e₀₀ = ⟨χ₀|D₀ − 1|χ₀⟩ and e₁₁ = ⟨χ₁|D₁ − 1|χ₁⟩.
- If φ₀, φ₁ are products, then M = ⊗_jM_j with M_j = (1+t)⟨a_j|b_j⟩·1 − t|b_j⟩⟨a_j|, and D₀ = ⊗_j(1 + tP^⊥_{a_j}).
  In particular M_j = −t|b_j⟩⟨a_j| when a_j ⊥ b_j, and M_j = 1 + tP^⊥_{a_j} when a_j = b_j.

**Homogeneous budget.** For a set R of sites, a fixed U-pair (φ′₀, φ′₁) on R with law π′ := law(φ′₀⊗φ′₁), and any two-copy
vector W on R, put

  B′_R[W] := Σ_{E⊆R} β^{|E|} √(π′_E) ‖Π_E W‖.

This is a seminorm in W (a sum of seminorms), with B′_R[ξ₀⊗ξ₁] ≤ ‖ξ₀‖‖ξ₁‖ by Cauchy–Schwarz, since Σπ′ = 1. For unit
ξ's, B′_R[ξ₀⊗ξ₁] is exactly B′_t of the quadruple (φ′₀, φ′₁, ξ₀, ξ₁). Write E′_k(ξ) := ⟨φ′_kξ|Â_R|φ′_kξ⟩ ≥ 0.

**Definition (good U-pair).** For c ∈ {1, 1/t}, the pair (φ′₀, φ′₁) is *c-good at t* if for **all** vectors ξ₀, ξ₁ on R

  |⟨φ′₀ξ₁|G_R|φ′₁ξ₀⟩| ≤ B′_R[ξ₀⊗ξ₁] + c √(E′₀(ξ₀)E′₁(ξ₁)).   (𝔊_c)

Both sides are homogeneous of degree (1, 1) in (ξ₀, ξ₁). So (𝔊_c) is (P1) (c = 1), respectively (Pk) (c = 1/t), for the
quadruples (φ′₀, φ′₁, ξ₀, ξ₁) with ξ's of any norm. For R = ∅ we put H_R = ℂ, G_R = 1, Â_R = 0 and π′ = δ_∅. Then (𝔊_c)
reads |ξ̄₁ξ₀| ≤ |ξ₀ξ₁| and holds trivially.

---

## 1. Theorem M (orthogonal-flip lifting; PROVED for all m, d)

**Statement.** Let R and K be disjoint site sets, and let (φ′₀, φ′₁) be c-good at t on R. For j ∈ K let a_j, b_j ∈ ℂ^d be
unit vectors with a_j ⊥ b_j. Put z₀ = ⊗_{j∈K}a_j, z₁ = ⊗_{j∈K}b_j, φ₀ = z₀⊗φ′₀ and φ₁ = z₁⊗φ′₁. Assume either
- c = 1/t and t ∈ (0, 1], or
- c = 1 and t ∈ [½, 1].

Then (φ₀, φ₁) is c-good at t on K ∪ R. In particular, for all unit χ₀, χ₁ on K ∪ R, the quadruple (φ₀, φ₁, χ₀, χ₁) satisfies
(Pk), respectively (P1), and hence (O1).

**Notation.**
- For x ∈ {0,1}^K let |x⟩_K := ⊗_{j∈K}(a_j if x_j = 0, b_j if x_j = 1). These are orthonormal (not complete if d > 2).
- x̄ := 1 − x and |x| := Σx_j.
- For a vector χ on K ∪ R, put χ(x) := (⟨x|_K ⊗ 1_R)χ, a vector on R.
- ξ₀ := χ₀(0) = ⟨z₀|χ₀⟩ and ξ₁ := χ₁(1) = ⟨z₁|χ₁⟩.
- ω_x := ((1+β)/2)^{|K|−|x|}((1−β)/2)^{|x|}. For t ≥ ½ this is t^{|K|−|x|}(1−t)^{|x|}. For t ≤ ½ it is 2^{−|K|}.
  In both cases ω₀ ≥ t^{|K|} and ω_x ≤ 1.

**Step 1 (cross term) [MZ].** G = G_K ⊗ G_R, and per site j ∈ K, Tr₁[(|b_j⟩⟨a_j| ⊗ 1)g_j] = (1+t)⟨a_j|b_j⟩ − t|b_j⟩⟨a_j|
= −t|b_j⟩⟨a_j|. Hence M = (−t)^{|K|}|z₁⟩⟨z₀| ⊗ M′, with M′ := Tr₁[(|φ′₁⟩⟨φ′₀| ⊗ 1)G_R], and

  Z = (−t)^{|K|} ⟨ξ₁|M′|ξ₀⟩ = (−t)^{|K|} ⟨φ′₀ξ₁|G_R|φ′₁ξ₀⟩.

**Step 2 (energies) [ME0], [ME1].**
- D₀ = ⊗_{j∈K}(1 + tP^⊥_{a_j}) ⊗ D′₀ with D′₀ = 1 + Ê′₀ ⪰ 1.
- On K, D₀ is diagonal in any product basis that contains a_j and b_j at each site. The weight of |x⟩_K is (1+t)^{|x|}.
- Every diagonal block λ_y|y⟩⟨y| ⊗ D′₀ − |y⟩⟨y| ⊗ 1 of D₀ − 1 is ⪰ 0 (λ_y ≥ 1). Dropping all blocks other than y ∈ {0,1}^K gives

  e₀₀ ≥ Σ_{x∈{0,1}^K} A_x,   A_x := (1+t)^{|x|} E′₀(χ₀(x)) + ((1+t)^{|x|} − 1)‖χ₀(x)‖² ≥ 0.

- Likewise, with b_j-adapted weights (the weight of |y⟩_K is (1+t)^{#{j: y_j = 0}}), substituting y = x̄:

  e₁₁ ≥ Σ_x C_x,   C_x := (1+t)^{|x|} E′₁(χ₁(x̄)) + ((1+t)^{|x|} − 1)‖χ₁(x̄)‖².

**Step 3 (budget: the sector lower bound) [MB1], [MB2].**
- π^U_{E′∪E″} = 2^{−|K|}π′_{E″} for E′ ⊆ K and E″ ⊆ R, because law(a_j⊗b_j) = (½, ½) when a_j ⊥ b_j.
- Per site j ∈ K, span{a_jb_j, b_ja_j} ⊂ ℂ^d⊗ℂ^d is F_j-invariant, hence P^{s/a}_j-invariant. So the sector
  S_K := span{|x⟩_K⊗|x̄⟩_K} ⊗ (H_R⊗H_R) is invariant under every Π_E, and ‖Π_E(χ₀⊗χ₁)‖ ≥ ‖Π_E P_{S_K}(χ₀⊗χ₁)‖.
- Also P_{S_K}(χ₀⊗χ₁) = Σ_x |x⟩|x̄⟩ ⊗ χ₀(x)⊗χ₁(x̄), after reordering the copies.
- Per site, P^s|ab⟩ = P^s|ba⟩ = u_s and P^a|ab⟩ = −P^a|ba⟩ = u_a, with ‖u_s‖² = ‖u_a‖² = ½.
  Hence Π^K_{E′}|x⟩|x̄⟩ = (−1)^{|x∩E′|}v_{E′}, with ‖v_{E′}‖² = 2^{−|K|}, and

  √(π^V_{E′∪E″}) ≥ 2^{−|K|/2} ‖Π_{E″} W_{E′}‖,   W_{E′} := Σ_x (−1)^{|x∩E′|} χ₀(x)⊗χ₁(x̄).

- Keep only the patterns E = E′∪E″ with E′ ⊆ K, use β^{|E|} = β^{|E′|}β^{|E″|} and the triangle inequality in E′. Since
  2^{−|K|}Σ_{E′⊆K}β^{|E′|}(−1)^{|x∩E′|} = ω_x, this gives

  B′_t ≥ Σ_{E″} β^{|E″|} √(π′_{E″}) ‖Π_{E″}(Σ_x ω_x χ₀(x)⊗χ₁(x̄))‖ = B′_R[Σ_x ω_x χ₀(x)⊗χ₁(x̄)]        [MB1]
      ≥ ω₀ B′_R[ξ₀⊗ξ₁] − Σ_{x≠0} ω_x ‖χ₀(x)‖ ‖χ₁(x̄)‖.                                         [MB2]

  The second line uses the seminorm property and B′_R[u⊗v] ≤ ‖u‖‖v‖.

**Step 4 (the base) [MU], [MZc].** By hypothesis |⟨φ′₀ξ₁|G_R|φ′₁ξ₀⟩| ≤ B′_R[ξ₀⊗ξ₁] + c√(E′₀(ξ₀)E′₁(ξ₁)). With Step 1:

  |Z| ≤ t^{|K|}B′_R[ξ₀⊗ξ₁] + t^{|K|}c√(A₀C₀),   since A₀ = E′₀(ξ₀) and C₀ = E′₁(ξ₁).

**Step 5 (assembly) [MC1], [MC2].** Use t^{|K|} ≤ ω₀ and [MB2]:

  |Z| ≤ B′_t + Σ_{x≠0} ω_x‖χ₀(x)‖‖χ₁(x̄)‖ + t^{|K|}c√(A₀C₀).

For x ≠ 0, put k = |x| ≥ 1. Then ‖χ₀(x)‖‖χ₁(x̄)‖ ≤ √(A_xC_x)/((1+t)^k − 1).
- **Case c = 1/t.** ω_x ≤ 1 ≤ k ≤ ((1+t)^k − 1)/t (Bernoulli).
- **Case c = 1, t ≥ ½.** ω_x ≤ (1−t) ≤ t ≤ (1+t)^k − 1.

So every term is ≤ c√(A_xC_x), the x = 0 term included (t^{|K|} ≤ 1). Cauchy–Schwarz over x and Step 2 then give

  |Z| ≤ B′_t + c √(Σ_xA_x · Σ_xC_x) ≤ B′_t + c √(e₀₀e₁₁).

Every step is homogeneous of degree (1, 1) in (χ₀, χ₁), so the conclusion is (𝔊_c) on K ∪ R. ∎

[chk_M.out: 3234 instances.
- Configurations: |K| ≤ 4, |R| ≤ 3, d = 2, 3; bases 'none', 'one' and 'eq'.
- χ-families: random; near (φ₀, φ₁) with energies 10⁻⁶ to 10⁻¹; anchored χ₀ = φ₀; crossed χ₀ ≈ φ₁; GHZ-like superpositions of
  φ₀, φ₁; product base; orthogonal base.
- t ∈ {0.3, ½, 2/3, 1/√2}, plus 0.9 and 1 for the c = 1 bases.
- Results: identities [MZ] ≤ 1.5·10⁻¹⁵; inequalities [ME*], [MB*], [MU], [MZc], [MC*] ≤ 2·10⁻¹⁴ (round-off); [PK] ≤ −6.6·10⁻⁷;
  [P1] ≤ −6.6·10⁻⁷.]

**Remarks.**
1. **What makes it work.** In the sector S_K, the zero-energy amplitude χ₀(0)χ₁(1) is isolated. Every other amplitude
   χ₀(x)χ₁(x̄) with x ≠ 0 is **doubly** energetic: χ₀(x) carries |x| excitations relative to z₀, and χ₁(x̄) carries |x|
   relative to z₁. So it is paid by the geometric mean √(e₀₀e₁₁), which is the pairing transfer.
2. **Why the bilinear/sesquilinear problem does not arise.** Z contains only the single K-amplitude ξ₀ = ⟨z₀|χ₀⟩,
   ξ₁ = ⟨z₁|χ₁⟩ (Step 1). The phases of the other x play no role, because they are bounded in modulus.
3. **Tightness.** In the K-sector, Step 3 is an equality at χ₀ = z₀⊗ξ₀, χ₁ = z₁⊗ξ₁ (anchored-type configurations). The class
   contains anchored GHZ (R = ∅, χ_k = z_k), where (P1) is tight (agentO1 Prop A).

### Bases (PROVED)

- **(B0)** R = ∅. Trivially c-good for all c and t.
- **(B1)** |R| = 1, and φ′₀, φ′₁ ∈ ℂ^d arbitrary. These are 1-good for every t ∈ (0, 1]. This is agentO1 Proposition 1 ((P1) at
  m = 1, any d), which is homogeneous in (ξ₀, ξ₁).
- **(B2)** φ′₀ = φ′₁ = φ′, an arbitrary (entangled) unit vector on R. This is (1/t)-good for every t ∈ (0, 1/√2].
  *Proof.* M′ = D′ = 1 + Ê′. agentS1 Theorem 2 in homogeneous form (S1e; agentS1 Thm 4 step 3) gives
  |⟨ξ₁|ξ₀⟩| ≤ √(s_∅(φ′))‖Π_∅(ξ₀⊗ξ₁)‖ + κ√(E′(ξ₀)E′(ξ₁)). Also |⟨ξ₁|Ê′|ξ₀⟩| ≤ √(E′(ξ₀)E′(ξ₁)), since Ê′ ⪰ 0, and κ + 1 = 1/t.
  Finally √(s_∅(φ′))‖Π_∅(ξ₀⊗ξ₁)‖ is the E = ∅ term of B′_R[ξ₀⊗ξ₁], because π′ = s(φ′). ∎ [MU] for base 'eq'.

### Corollary M.1 (new classes; PROVED, all m, d)

For arbitrary unit χ₀, χ₁ (entangled across every cut), and z₀, z₁ fully orthogonal products on K:
1. **φ₀ = z₀⊗φ′, φ₁ = z₁⊗φ′**, with φ′ arbitrary: (Pk), hence (O1), for t ∈ (0, 1/√2]. (Theorem M with B2.)
   - K = ∅ is the half-spectator class, so this strictly extends agentS1 Corollary 2.1.
   - The threshold 1/√2 is sharp (F1-W lies in the class).
2. **φ₀ = z₀⊗a, φ₁ = z₁⊗b**, with (a, b) any one-site pair: (P1) for t ∈ [½, 1], and (Pk), hence (O1), for t ∈ (0, 1].
   (Theorem M with B1.)
3. **φ₀ = z₀, φ₁ = z₁**: (P1) for t ∈ [½, 1] (Theorem M with B0).
   - Example: φ₀ = |0^m⟩, φ₁ = |1^m⟩ with χ₀, χ₁ ∈ {W, Dicke, GHZ±, random}.
   - None of these was covered before. Only χ_k = φ_k (anchored) and products were.
4. All of the above with U ↔ V exchanged, by the symmetry in §0.

**Frame form (agentOVR Prop 5).** With u_k = |k⟩_c⊗φ_k and v_k = |k⟩_c⊗χ_k, item 1 is AH_tw(t) for
U = (|0⟩z₀, |1⟩z₁) ⊗ φ′ (a GHZ-type core on c ∪ K times an arbitrary spectator) and V an **arbitrary** orthogonal-site frame.
The previously proved frame classes do not cover this:
- agentSLT Cor 2 handles GHZ cores only when V is product across the same cut;
- agentS1 Thm 4 needs a one-site core;
- agentOVR Thm 1 needs a common product vector.

### Corollary M.2 ((Pk) ⊗ (P1) ⊆ (Pk); PROVED for t ∈ (0, 1])

Let Q = Q₁⊗Q₂ be a product across a cut (all four states factor), with Q₁ satisfying (Pk) and Q₂ satisfying (P1). By agentO1
Lemma 0, B′ is multiplicative, and with ε_i = √(e^{(i)}₀₀e^{(i)}₁₁) agentO1's (✱) gives ε₁ + ε₂ + ε₁ε₂ ≤ √(e₀₀e₁₁). Then

  |Z| ≤ (B′₁ + ε₁/t)(B′₂ + ε₂) ≤ B′₁B′₂ + ε₁/t + ε₂ + ε₁ε₂/t ≤ B′ + √(e₀₀e₁₁)/t,

using B′_i ≤ 1 and t ≤ 1. ∎ [chk_M [TPK]: 180 instances (M.1 item 1 ⊗ near-equal products), max −2·10⁻⁴]

So M.1 ⊗ 𝒫 satisfies (Pk), hence (O1). Also items 2 and 3 tensored with each other and with 𝒫 satisfy (P1), by agentO1
Theorem T(a).

---

## 2. CONJECTURE P (product U-pair) and the obstruction

**CONJECTURE P.** If φ₀ = ⊗a_j and φ₁ = ⊗b_j, then (Pk) holds for all χ₀, χ₁ and all t ≤ 1/√2.
- **NUMERICAL** (RESULTS.md §3): m = 2, 3, 4 at d = 2 and m = 2 at d = 3, all at t = 2/3; m = 3 at t = 1/√2. Max gaps are
  −2·10⁻⁸ to −5·10⁻⁶.
- **False for t ≥ 0.9.** At m = 2, (Pk) gap +0.034 at t = 0.9 and +0.134 at t = 1. This is forced: the class contains the
  half-spectator class, whose threshold is 1/√2 (agentSLT).
- Theorem M covers the cases a_j ∈ {b_j, b_j^⊥} at every site (item 1), and all-orthogonal plus one free site (item 2).

**Exact reformulation (PROVED; d = 2, a-basis for χ₀, b-basis for χ₁, per-site c_j = |⟨a_j|b_j⟩|, s_j = √(1 − c_j²)).**
Put X := D_a^{1/2}χ₀ and Y := D_b^{1/2}χ₁, so that ‖X‖² = 1 + e₀₀ and ‖Y‖² = 1 + e₁₁. Then Z = ⟨Y|⊗_jν_j|X⟩ with

  ν_j = [[c_j² − ts_j², √(1+t)c_js_j], [−√(1+t)c_js_j, c_j²]].   [chk_R [NU]: 3·10⁻¹⁵]

- Numerically ‖ν_j‖ = 1 exactly in the worst case c_j = 1 (max over c, for t ∈ {½, 2/3, 1/√2, 0.9, 1}).
- But the entrywise modulus |ν_j| has norm up to 1.29.

At c_j ∈ (0, 1) the **singly** energetic amplitudes are coupled to the zero-energy one with weight (1+t)c_js_j:
- χ₀ along a_j with χ₁ along b_j^⊥;
- χ₀ along a_j^⊥ with χ₁ along b_j.

They cannot be paid by √(e₀₀e₁₁), only by the budget. The budget is bilinear in (χ₀, χ₁) while Z is sesquilinear, so the
sector argument of Theorem M (which isolates one amplitude) does not apply. Linearly decomposing b_j = c_ja_j + s_ja_j^⊥ into
Theorem-M pieces fails: the per-site budget test needs c + s/√2 ≤ √((1+c²)/2), which is false at c = 0.9.

---

## 3. Framework identities (PROVED; chk_R)

1. **[PT] Partial-transpose form (any d, complex).** With Ã_k := φ_k⊗χ̄_k and H := G^{T₂} = ⊗_j((1+t) − t d|Φ⁺⟩⟨Φ⁺|_j):

   Z = ⟨Ã₀|H|Ã₁⟩ and e_kk = ⟨Ã_k|H|Ã_k⟩ − 1.

   Proof: ⟨a f|O|b c⟩ = ⟨a c̄|O^{T₂}|b f̄⟩, and F^{T₂} = d|Φ⁺⟩⟨Φ⁺|.
   - For d = 2, H ≻ 0, with eigenvalue 1−t on Φ⁺ and 1+t elsewhere. So (O1) asks for a gain over Cauchy–Schwarz in the
     H-inner product between two copy-product vectors. [3·10⁻¹⁶]
2. **[PL] Multi-site Plücker expansion (qubits).** For x, y, z, w ∈ ℂ², with W = [[0, −1], [1, 0]] and bilinear contractions:

   (1+t)(x·y)(w·z) − t(x·z)(w·y) = (x·y)(z·w) − t(xᵀWy)(zᵀWw) + t(xᵀWz)(yᵀWw).

   Applied site by site to (φ̄₀, φ₁, χ₀, χ̄₁):

   Z = Σ_{C} t^{|C|} Y_C,   Y_C = Σ_{E⊆C^c}(−t)^{|E|} Net(C, E),

   where Net is the 4-cycle with complementary W-bonds on C, U/V W-bonds on E, and U/V δ-bonds elsewhere. [2.6·10⁻¹⁶]
3. **[TL] The complex obstruction, exactly.** Cutting Net(C, E) along its bonds gives pieces whose norms are pattern data of
   the pairs (φ̄₀, φ₁), (χ₀, χ̄₁), (φ̄₀, χ₀) and (φ₁, χ̄₁).
   - For real states these are π^U, π^V and the sector energies ℓ⁰_C, ℓ¹_C.
   - For complex states the U/V pieces are governed by law(φ̄₀⊗φ₁) ≠ π^U. chk_R prints a complex m = 2 example; the real
     difference is 0.
   - So any proof that cuts the Plücker network yields (O1) with the **transposed** budget B̂ (built from law(φ̄₀, φ₁) and
     law(χ₀, χ̄₁)), not with B. This is the precise form of the "complex break" in the brief.
   - Equivalently, in sesquilinear terms π^V_E is an indefinite quadratic form in the operator |χ₀⟩⟨χ₁|, nonnegative only on
     rank-one operators. In bilinear terms it is a PSD form in χ₀⊗χ₁. Z is linear in |χ₀⟩⟨χ₁|.

---

## 4. Refuted (exact)

- **[REF-Y] Plücker split.** "|Y_∅| ≤ B′ + c√(e₀₀e₁₁) and |Σ_{C≠∅}t^{|C|}Y_C| ≤ (1/t − c)√(e₀₀e₁₁)" is REFUTED for every c.
  - Instance: m = 2, real, φ₀ = φ₁ = Ψ⁺ = (|01⟩+|10⟩)/√2, χ₀ = χ₁ = Φ⁺ = (|00⟩+|11⟩)/√2, t = 2/3.
  - Values: Z = 5/3, Y_∅ = 5/9, Σ_{C≠∅}t^{|C|}Y_C = 10/9, e₀₀ = e₁₁ = 2/3, B′ = 7/9.
  - The complementary part alone exceeds the whole energy allowance: 10/9 > (2/3)/t = 1. So the UV and complementary parts of
    the real-Plücker expansion cannot be budgeted separately, even on a half-spectator quadruple.
  - Adversarially, the complementary part has |Σ_{C≠∅}…| − √(e₀₀e₁₁) up to +0.444 (RESULTS.md §3).
- **[REF-t1] (O1) at t = 1.** φ₀ = φ₁ = |00⟩, χ₀ = χ₁ = Φ⁺ gives (O1) gap 1 − √(3/4) = +0.134 at t = 1, and +0.118 at
  t = 0.99. This is a half-spectator quadruple: at t = 1, κ = 0, so (O1) reduces to B ≥ 1, which fails for every entangled
  half-spectator V.
  - So any all-t mechanism must fail. This is consistent with the coordinator's m = 2 counterexample at t = 1 (reproduced in
    `cx_t1.py`: +3.5·10⁻³) and with agentSLT's threshold 1/√2.
  - Theorem M is not affected: its c = 1 forms (items 2 and 3) do not contain entangled half-spectators, and the c = 1/t form
    uses agentS1 only at t ≤ 1/√2.

---

## 5. What is proved for all m, and the single remaining gap

**PROVED (all m, d):**
- Theorem M: good U-pairs stay good under orthogonal product flips, against arbitrary entangled V.
- Corollary M.1:
  - (O1), via (Pk), for φ_k = z_k⊗φ′ (t ≤ 1/√2);
  - (P1) for φ_k = z_k⊗a_k-type pairs (t ∈ [½, 1]) and for fully orthogonal product pairs (t ∈ [½, 1]);
  - V arbitrary in all cases, and likewise with U ↔ V.
- Corollary M.2: closure under ⊗ with 𝒫.
- The identities [PT], [PL], [TL].

**Single remaining gap.** (O1) for quadruples in which **neither** the U-pair nor the V-pair is of the form "common state up
to an orthogonal product flip". The smallest instance not covered by any proved class is the product U-pair with intermediate
overlaps 0 < |⟨a_j|b_j⟩| < 1 at two or more sites, with V entangled (CONJECTURE P, NUMERICAL m ≤ 4).

There, Z couples the zero-energy amplitude to singly-energetic ones with weight (1+t)c_js_j. A proof must pay these from the
budget coherently, despite Z being sesquilinear and B′ bilinear in (χ₀, χ₁). That is the same complex/bilinear mismatch that
blocks the real-Plücker route (§3.3).
