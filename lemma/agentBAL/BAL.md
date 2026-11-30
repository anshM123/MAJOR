# Agent BAL: retention of balancing maps, and whether 2/3 can be beaten

Nothing is committed. The repo and the other agents' folders were read only. The user's notes (TWO_THIRDS_AND_FRAME,
COLLAPSE_AND_HYBRID, STRONGLY_BALANCED), agentIND/IND.md and agentRI/HYBRID.md are taken as true.

Labels: **[proved]** (argument given here, from the user's Steps A–C where cited); **[exact]** (identity checked in
floating point to ≤ 1e−12); **[numerical]**; **[conjecture]**.

Notation:
- ratio(C) = q_N(C)/‖C‖²_F = E[(−½)^K], where K is the Ω-click count of vec C/‖C‖.
- μ(C) = E[K]/N is the mean click fraction, so μ = (1/3N) Σ_s ‖Tr_s C‖²/‖C‖².
- ℓ = inf ratio over all n and all rank ≤ 2 operators (−½ ≤ ℓ ≤ 0).
- a, b, c = 11/12, −1/12, 2/3 are the repo's flag constants.

---

## 0. Verdict

1. **The 2/3 is a positivity (PSD) barrier, not a balancing barrier [proved].**
   - Every PSD operator has per-site click probability ≥ 1/9 (Lemma P).
   - So every family of rank-≤2 PSD operators has ratio in [(2/3)ℓ − o(1), 2/3 + o(1)], balanced or not, and in
     particular every family of rank-two projectors (Theorem P).
   - Balance is only the equality case μ = 1/9.
   - The 2/3 is therefore lost at the step C → projector (Prop 4′ dilation, which keeps ≤ ½), not at balancing.
2. **"Beating 2/3" is logically equivalent to ℓ = 0 [proved, Prop L].**
   - If ℓ < 0, no construction of any kind lands in rank-≤2 PSD operators with ratio ≤ (2/3 + η)ℓ for large N.
   - If ℓ = 0, the products P ⊗ g₂^{⊗j} do it trivially.
   - The same holds for "retention > W_G" (RI's H1 gives r ≥ W_G·ℓ − o(1) for every rank-two Π) and for RI's H5,
     whose hypothesis class is empty when ℓ < 0.
   - So Route 3 is a restatement, not a reduction. A construction can only succeed as a proof by contradiction that
     uses the assumed near-minimiser's structure non-affinely.
3. **No-go for the natural class [proved].**
   - **NG1, affine transfer.** Every map with a two-sided transfer law |ratio(ΦC) − ρ·ratio(C)| ≤ ε, on a domain
     containing a click-free input (ratio 1), has ρ ≤ 2/3 + ε + o(1). It also has ρ ≤ 11/12 + ε at every finite size.
     This covers R, B, B_sync, GHZ or repetition padding, the products, and any exact "logical Werner" block encoding.
   - **NG2, click-free flag dilations.** At most 3 mutually click-free flags exist. Every such dilation obeys
     ratio(Π) ≥ (2/3)ℓ − 3·2^{−k}. This is exact at finite size.
   - **NG3, block encodings.**
     - The logical traceless eigenvalue is ≤ 11/12 at every block size, ≤ 0.896 once b ≥ 3 (b = 2 is impossible), and
       ≤ 2/3 + o(1) for large blocks.
     - A Werner-shaped logical map needs a strongly balanced rank-3 code projector with q < 0.
     - None was found: every explicit code tested, and about 1,570 random qutrit stabilizer codes with b ≤ 7, have a
       positive-definite logical matrix. So these encodings make every input positive.
4. **Equality structure [proved].** A balanced family with ratio → (2/3)ℓ (ℓ < 0) must have:
   - click law K/N ⇒ (2/3)δ₀ + (1/3)δ_{1/3};
   - mean partial-trace profile avg_{|J|=j} ‖Tr_J Π‖²/‖Π‖² → 1/3 for every fixed j (the GHZ profile).

   This is GHZ padding's law exactly. No construction can move mass "beyond" 1/3, because density > 1/3 is
   forbidden uniformly (Step B).

---

## 1. Retention ledger of the existing constructions (Task 1)

Retention means ratio(output)/ratio(input) on negative inputs. "Loss" says where the factor goes.

| construction | exact transfer law | retention | where the loss is |
|---|---|---|---|
| Prop 4′ dilation C → projector (flags \|0^k⟩, \|1^k⟩) | ratio(Π) = ratio(C)·‖C‖²/(4σ₁²) + O(m^k) | ∈ [¼, ½] | **Branch count.** A 2-symbol click-free dilation: the off-diagonal fraction is 2Tr(G₀G₁)/2 ≤ ½ (NG2 with m = 2), and the singular-value spread costs the rest. The flag coefficient for off-diagonal blocks is exactly 1. |
| Theorem R (realification) | ½[a^r q + b^r Re b(C, C̄) + c^r q(T)] | ½·a^r | **Both.** ½ from 2 branches with diagonal-type flags (only diagonals survive), and a^r from the flag coefficient. Since r ≈ log(32/δ)/log(11/8), a^r ≈ (δ/32)^{0.273}, a power-law loss. |
| Theorem B (independent twirl) | a_*^{mℓ}/g₀ | 12^{−N}·a^{mℓ} | Branch count 12^N, exponential. |
| Theorem B_sync | (a^{15ℓ}/144)[12q + …] | a^{15ℓ}/12 | **1/12 from branch count** (12 diagonal blocks of weight 1/12; the off-diagonal R_jCR_k^T blocks carry 11/12 of the norm and are suppressed by (c/a)^{8ℓ}). **a^{15ℓ} from flags**: 8ℓ log(11/8) ≥ log(1/ε) forces a^{15ℓ} = ε^{(15/8)θ} with θ = log(12/11)/log(11/8) = 0.2732, so ε^{0.512}. |
| Full chain (dilation + R + B_sync), `chain.log` | q/2 ≤ −a^{15ℓ+r}δ/768 | 3.7e−7 (δ = 0.1); 8e−9 (δ = 1e−3); 6e−12 (δ = 1e−6) | The final margin is ≈ δ^{1.93}·const asymptotically (exponent 1 + θ + (15/8)θ(1+θ) = 1.926). [numerical evaluation of the repo's constraints] |
| GHZ padding P ⊗ g_r g_r* (P balanced) | ratio × [(2/3)(1 + (−½)^r) + 2^{−r}/3] | → 2/3 (r even: 11/12, 0.729, 0.682, 0.671 at r = 2, 4, 6, 8) | **Branch count only.** 3 click-free symbols; 6 of the 9 blocks \|a^r⟩⟨b^r\| (a ≠ b) have flag coefficient exactly 1. The 3 diagonal blocks have coefficient 2^{−r}. The flag coefficients cost nothing. |
| P ⊗ g₂^{⊗j} | (11/12)^j | (11/12)^j → 0 | **Flag coefficient only** (one branch, a = 11/12 per pair). |

Two kinds of flag:
- **Diagonal-type** flags (h₀, h₁, f, g, which are maximally entangled): keep the diagonal blocks with coefficient a < 1
  per pair and suppress the transitions by (c/a) per pair. The suppression needed makes the loss a power of the error,
  so a power of δ.
  - c ≥ 2^{−m} > 0 always, because rank-one q ≥ 2^{−m}‖·‖² (Song–Chen). So transitions can never be killed exactly.
  - Some power-law loss θ > 0 is forced for every product-flag synchronous twirl with per-position constants.
- **Click-free** flags (repetition, GHZ): keep the off-diagonal blocks with coefficient exactly 1, but there are at most
  three symbols, hence the 2/3 (Lemma CF).

---

## 2. The intrinsic barrier (Task 2b–c)

**Lemma P (PSD clicks) [proved; numerical check `checks.log`: min 0.1209 ≥ 1/9 over 200 random PSD rank-2, n = 3].**
- Statement: for PSD C = Σσ_i|u_i⟩⟨u_i| and every site s, ‖Tr_s C‖² ≥ ‖C‖²/3, so the click probability at s is ≥ 1/9.
- Equality holds iff ρ_s^{ii} = I/3 and ρ_s^{ik} = 0 for i ≠ k (strong balance at s), with
  ρ_s^{ik} = Tr_{s^c}|u_i⟩⟨u_k|.
- Proof. ‖Tr_sC‖² = Σ_{ik}σ_iσ_k‖ρ_s^{ik}‖² ≥ Σ_iσ_i²‖ρ_s^{ii}‖² ≥ Σσ_i²/3. All terms are ≥ 0, and a trace-one 3×3 PSD
  matrix has purity ≥ 1/3. ∎
- Non-PSD operators can have zero clicks, for example |0⟩⟨1| ⊗ X.

**Theorem P (click-fraction window) [proved from the user's Steps A–C].**
- Statement: for rank-≤2 C_N on N → ∞ sites with μ(C_N) → μ,

      (1 − 3μ)ℓ − o(1) ≤ ratio(C_N) ≤ 1 − 3μ + o(1),   with o(1) uniform.

- Proof of the upper bound.
  - Let τ_c = sup Pr(K/N > c), which → 0 for c > 1/3 (Step B; uniform because ‖Tr_J C‖² ≤ ‖C‖₁² ≤ 2‖C‖²).
  - Let p = Pr(K ≤ δN). Then μ ≤ δp + c(1 − p) + τ_c, so p ≤ (c − μ + τ_c)/(c − δ).
  - ratio ≤ p + 2^{−δN−1}. Let c ↓ 1/3 and δ → 0 with δN → ∞.
- Proof of the lower bound. This is Step A with Step C, with 1/9 replaced by μ: E a_r ≤ 1 − (μ − τ_c)(1 − a_r(cN))/c + τ_c,
  using convexity of a_r in K. ∎
- **Corollary P.** Every rank-≤2 PSD family, and so every rank-two projector family (balanced or not), has
  ratio ∈ [(2/3)ℓ − o, 2/3 + o]. GHZ g_N with N even attains the top. ∎
- **Finite-size top [proved].** If μ ≥ 1/9 then Pr(K ≥ 1) ≥ E K/N ≥ 1/9 and (−½)^K ≤ ¼ for K ≥ 1. So
  ratio ≤ 1 − ¾·(1/9) = 11/12 at every N, with equality at g₂.
- **Corollary N (near-minimisers are click-sparse) [proved].** If ℓ < 0 and ratio(C_N) → ℓ with N → ∞, then μ → 0.
  Tensoring with |0⟩⟨1| keeps the ratio and sends μ → 0, so this is the generic shape.
  - So a construction must map a μ ≈ 0 input, whose window is [ℓ, 1], to a μ ≥ 1/9 output, whose window is
    [(2/3)ℓ, 2/3]. Both ends of the window shrink by the same factor 1 − 3μ.

**Prop L (logical status) [proved].**
- (a) If ℓ < 0, then for every η > 0 and all large N, every rank-≤2 PSD Π has ratio ≥ (2/3)ℓ − o(1) > (2/3 + η)ℓ.
- (b) If ℓ = 0, P ⊗ g₂^{⊗j} has ratio → 0 ≤ (2/3 + η)ℓ + o(1).
- So the Route-3 hypothesis ⇔ ℓ = 0.
- **Same for RI's H1/H5.**
  - H1 gives r ≥ W_G·ℓ − o(1), so retention r/ℓ ≤ W_G + o(1) whenever ℓ < 0.
  - With absolute branch weights, W_G ≤ W_G + W_D = E_{k′}E[a_{k′}(K)] ≤ 2/3 + o(1) (Step C, k → ∞, k = o(N)). This
    holds for every PSD rank-two family [proved]. It sharpens HYBRID's 5/6, which counted W_G + W_D ≈ 1; but the
    no-click-on-S mass is itself ≤ 2/3 + o(1).
  - Near-extremal Π (r ≤ (2/3 + η₀)ℓ) would need W_G ≥ 2/3 + η₀ − o(1). That is impossible, so H5's hypothesis class
    is empty when ℓ < 0, and H5 is vacuous rather than false.
- **Finite-size caveat [exact].** The retention can exceed the plain no-click weight W₀ = Pr(K_pad = 0) at finite
  size, because even click counts enter with + sign. Examples:
  - g₂: 11/12 > W₀ = 8/9;
  - g₂^{⊗j}: (11/12)^j > (8/9)^j;
  - g_r (r = 4, 6, 8): 0.729 < 0.741, 0.682 < 0.697, 0.671 < 0.680.

  None of this survives N → ∞ (Corollary P).

**Equality characterisation (Task 2c) [proved].**
- Let Π_N be balanced (or PSD with μ → 1/9) with ratio ≤ (2/3)ℓ + o(1), and ℓ < 0. Then:
  - (i) Step A forces E a_r(K) ≥ 2/3 − o(1) for r → ∞, r/N → 0.
  - (ii) With ν a limit law of K/N: supp ν ⊂ [0, 1/3] (Step B), ∫x dν = 1/9, and ν{0} ≥ 2/3 by (i). Since
    1/9 ≤ (1/3)(1 − ν{0}), we get ν = (2/3)δ₀ + (1/3)δ_{1/3}.
  - (iii) Hence E[C(K,j)]/C(N,j) → (1/3)3^{−j}, i.e. avg_{|J|=j}‖Tr_JΠ‖²/‖Π‖² → 1/3 for every fixed j. All small
    partial traces keep a third of the norm: the GHZ profile.
  - (iv) The no-click mass of 2/3 has conditional ratio → ℓ (its residuals are near-minimisers).
- So "putting click mass near 1/3" is necessary even to reach 2/3. Mass cannot go beyond 1/3, and there is no other
  tail to exploit: the GHZ law is the unique extremal law.
- **[conjecture]** The density-1/3 third consists of residuals that are locally pure on most sites, i.e. ‖Tr_sC_y‖ ≈ ‖C_y‖,
  like the diagonal GHZ blocks |a^r⟩⟨a^r|.

---

## 3. No-go theorems (Task 3)

**NG1 (affine transfer) [proved].**
- Setting: maps Φ_N from rank-≤2 operators to rank-≤2 operators on N sites with μ(Φ_N C) ≥ 1/9 (PSD, or strongly
  balanced range and co-range; for the latter μ = 1/9 exactly, by the cross-marginal formula). Suppose
  |ratio(Φ_N C) − ρ_N·ratio(C)| ≤ ε_N for all C in a domain that contains a click-free input. Then:
  - ρ_N ≤ 2/3 + ε_N + o(1);
  - ρ_N ≤ 11/12 + ε_N at every N.
- Proof. Evaluate at the click-free input, whose ratio is 1, and use Corollary P or the finite-size top. ∎
- If the domain only has sup ratio M_in < 1 (for example, projectors only), the bound is ρ ≤ (2/3 + ε)/M_in.
- Scope: R, B, B_sync, GHZ padding, P ⊗ g₂^{⊗j}, realification, and any exact logical-Werner block encoding
  (ρ = λ₀^n) all have this form.
- A one-sided law (only on negative inputs) cannot be refuted without deciding ℓ. For GHZ padding, one-sided
  retention ρ > 2/3 is equivalent to ℓ ≥ −ε/(ρ − 2/3).

**Lemma CF (click-free flags) [proved].**
- Statement: let F₁..F_m be unit vectors on k sites with one-site reduced states ρ_s^a, and weights w_a ≥ 0 with
  Σw_a = 1. Then at every site

      Σ_{a≠b} w_a w_b Tr(ρ_s^a ρ_s^b) ≥ 1/3 − Σ_a w_a².

- Note ‖Tr_s|F_a⟩⟨F_b|‖² = Tr(ρ_s^aρ_s^b). So exact click-freeness (Tr_s|F_a⟩⟨F_b| = 0 for all s and all a ≠ b) gives
  Σw_a² ≥ 1/3 for every weight vector, hence m ≤ 3.
- Proof. ‖Σw_aρ_a‖² ≥ 1/3 and Tr ρ_a² ≤ 1. ∎
- This is the local origin of 2/3 = 1 − 1/d. The qubit analogue would be ½.

**NG2 (click-free flag dilations, finite size) [proved; identity exact, `checks.log`].**
- Setting: Π = Σ_{a,b} L_aL_b† ⊗ |a^k⟩⟨b^k| with Σ_a L_a†L_a = I₂ and G_a = L_a†L_a.
- Identity:

      q(Π) = Σ_{a≠b} q(L_aL_b†) + Σ_{a,c} b(L_aL_a†, L_cL_c†)·[2^{−k}δ_{ac} + (−½)^k(1−δ_{ac})].

- The off-diagonal blocks carry norm fraction 1 − ΣTrG_a²/2 ≤ 1 − 1/m ≤ 2/3, using TrG_a² ≥ (TrG_a)²/2 and
  Σ TrG_a = 2. Each block has q ≥ ℓ‖·‖². Hence

      ratio(Π) ≥ (2/3)ℓ − 3·2^{−k}   (no asymptotics).

- Prop 4′ is the case m = 2, which gives ≤ ½.
- A 3-branch dilation reaching exactly 2/3 would need three frames L_a whose six products are all near-minimisers.
  - Example: C = R·P with R a product unitary of order 3 and P a projector.
  - Even then it only reaches 2/3 and never beats it.
- Numerically, the off-diagonal norm share of random 3-branch frames is 0.59–0.65.

**NG3 (logical Werner block encodings) [proved / exact / numerical as marked].**
- Setting: E: ℂ³ → (ℂ³)^{⊗b} with strongly balanced range; logical matrix G_{XY} = ⟨EXE†, M^{⊗b}(EYE†)⟩. Then
  q(E^{⊗n}CE^{†⊗n}) = ⟨C, G^{⊗n}C⟩.
- (i) [proved] ⟨X, GX⟩/‖X‖² = ratio(EXE†) for rank-≤2 X.
  - This is ≤ 11/12 at every b, and ≤ 2/3 + o(1) as b → ∞.
  - Via the LP max E(−½)^K subject to E K = b/9, it is ≤ 0.896 for b ≥ 3 (≤ 7/8 at b = 3).
- (ii) [proved] b = 2 is impossible: no 2-dimensional subspace of ℂ³⊗ℂ³ is strongly balanced.
  - Complex case: one would need U₀†U₁ = 0 for unitaries.
  - Real case: U₁ would be antisymmetric orthogonal in odd dimension, so det = 0.
- (iii) [proved] An exact Werner-shaped G = λ₀W gives retention λ₀^n ≤ 0.896^n on n-site inputs, which is < 2/3 for n ≥ 4.
  It also requires λ_I = q_b(P_code)/3 = −λ₀/2 < 0, i.e. a strongly balanced rank-3 code projector with q < 0.
- (iv) [exact] Stabilizer formula: M^{⊗b}h = (−½)^{b−wt h}h on Weyl operators, so G is diagonal in the logical Weyl
  basis with λ_a = 3^{1−b} Σ_{h∈S·X̄_a} (−½)^{b−wt h}.
  - λ_I is the expectation over the reversed stabilizer weight distribution.
  - This reproduces the direct computations below.
- (v) [exact, `codes40.log`] The coordinator's codes (convention W(a,b) = ω^{ab}Z^bX^a; all strongly balanced):

  | code | traceless eig | identity eig | min eig of G | Werner needs | encoded \|0⟩⟨1\| click law P(K=0..) |
  |---|---|---|---|---|---|
  | [[3,1,2]]₃ (real) | ½ (×8) | 7/8 | ½ | −¼ | 2/3, 1/3 |
  | ((3,2,2))₃ (real, qubit) | ½ | ¾ | ½ | — | 2/3, 1/3 |
  | [[5,1,3]]₃ | 4/9 (×8) | 71/288 = 0.2465 | 0.2465 | −2/9 | 0.568, 0.309, 0.123 |
  | [[7,1,3]]₃ | 0.2639 (×8) | 0.2352 | 0.2352 | −0.132 | 0.434, 0.398, 0.132, … |

  - All four are exactly covariant: G = λ₀·M_{s′} with s′ < 0, i.e. a positive-definite logical form, not Werner.
- (vi) [numerical, `stabscan2.log`] Over about 1,570 random strongly balanced qutrit stabilizer codes (b = 3..7):
  - λ_I > 0 in every case;
  - the minimum of λ_I/mean λ_tl is 1.75, 1.14, 0.55, 0.73, 0.57 for b = 3..7;
  - the largest traceless eigenvalue seen is 0.833 (b = 4).
- (vii) [exact, `encode_test.log`] Encoded test inputs:
  - The odd-GHZ zero (ratio 0, n = 3) goes to 0.246, 0.054 and 0.016. A zero is lifted to a positive value, so
    retention is meaningless.
  - The IND M = 5 minimiser (0.3169) goes to 0.048, 0.013 and 0.0012 (retention 0.15, 0.042, 0.004), against the GHZ
    baseline (2/3)·0.3169 = 0.211.
  - |0⟩⟨1|^{⊗3} goes to 1/8, 0.088 and 0.018.
- (viii) [exact] AME(4,3) used as a padding state has ratio 19/48 = 0.396 and W₀ = 16/27. GHZ₄ has 0.729. Higher
  uniformity adds clicks, so it is worse. GHZ is the optimal padding in the limit (Corollary P).

**W_G alongside retention** (W_G is the asymptotic low-density weight, the N → ∞ limit of Pr(K_pad/N ≈ 0)):

| construction | retention | W_G | comment |
|---|---|---|---|
| GHZ padding, r → ∞ | 2/3 | 2/3 | equality |
| 3-branch click-free dilation | ≤ 2/3 | = off-diagonal share ≤ 2/3 | equality class (NG2) |
| Prop 4′ dilation | ≤ ½ | ½ (σ₁ = σ₂) | equality class |
| g₂^{⊗j}, B_sync, R (flags → ∞) | → 0 | → 0 (flags dense at 1/9) | |
| block encodings, n → ∞ | ≤ 0 (outputs positive) | → 0 (law of large numbers per block) | |

- No construction has retention > W_G asymptotically. This is forced by H1 if ℓ < 0.

---

## 4. What a successful argument would have to look like

- It must be non-affine (NG1), not a click-free flag dilation of rank-≤2 blocks (NG2), and not a per-site encoding
  (NG3).
- Its output must be GHZ-like (§2 equality law). It can only "beat" 2/3 by contradiction, i.e. it is a positivity
  proof.
- A cleaner use of these facts is a **rigidity target [conjecture]:** if ℓ < 0, then β_∞ = (2/3)ℓ_* for some ℓ_*.
  Separately, the two sub-questions below are well posed and not covered by the no-gos.
  - **(Q1) PSD → balanced.** Is liminf β_N equal to ℓ₊ := liminf of the minimum over all rank-two projectors?
    NG1 does not forbid near-lossless balancing of PSD inputs, because that domain also tops out at 2/3.
  - **(Q2) C → PSD.** Is ℓ₊ = (2/3)ℓ? A 3-frame "triangle" structure of near-minimisers would give it via NG2.
    Known: (2/3)ℓ ≤ ℓ₊ ≤ ¼ℓ, and ℓ₊ ≤ ½ℓ_{σ₁=σ₂}.
  - Neither closes EP, but together they would pin β_∞ = (2/3)ℓ exactly.

## 5. Files (this folder)

- `ballib.py`: q via M_s^{⊗n}, click laws by interpolation, balance defect.
- `codes.py`, `codes40.py` (`codes40.log`): the codes and their logical matrices G.
- `stabscan.py`, `stabscan2.py` (`stabscan2.log`): the random stabilizer scan, using the coset formula.
- `encode_test.py` (`encode_test.log`): encoded inputs.
- `checks.py` (`checks.log`): GHZ laws, flag constants, PSD click bound, the NG2 identity.
- `chain.log`: B_sync chain retention against δ.
- `Gs.npy`: the logical matrices.
