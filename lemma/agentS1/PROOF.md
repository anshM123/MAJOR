# Agent S1: the three-state spectator inequality (S1) for all m, and AH_tw on one-sided product frames

**What is proved here, for all m (spectator size), all local dimensions d ≥ 2 and all t ∈ (0, 1/√2], so at t = 2/3:**

- **Theorem 2 (S1⁺).** For all unit φ, χ₀, χ₁ on m sites:
  |⟨χ₀|χ₁⟩| ≤ √(s_∅ν_∅) + (κ/2)(√(e₀e₁) + Re ŵ) ≤ B_ν + κ√(e(φ,χ₀)e(φ,χ₁)).
  This is (S1), proved for every m. The energies keep their full (linear-in-pattern-size) growth.
  The proof is short: it applies agentSLT's Theorem 1 to the **superposition** αχ₀ + βχ₁, and does not use the
  separate purity bounds whose combination (S30) agentOVR refuted.
- **Corollary 2.1.** AH_tw(t) holds on every half-spectator frame (u_k = |k⟩φ, v_k = |k⟩χ_k) at every n. The
  threshold t ≤ 1/√2 is sharp.
- **Theorem 4 (one-sided product frames).** AH_tw(t) holds on every frame with U = (a₀⊗φ, a₁⊗φ), where a₀ ⊥ a₁
  live on **one** site c, and V is an **arbitrary** orthonormal 2-frame on all n sites. The same holds with U and V
  exchanged. In fact the single budget term K = {c} suffices: g(A) ≥ −2t√(σ^U_{c}σ^V_{c}). This contains the
  half-spectator frames, every product-cut frame with a one-site core (agentSLT Cor. 2), and F1-W.
- **Theorem 3 (four-state, pairing-averaged).**
  |⟨φ₀|φ₁⟩⟨χ₀|χ₁⟩| ≤ B_t + (κ/2)(√(e₀₀e₁₁) + √(e₀₁e₁₀)). The four-state inequality (O1) is **not** proved;
  Remark 3.1 explains why this method yields only the pairing average.

Every step is checked numerically. Run the checks from `lemma/agentS1/` as `python3 -I <script>`:

| script | output | what it checks |
|---|---|---|
| `chk_s1.py` | `chk_s1.out` | Theorem 2, steps [P2]–[P6], (S1), sharpness [SH], cx_S30_m4 [CX], half-spectator AH [AH], refutations [REF] |
| `chk_ah1.py` | `chk_ah1.out` | Theorem 4, steps [T4id]–[T4d], [T4]; Theorem 3 [T3] |

Adversarial searches (`adv.py`, `ahs.py`, statements in `stmts.py`) are logged in RESULTS.md and `batch*.out`.
The tag [..] after a step names the line of the `.out` file that checks it.

## Conventions

These are agentTWB/agentSLT/agentOVR's.

- **Sites and swaps.** m spectator sites with local dimension d. F_R swaps the two copies on the sites R, and
  P^{s/a}_j = (1 ± F_j)/2. Π_E := ⊗_{j∈E}P^a_j ⊗_{j∉E}P^s_j, so Π_∅ = ⊗_jP^s_j = 2^{−m}Σ_RF_R.
- **Constants.** λ := 1 + 2t, κ := (1−t)/t, G := ⊗_j(1 + 2tP^a_j) = Σ_Eλ^{|E|}Π_E, and Â := G − 1 ⪰ 0.
- **Pattern laws.** s_E := ⟨φφ|Π_E|φφ⟩. This is zero for odd E, and s_∅ = 2^{−m}Σ_R Tr ρ_R².
  ν_E := ⟨χ₀χ₁|Π_E|χ₀χ₁⟩ is the pattern law of χ₀⊗χ₁.
- **Energies.** e_k := e(φ,χ_k) := ⟨φχ_k|Â|φχ_k⟩. For non-normalised x, E(x) := ⟨φx|Â|φx⟩ = ‖x‖²e(φ, x/‖x‖), and
  E(x,y) := ⟨φx|Â|φy⟩.
- **The statement.** o := ⟨χ₀|χ₁⟩, B_ν := Σ_{E even}t^{|E|}√(s_Eν_E), and
  (S1): |o| ≤ B_ν + κ√(e₀e₁).
- **agentSLT Theorem 1 (ST_t form), used as a black box.** For t ∈ (0,1/√2] and all unit φ, χ on any number of
  sites, κ e(φ,χ) ≥ 1 − √(s_∅(φ)s_∅(χ)), where s_∅(χ) := ⟨χχ|Π_∅|χχ⟩.

---

## Theorem 2 (S1⁺; PROVED for all m, d and t ∈ (0, 1/√2])

**Statement.** Let φ, χ₀, χ₁ be unit vectors in (C^d)^{⊗m}. Put w := ⟨φχ₀|Â|φχ₁⟩ and
ŵ := e^{−i arg o}w (ŵ := |w| if o = 0). Then

  |o| ≤ √(s_∅ν_∅) + (κ/2)(√(e₀e₁) + Re ŵ)        (S1⁺)
     ≤ √(s_∅ν_∅) + κ√(e₀e₁)                       (S1e)
     ≤ B_ν + κ√(e₀e₁)                             (S1)

More precisely, for every α, β > 0, with ψ_± := αχ₀ ± βe^{−i arg o}χ₁, n_± := ‖ψ_±‖² and
s^±_∅ := s_∅(ψ_±/√n_±):

  4αβ(|o| − √(s_∅ν_∅)) ≤ n₊(1 − √(s_∅s⁺_∅)) − n₋(1 − √(s_∅s⁻_∅)) ≤ κ⟨φψ₊|Â|φψ₊⟩.        (★)

*Proof.*

0. **Phase.** Replacing χ₁ by e^{−i arg o}χ₁ changes none of ν (ν_E is invariant under a phase of χ₁), e₁ or B_ν.
   It turns o into |o| and w into ŵ. So assume o = |o| ≥ 0 and w = ŵ.

1. **Polarisation [P2].** ψ₊⊗ψ₊ − ψ₋⊗ψ₋ = 2αβ(χ₀⊗χ₁ + χ₁⊗χ₀), as an identity in H⊗H with no complex
   conjugation.

2. **Symmetrisation [P2].** Π_∅F_{[m]} = Π_∅, since P^sF = P^s on each site. Hence Π_∅(χ₁⊗χ₀) = Π_∅(χ₀⊗χ₁), and

   4αβ Π_∅(χ₀⊗χ₁) = Π_∅(ψ₊⊗ψ₊) − Π_∅(ψ₋⊗ψ₋).

3. **Norms [P3].** ‖Π_∅(χ₀⊗χ₁)‖² = ν_∅ and ‖Π_∅(ψ_±⊗ψ_±)‖ = n_±√(s^±_∅). If n₋ = 0, that term is 0. The
   triangle inequality gives

   4αβ√ν_∅ ≥ n₊√(s⁺_∅) − n₋√(s⁻_∅).

4. **SLT on the superposition [P4].** n₊ = α² + β² + 2αβ|o| > 0.
   - agentSLT Theorem 1 for the pair (φ, ψ₊/√n₊) gives √(s_∅s⁺_∅) ≥ 1 − κe(φ, ψ₊/√n₊).
   - n₊e(φ, ψ₊/√n₊) = ⟨φψ₊|Â|φψ₊⟩ = α²e₀ + β²e₁ + 2αβ Re w. [P4: identity to 1·10⁻¹³; P4w: w by direct G to 2·10⁻¹⁵]
   - Also √(s_∅s⁻_∅) ≤ 1.

5. **Combination [P5].** Multiply step 3 by √s_∅ and use n₊ − n₋ = 4αβ|o|. This gives (★), and hence

   |o| ≤ √(s_∅ν_∅) + κ(α²e₀ + β²e₁ + 2αβ Re w)/(4αβ)   for every α, β > 0.

6. **Optimisation [P6].** inf_{α,β>0}(α²e₀ + β²e₁)/(4αβ) = √(e₀e₁)/2. It is attained at α²e₀ = β²e₁ when e₀e₁ > 0,
   and approached as α/β → 0 or ∞ otherwise. This gives (S1⁺).

7. **The weaker forms [S1e], [S1].**
   - |w| ≤ √(e₀e₁) by Cauchy–Schwarz, since Â ⪰ 0. This gives (S1e).
   - √(s_∅ν_∅) is the E = ∅ term of B_ν, and every term of B_ν is ≥ 0. This gives (S1). ∎

[chk_s1: 1080 triples, m = 2..7 at d = 2 and m = 2, 3 at d = 3. Families: random (φ = |0⟩, random product,
entangled), near-φ, χ₁ near χ₀, W, Dicke, GHZ±, Bell products, small-amplitude GHZ. t ∈ {0.3, 0.5, 2/3, 0.7, 1/√2},
six values of α/β. Every slack ≥ −4·10⁻¹⁵.]

**Sharpness [SH].** At χ₀ = χ₁, (S1) is SL_t. For t > 1/√2 it fails at (φ, χ₀, χ₁) = (|0^m⟩, W_m, W_m) once
m > 1/(2t² − 1), with gap t − √((m+1)/(2m)). This reproduces agentTWB's F1-W, and t = 0.75 gives +0.0084 at m = 10.
So **(S1) holds for every m iff t ≤ 1/√2.**

**Equality.** Equality holds at φ = χ₀ = χ₁ = a product (then e = 0, o = 1 and s_∅ = ν_∅ = 1). At t = 1/√2,
(|0^m⟩, W_m, W_m) is asymptotically tight, inherited from SLT.

**Remark 2.2 (why the refuted (S30) is avoided).**
- agentOVR's (S30) bounds κe_k by 1 − √(s_∅s^k_∅) for **each** k separately, which saturates at 1. It is false
  (cx_S30_m4: gap +0.032 [CX]).
- Here SLT is applied once, to the superposition ψ₊. Its energy ⟨φψ₊|Â|φψ₊⟩ = α²e₀ + β²e₁ + 2αβRe w is the exact
  quadratic form, which keeps the full linear growth of e. Only after that does the geometric mean appear, through
  AM–GM in the free ratio α/β.
- At cx_S30_m4 the (S1⁺) gap is −0.77 [CX].

**Remark 2.3 (the strengthening).** (S1⁺) replaces κ√(e₀e₁) by (κ/2)(√(e₀e₁) + Re ŵ), which is smaller whenever
the phase-aligned cross energy Re ŵ is below √(e₀e₁) (e.g. it is ≤ 0 for relative-sign GHZ pairs). The term
n₋(1 − √(s_∅s⁻_∅)) dropped in (★) is a further slack.

### Corollary 2.1 (half-spectator frames; PROVED for all n at t ≤ 1/√2)

Let u_k = |k⟩_c⊗φ and v_k = |k⟩_c⊗χ_k, with φ, χ₀, χ₁ arbitrary on m = n − 1 sites. Then AH_tw(t) holds for every
t ≤ 1/√2.

*Proof.* agentOVR Prop 5.3: O1-gap ≤ t·(S1)-gap. Then apply Theorem 2. ∎
[chk_s1 [AH]: AH_tw excess ≤ −0.05 and O1-gap − t·S1-gap ≤ −1.4·10⁻³ on 96 frames]

The class is closed under adding spectators: (U ⊗ φ′, V ⊗ χ′) is again half-spectator. Theorem 4 below contains
it.

---

## Theorem 4 (AH_tw on one-site-core one-sided product frames; PROVED for all n, d and t ∈ (0, 1/√2])

**Statement.** Let n = 1 + m, and let c be one site.
- U = (a₀⊗φ, a₁⊗φ), where a₀ ⊥ a₁ are unit vectors in C^d_c and φ is any unit vector on the other m sites.
- V = (v₀, v₁) is any orthonormal 2-frame on all n sites.

Then for every t ∈ (0, 1/√2],

  g(A) ≥ −2t√(σ^U_{c}σ^V_{c}) ≥ −2tB_t,

where K = {c} is a single-site pattern. So **AH_tw(t) holds**. By the U ↔ V symmetry of g(A) and B_t, the same
holds when V has this form and U is arbitrary.

**Notation for the proof.**
- A local unitary on c, applied to both frames, leaves Q_T, σ and g unchanged. So take a_k = |k⟩.
- Write v_l = Σ_{i<d}|i⟩_c⊗χ_{l,i}, with χ_{l,i} unnormalised vectors on R.
- For a 2×2 matrix M with |det M| = 1, put η_{k,i} := Σ_l M̄_{kl}χ_{l,i} and ζ := η₀₀ + η₁₁.
- Put D := χ₀₀⊗χ₁₁ − χ₀₁⊗χ₁₀ ∈ H_R⊗H_R.
- Recall g(A) = inf_{|det M|=1}⟨vec M|A^Γ|vec M⟩ with (A^Γ)_{(kl),(k'l')} = A_{(kl'),(k'l)}, and
  A = (U⊗V)†(G_n − 1)(U⊗V) (agentOVR Prop 0).

*Proof.*

1. **[T4id] Exact expansion.** Write G_n = g_c⊗G_R. Then ⟨k i|g_c|k′ i′⟩ = (1+t)δ_{kk′}δ_{ii′} − tδ_{ki′}δ_{ik′}.
   Summing against M̄_{kl}M_{k′l′} and using Σ_{k,i}‖η_{k,i}‖² = ‖M‖²_F (V is orthonormal):

   ⟨vec M|A^Γ|vec M⟩ = tΣ_{k,i}‖η_{k,i}‖² − t‖ζ‖² + (1+t)Σ_{k,i}E(η_{k,i}) − tE(ζ).

   The two terms come as follows.
   - The δ_{kk′}δ_{ii′} term gives Σ_{k,i}⟨φη_{k,i}|G_R|φη_{k,i}⟩.
   - The swap term gives ⟨φζ|G_R|φζ⟩, because its bra and ket indices pair χ_{l′,k′} with χ_{l,k}.

   [identity to 6·10⁻¹⁴ on 1080 (frame, M) pairs]

2. **[T4a] Drop non-negative terms and use AM–GM.**
   - Expand ‖ζ‖² = ‖η₀₀‖² + ‖η₁₁‖² + 2Re⟨η₀₀|η₁₁⟩ and E(ζ) = E₀₀ + E₁₁ + 2Re E(η₀₀,η₁₁).
   - Drop every term with i ≥ 2, and the terms E(η₀₁) and E(η₁₀); all are ≥ 0.
   - Use |E(η₀₀,η₁₁)| ≤ √(E₀₀E₁₁), since Â ⪰ 0, and E₀₀ + E₁₁ ≥ 2√(E₀₀E₁₁).

   This gives

   ⟨vec M|A^Γ|vec M⟩ ≥ t[‖η₀₁‖² + ‖η₁₀‖² − 2|⟨η₀₀|η₁₁⟩| + 2κ√(E₀₀E₁₁)].

3. **[T4b] Theorem 2.** The form (S1e) is homogeneous: scale by ‖x‖‖y‖. For any vectors x, y on R it reads
   |⟨x|y⟩| ≤ √s_∅‖Π_∅(x⊗y)‖ + κ√(E(x)E(y)). With x = η₀₀ and y = η₁₁:

   ⟨vec M|A^Γ|vec M⟩ ≥ t[‖η₀₁‖² + ‖η₁₀‖² − 2√s_∅‖Π_∅(η₀₀⊗η₁₁)‖].

4. **[T4c] The determinant.** Expand η₀₀⊗η₁₁ − η₀₁⊗η₁₀ = Σ_{l,l′}M̄_{0l}M̄_{1l′}(χ_{l0}⊗χ_{l′1} − χ_{l1}⊗χ_{l′0}).
   - The l = l′ terms are antisymmetric, so Π_∅ kills them (step 2 of Theorem 2).
   - The l ≠ l′ terms give ±D up to a swap.

   Hence Π_∅(η₀₀⊗η₁₁ − η₀₁⊗η₁₀) = conj(det M)·Π_∅D [2.6·10⁻¹⁵]. So
   ‖Π_∅(η₀₀⊗η₁₁)‖ ≤ ‖Π_∅D‖ + ‖η₀₁‖‖η₁₀‖.

5. **Conclusion.** Since s_∅ ≤ 1, ‖η₀₁‖² + ‖η₁₀‖² − 2√s_∅‖η₀₁‖‖η₁₀‖ ≥ 0. Therefore

   ⟨vec M|A^Γ|vec M⟩ ≥ −2t√s_∅‖Π_∅D‖   for every |det M| = 1.

6. **[T4d] Budget.**
   - The wedge of U is (singlet)_c⊗(φ⊗φ). So σ^U_{c} = ⟨φφ|Π_∅|φφ⟩ = s_∅.
   - Also σ^V_{c} = 2⟨v₀v₁|P^a_c⊗Π^R_∅|v₀v₁⟩ = Σ_{i<i′}‖Π_∅(χ_{0i}⊗χ_{1i′} − χ_{0i′}⊗χ_{1i})‖² ≥ ‖Π_∅D‖².
     [both to 9·10⁻¹⁶]
   - So √s_∅‖Π_∅D‖ ≤ √(σ^U_{c}σ^V_{c}). This is the K = {c} term of B_t, with weight t⁰.
   - Hence g(A) ≥ −2t√(σ^U_{c}σ^V_{c}) ≥ −2tB_t. ∎

[chk_ah1 [T4]: 60 frames, n = 2..5 at d = 2 and n = 2, 3 at d = 3. Frames: random V, exact and near half-spectator,
V entangled across c|R (with |2⟩_c components at d = 3), and F1-W. t ∈ {1/2, 2/3, 1/√2}.
min(g(A) + 2t√s_∅‖Π_∅D‖) = +1.2·10⁻² and min(g/(2t) + B_t) = +1.2·10⁻². Adversarial runs (`ahs.py`): RESULTS.md §3]

**Remarks.**
- At v_l = |l⟩χ_l (half-spectator) the minimising M is diagonal, and steps 2–5 reduce to Theorem 2 exactly.
- At V = (|0⟩χ, |1⟩χ) (product cut), D = χ⊗χ and the bound is −2t√(s_∅(φ)s_∅(χ)), which is agentSLT's ST_t.
- Sharp in t: F1-W lies in the class.
- What is new compared with Corollary 2.1: V may be entangled across c|R in any way, and the core site may have
  d > 2 with V using all d levels.

---

## Theorem 3 (four-state, pairing-averaged; PROVED for all m, d and t ∈ (0, 1/√2])

**Statement.** Let φ₀, φ₁, χ₀, χ₁ be unit vectors on m sites, phased so that o_U := ⟨φ₀|φ₁⟩ ≥ 0 and
o_V := ⟨χ₀|χ₁⟩ ≥ 0. Put p := φ₀χ₁, q := φ₁χ₀, A₀ := φ₀χ₀, A₁ := φ₁χ₁ (vectors; e_X := ⟨X|Â|X⟩), and let π^{U/V} be the pattern laws of
φ₀⊗φ₁ and χ₀⊗χ₁. Then

  o_Uo_V ≤ √(π^U_∅π^V_∅) + (κ/4)[√(e_{A₀}e_{A₁}) + √(e_pe_q) + Re⟨A₀|Â|A₁⟩ + Re⟨p|Â|q⟩]
         ≤ B_t + (κ/2)[√(e₀₀e₁₁) + √(e₀₁e₁₀)].

*Proof.*

1. **Polarise both sides.** Take scalars a, b, α, β > 0 and Φ_ε = aφ₀ + εbφ₁ and X_ε = αχ₀ + εβχ₁ for ε = ±. As in Theorem 2,
   4abΠ_∅(φ₀φ₁) = Π_∅(Φ₊Φ₊) − Π_∅(Φ₋Φ₋), and likewise for χ.

2. **Lower bound on the product.** Write x_ε := ‖Π_∅Φ_εΦ_ε‖ ≤ n^U_ε and y_ε := ‖Π_∅X_εX_ε‖ ≤ n^V_ε. Then

   16abαβ√(π^U_∅π^V_∅) ≥ |x₊ − x₋||y₊ − y₋| ≥ x₊y₊ + x₋y₋ − n^U_+n^V_− − n^U_−n^V_+.

3. **SLT on the products.** agentSLT gives x_εy_ε ≥ n^U_εn^V_ε − κ⟨Φ_εX_ε|Â|Φ_εX_ε⟩.

4. **Sum over ε.** The cross terms between the pairs (A₀,A₁) and (p,q) cancel, leaving
   Σ_ε⟨Φ_εX_ε|Â|Φ_εX_ε⟩ = 2‖aα·A₀ + bβ·A₁‖²_Â + 2‖aβ·p + bα·q‖²_Â.

5. **Optimise.** The two ratios aα/(bβ) and aβ/(bα) are independent, so optimise each. ∎

[chk_ah1 [T3]: 120 quadruples, min slack +1.1·10⁻²]

**Remark 3.1 (pairing obstruction: why this does not give (O1)).** (O1) needs
t|⟨p|G|q⟩| ≤ tB_t + √(e₀₀e₁₁), with the complementary energies only.

- **Product superpositions carry both pairings.** Any argument that feeds products Φ⊗X with Φ ∈ span{φ₀, φ₁} and
  X ∈ span{χ₀, χ₁} to SLT, or to Theorem 2, produces the energies of all four pairs. The geometric means of the
  pair weights are equal: |aα·bβ| = |aβ·bα|. So the best such argument yields the average √(e₀₀e₁₁) + √(e₀₁e₁₀),
  as in Theorem 3.
- **The same obstruction in M-form.** Redo step 1 of Theorem 4 for u_k = |k⟩φ_k. The swap term becomes
  −2t Re⟨φ₀η₁₁|G|φ₁η₀₀⟩. Its Â-part is controlled by Cauchy–Schwarz only through E₀(η₁₁)E₁(η₀₀), the wrong
  pairing, where E_k(x) := ⟨φ_kx|Â|φ_kx⟩. AH needs E₀(η₀₀)E₁(η₁₁).
- **Why Theorems 2 and 4 escape it.** There φ₀ = φ₁, so the two pairings coincide.

---

## Statements tested on the way, before the proof was found

Full numbers are in RESULTS.md §2.

| statement | label |
|---|---|
| (S1e) truncated budget | NUMERICAL, then **PROVED** (Theorem 2) |
| (K) \|o\| − √(s_∅ν_∅) ≤ 1 − √(1−μ_r), with μ_r = Σ\|T\|√(q⁰_Tq¹_T) | NUMERICAL (m ≤ 3 at d = 2, m = 2 at d = 3); not needed |
| (K2) s_∅ν_∅ ≥ \|o\|²(1 − μ_r); (K2g), (K2c), (Ka) | NUMERICAL (m ≤ 5); not needed |
| (Kb) s_∅ν_∅ ≥ \|o\|²(1 − \|⟨φχ₀\|N\|φχ₁⟩\|) | **REFUTED** (m = 4, free φ: `cx_Kb_free_m4_d2.npy`, gap +0.031) |
| (H) \|o\| − Σ_Th_T\|c_T\| ≤ √(s_∅ν_∅), and (Hr) | NUMERICAL (m ≤ 5, φ product); not needed |
| (S1R) linearised (S1) | **REFUTED**, see below |
| (G) linear gain at γ = 2t − 1 | **REFUTED**, see below |

**(S1R) linearised (S1)**, Re(ō Σ_T(1 − h_T)c_T)/|o| ≤ B_ν.
- **REFUTED** at φ = |000⟩, χ_{0/1} = √(½+δ)|000⟩ ± √(½−δ)|111⟩, δ = 10⁻³, t = 2/3: gap +0.20 [REF].
- The relative-sign GHZ pair makes c_T < 0 for T ≠ ∅.

**(G) linear gain**, |c_∅ + (2t−1)Σ_{|T|=1}c_T| ≤ √(s_∅ν_∅).
- **REFUTED** at m = 4: φ = |0000⟩, χ₀ = χ₁ = cos θ|0000⟩ + sin θ|1111⟩, θ = 0.1, gap +1.6·10⁻⁴ [REF]. This is
  already an SLT instance.
- NUMERICAL at m ≤ 3.
- The realigned Cauchy–Schwarz behind it needs weights 1 + γ(m − 2|R|) ≥ 0, so m ≤ 1/γ.

---

## What is proved for all m (and all n), and the single remaining gap

**PROVED, for all m, n, d and every t ∈ (0, 1/√2], so at t = 2/3.** The thresholds are sharp (F1-W).
- **(S1) and the stronger (S1⁺)** for all (φ, χ₀, χ₁) (Theorem 2).
- **AH_tw on all half-spectator frames** (Corollary 2.1).
- **AH_tw on all one-sided product frames with a one-site core** (Theorem 4): U = (a₀⊗φ, a₁⊗φ) with V arbitrary,
  or U and V exchanged. Only the single-site budget term K = {c} is needed.
- **The four-state pairing-averaged inequality** (Theorem 3).

**The single remaining gap (on the orthogonal-site class O1): the four-state inequality (O1)**,
  t|⟨φ₀χ₁|G|φ₁χ₀⟩| ≤ tB_t + √(e(φ₀,χ₀)e(φ₁,χ₁)),
with complementary-pair energies, for φ₀ ≠ φ₁ and χ₀ ≠ χ₁. It is NUMERICAL (agentOVR, m ≤ 6). Equivalently,
in M-form, for all |det M| = 1:

  t(‖η₀₁‖² + ‖η₁₀‖²) + E₀(η₀₀) + E₁(η₁₁) + (1+t)(E₀(η₀₁) + E₁(η₁₀)) − 2t Re⟨φ₀η₁₁|G|φ₁η₀₀⟩ ≥ −2tB_t.

What is missing is a bound on the cross energy ⟨φ₀η₁₁|Â|φ₁η₀₀⟩ by the complementary energies E₀(η₀₀)E₁(η₁₁),
which the method above cannot produce (Remark 3.1). It must come from the odd (wedge) part of B_t, as it does in
the anchored case (agentOVR Theorem 1, where E₀(η₀₀) = 0).

**Next targets outside O1.** Frames with a multi-site entangled core times a spectator, U = U_C⊗φ with |C| ≥ 2
and V arbitrary, and the general case (E). There the core kernel ⟨a_k i|g_C|a_{k′} i′⟩ carries signed swap
coefficients, and steps 1–2 of Theorem 4 no longer apply as they stand.
