# Agent O1: the four-state inequality (O1) — a Ptolemy mechanism, tensor stability, and what remains

**Summary.** (O1) is **not** proved for all quadruples. What is proved here, for **all m, all d ≥ 2 and all
t ∈ (0, 1]** (so at t = 2/3, and for every t ≤ 1/√2 where the half-spectator input is available):

- **Lemma W (wedge Ptolemy).** For unit vectors a, b, c, f in any Hilbert space,
  |⟨a|b⟩⟨f|c⟩ − ⟨a|c⟩⟨f|b⟩| ≤ ‖a∧b‖‖c∧f‖ + ‖a∧c‖‖b∧f‖. This is a one-site *pairing transfer*: the cross
  pairing (a f | b c) of (O1) is paid by the U/V wedges plus the **complementary** wedges.
- **Theorem P (product spectators).** If φ₀, φ₁, χ₀, χ₁ are product states, then (O1) holds, in the
  stronger form (P1) below, with energy coefficient 1 instead of 1/t.
- **Proposition A (anchored quadruples).** If φ₀ = χ₀ (or φ₁ = χ₁) is a product state, (P1) holds.
- **Theorem T (tensor stability).** (P1) is stable under tensor products across a cut, and
  (O1) ⊗ (P1) ⊆ (O1). Hence (O1) holds for every quadruple of the form Q₁ ⊗ Q₂ where Q₁ satisfies (O1)
  (e.g. φ₀ = φ₁, or χ₀ = χ₁, at t ≤ 1/√2; or any (P1) quadruple) and Q₂ is a tensor product of one-site and
  anchored quadruples. This is AH_tw on the corresponding orthogonal-site frames for every n.
- **Proposition S (entangled-superposition mechanism for the overlap).** With A_k = φ_k⊗χ_k,
  |⟨φ₀|φ₁⟩⟨χ₀|χ₁⟩| ≤ √(π^U_∅π^V_∅) + √(e₀₀e₁₁)/(2t): the overlap part of (O1) is controlled by the
  **complementary** energies alone. The constant 1/(2t) equals κ only at t = ½.

Equality: Theorem P and Proposition A are tight on the one-site frame and on the anchored GHZ family
(φ₀ = χ₀ = |0^m⟩, φ₁ = χ₁ = |1^m⟩, where |Z| = t^m = B′_t).

Every step is checked numerically (run from `lemma/agentO1/` as `python3 -I <script>`):

| script | output | checks |
|---|---|---|
| `chk_prod.py` | `chk_prod.out` | Lemma W [W], [Wd]; Theorem P steps [Z], [S], [B], [Bw], [E], [P1], [O1] |
| `chk_tensor.py` | `chk_tensor.out` | Proposition A [id], [A]; Lemma 0 [mult]; weight lemma [w]; Theorem T [T], [TP] |
| `chk_s4.py` | `chk_s4.out` | Lemma C [C]; Proposition S [S1], [S2], [S], [Sk]; exact refutations [REF] |

Adversarial searches (`adv.py`, statements in `stmts.py`, large-m symmetric search `symo1.py`) are in
RESULTS.md and `batch*.out`.

---

## 0. Conventions (agentOVR Prop 5, agentS1)

- m spectator sites of local dimension d; F_R swaps the two copies on R; P^{s/a}_j = (1 ± F_j)/2;
  Π_E = ⊗_{j∈E}P^a_j ⊗_{j∉E}P^s_j; L_S = ⊗_{j∈S}(1 − F_j).
- G = ⊗_j(1 + 2tP^a_j) = ⊗_j((1+t)·1 − tF_j) = Σ_S t^{|S|}L_S = Σ_E λ^{|E|}Π_E, λ = 1+2t, Â = G − 1 ⪰ 0, κ = (1−t)/t.
- For unit φ₀, φ₁, χ₀, χ₁: p = φ₀⊗χ₁, q = φ₁⊗χ₀, A_k = φ_k⊗χ_k,
  Z = ⟨p|G|q⟩, e_kl = ⟨φ_kχ_l|Â|φ_kχ_l⟩, π^U_E = ⟨φ₀φ₁|Π_E|φ₀φ₁⟩, π^V_E = ⟨χ₀χ₁|Π_E|χ₀χ₁⟩.
- B_t = Σ_E w_E√(π^U_Eπ^V_E), w_E = t^{|E|} (|E| even), t^{|E|−1} (|E| odd).
- **(O1)** t|Z| ≤ tB_t + √(e₀₀e₁₁). By agentOVR Prop 5 this is exactly AH_tw(t) on the orthogonal-site
  frame u_k = |k⟩⊗φ_k, v_k = |k⟩⊗χ_k (n = m+1).
- **New notation.** β_t := max(2t − 1, 0) (with 0⁰ := 1) and B′_t := Σ_E β_t^{|E|}√(π^U_Eπ^V_E).
- **(P1)** |Z| ≤ B′_t + √(e₀₀e₁₁).

**Facts.** (i) β_t^k ≤ w_k for every k ≥ 0, so B′_t ≤ B_t. (ii) B′_t ≤ B_t ≤ Σ_E√(π^U_Eπ^V_E) ≤ 1 (Cauchy–Schwarz,
Σ_Eπ_E = 1). (iii) **(P1) ⇒ (O1)** for t ≤ 1: t|Z| ≤ tB′_t + t√(e₀₀e₁₁) ≤ tB_t + √(e₀₀e₁₁).
(P1) has energy coefficient 1, (O1) has 1/t; this slack is what makes (P1) tensor-stable.

**Lemma 0 (product cut).** If every one of the four states is a product across a cut R₁|R₂,
φ_k = φ_k^{(1)}⊗φ_k^{(2)} and χ_k = χ_k^{(1)}⊗χ_k^{(2)}, then
Z = Z^{(1)}Z^{(2)}, 1 + e_kl = (1 + e^{(1)}_kl)(1 + e^{(2)}_kl), π_E = π^{(1)}_{E∩R₁}π^{(2)}_{E∩R₂}, hence
B′_t = B′^{(1)}_tB′^{(2)}_t. *Proof.* G and Π_E are tensor products over sites. ∎ [chk_tensor [mult]: 5·10⁻⁹,
the round-off of √ at π ≈ 10⁻¹⁷]

---

## 1. Lemma W (wedge Ptolemy; PROVED, any Hilbert space)

For unit a, b, c, f, with ‖x∧y‖ := (1 − |⟨x|y⟩|²)^{1/2},

  |⟨a|b⟩⟨f|c⟩ − ⟨a|c⟩⟨f|b⟩| ≤ ‖a∧b‖‖c∧f‖ + ‖a∧c‖‖b∧f‖.

*Proof.* Put β = ⟨a|b⟩, γ = ⟨a|c⟩, r = ⟨b|c⟩ and v := βc − γb, so the left side is |⟨f|v⟩|.
If |r| = 1 then b = e^{iθ}c and v = 0. Otherwise put

  x = (βr − γ)/(1 − |r|²), y = (β − γr̄)/(1 − |r|²), v₁ = x(b − r̄c), v₂ = y(c − rb).

Then v₁ ⊥ c, v₂ ⊥ b, and v₁ + v₂ = (x − yr)b + (y − xr̄)c = −γb + βc = v. Since ‖b − r̄c‖ = ‖c − rb‖ = ‖b∧c‖,

  ‖v₁‖ = |⟨a|P_b^⊥|c⟩|/‖b∧c‖ ≤ ‖a∧b‖,   ‖v₂‖ = |⟨a|P_c^⊥|b⟩|/‖b∧c‖ ≤ ‖a∧c‖

(βr − γ = −⟨a|P_b^⊥|c⟩, β − γr̄ = ⟨a|P_c^⊥|b⟩, and Cauchy–Schwarz with ‖P_b^⊥a‖ = ‖a∧b‖ etc.). Finally
|⟨f|v⟩| ≤ |⟨P_c^⊥f|v₁⟩| + |⟨P_b^⊥f|v₂⟩| ≤ ‖c∧f‖‖a∧b‖ + ‖b∧f‖‖a∧c‖. ∎

[chk_prod [W]: max(LHS − RHS) = +4·10⁻¹⁴ over 16000 random and 240 optimised 4-tuples, d = 2..5;
[Wd]: decomposition identities to 1·10⁻¹⁴]

**Meaning.** The left side is the one-site (1 − F) matrix element ⟨a f|(1−F)|b c⟩, i.e. the cross pairing
(φ₀χ₁ | φ₁χ₀) of (O1). The right side has the U/V wedges ‖a∧b‖‖c∧f‖ = 2√(π^U_aπ^V_a) and the
**complementary** wedges ‖a∧c‖‖b∧f‖ = √(e₀₀e₁₁)/t. This is the pairing transfer that SLT-type arguments cannot
produce (agentS1 Remark 3.1). For qubits it is the Plücker relation in modulus form.

**Remark W′ (why it does not lift naively).** The decomposition v = v₁ + v₂ depends non-linearly on b and c
(division by ‖b∧c‖²). No fixed operator N_C can satisfy |⟨y|N_C|x⟩| ≤ δ‖x∧y‖ for all x, y unless N_C = 0
(its numerical range would vanish). So Lemma W cannot be applied site by site to entangled states through a fixed
operator splitting. For **real** qubit states the Plücker identity is multilinear and does extend (see §6).

---

## 2. Proposition 1 (one site; PROVED)

Every quadruple with m = 1 (any d) satisfies (P1), for every t ∈ (0, 1].

*Proof.* Write a, b, c, f for φ₀, φ₁, χ₀, χ₁. With g = 1 + t(1 − F):

  Z = O + tW,  O = ⟨a|b⟩⟨f|c⟩,  W = ⟨a|b⟩⟨f|c⟩ − ⟨a|c⟩⟨f|b⟩.

Put u = |⟨a|b⟩|, v = |⟨c|f⟩|, σ = √(π^U_∅π^V_∅) = ½√((1+u²)(1+v²)), α = √(π^U_{1}π^V_{1}) = ½‖a∧b‖‖c∧f‖.
At one site e₀₀ = t‖a∧c‖² and e₁₁ = t‖b∧f‖², so √(e₀₀e₁₁) = t‖a∧c‖‖b∧f‖.

1. **[S]** uv ≤ σ − α. Indeed (1+u²)(1+v²) − (1+uv)² = (u−v)² ≥ 0 and (1−uv)² − (1−u²)(1−v²) = (u−v)² ≥ 0,
   so 2σ ≥ 1 + uv and 2α ≤ 1 − uv.
2. Lemma W: |W| ≤ 2α + √(e₀₀e₁₁)/t.
3. |Z| ≤ uv + 2tα + √(e₀₀e₁₁) ≤ σ + (2t − 1)α + √(e₀₀e₁₁) ≤ σ + β_tα + √(e₀₀e₁₁) = B′_t + √(e₀₀e₁₁). ∎

---

## 3. Theorem T (tensor stability; PROVED for t ∈ (0, 1])

**Weight lemma.** w_{k₁}β_t^{k₂} ≤ w_{k₁+k₂} for all k₁, k₂ ≥ 0.
*Proof.* Trivial if k₂ = 0 or β_t = 0. For t ≥ ½ and k₂ ≥ 1 use β ≤ t and β ≤ t² (t² − 2t + 1 ≥ 0):
k₁ even, k₂ even: t^{k₁}β^{k₂} ≤ t^{k₁+k₂}. k₁ even, k₂ odd: t^{k₁}β^{k₂} ≤ t^{k₁+k₂−1}.
k₁ odd, k₂ even: t^{k₁−1}β^{k₂} ≤ t^{k₁+k₂−1}. k₁ odd, k₂ odd: t^{k₁−1}β·β^{k₂−1} ≤ t^{k₁−1}t²t^{k₂−1} = t^{k₁+k₂}. ∎
[chk_prod [Bw]: max_{k ≤ 11, t}(β^k − w_k) = 0]

Consequently, for a product cut (Lemma 0), B^{(1)}_t B′^{(2)}_t ≤ B_t [chk_tensor [w]].

**Theorem T.** Let Q = Q₁ ⊗ Q₂ be a quadruple that is a product across a cut (Lemma 0), and write
ε_i = √(e^{(i)}_{00}e^{(i)}_{11}).

(a) If Q₁ and Q₂ satisfy (P1), so does Q.
(b) If Q₁ satisfies (O1) and Q₂ satisfies (P1), then Q satisfies (O1).

*Proof.* By Lemma 0, e_kk = e^{(1)}_kk + e^{(2)}_kk + e^{(1)}_kke^{(2)}_kk, so by Cauchy–Schwarz on three terms

  ε₁ + ε₂ + ε₁ε₂ ≤ √(e₀₀e₁₁).   (✱)

(a) |Z| = |Z^{(1)}||Z^{(2)}| ≤ (B′^{(1)} + ε₁)(B′^{(2)} + ε₂) ≤ B′^{(1)}B′^{(2)} + ε₁ + ε₂ + ε₁ε₂ ≤ B′_t + √(e₀₀e₁₁),
using B′^{(i)} ≤ 1, Lemma 0 and (✱).

(b) |Z| ≤ (B^{(1)} + ε₁/t)(B′^{(2)} + ε₂) ≤ B^{(1)}B′^{(2)} + ε₂ + ε₁/t + ε₁ε₂/t ≤ B_t + (ε₁ + ε₂ + ε₁ε₂)/t
≤ B_t + √(e₀₀e₁₁)/t, using B^{(1)}, B′^{(2)} ≤ 1, t ≤ 1, the weight lemma and (✱). Multiply by t. ∎

[chk_tensor [T], [TP]: 1134 product-cut pairs; chain violations ≤ 5·10⁻⁸ (√-round-off), final gaps ≤ −0.024]

**Why (O1) ⊗ (O1) does not follow.** The same computation leaves ε₁ε₂/t² against ε₁ε₂/t, and B^{(1)}B^{(2)} is not
≤ B_t (|E₁| = |E₂| = 1 gives weight 1 against t²). The energy slack of (P1) is essential.

---

## 4. Theorem P and Proposition A (PROVED, all m, d, t ∈ (0, 1])

**Theorem P (product spectators).** If φ_k = ⊗_jφ_{k,j} and χ_k = ⊗_jχ_{k,j}, then (P1) holds, hence (O1).
Explicitly, with per-site σ_j, α_j and ε_j = √(e^{(j)}_{00}e^{(j)}_{11}),

  |Z| ≤ Π_j(σ_j + β_tα_j + ε_j) ≤ Π_j(σ_j + β_tα_j) + [Π_j(1 + ε_j) − 1] ≤ B′_t + √(e₀₀e₁₁).

*Proof.* Proposition 1 and Theorem T(a), by induction on m. ∎
[chk_prod [Z] (sector factorisation Z = Π_j(O_j + tW_j) to 4·10⁻¹⁴), [B], [E], [P1] (min slack 7·10⁻³), [O1];
576 product instances, m = 1..6 (d = 2), m = 2, 3 (d = 3), t ∈ {0.3, ½, 0.6̄, 1/√2, 0.9, 1}.
Adversarial: `batch3.out`, `batch4.out`, `batch7.out` (product parametrisation, m = 2..6)]

So AH_tw(t) holds on every orthogonal-site frame u_k = |k⟩⊗(⊗_jφ_{k,j}), v_k = |k⟩⊗(⊗_jχ_{k,j}), for every n
and every t ∈ (0, 1]. These frames are new: span U ∩ span V contains no product vector in general (so agentOVR
Theorem 1 does not apply), they are not product across a common cut (agentSLT/agentTWB), and U is not one-sided
product (agentS1 Theorem 4) unless φ_{0,j} = φ_{1,j} at every spectator site.

**Proposition A (anchored quadruples satisfy (P1)).** If φ₀ = χ₀ = z is a product state (φ₁, χ₁ arbitrary,
entangled), then |Z| ≤ Σ_x|c_xd_x|t^{|x|} ≤ B′_t, so (P1) holds with e₀₀ = 0. The same holds if φ₁ = χ₁ is a
product (relabel 0 ↔ 1: Z ↦ Z̄, e₀₀ ↔ e₁₁, π unchanged).

*Proof.* Take per-site orthonormal bases with |0⟩_j = z_j and expand φ₁ = Σ_xc_x|x⟩, χ₁ = Σ_xd_x|x⟩.
- Per site ⟨0y|g|x0⟩ = (1+t)δ_{x0}δ_{y0} − tδ_{xy}, so Z = Σ_x d̄_xc_x(−t)^{|x|} (agentOVR [A2]).
- Π_E|0x⟩ ≠ 0 iff E ⊆ supp x, with ‖Π_E|0x⟩‖² = 2^{−|x|}, and distinct x give orthogonal vectors (agentOVR [A3]).
  So π^U_E = Σ_x|c_x|²2^{−|x|}[E ⊆ supp x], likewise π^V_E with d_x.
- Cauchy–Schwarz: √(π^U_Eπ^V_E) ≥ Σ_x|c_xd_x|2^{−|x|}[E ⊆ supp x]. Summing with β^{|E|} ≥ 0:
  B′_t ≥ Σ_x|c_xd_x|((1+β_t)/2)^{|x|}. For t ≥ ½, (1+β)/2 = t; for t < ½, ½ ≥ t. Either way B′_t ≥ Σ_x|c_xd_x|t^{|x|} ≥ |Z|. ∎

[chk_tensor [id]: Σ_{E⊆S}β^{|E|}2^{−|S|} = t^{|S|} to 1·10⁻¹⁶; [A]: 392 anchored quadruples, max (P1) gap −1.7·10⁻³]

**Corollary T.** Let 𝒫 be the smallest class of quadruples containing all one-site quadruples and all anchored
quadruples and closed under tensor products across cuts (and under local unitaries applied to all four states).
1. Every Q ∈ 𝒫 satisfies (P1), hence (O1), for every t ∈ (0, 1].
2. If Q₁ satisfies (O1) at t and Q₂ ∈ 𝒫, then Q₁⊗Q₂ satisfies (O1) at t. In particular this holds for every
   half-spectator Q₁ (φ₀ = φ₁, or χ₀ = χ₁, any entanglement) at every t ≤ 1/√2 (agentS1 Theorem 2 with
   agentOVR Prop 5.3).
3. Equivalently, AH_tw(t) holds for every n on the orthogonal-site frames
   u_k = |k⟩⊗φ_k^{(1)}⊗φ_k^{(2)}, v_k = |k⟩⊗χ_k^{(1)}⊗χ_k^{(2)}, with (φ^{(1)}, χ^{(1)}) half-spectator, anchored or
   in 𝒫, and (φ^{(2)}, χ^{(2)}) ∈ 𝒫.

So (O1) reduces to **𝒫-irreducible** quadruples: those with no product cut that splits off a factor in 𝒫.

---

## 5. Proposition S (complementary-pair overlap bound; PROVED, all m, d, t ∈ (0, 1])

**Lemma C.** |⟨A₀|Π_∅|A₁⟩| ≤ √(π^U_∅π^V_∅) and |⟨p|Π_∅|q⟩| ≤ √(π^U_∅π^V_∅).
*Proof.* Π_∅ = 2^{−m}Σ_RF_R. With X_R = Tr_{R^c}|φ₁⟩⟨φ₀| and Y_R = Tr_{R^c}|χ₁⟩⟨χ₀|,
⟨A₀|F_R|A₁⟩ = Tr(X_RY_R) and ⟨p|F_R|q⟩ = Tr(X_RY_R†), both of modulus ≤ ‖X_R‖₂‖Y_R‖₂. Also
‖X_R‖₂² = Tr(ρ^{φ₀}_{R^c}ρ^{φ₁}_{R^c}), so 2^{−m}Σ_R‖X_R‖₂² = π^U_∅. Cauchy–Schwarz over R. ∎ [chk_s4 [C]]

**Proposition S.** Let o = ⟨A₀|A₁⟩ = ⟨φ₀|φ₁⟩⟨χ₀|χ₁⟩, w = ⟨A₀|Â|A₁⟩, ŵ = e^{−i arg o}w. Then

  |o| ≤ |⟨A₀|Π_∅|A₁⟩| + (√(e₀₀e₁₁) + Re ŵ)/(4t) ≤ √(π^U_∅π^V_∅) + √(e₀₀e₁₁)/(2t).

For t ≤ ½ this gives |o| ≤ √(π^U_∅π^V_∅) + κ√(e₀₀e₁₁), the two-sided analogue of agentS1's (S1e).

*Proof.* Rephase χ₁ so that o ≥ 0 (o, w and c₀ := ⟨A₀|Π_∅|A₁⟩ get the same phase; e, π are unchanged).
For a, b > 0 put Ψ_± = aA₀ ± bA₁. These are **entangled** two-copy vectors carrying only the complementary pairs.
1. **[S1]** ‖Ψ₊‖² − ‖Ψ₋‖² = 4ab·o and ‖Π_∅Ψ₊‖² − ‖Π_∅Ψ₋‖² = 4ab Re c₀, so
   4ab(o − Re c₀) = ‖(1−Π_∅)Ψ₊‖² − ‖(1−Π_∅)Ψ₋‖² ≤ ‖(1−Π_∅)Ψ₊‖².
2. **[S2]** Â = Σ_T(λ^{|T|}−1)Π_T ⪰ 2t(1 − Π_∅) as operators, valid for every vector, entangled or not. So
   ‖(1−Π_∅)Ψ₊‖² ≤ ⟨Ψ₊|Â|Ψ₊⟩/(2t) = (a²e₀₀ + b²e₁₁ + 2ab Re w)/(2t).
3. Divide by 4ab and minimise over a/b: o − Re c₀ ≤ (√(e₀₀e₁₁) + Re ŵ)/(4t).
4. Lemma C and |w| ≤ √(e₀₀e₁₁) (Cauchy–Schwarz, Â ⪰ 0). For t ≤ ½, 1/(2t) ≤ κ. ∎

[chk_s4 [S1] identity to 3·10⁻¹⁵, [S2] ≤ 7·10⁻¹⁶, [S] min slack 1·10⁻⁸, [Sk] −1·10⁻²; 450 quadruples]

**Remarks.** (i) This is the first bound on the four-state overlap that uses the complementary energies only.
It works because step 2 is an operator inequality, so it accepts the entangled superposition aA₀ + bA₁. SLT/ST_t
needs product vectors (P(odd) ≤ ½); for entangled Ψ the odd mass can exceed ½, which is why the constant stays
1/(2t) instead of κ for t > ½. (ii) Proposition S bounds only the overlap ⟨p|q⟩ = o. The cross energy
⟨p|Â|q⟩ still needs a pairing transfer. Splitting (O1) as "overlap + cross energy" is REFUTED (AQ1, AQh below).
The anchored case shows why: there the overlap vanishes and the whole budget, including its ∅ term, must pay the
cross energy.

---

## 6. Statements tested on the way (full numbers in RESULTS.md)

| statement | label |
|---|---|
| (O1) itself | NUMERICAL (φ's products: m = 4, 5 at t = 2/3, m = 4 at t = 1/√2, m = 3 at d = 3; all products m = 2..4; symmetric qubit quadruples m = 6..24 at t = 2/3 and m = 12, 20 at t = 1/√2; agentOVR free m ≤ 6) |
| (Pk) \|Z\| ≤ B′_t + √(e₀₀e₁₁)/t (stronger than O1, budget B′_t) | NUMERICAL (m = 2, 3 at t = 2/3 and 1/√2; m = 2 at d = 3); tight on anchored GHZ |
| (P1) \|Z\| ≤ B′_t + √(e₀₀e₁₁) for general quadruples | **REFUTED**: φ₀ = φ₁ = χ₀ = χ₁ = Bell pair (m = 2), gap (1 − β²)/4 = 2/9 at t = 2/3 (exact) |
| (P1) when φ₀ and χ₀ are products (φ₁, χ₁ arbitrary) — "TPA" | NUMERICAL (m = 2, 3, 4 at d = 2, m = 2 at d = 3); CONJECTURE |
| (S4) \|⟨φ₀\|φ₁⟩⟨χ₀\|χ₁⟩\| ≤ B_t + κ√(e₀₀e₁₁) | NUMERICAL (m = 2, 3) |
| (S4e) same with √(π^U_∅π^V_∅) in place of B_t | NUMERICAL (m = 2, 3); PROVED for t ≤ ½ (Prop S) |
| (S4′) \|o\| ≤ B_even − (2t−1)B_odd + κ√(e₀₀e₁₁) | NUMERICAL (m = 2). With AH_m on span(φ), span(χ) it gives (O1) at m+1 |
| (AQ) \|⟨p\|Â\|q⟩\| ≤ √(e₀₀e₁₁) + 2tB_odd | NUMERICAL (m = 2); equivalent to the general AH_m (case E), so not a reduction |
| (AQ1) \|⟨p\|Â\|q⟩\| ≤ (B_t − √(π^U_∅π^V_∅)) + √(e₀₀e₁₁) | **REFUTED**: m = 1, φ₀ = χ₀ = \|0⟩, φ₁ = χ₁ = \|1⟩: gap t − ½ (exact) |
| (AQh) same with √(e₀₀e₁₁)/(2t) | **REFUTED** (same point and m = 2: +0.44) |
| (CG) CGSL_tw on orthogonal-site frames (sector-wise) | NUMERICAL (m = 2) |

**Observation (real qubit states).** For real φ's and χ's at d = 2, the Plücker identity ε₁₄ε₂₃ = ε₁₃ε₂₄ − ε₁₂ε₃₄
is multilinear in the four copies, so each sector term t^{|S|}⟨p|L_S|q⟩ expands exactly into 2^{|S|} terms. Each term
is a 4-cycle tensor network φ₀–χ₀–χ₁–φ₁–φ₀: complementary (ε) bonds on F ⊆ S and U/V bonds elsewhere. Cutting the cycle
along the U/V bonds gives √(ℓ⁰_Fℓ¹_F), the complementary sector energies. Cutting it along the complementary bonds gives
U/V data. A proof along these lines needs a multi-site replacement of the one-site step uv ≤ σ − α. For complex states
the sector term is antilinear in φ₀ and χ₁ while the Plücker contractions are bilinear, and the expansion is lost.

---

## 7. What is proved for all m (and all n), and the single remaining gap

**PROVED (all m, n, d; every t ∈ (0, 1], so at t = 2/3):**
- Lemma W (wedge Ptolemy), Lemma C, Proposition S (complementary overlap bound; κ-form for t ≤ ½).
- (P1), hence (O1), for every quadruple in 𝒫: tensor products of one-site quadruples (in particular all product
  states, Theorem P) and anchored quadruples (Proposition A). Tight on the one-site frame and on anchored GHZ.
- Theorem T: (O1) ⊗ (P1) ⊆ (O1). Hence (O1) for (half-spectator or anchored or 𝒫) ⊗ 𝒫 at every t ≤ 1/√2.
  Equivalently AH_tw(t) on the corresponding orthogonal-site frames for every n.

**The single remaining gap.** (O1) for 𝒫-irreducible quadruples, i.e. quadruples with no product cut splitting
off a one-site or anchored factor, that are not half-spectator:

  t|⟨φ₀χ₁|G|φ₁χ₀⟩| ≤ tB_t + √(e(φ₀,χ₀)e(φ₁,χ₁)).

It is NUMERICAL (no violation; tight only at the one-site frame). Two mechanisms are now known, and neither covers
the gap alone:
- the **SLT / κ mechanism** (agentSLT, agentS1). It handles entanglement but only one pairing at a time.
- the **Ptolemy mechanism** (here). It transfers the pairing but only with energy coefficient 1 and only
  site-locally, so it covers product and anchored structure.

The gap is a statement combining both. Its cleanest numerically supported form is (Pk):
|Z| ≤ Σ_Eβ_t^{|E|}√(π^U_Eπ^V_E) + √(e₀₀e₁₁)/t. Note F1-W, which is SLT-tight, lies in the product-φ class, so
any proof must contain ST_t. A concrete next step is the TPA conjecture: (P1) whenever φ₀ and χ₀ are products. It
is NUMERICAL for m ≤ 4, contains Theorem P and Proposition A, and by Theorem T would enlarge 𝒫 to all
"product-anchor-pair" quadruples.
