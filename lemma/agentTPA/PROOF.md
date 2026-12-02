# Agent TPA: one-sided tensor stability, an energy–Ptolemy lemma, and a refutation of TPA near t = 1

**Summary.** The TPA conjecture of agentO1 — (P1) whenever φ₀ and χ₀ are product states — is **REFUTED as stated
("all t ∈ (0, 1]")**: it fails for t ∈ [0.985, 1] already at m = 2, d = 2, with real states (explicit counterexample
in §5; at t = 1 the same point also violates (Pk) and (O1), which coincide with (P1) there). At t ≤ 0.9, in particular
at t = 2/3 and t = 1/√2, TPA is NUMERICAL (no violation; m ≤ 5 at d = 2, m ≤ 3 at d = 3).

What is **PROVED here, for all m, all d ≥ 2 and every t ∈ (0, 1]** (so at t = 2/3):

- **Lemma 2 (vector form).** For a fixed triple (φ₀, φ₁, χ₀), the statement "(P1) [or (Pk), or (O1)] holds for every χ₁"
  is equivalent to a membership v ∈ C (a Minkowski sum of ellipsoids), where Z = ⟨χ₁|v⟩.
- **Lemma 1 (one-site decomposition).** Prop 1 of agentO1 in vector form, with an explicit certificate taken from the
  Lemma W split.
- **Theorem 1 (one-sided tensor stability).** If the triples τ₁, τ₂ live on disjoint sites, τ₂ satisfies (P1) for every χ₁,
  and τ₁ satisfies (P1) [resp. (Pk), (O1)] for every χ₁, then τ₁ ⊗ τ₂ satisfies (P1) [resp. (Pk), (O1)] **for every χ₁,
  including χ₁ entangled across the cut.** agentO1's Theorem T needed χ₁ to factorise as well.
- **Corollary 1.1.** TPA holds whenever, in addition, φ₁ **or** χ₁ is a product state (χ₁, resp. φ₁, arbitrary).
- **Corollary 1.2.** (O1) holds, for t ≤ 1/√2, for φ₀ = φ⊗φ₀′, φ₁ = φ⊗φ₁′, χ₀ = χ⊗χ₀′ with φ, χ arbitrary on block A,
  (φ₀′, φ₁′, χ₀′) a (P1)-triple on block B, and **χ₁ arbitrary on A ∪ B**.
- **Lemma 3 (energy–Ptolemy inequality).** For f, g ∈ C^d ⊗ H_R and any orthonormal basis {|y⟩} of H_R,
  t (Σ_y ‖f_y ∧ g_y‖)² ≤ e(f, g). The proof uses Ptolemy's inequality for the chordal metric ‖x ∧ y‖ on projective space.
- **Theorem 2 (one non-anchored site).** If φ₀ = a ⊗ z and χ₀ = c ⊗ z with z a product state on the other m − 1 sites,
  then (P1) holds for **all** φ₁, χ₁, both entangled.
- **Corollary 2.1 (main positive result).** Let φ₀ = ⊗_j a_j and χ₀ = ⊗_j c_j, and call site j *non-anchored* if
  a_j ∦ c_j. If φ₁ (or χ₁) is a product across a partition of the sites in which every block contains **at most one**
  non-anchored site, then (P1), and hence (Pk) and (O1), hold, with the other state arbitrary. This contains agentO1's
  Theorem P and Proposition A, and Corollary 1.1 and Theorem 2.

**The single remaining gap.** TPA at t ≤ 1/√2 (or t = 2/3) when **both** φ₁ and χ₁ are entangled across two
non-anchored sites. No argument valid at t = 1 can close it: every statement above holds for all t ∈ (0, 1], and TPA
fails at t = 1 exactly in this configuration (§5–6).

Every step is checked in `chk_tpa.py` → `chk_tpa.out`; run it from anywhere as `python3 -I chk_tpa.py`. The tag [..]
after a step names the line that checks it. Adversarial searches are logged in RESULTS.md.

---

## 0. Conventions (agentO1/PROOF.md §0)

- m sites of local dimension d, H = (C^d)^{⊗m}. F_R swaps the two copies on the sites R, P^{s/a}_j = (1 ± F_j)/2,
  Π_E = ⊗_{j∈E}P^a_j ⊗_{j∉E}P^s_j, L_S = ⊗_{j∈S}(1 − F_j), G = ⊗_j((1+t)1 − tF_j) = Σ_S t^{|S|}L_S = Σ_E λ^{|E|}Π_E with
  λ = 1 + 2t, and Â = G − 1 ⪰ 0.
- Quadruple (φ₀, φ₁, χ₀, χ₁) of unit vectors: Z = ⟨φ₀χ₁|G|φ₁χ₀⟩, e_kl = ⟨φ_kχ_l|Â|φ_kχ_l⟩,
  π^U_E = ⟨φ₀φ₁|Π_E|φ₀φ₁⟩, π^V_E = ⟨χ₀χ₁|Π_E|χ₀χ₁⟩.
- β = max(2t − 1, 0), B′_t = Σ_E β^{|E|}√(π^U_Eπ^V_E), and B_t = Σ_E w_E√(π^U_Eπ^V_E) with w_E = t^{|E|} (|E| even),
  t^{|E|−1} (|E| odd).
- **(P1)** |Z| ≤ B′_t + √(e₀₀e₁₁). **(Pk)** |Z| ≤ B′_t + √(e₀₀e₁₁)/t. **(O1)** t|Z| ≤ tB_t + √(e₀₀e₁₁).
  For t ≤ 1, (P1) ⇒ (Pk) ⇒ (O1). At t = 1 all three coincide, since β = 1 = w_E and 1/t = 1.
- Homogeneous wedge: ‖x ∧ y‖² := ‖x‖²‖y‖² − |⟨x|y⟩|². Homogeneous energy: e(f, g) := ⟨f g|Â|f g⟩ = ⟨fg|G|fg⟩ − ‖f‖²‖g‖².
- **Symmetry.** Exchanging (φ₀, φ₁) ↔ (χ₀, χ₁) conjugates Z (G commutes with the copy swap), exchanges π^U ↔ π^V and
  leaves e₀₀, e₁₁ unchanged. So (P1), (Pk) and (O1) are invariant under φ ↔ χ.

**TPA** is the conjecture: (P1) holds whenever φ₀ and χ₀ are product states.

---

## 1. The vector form (Lemma 2; PROVED)

Fix a **triple** τ = (φ₀, φ₁, χ₀). Define, with the copy-1 factor contracted:

  v := (⟨φ₀| ⊗ 1) G (|φ₁⟩ ⊗ |χ₀⟩) ∈ H,   N_E := (⟨χ₀| ⊗ 1) Π_E (|χ₀⟩ ⊗ 1),   Ĥ := (⟨φ₁| ⊗ 1) Â (|φ₁⟩ ⊗ 1).

Then for every χ₁: **Z = ⟨χ₁|v⟩, π^V_E = ⟨χ₁|N_E|χ₁⟩, e₁₁ = ⟨χ₁|Ĥ|χ₁⟩**. Also N_E ⪰ 0, Σ_E N_E = 1 (because Σ_EΠ_E = 1 and
‖χ₀‖ = 1), and Ĥ ⪰ 0. The numbers π^U_E and e₀₀ depend on τ only. [VF: to 2·10⁻¹⁵]

**Lemma 2.** Let ω = (ω_E) ≥ 0 and κ′ > 0, and put

  C_τ(ω, κ′) := Σ_E ω_E √(π^U_E) N_E^{1/2}(Ball) + κ′√(e₀₀) Ĥ^{1/2}(Ball)   (Minkowski sum; Ball = closed unit ball of H).

Then |Z| ≤ Σ_E ω_E√(π^U_Eπ^V_E) + κ′√(e₀₀e₁₁) holds for every unit χ₁ **iff** v ∈ C_τ(ω, κ′).

*Proof.* Both sides are homogeneous of degree 1 in χ₁ =: g, so the statement is |⟨g|v⟩| ≤ Σ_E‖A_Eg‖ + ‖A_eg‖ for all g,
where A_E = ω_E√(π^U_E)N_E^{1/2} and A_e = κ′√(e₀₀)Ĥ^{1/2} are Hermitian. The right side is the support function
sup_{u∈C} Re⟨g|u⟩ of the compact convex balanced set C = C_τ(ω, κ′). If v ∈ C, then |⟨g|v⟩| ≤ Σ|⟨A_Eg|w_E⟩| + |⟨A_eg|w_e⟩|
≤ RHS. If v ∉ C, the separation theorem in the real space (H, Re⟨·|·⟩) gives a g with Re⟨g|v⟩ > sup_C Re⟨g|·⟩ = RHS. ∎

We write τ ∈ 𝒯^{P1} if v ∈ C_τ(β^{|E|}, 1), τ ∈ 𝒯^{Pk} if v ∈ C_τ(β^{|E|}, 1/t), and τ ∈ 𝒯^{O1} if v ∈ C_τ(w_E, 1/t).
Equivalently, the statement holds for every χ₁. Mirror triples (φ₀, χ₀, χ₁) with φ₁ free are handled by the φ ↔ χ symmetry.

**Fact (norm of budget vectors).** If x ∈ Σ_E ω_E√(π^U_E)N_E^{1/2}(Ball) with all ω_E ≤ 1, then ‖x‖ ≤ 1:
|⟨g|x⟩| ≤ Σ_E√(π^U_E)‖N_E^{1/2}g‖ ≤ (Σ_Eπ^U_E)^{1/2}(Σ_E⟨g|N_E|g⟩)^{1/2} = ‖g‖. The weights β^{|E|} and w_E are ≤ 1 for t ≤ 1.

---

## 2. Base triples (PROVED, explicit certificates)

**Lemma 1 (one site).** Every one-site triple (a, b, c) (unit vectors in C^d, any d) is in 𝒯^{P1}, for every t ∈ (0, 1].
Explicitly, with r = ⟨b|c⟩ and v = Kb = (1+t)⟨a|b⟩c − t⟨a|c⟩b, take the split of agentO1 Lemma W:
v₁ = x̂(b − r̄c) and v₂ = ŷ(c − rb), where x̂ = (⟨a|b⟩r − ⟨a|c⟩)/(1 − |r|²) and ŷ = (⟨a|b⟩ − ⟨a|c⟩r̄)/(1 − |r|²).
(If |r| = 1, take v₁ = v₂ = 0.) Then

  v = x + y,  x := ⟨a|b⟩c + t v₁,  y := t v₂,

with:
- **energy part.** y ⊥ b and ‖y‖ ≤ t‖a ∧ c‖. Here Ĥ = t(1 − |b⟩⟨b|) and √e₀₀ = √t‖a ∧ c‖, so y ∈ √e₀₀Ĥ^{1/2}(Ball).
- **budget part.** N_∅ = (1 + |c⟩⟨c|)/2, N_1 = (1 − |c⟩⟨c|)/2, u₀ := π^U_∅ = (1 + |⟨a|b⟩|²)/2 and u₁ := π^U_{1} = ‖a ∧ b‖²/2.
  Since v₁ ⊥ c and ‖v₁‖ ≤ ‖a ∧ b‖ (Lemma W), x = √u₀N_∅^{1/2}w₀ + β√u₁N_1^{1/2}w₁ with
  - for t ≥ ½: w₀ = (⟨a|b⟩c + v₁/√2)/√u₀ and w₁ = v₁/√(2u₁). Then ‖w₀‖² ≤ (|⟨a|b⟩|² + ½‖a∧b‖²)/u₀ = 1 and ‖w₁‖ ≤ 1.
    This uses t = (1 + β)/2.
  - for t < ½ (β = 0): w₀ = (⟨a|b⟩c + √2 t v₁)/√u₀, with ‖w₀‖² ≤ (u² + 2t²(1 − u²))/((1 + u²)/2) ≤ 1 iff t ≤ ½
    (u = |⟨a|b⟩|).

[W1: residual 2·10⁻¹³, |⟨b|y⟩| ≤ 4·10⁻¹³, ‖y‖ − t‖a∧c‖ ≤ 1.4·10⁻⁹ and ‖w_E‖ − 1 ≤ 3·10⁻⁹ (round-off of the 1/‖b∧c‖² division at b ≈ c), reconstruction of x to 1·10⁻¹⁴; 1260 triples,
d = 2..4, seven values of t] ∎

By Lemma 2 this is agentO1 Proposition 1 for all χ₁ = h ∈ C^d, in homogeneous form:
|Z₁(b, h)| ≤ σ(b, h) + βα(b, h) + t‖a ∧ c‖‖b ∧ h‖, where Z₁(b, h) := (1+t)⟨a|b⟩⟨h|c⟩ − t⟨a|c⟩⟨h|b⟩,
σ = √(π^U_∅(b)π^V_∅(h)), α = √(π^U_{1}(b)π^V_{1}(h)), and all are homogeneous of degree 1 in b and in h.

**Lemma A′ (anchored).** If z is a product state, (z, φ₁, z) ∈ 𝒯^{P1} for every φ₁, with y = 0 (e₀₀ = 0).
In a z-adapted product basis, v = Σ_x f_x(−t)^{|x|}|x⟩ and N_E|x⟩ = w_E(x)|x⟩ with w_E(x) = 2^{−|x|}[E ⊆ supp x]
(agentOVR [A2], [A3]). Put ρ = 2t/(1+β) ≤ 1. The certificate is
W_E = π_E^{−1/2}Σ_x f_x(−ρ)^{|x|}√(w_E(x))|x⟩: then ‖W_E‖ ≤ 1 and
Σ_Eβ^{|E|}√(π_E)N_E^{1/2}W_E = Σ_x f_x(−ρ(1+β)/2)^{|x|}|x⟩ = v. This is agentO1 Proposition A for all χ₁. ∎

---

## 3. Theorem 1 (one-sided tensor stability; PROVED, all m, d, t ∈ (0, 1])

**Theorem 1.** Let τ₁ = (φ₀¹, φ₁¹, χ₀¹) on sites R₁ and τ₂ = (φ₀², φ₁², χ₀²) on disjoint sites R₂, and
τ = τ₁ ⊗ τ₂ = (φ₀¹φ₀², φ₁¹φ₁², χ₀¹χ₀²). Then:

(a) τ₁, τ₂ ∈ 𝒯^{P1} ⇒ τ ∈ 𝒯^{P1};  (b) τ₁ ∈ 𝒯^{Pk}, τ₂ ∈ 𝒯^{P1} ⇒ τ ∈ 𝒯^{Pk};  (c) τ₁ ∈ 𝒯^{O1}, τ₂ ∈ 𝒯^{P1} ⇒ τ ∈ 𝒯^{O1}.

In words: the statement then holds **for every χ₁ on R₁ ∪ R₂**, including χ₁ entangled across R₁|R₂.
The mirror statement (φ₁ free) holds by symmetry.

*Proof.*
1. **Factorisation.** G = G₁ ⊗ G₂, so v = v₁ ⊗ v₂, N_E = N¹_{E₁} ⊗ N²_{E₂} and π^U_E = π^{U,1}_{E₁}π^{U,2}_{E₂}, where E_i = E ∩ R_i.
   Also (⟨φ₁|⊗1)G(|φ₁⟩⊗1) = (1 + Ĥ₁) ⊗ (1 + Ĥ₂), so

   Ĥ = Ĥ₁⊗1 + 1⊗Ĥ₂ + Ĥ₁⊗Ĥ₂,  and likewise e₀₀ = e₁ + e₂ + e₁e₂  (e_i := e₀₀ of τ_i; agentO1 Lemma 0).

2. **Decompose the factors.** Write v_i = x_i + y_i, with
   - x₁ = Σ_{E₁}ω¹_{E₁}√(π^{U,1}_{E₁})(N¹_{E₁})^{1/2}w¹_{E₁} and y₁ = κ₁√(e₁)Ĥ₁^{1/2}z₁, where (ω¹, κ₁) = (β, 1), (β, 1/t) or (w, 1/t);
   - x₂ = Σ_{E₂}β^{|E₂|}√(π^{U,2}_{E₂})(N²_{E₂})^{1/2}w²_{E₂} and y₂ = √(e₂)Ĥ₂^{1/2}z₂;
   - all w, z have norm ≤ 1.

   By the Fact, ‖x₁‖, ‖x₂‖ ≤ 1.

3. **Budget term.** x₁ ⊗ x₂ = Σ_E ω¹_{E₁}β^{|E₂|}√(π^U_E)N_E^{1/2}(w¹_{E₁} ⊗ w²_{E₂}).
   - For (a) and (b): ω¹_{E₁}β^{|E₂|} = β^{|E|}.
   - For (c): w_{E₁}β^{|E₂|} ≤ w_E, by agentO1's weight lemma.

   Shrinking a ball keeps it inside the ball, so x₁ ⊗ x₂ ∈ Σ_E ω_E√(π^U_E)N_E^{1/2}(Ball).

4. **Energy terms.** For any g ∈ H, with q₁ = ‖(Ĥ₁⊗1)^{1/2}g‖, q₂ = ‖(1⊗Ĥ₂)^{1/2}g‖ and q₁₂ = ‖(Ĥ₁⊗Ĥ₂)^{1/2}g‖:

   |⟨g|y₁⊗x₂⟩| ≤ κ₁√e₁ q₁,  |⟨g|x₁⊗y₂⟩| ≤ √e₂ q₂,  |⟨g|y₁⊗y₂⟩| ≤ κ₁√(e₁e₂) q₁₂.

   Since κ₁ ≥ 1, Cauchy–Schwarz on three terms and step 1 give

   |⟨g|y₁⊗x₂ + x₁⊗y₂ + y₁⊗y₂⟩| ≤ κ₁√(e₁ + e₂ + e₁e₂)·√(q₁² + q₂² + q₁₂²) = κ₁√(e₀₀)‖Ĥ^{1/2}g‖.

5. **Conclusion.** For every g: |⟨g|v⟩| ≤ Σ_E ω_E√(π^U_E)‖N_E^{1/2}g‖ + κ₁√e₀₀‖Ĥ^{1/2}g‖. By Lemma 2 (or directly, at unit
   g = χ₁) this is the claim. ∎

[TP: explicit product certificates for 56 triples built from one-site and anchored blocks (m ≤ 4, d = 2, 3, seven t):
v = X + ΣY_S to 1·10⁻¹⁵, ‖W_E‖ ≤ 1, X = Σ_E A_EW_E to 1·10⁻¹⁵, ‖Ĥ^{+1/2}Y‖ ≤ √e₀₀ (margin 0.09);
(P1) with random entangled χ₁: max gap −0.42]

**Corollary 1.1 (TPA with one product among φ₁, χ₁; PROVED).** If φ₀, φ₁, χ₀ are products, then (P1) holds for every χ₁.
By symmetry the same holds if φ₀, χ₀, χ₁ are products and φ₁ is arbitrary. *Proof.* Lemma 1 and Theorem 1(a), by
induction on m. ∎ (This strictly contains agentO1 Theorem P.)

**Corollary 1.2 (O1 with a half-spectator block; PROVED for t ≤ 1/√2).** For any φ, χ on block A, (φ, φ, χ) ∈ 𝒯^{O1}.
This is agentS1 Theorem 2 with agentOVR Prop 5.3: (O1) holds for every χ₁ when φ₀ = φ₁. Hence, by Theorem 1(c), (O1)
holds for (φ⊗φ₀′, φ⊗φ₁′, χ⊗χ₀′, χ₁) for every χ₁ on A ∪ B and every (φ₀′, φ₁′, χ₀′) ∈ 𝒯^{P1} on B.
Equivalently, AH_tw(t) holds on the orthogonal-site frames u_k = |k⟩φ⊗φ_k′ and v₀ = |0⟩χ⊗χ₀′, with v₁ = |1⟩χ₁ arbitrary.
[TPO: 480 random instances, max O1 gap −0.32]

---

## 4. Lemma 3 (energy–Ptolemy) and Theorem 2 (one non-anchored site); PROVED, all m, d, t ∈ (0, 1]

**Ptolemy for the chordal metric.** For unit x, y, ‖x ∧ y‖ = ‖|x⟩⟨x| − |y⟩⟨y|‖_HS/√2. So x ↦ |x⟩⟨x|/√2 embeds
(projective space, ‖·∧·‖) isometrically into the real inner-product space of Hermitian matrices. Ptolemy's inequality
holds in every real inner-product space, so for all P, Q, R, S (by homogeneity, also unnormalised):

  ‖P∧R‖‖Q∧S‖ ≤ ‖P∧Q‖‖R∧S‖ + ‖P∧S‖‖Q∧R‖.   [PT]

**Pair inequality.** With Ξ := ‖P⊗S − Q⊗R‖² = ‖P‖²‖S‖² + ‖Q‖²‖R‖² − 2Re(⟨P|Q⟩⟨S|R⟩):

  ‖P∧R‖‖Q∧S‖ ≤ ½(‖P∧S‖² + ‖Q∧R‖²) + ½Ξ.   [PI]

*Proof.* Apply AM–GM to the second Ptolemy term. For the first: with u = |⟨P|Q⟩| and w = |⟨R|S⟩|,
‖P∧Q‖‖R∧S‖ = √((‖P‖²‖Q‖² − u²)(‖R‖²‖S‖² − w²)) ≤ ‖P‖‖Q‖‖R‖‖S‖ − uw. The difference of squares is
(‖P‖‖Q‖w − ‖R‖‖S‖u)² ≥ 0. Then AM–GM gives ‖P‖‖Q‖‖R‖‖S‖ ≤ ½(‖P‖²‖S‖² + ‖Q‖²‖R‖²), and uw ≥ Re(⟨P|Q⟩⟨S|R⟩). ∎

**Lemma 3 (energy–Ptolemy inequality).** Let H = C^d ⊗ H_R, where site 1 is first and R is any set of sites. Let
{|y⟩} be **any** orthonormal basis of H_R, and for f, g ∈ H put f_y := (1 ⊗ ⟨y|)f ∈ C^d. Then for every t ∈ (0, 1]:

  t (Σ_y ‖f_y ∧ g_y‖)² ≤ e(f, g).

*Proof.*
1. Write x_y := ‖f_y ∧ g_y‖. Apply [PI] with P = f_y, Q = f_z, R = g_y, S = g_z for y ≠ z:

   (Σ_y x_y)² = Σ_y x_y² + Σ_{y≠z}x_yx_z ≤ Σ_{y,z}‖f_y ∧ g_z‖² + ½Σ_{y≠z}Ξ_{yz}.

2. **[XI]** Σ_{y,z}‖f_y ∧ g_z‖² = ⟨fg|(1 − F₁)⊗1|fg⟩ and ½Σ_{y≠z}Ξ_{yz} = ‖f‖²‖g‖² − Σ_{y,z}⟨f_y|f_z⟩⟨g_z|g_y⟩ = ⟨fg|1⊗(1 − F_R)|fg⟩,
   where F_R = ⊗_{j∈R}F_j is the full swap on R. In the second identity the diagonal terms of Σ_{y,z} cancel.
   [both to 6·10⁻¹⁶]
3. **[OP]** As operators, t(1 − F₁)⊗1 + t·1⊗(1 − F_R) ⪯ G − 1.
   - All F_j commute. On a joint eigenvector, let ℓ ∈ {0, 1} indicate F₁ = −1 and let k = #{j ∈ R: F_j = −1}.
   - The right side is (1+2t)^{ℓ+k} − 1, and the left side is 2tℓ + t(1 − (−1)^k).
   - Cases: (0,0) gives 0 ≤ 0. (1,0) gives 2t ≤ 2t. For ℓ = 0 and k odd, 2t ≤ (1+2t)^k − 1. For ℓ = 0 and k even, 0 ≤ ·.
     For ℓ = 1 and k ≥ 1, 4t ≤ (1+2t)² − 1.
   [min eigenvalue ≥ −1·10⁻¹⁴]
4. Multiply step 1 by t and combine with 2 and 3. ∎ [EN: 420 pairs, max(lhs − rhs) = +6·10⁻¹⁶, equality on the
   Bell-swap pair f ∝ |00⟩ + |11⟩, g ∝ |01⟩ + |10⟩ at t = 1]

**Theorem 2 (one non-anchored site).** Let φ₀ = a ⊗ z and χ₀ = c ⊗ z, where a, c ∈ C^d (site 1) are arbitrary and
z = ⊗_{j∈R}z_j is a product state on the other m − 1 sites. Then for **all** unit φ₁, χ₁ and every t ∈ (0, 1]:

  |Z| ≤ Σ_y t^{|y|}|Z₁(f_y, g_y)| ≤ B′_t + √(e₀₀e₁₁),

where y runs over a z-adapted product basis of H_R (|0⟩_j = z_j), |y| := |supp y|, f_y := (1⊗⟨y|)φ₁, g_y := (1⊗⟨y|)χ₁,
and Z₁ is the one-site Z of (a, ·, c, ·).

*Proof.*
1. **[S1] Expansion.** G = g₁ ⊗ G_R. Contracting with z ⊗ z on R gives (⟨z|⊗1)G_R(1⊗|z⟩) = ⊗_j((1+t)|z_j⟩⟨z_j| − t),
   which is diagonal, with entry (−t)^{|y|} at |y⟩. So Z = Σ_y(−t)^{|y|}Z₁(f_y, g_y). [to 8·10⁻¹⁵]
2. **One site, per y.** By Lemma 1 (homogeneous form),
   |Z₁(f_y, g_y)| ≤ σ_y + βα_y + t‖a∧c‖‖f_y ∧ g_y‖, where σ_y = √(π^{(1)}_∅(f_y)π′^{(1)}_∅(g_y)) and
   α_y = √(π^{(1)}_{1}(f_y)π′^{(1)}_{1}(g_y)).
3. **Budget.**
   - The R-part of φ₀ and of χ₀ is the same z, so π^U_E = Σ_y w_{E_R}(y)π^{(1)}_{E₁}(f_y) and
     π^V_E = Σ_y w_{E_R}(y)π′^{(1)}_{E₁}(g_y). Both are diagonal in y, with w_{E_R}(y) = 2^{−|y|}[E_R ⊆ supp y].
   - Cauchy–Schwarz gives √(π^U_Eπ^V_E) ≥ Σ_y w_{E_R}(y)√(π^{(1)}_{E₁}(f_y)π′^{(1)}_{E₁}(g_y)).
   - Then Σ_{E_R}β^{|E_R|}w_{E_R}(y) = ((1+β)/2)^{|y|} ≥ t^{|y|} (equality for t ≥ ½), so B′_t ≥ Σ_y t^{|y|}(σ_y + βα_y).
4. **Energy.** e₀₀ = t‖a∧c‖², because the R-part is anchored. By Lemma 3 in the basis {|y⟩}, using t^{|y|} ≤ 1:
   t‖a∧c‖Σ_y t^{|y|}‖f_y ∧ g_y‖ ≤ √(t‖a∧c‖²)·√(t(Σ_y‖f_y ∧ g_y‖)²) ≤ √(e₀₀e₁₁).
5. Sum steps 2–4. ∎ [S1: 350 quadruples, m = 2..4 (d = 2), m = 2, 3 (d = 3), seven t; final chain max −6.5·10⁻³]

Theorem 2 contains agentO1 Proposition 1 (R = ∅) and Proposition A (a = c). As a triple statement:
(a⊗z, φ₁, c⊗z) ∈ 𝒯^{P1} for every φ₁, and likewise for the mirror triple.

**Corollary 2.1 (TPA when φ₁ or χ₁ separates the non-anchored sites; PROVED, all t ∈ (0, 1]).** Let φ₀ = ⊗_ja_j and
χ₀ = ⊗_jc_j, and let N = {j : |⟨a_j|c_j⟩| < 1}. Suppose φ₁ = ⊗_b φ₁^{(b)} over a partition of the sites into blocks b
with |b ∩ N| ≤ 1. Then (P1) holds for every χ₁. The same holds with the roles of φ₁ and χ₁ exchanged.

*Proof.* Each block triple (a_b, φ₁^{(b)}, c_b) is in 𝒯^{P1}:
- if b ∩ N = ∅, it is anchored up to phases (Lemma A′);
- if b ∩ N = {j}, apply Theorem 2 with site j and R = b ∖ j (phases of the c_i, i ∈ R, change nothing).

Then apply Theorem 1(a). ∎

Hence (P1), (Pk) and (O1) hold, and AH_tw(t) holds on the corresponding orthogonal-site frames, for every t ∈ (0, 1].
[bug check: advx.py modes tpa1s, split, tpa3 at t = 1 and 2/3, RESULTS.md §2]

---

## 5. Refutation of TPA (and of (Pk), (O1)) at t near 1 (REFUTED, exact)

**Counterexample (m = 2, d = 2, real; t = 1).** In the computational basis (|00⟩, |01⟩, |10⟩, |11⟩), with
c = (cos 1.18, sin 1.18):

  φ₀ = |00⟩,  χ₀ = c ⊗ c,  φ₁ ∝ (1, −0.36, −0.36, 0.33),  χ₁ ∝ (−0.13, 0.05, 0.05, 1).

At t = 1: (P1) gap = (Pk) gap = (O1) gap = **+3.53·10⁻³** (brute-force two-copy computation, `cx_exact_t1.npy`). [REF]

The optimised point `cx_P1_tpa_m2_d2_t1.000.npy` has gap +3.678·10⁻³ at t = 1 and +1.18·10⁻³ at t = 0.99.
- φ₀ and χ₀ are exact products, with angles θ₁ ≈ θ₂ ≈ 1.18 between a_j and c_j.
- φ₁ and χ₁ are weakly entangled (Schmidt coefficients 0.992/0.129 and 0.988/0.155) and real up to a global phase.
- Their overlaps with φ₀, χ₀ are about 0.86.

|Z| = 3.409, B′ = 0.990 and √(e₀₀e₁₁) = 2.415, so this is the energy-dominated regime, near the trivial equality
manifold φ₁ = φ₀, χ₁ = χ₀ (where Z = 1 + e₀₀ and (P1) is an equality for every t).

**Threshold (NUMERICAL).** The re-optimised maximal (P1) gap on the TPA class (`thresh.py`, continuation in t) is:

| class | t = 1 | 0.995 | 0.99 | 0.985 | 0.98 | 0.95 … 0.85 |
|---|---|---|---|---|---|---|
| m = 2, d = 2 (general) | +3.7e−3 | | +1.3e−3 | +2.9e−4 | −2e−8 | < 0 |
| m = 3, d = 2 (general, adv.py) | +4.2e−3 | | | | | < 0 (t = 0.9) |
| m = 3, d = 2 (symmetric, symscan.py) | +4.2e−3 | +1.1e−3 | ≤ 0 | ≤ 0 | ≤ 0 | ≤ 0 |

- Tensoring all four states with |0⟩ on extra sites changes nothing: Z, π, e and the gap are all unchanged. So the m = 2
  counterexamples persist for every m ≥ 2, and the threshold t*(m) is non-increasing in m.
- At m = 2, d = 3 and t = 1 the gap is +3.66e−3.
- Symmetric qubit states at t = 1 give m = 4: +2.5e−3 and m = 6: +3.1e−4; the symmetric violation shrinks with m.
- (Pk) and (O1) on the TPA class are violated only at t = 1 itself: at t = 0.995 the gaps are −9.6e−3 and −1.1e−2.

So **TPA fails for every m ≥ 2 and every t ∈ [0.985, 1]**; its threshold is t* ≈ 0.98. At t ≤ 0.9 (and at t = 2/3, 1/√2, ½, 0.3) no violation was found
(RESULTS.md).

**Consequences.**
- (O1) at t = 1 fails, so AH_tw(1) fails on an orthogonal-site frame with n = 3.
- Every PROVED statement in §§1–4 holds for **all** t ∈ (0, 1]. So the case left open — φ₁ and χ₁ both entangled across
  two non-anchored sites — is exactly where t-dependence must enter. No argument that is valid at t = 1 (Lemma 1/W,
  Lemma 3, Theorem 1, Ptolemy-type identities) can prove TPA there.
- Equivalently, for fixed (φ₀, φ₁, χ₀), (P1) for all **product** χ₁ (Corollary 1.1, mirrored) does **not** imply (P1)
  for all χ₁ at t = 1. The passage from product to entangled test vectors g in Lemma 2 is where the gap sits.

---

## 6. Statements tested on the way

| statement | label |
|---|---|
| TPA ((P1), φ₀, χ₀ products), t ≤ 0.95 | NUMERICAL: m = 2..5 (d = 2) at t = 2/3; m = 2, 3 at t = 1/√2 and 0.9; m = 4 at t = 0.8; m = 2 at t = 0.3, 0.5, 0.95; m = 2, 3 (d = 3) at t = 2/3 |
| TPA for all t ∈ (0, 1] | **REFUTED** (§5): fails for t ∈ [0.985, 1], m = 2 |
| (P1) when φ₁ or χ₁ separates the non-anchored sites | **PROVED** (Cor. 2.1), all t |
| (Pk), (O1) at t = 1 on the TPA class | **REFUTED** (§5); at t = 0.99 NUMERICAL (−9e−9, −1.1e−6), (Pk) also at 0.95 |
| (RS) real split: \|Z − Z_∅\| ≤ √(e₀₀e₁₁), Z_∅ = ⟨χ₁\|⊗_jV_jD\|φ₁⟩ (K_j = V_jD − ts_jJ, d = 2) | **REFUTED**, m = 2 real, gap +0.139 (θ = (0.906, 1.526), t = 2/3); true at m = 1 |
| (Z0) \|⟨χ₁\|⊗V_jD\|φ₁⟩\| ≤ B′_t | NUMERICAL (and immediate from the diagonal Cauchy–Schwarz of Lemma A′) |
| (P1S) sector-split energy \|Z\| ≤ B′_t + Σ_{S≠∅}t^{\|S\|}√(⟨A₀\|L_S\|A₀⟩⟨A₁\|L_S\|A₁⟩) on the TPA class | NUMERICAL m = 2, t = 2/3 (stronger than TPA) |
| EN_N, block version of Lemma 3: (Σ_y t^{\|y\|}√e_N(f_y, g_y))² ≤ e(f, g) for a two-site block N | **REFUTED** (+0.133, m = 3, 4) |
| energy Ptolemy (P) for multi-site energies: 2√(e(x,y)e(x′,y′)) ≤ e(x,y′) + e(x′,y) + tΞ | **REFUTED** (+2.2 at m = 2); true at m = 1 (= [PI]) |

---

## 7. What is proved, and the single remaining gap

**PROVED (all m, n, d; every t ∈ (0, 1], so at t = 2/3):**
- Lemma 2 (vector form of (P1), (Pk), (O1) for a fixed triple).
- Lemma 1 (explicit one-site certificate) and Lemma A′ (anchored).
- **Theorem 1:** 𝒯^{X} ⊗ 𝒯^{P1} ⊆ 𝒯^{X} for X ∈ {P1, Pk, O1}, with χ₁ arbitrary (entangled across the cut).
- **Lemma 3:** t(Σ_y‖f_y ∧ g_y‖)² ≤ e(f, g), for any orthonormal basis of the spectator.
- **Theorem 2:** (P1) for φ₀ = a⊗z, χ₀ = c⊗z, with φ₁, χ₁ arbitrary.
- **Corollary 2.1:** TPA whenever φ₁ or χ₁ is a product across a partition with at most one non-anchored site per block.
  This contains Theorem P, Prop A, Cor. 1.1 and Thm 2.
- **Corollary 1.2:** (O1) for (half-spectator triple) ⊗ (𝒯^{P1} triple) with χ₁ arbitrary, at t ≤ 1/√2.
- AH_tw(t) on all the corresponding orthogonal-site frames u_k = |k⟩φ_k, v_k = |k⟩χ_k, for every n.

**REFUTED:** TPA (and (Pk), (O1)) at t = 1, and TPA on [0.985, 1], with an explicit real m = 2 counterexample.

**The single remaining gap (TPA at t = 2/3 or t ≤ 1/√2).** φ₀ = ⊗a_j and χ₀ = ⊗c_j products, with **both** φ₁ and χ₁
entangled across two sites j, j′ that are both non-anchored (a_j ∦ c_j, a_{j′} ∦ c_{j′}). The smallest instance is
m = 2 with θ₁, θ₂ ∈ (0, π/2] and φ₁, χ₁ both entangled. It is NUMERICAL for t ≤ 0.9 and false for t ≥ 0.985. So a proof
must use t ≤ t*(m) < 1 in an essential way, e.g. through the (Pk)/(O1) slack (1/t − 1)√(e₀₀e₁₁), which vanishes at t = 1.
