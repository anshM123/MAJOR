# AH₂ (agent AH2): proofs

Throughout, two sites A, B of arbitrary dimensions (the target case is d_A = d_B = 3). There are two copies; F_A and F_B swap the A-sites and the B-sites of the copies, F = F_A F_B, L_S = Π_{j∈S}(I − F_j), and P^{s/a}_j = (I ± F_j)/2. For vectors u0, u1, v0, v1 ∈ A⊗B, write ⟨X⟩_x = ⟨u0 v1|X|u1 v0⟩ (cross term) and ⟨X⟩_aa = ⟨u_a v_a|X|u_a v_a⟩. Also

- ζ_S = ⟨L_S⟩_x, so that z_S = t^{|S|} ζ_S,
- E^S_a = ⟨L_S⟩_aa ≥ 0, so that e_a = t E^A_a + t E^B_a + t² E^{AB}_a,
- D_U = ‖u0∧u1‖, with D_U² = ⟨u0u1|I − F|u0u1⟩,
- (D^A_U)² = ½⟨u0u1|(I − F_A)(I + F_B)|u0u1⟩ and (D^B_U)² = ½⟨u0u1|(I + F_A)(I − F_B)|u0u1⟩.

The last two satisfy (D^A_U)² + (D^B_U)² = D_U². The same definitions apply with V.

For an operator C on A⊗B, define ℓ_S(C) = Σ_{K⊆S} (−1)^{|K|} ‖Tr_K C‖² and its polarisation ℓ_S(X, Y). For rank-one A = u0v0† and B = u1v1†, the swap trick gives ⟨Tr_K A, Tr_K B⟩ = ⟨u0 v1|F_K|u1 v0⟩. Hence

  ℓ_S(A, B) = ζ_S  and  ℓ_S(A) = E^S_0.  (0.1)

(0.1) was checked numerically in check0.py and verifyP1.py.

---

## 1. Reformulation and the t-linearity reduction (PROVED)

**Lemma 1.1.** AH₂(t) holds for a frame if and only if, for all complex α, β and all unit phases λ_A, λ_B, λ_AB, with A = αu0v0†, B = βu1v1† and C_S = A + λ_S B:

  t ℓ_A(C_A) + t ℓ_B(C_B) + t² ℓ_AB(C_AB) ≥ −2t σ₁σ₂,  where σ₁σ₂ = |αβ| D_U D_V.  (1.1)

*Proof.* By (0.1), ℓ_S(A + λB) = |α|²E^S_0 + |β|²E^S_1 + 2 Re(ᾱβλ ζ_S). So the left side of (1.1) equals |α|²e0 + |β|²e1 + 2 Re(ᾱβ Σ_S λ_S z_S). Its minimum over the phases is |α|²e0 + |β|²e1 − 2|αβ| Σ_S|z_S|. Minimising over |α|/|β| gives the AH₂ inequality.

The singular-value product is independent of the phases, because Λ²(C_S) = αβλ_S (u0∧u1)(v0∧v1)†. ∎

**Corollary 1.2 (linearity in t).** For a fixed frame and fixed α, β, λ, divide (1.1) by t:

  ℓ_A(C_A) + ℓ_B(C_B) + 2σ₁σ₂ + t·ℓ_AB(C_AB) ≥ 0.

This is affine in t. So

  AH₂(0) and AH₂(1) together imply AH₂(t) for every t ∈ [0, 1], in particular for t = 2/3.

Here AH₂(0) is the statement ℓ_A(C_A) + ℓ_B(C_B) ≥ −2σ₁σ₂, which is the t → 0 limit of AH₂(t)/t. AH₂(1) is the "phased L1" inequality:

  ‖Tr_A C_A‖² + ‖Tr_B C_B‖² + ‖Tr_A C_AB‖² + ‖Tr_B C_AB‖²
    ≤ ‖C_A‖² + ‖C_B‖² + ‖C_AB‖² + |Tr C_AB|² + 2σ₁σ₂.

When C_A = C_B = C_AB this is exactly L1, which proves H₂.

The same argument applies to the "separated" form (II′) of §3: its t-version is affine in t after dividing by t.

---

## 2. Theorem P1: one-site Ptolemy with an ancilla (PROVED, all dimensions)

**Theorem P1.** For all u0, u1, v0, v1 ∈ A⊗B, with any d_A and d_B:

  |⟨u0 v1|L_A|u1 v0⟩| ≤ D^A_U D^A_V + √(⟨u0v0|L_A|u0v0⟩ ⟨u1v1|L_A|u1v1⟩).

Equivalently, for every C = u0v0† + u1v1†:

  ‖Tr_A C‖² ≤ ‖C‖² + 2 D^A_U D^A_V.

Since D^A_U D^A_V = σ₁σ₂ κ_A κ'_A with κ_A ≤ 1, this refines ‖Tr_A C‖₂ ≤ ‖C‖₁. Here κ_A² is the fraction of the 2-vector of ran C that is antisymmetric on A and symmetric on B.

**Proof.**

*Step 0 (logical register).* Put ψ = u0⊗|0⟩ + u1⊗|1⟩ and φ = v0⊗|0⟩ + v1⊗|1⟩ in A⊗B⊗L, with L = C². Let F_L swap the L registers. For Hermitian X,

  ⟨ψφ|X⊗F_L|ψφ⟩ = Σ_{k,l} ⟨u_k v_l|X|u_l v_k⟩ = ⟨X⟩_00 + ⟨X⟩_11 + 2 Re⟨X⟩_x.

Next, P^a_L(ψ⊗ψ) = ½(u0⊗u1 − u1⊗u0)⊗(|01⟩ − |10⟩), and P^a_A(I − F) = P^a_A(I + F_B). Hence

  G_A(ψ) := ⟨ψψ|P^a_A⊗P^a_L|ψψ⟩ = (D^A_U)².

This was checked numerically in verifyP1.py. Rescaling and rephasing the components of ψ and φ absorbs α and β. So P1 is equivalent to

  ⟨ψφ|L_A⊗F_L|ψφ⟩ ≥ −2√(G_A(ψ) G_A(φ))  for all ψ, φ ∈ A⊗B⊗C².

Using ψ → sψ and φ → φ/s, this is in turn equivalent to

  Φ := ⟨ψφ|L_A⊗F_L|ψφ⟩ + G_A(ψ) + G_A(φ) ≥ 0.

*Step 1 (pass to marginals).* Every operator in Φ acts as the identity on B and B′. So with ρ = Tr_B|ψ⟩⟨ψ| and σ = Tr_B|φ⟩⟨φ|, both PSD on A⊗L, and Π := P^a_A⊗P^a_L:

  Φ = 𝔅(ρ, σ) + Q(ρ) + Q(σ),  where 𝔅(ρ, σ) = Tr[(L_A⊗F_L)(ρ⊗σ)] and Q(ρ) = Tr[Π(ρ⊗ρ)] ≥ 0.

𝔅 is real and bilinear. Every PSD ρ occurs once d_B ≥ rank ρ. In blocks ρ = Σ ρ_kl ⊗ |k⟩⟨l|, and with a(Y, Z) = Tr[P^a_A(Y⊗Z)] = ½(TrY·TrZ − Tr YZ):

  𝔅 = 2 Σ_{kl} a(ρ_kl, σ_lk)  and  Q(ρ) = a(ρ00, ρ11) − a(ρ01, ρ10).

*Step 2 (reduce to d_A = 2).* Write P^a_A = Σ_{i<j} |ω_ij⟩⟨ω_ij|, where ω_ij is the antisymmetric vector of span{e_i, e_j}. Then a(Y, Z) is the sum over pairs i < j of the same form evaluated on the compressions of Y and Z to span{e_i, e_j}. Φ is built only from a(·,·) applied to blocks. So

  Φ(ρ, σ) = Σ_{i<j} Φ₂(ρ^{(ij)}, σ^{(ij)}),

where each ρ^{(ij)} = (P_ij⊗I)ρ(P_ij⊗I) is PSD and Φ₂ is the d_A = 2 expression. It therefore suffices to prove Φ₂ ≥ 0.

*Step 3 (pure states: von Neumann).* For ρ = xx† and σ = yy†, Φ ≥ 0 is P1 with d_B = 1. In that case F_B = 1, so D^A_U = ‖u0∧u1‖, D^A_U D^A_V = σ₁σ₂, and ℓ_A(C) = ‖C‖² − |Tr C|². The inequality becomes |Tr C| ≤ ‖C‖₁, because ‖C‖₁² = ‖C‖² + 2σ₁σ₂ at rank ≤ 2. Using homogeneity (ρ → sρ, σ → σ/s), it follows that

  𝔅(ρ′, σ′) ≥ −2√(Q(ρ′)Q(σ′))  for all rank-one ρ′, σ′.

*Step 4 (Uhlmann/Wootters decomposition, d_A = 2).* Since Λ²C² is one-dimensional, Π = |θ⟩⟨θ| with θ = χ_A⊗χ_L. Then θ is symmetric under the copy swap, so ⟨θ|x⊗y⟩ = xᵀMy with M = Mᵀ.

Write ρ = Σ_{k≤r} w_k w_k†, set τ_kl = w_kᵀ M w_l, and note Q(ρ) = ‖τ‖_F². Take the Takagi factorisation τ = VΛVᵀ with Λ = diag(λ_k). Any U with U†U = I gives a decomposition ρ = Σ_s x_s x_s† with x_s = Σ_k U_sk w_k, and then ⟨θ|x_s⊗x_s⟩ = (UτUᵀ)_ss.

Choose U = HV†. Let H have rows h_ε = 2^{−(r−1)/2}(e^{iθ₁/2}, ε₂e^{iθ₂/2}, …, ε_r e^{iθ_r/2}), one for each ε ∈ {±1}^{r−1}. Then H†H = I, and every diagonal entry (HΛHᵀ)_εε equals 2^{−(r−1)} Σ_k λ_k e^{iθ_k}. Hence

  Σ_s √Q(x_s x_s†) = |Σ_k λ_k e^{iθ_k}|.

Choose signs e^{iθ_k} = ±1 greedily: take the λ_k in decreasing order and give each the sign opposite to the current partial sum. This gives |Σ ±λ_k| ≤ max λ_k ≤ ‖λ‖₂ = √Q(ρ).

*Step 5.* Decompose σ in the same way into y_{s′}. Then

  𝔅(ρ, σ) = Σ_{s,s′} 𝔅(x_s x_s†, y_{s′} y_{s′}†)
     ≥ −2 (Σ_s √Q(x_s)) (Σ_{s′} √Q(y_{s′}))
     ≥ −2 √(Q(ρ)Q(σ))
     ≥ −Q(ρ) − Q(σ).

So Φ₂ ≥ 0. ∎

The whole chain (the explicit decompositions, the roof bound, pairwise Ptolemy and Φ ≥ 0) was checked end to end on random mixed states in verifyR2.py. The largest violation was below 1e−14.

**Corollary 2.1 (AH₂ at t → 0, i.e. AH₂(0)) — PROVED.** For every frame,

  |ζ_A| + |ζ_B| ≤ D_U D_V + √((E^A_0 + E^B_0)(E^A_1 + E^B_1)).

Equivalently, AH₂(t)/t holds at t = 0, which is one endpoint in Corollary 1.2.

*Proof.* Apply P1 at site A, and P1 at site B (swap the roles of the sites). Then use Cauchy–Schwarz twice: D^A_U D^A_V + D^B_U D^B_V ≤ D_U D_V, because (D^A)² + (D^B)² = D², and √(ab) + √(cd) ≤ √((a + c)(b + d)). ∎

---

## 3. What remains (CONJECTURE, NUMERICAL)

By Corollary 1.2, AH₂ at t = 2/3 follows from the single endpoint statement AH₂(1), the phased L1 inequality. It would also follow from the stronger separated inequality:

  (II′)  |ζ_A| + |ζ_B| + |ζ_AB| ≤ D^A_U D^A_V + D^B_U D^B_V + Σ_{S∈{A,B,AB}} √(E^S_0 E^S_1).

(II′) is P1 at A plus P1 at B, plus the claim that the cross term ζ_AB = ⟨L_A L_B⟩_x is paid by the two P1 slacks together with √(E^{AB}_0 E^{AB}_1). Neither statement is proved here; see RESULTS.md for the numerics and for the decompositions that are refuted.
