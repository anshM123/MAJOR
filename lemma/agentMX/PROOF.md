# Agent MX: proofs

This file proves four things:

- **(MX)** for all K.
- **FP1 (family-P1) for all anchors, all local dimensions and all K**, in the stronger trace-norm form. Consequently AMAH₂(0) holds for every d.
- A **family P1×** at qubit sites.
- **AMAH₂(1) at d_A = d_B = 2**, and hence **AMAH₂(t) for all t ∈ [0,1] at d = 2**, for all K.

Each step was checked numerically. The scripts are in this folder; run them as `python3 -I <script>` from `lemma/agentMX/`. §5 lists the checks.

---

## 0. Definitions and conventions (re-checked against agentAMAH2)

**Operators.**
- Two sites A and B. Two copies. F_A and F_B swap the A-sites (resp. B-sites) of the copies.
- L_A = I − F_A, L_B = I − F_B, L_AB = L_A L_B.

**Basic quantities** (for vectors in A⊗B):
- ζ_S(u0,u,v0,v) = ⟨u0⊗v|L_S|u⊗v0⟩;
- E^S(x,y) = ⟨x⊗y|L_S|x⊗y⟩;
- D^A(x,y)² = ½⟨xy|(I−F_A)(I+F_B)|xy⟩, and D^B is defined symmetrically.

**Family data.** Anchors u0, v0 and a family (u^k, v^k), k = 1..K.
- Cross matrices: **Z_S[k,l] := ζ_S(u0,u^k,v0,v^l)**, of size K×K.
- (D^A_U)² = Σ_k D^A(u0,u^k)², and likewise for D^A_V, D^B_U, D^B_V.
- E^S_0 = E^S(u0,v0) and E^S_1 = Σ_{k,l} E^S(u^k,v^l).

**FP1** (agentAMAH2 §3) is

  Σ_k |ζ_A(k)| ≤ D^A_U D^A_V + √(E^A_0 E^A_1),

where ζ_A(k) = Z_A[k,k]. **Strong FP1** replaces the left side by ‖Z_A‖₁.

**Remark 0.1 (strong forms cost nothing).**
1. Take unitaries G, G′ acting on the family index:
   - u^k ↦ Σ_j G_kj u^j;
   - v^l ↦ Σ_j G′_lj v^j.
2. These maps leave the following unchanged:
   - every D-term, because D_U² is a fixed PSD quadratic form summed over k;
   - every E^S_1, which depends only on ρ_U = Σ|u^k⟩⟨u^k| and ρ_V.
3. Z_S is linear in u^k and antilinear in v^l, so it maps to G Z_S G′†.
4. Since max_{G,G′} Σ_k |(G Z G′†)_kk| = ‖Z‖₁, any statement "Σ_k |Z_S[k,k]| ≤ (invariant RHS) for all families" is equivalent to its trace-norm version.

The same applies to sums over S when a separate unitary is allowed for each S. That is the FD-type form.

### Matrix language at d_A = 2

**Identification.** Identify u ∈ C²⊗C^{d_B} with U ∈ C^{2×d_B} (rows A). Let ε = [[0,1],[−1,0]] and

  **Π(X,Y) := XᵀεY** (a d_B × d_B matrix).

**Lemma 0.2.**
- ζ_A(u0,u,v0,v) = ⟨Π(U0,V), Π(U,V0)⟩;
- E^A(x,y) = ‖Π(X,Y)‖²;
- D^A(x,y) = ‖sym Π(X,Y)‖, where sym M = (M+Mᵀ)/2.

*Proof.*
1. At d_A = 2, I − F_A = |ε⟩⟨ε|_{AA′} ⊗ I, with |ε⟩ = |01⟩ − |10⟩.
2. ⟨ε|_{AA′}(x⊗y) = Σ_{bb′} Π(X,Y)_{bb′}|bb′⟩. This gives the first two formulas.
3. The factor ½(I + F_B) turns ‖Π‖² into ‖sym Π‖². ∎

(Checked against brute-force swap operators in fp1_nf.py and star_check.py.)

**2×2 facts used throughout.**
- adj M := (Tr M)I − M = εMᵀεᵀ = εᵀMᵀε.
- M⁰ := M − (Tr M/2)I.
- M − adj M = 2M⁰.
- MᵀεM = (det M)ε.
- sym(εM) = εM⁰.

---

## 1. (MX): re-derivation, a correction to the normal form, and a short proof

**Proposition 1.1 (re-derivation, PROVED).** Take u0 = v0 = Φ = I/√2 and W := adj V. Then twice FP1 is exactly

  **(MX)** Σ_k |⟨W_k,U_k⟩| ≤ √(Σ‖U_k⁰‖²)·√(Σ‖W_k⁰‖²) + √(2 Σ_{k,l} ‖W_l U_k‖²).

(mx_equiv.py (1): the three terms agree with 2×FP1 to 5·10⁻¹⁶.)

**Remark 1.2 (the normal form in agentAMAH2 Prop 3.2(c) is not general).**

1. **The action.** FP1 is covariant under
   - (M, O, O′) ∈ GL(2)_A × U(B_u) × U(B_v), acting by U ↦ MUO and V ↦ MVO′;
   - every term is multiplied by |det M|².

   Note that the u-side and v-side B-spaces never meet, so O and O′ are independent.

2. **The invariant.** The only invariant of the anchors is the singular-value ratio of U0⁻¹V0.

3. **Consequences.**
   - The pair u0 = v0 = √p0|00⟩ + √p1|11⟩ is mapped by M = Λ⁻¹ to u0 = v0 = I. So "FP1 at p0 ≠ p1" in that normal form is literally (MX) (mx_equiv.py (2), agreement to 7·10⁻¹⁶).
   - The **general** normal form is **U0 = I, V0 = Λ = diag(λ, 1/λ)**. This is treated in §2.

**Theorem 1.3 ((MX), PROVED, all K).**

*Proof (short, pinching).*

1. **Split each W_l.** Let {e_i^l} be an eigenbasis of W_l†W_l. Let N_l be the pinching of W_l in that basis, and put E_l = W_l − N_l. Then:
   - N_l N_l† = Σ_i |⟨e_i,W_l e_i⟩|² e_ie_i† ≤ Σ_i ‖W_l e_i‖² e_ie_i† = W_l†W_l;
   - E_l is off-diagonal, hence traceless;
   - ‖E_l‖² = ‖W_l⁰‖² − ½|⟨e_1,W_le_1⟩ − ⟨e_2,W_le_2⟩|² ≤ ‖W_l⁰‖².

2. **Split the pairing.** ⟨W_k,U_k⟩ = Tr(N_k†U_k) + ⟨E_k,U_k⁰⟩.

3. **The E-part.** By Cauchy–Schwarz, the second terms sum to at most √(Σ‖E‖²)·√(Σ‖U⁰‖²) ≤ D-term.

4. **The N-part.**
   - Let M be the 2K×2K block matrix with blocks N_l†U_k. It has rank ≤ 2.
   - So Σ_k θ_k Tr(N_k†U_k) = Tr((Θ⊗I)M) ≤ ‖M‖₁ ≤ √2‖M‖₂.
   - Finally ‖M‖₂² = Tr(Σ_l N_lN_l† · Σ_k U_kU_k†) ≤ Σ_{k,l}‖W_lU_k‖². ∎

(mx_proof_check.py: every link holds on 20 000 random and degenerate families, up to rounding.)

This is the case Λ = I of the general proof below.

---

## 2. FP1 for all anchors (PROVED)

**Theorem 2.1 (strong FP1).** For all d_A, d_B, all anchors and all K:

  ‖Z_A‖₁ ≤ D^A_U D^A_V + √(E^A_0 E^A_1).

In particular FP1 holds: Σ_k |ζ_A(k)| ≤ ‖Z_A‖₁.

**Reductions.**

**(R1) Pair compression: d_A = 2 suffices.** (agentAMAH2 Prop 3.2(a).)
- P^a_A = Σ_{i<j}|ω_ij⟩⟨ω_ij| and L_A = 2P^a_A ⊗ I. Each ⟨ω_ij|(x⊗y) sees only the compressions Π_ij x and Π_ij y.
- Hence the following split exactly as sums over the planes (ij) of the compressed data:
  - Z_A = Σ_{(ij)} Z_A^{(ij)};
  - E^A_{0,1} = Σ E^{(ij)}_{0,1};
  - (D^A_U)² = Σ (D^{(ij)}_U)².
- Apply the d_A = 2 result to each plane. Then ‖Z_A‖₁ ≤ Σ‖Z^{(ij)}‖₁, followed by Cauchy–Schwarz over the planes.

(t11_checks.py (3) in agentAMAH2: error 10⁻¹⁴.)

**(R2) Support restriction: d_B = 2 on each side.**
- Let S_u = supp_B(u0) and S_v = supp_B(v0). With d_A = 2, each has dimension ≤ 2.
- Write U0 = [U0′ 0] and U = [U_∥ U_⊥] in a B_u-basis adapted to S_u, and similarly for V.
- **ζ_A is unchanged.** ⟨Π(U0,V), Π(U,V0)⟩ only sees the S_u-rows and S_v-columns, so ζ_A = ⟨Π(U0′,V_∥), Π(U_∥,V0′)⟩.
- **The right side only decreases.**
  - ‖Π(U,V)‖² is a sum of four orthogonal blocks.
  - ‖sym Π(U0,U)‖² = ‖sym Π(U0′,U_∥)‖² + ½‖Π(U0′,U_⊥)‖².

(t11_checks.py (4).)

**(R3) Normal form.**
- **Covariance.** Π(MXO, MYO′) = det(M)·OᵀΠ(X,Y)O′. So every term of Theorem 2.1 is multiplied by |det M|². Also sym(OᵀPO) = Oᵀ(sym P)O.
- **Homogeneity.** The statement has degree 1 in v0.
- **The map.** For invertible U0, V0:
  - M = U0⁻¹ gives U0 = I;
  - the SVD of U0⁻¹V0 then gives V0 = Λ = diag(λ, 1/λ) with det Λ = 1.
- **Singular anchors** follow by continuity.

**Lemma 2.2 (reformulation, PROVED).** In this normal form put X_k := adj U_k and Y_l := Λ⁻¹V_l. Then:

- Z_A[k,l] = Tr(Y_l†ΛX_kΛ);
- E^A(u^k,v^l) = ‖X_kΛY_l‖²;
- E^A_0 = TrΛ²;
- D^A(u0,u^k) = ‖X_k⁰‖;
- D^A(v0,v^l) = ‖Y_l⁰‖.

*Proof.*
1. **Cross term.** Π(I,V) = εΛY and Π(U,Λ) = UᵀεΛ. So ζ = Tr(Y†Λ·εᵀUᵀε·Λ) = Tr(Y†Λ(adj U)Λ).
2. **Energy.** ‖UᵀεV‖ = ‖εᵀUᵀεV‖ = ‖(adj U)ΛY‖. Also E0 = ‖εΛ‖² = TrΛ².
3. **u-side wedge.** D(u0,u) = ‖sym(εU)‖ = ‖U⁰‖ = ‖(adj U)⁰‖.
4. **v-side wedge.** D(v0,v) = ‖sym(ΛεΛY)‖ = ‖sym(εY)‖ = ‖Y⁰‖, because ΛεΛ = (det Λ)ε = ε. ∎

(star_check.py: agreement with brute-force FP1 to 4·10⁻¹⁶.)

So Theorem 2.1 is equivalent to the following: for X_k, Y_k ∈ M_2 and Λ > 0 with det Λ = 1,

  ‖[Tr(Y_l†ΛX_kΛ)]_{kl}‖₁ ≤ √(Σ‖X_k⁰‖²)·√(Σ‖Y_k⁰‖²) + √(TrΛ² · Σ_{k,l}‖X_kΛY_l‖²).   (*)

**Lemma 2.3 (D-cost identity, PROVED).**

*Setting.*
- Λ > 0 is 2×2 with det Λ = 1 (not necessarily diagonal).
- {f_1, f_2} is any orthonormal basis, and J = f_1f_1† − f_2f_2†.
- η = ⟨f_1, Λ⁻²f_2⟩.
- For Y ∈ M_2, put Z = ΛYΛ, and let O be its f-off-diagonal part.

*Statement.*

  ‖Y⁰‖² − ‖O‖² = ½|Tr(Λ⁻¹JΛY)|² + 2 Re( η̄ · ⟨f_1, ΛYY†Λ f_2⟩ ).

*Proof.*
1. **Coordinates.** Work in the f-basis. Write H := Λ⁻² = [[h1, η],[η̄, h2]], with h1h2 − |η|² = 1, and Z = [[a,b],[c,d]].
2. **Rewrite the three ingredients.**
   - Y = Λ⁻¹ZΛ⁻¹, so ‖Y⁰‖² = Tr(HZHZ†) − ½|Tr(HZ)|²;
   - ‖O‖² = |b|² + |c|²;
   - ΛYY†Λ = ZHZ†, so the last bracket is P := (ZHZ†)_12 = (ah1 + bη̄)c̄ + (aη + bh2)d̄.
3. **The identity becomes**

     Tr(HZHZ†) − ½|Tr HZ|² − |b|² − |c|² − η̄P − ηP̄ = ½|h1a + η̄b − ηc − h2d|².

   Here h1a + η̄b − ηc − h2d = Tr(HJZ) = Tr(Λ⁻¹JΛY).
4. **Both sides are Hermitian forms in (a,b,c,d).**
   - The left side has coefficient matrix Q − η̄P − ηP̄.
   - The right side has coefficient matrix ½vv*, with v = (h1, η̄, −η, −h2).
   - These agree entry by entry once h1h2 = 1 + |η|² is used.
   - Example entry: the (b,b) coefficient of Q is h1h2 − ½|η|² − 1 = ½|η|², which equals ½|v_2|².
   - Full tables: dc_sym2.py, verified symbolically. ∎

(Also checked numerically for random non-diagonal Λ and bases, to 10⁻¹³: fp1_proof_check.py (ii).)

**Proof of (*), and hence of Theorem 2.1.**

1. **Reduce to the diagonal.**
   - Let Q be the unitary with Re Tr(QA) = ‖A‖₁, and put Ỹ_k = Σ_l conj(Q_lk) Y_l.
   - Then ΣỸỸ† = ΣYY†, Σ‖Ỹ⁰‖² = Σ‖Y⁰‖², and the energy is unchanged.
   - Also ‖A‖₁ = Re Σ_k Tr(Ỹ_k†ΛX_kΛ).
   - So it suffices to bound Re Σ_k Tr(Y_k†ΛX_kΛ) for an arbitrary family.

2. **Choose the basis.**
   - Let C := Σ_k Y_kY_k†.
   - Let {f_i} be an eigenbasis of ΛCΛ, with eigenvalues κ_i = Σ_k‖Y_k†Λf_i‖².
   - Split Z_k := ΛY_kΛ = P_k + O_k (f-diagonal + f-off-diagonal).

3. **Split the pairing.** Tr(Y_k†ΛX_kΛ) = ⟨Z_k, X_k⟩ = ⟨P_k, X_k⟩ + ⟨O_k, X_k⁰⟩. Here O_k is traceless.

4. **(a) Energy part.**
   - The diagonal entries satisfy z_{k,ii} = ⟨Y_k†Λf_i, Λf_i⟩, so |z_{k,ii}| ≤ ‖Y_k†Λf_i‖·‖Λf_i‖.
   - Also |⟨f_i, X_kf_i⟩| ≤ ‖X_kf_i‖.
   - Apply Cauchy–Schwarz over k and then over i:

       Σ_k |⟨P_k,X_k⟩| ≤ Σ_i ‖Λf_i‖ √κ_i √(Σ_k‖X_kf_i‖²) ≤ √(Σ_i‖Λf_i‖²) · √(Σ_{k,i} κ_i‖X_kf_i‖²) = √(TrΛ²) · √(Σ_{k,l}‖X_kΛY_l‖²).

   - The last equality uses Σ_l‖X_kΛY_l‖² = Tr(X_kΛCΛX_k†) = Σ_i κ_i‖X_kf_i‖².

5. **(b) D-part.**
   - Σ_k |⟨O_k, X_k⁰⟩| ≤ √(Σ‖O_k‖²) · √(Σ‖X_k⁰‖²).
   - Sum Lemma 2.3 over k. The η-term vanishes, because Σ_k⟨f_1, ΛY_kY_k†Λf_2⟩ = ⟨f_1, ΛCΛf_2⟩ = 0.
   - So Σ‖O_k‖² = Σ‖Y_k⁰‖² − ½Σ_k|Tr(Λ⁻¹JΛY_k)|² ≤ Σ‖Y_k⁰‖².

6. **Combine.** Add (a) and (b). ∎

(fp1_proof_check.py checks every link (i), (ii), (iii) on 40 000 families with K ≤ 4, diagonal and non-diagonal Λ, and rank-deficient or near-diagonal members. All gaps are ≥ −5·10⁻¹⁴, and the identities hold to 2·10⁻¹³.)

**Corollary 2.4 (AMAH₂(0), PROVED for every d and K, also in trace-norm form).**
- Apply Theorem 2.1 at A and at B, then Cauchy–Schwarz, using (D^A)² + (D^B)² = D².
- This gives ‖Z_A‖₁ + ‖Z_B‖₁ ≤ D_U D_V + √((E^A_0+E^B_0)(E^A_1+E^B_1)).
- This is agentAMAH2 Prop 3.1, now unconditional.

---

## 3. Family P1× and AMAH₂(1) at qubit sites (d_A = d_B = 2)

**Definitions** (P1X notation):
- S(u0,u) := U0εUᵀ − UεU0ᵀ ∈ Sym²A, with ‖S‖ = 2D^B(u0,u);
- T(u0,u) := U0ᵀεU − UᵀεU0 ∈ Sym²B, with ‖T‖ = 2D^A(u0,u);
- ⟨P,Q⟩_det := TrP TrQ − Tr(PQ);
- σ_kl := ⟨S(u0,u^k), S(v0,v^l)⟩_det and τ_kl := ⟨T(u0,u^k), T(v0,v^l)⟩_det. These are K×K matrices.

**Theorem 3.1 (family P1×_A, PROVED).** At d_A = d_B = 2, for all K:

  ‖Z_A‖₁ + ¼‖σ‖₁ ≤ D^A_U D^A_V + √(E^A_0 E^A_1).

The mirror statement (family P1×_B) also holds: ‖Z_B‖₁ + ¼‖τ‖₁ ≤ D^B_U D^B_V + √(E^B_0 E^B_1).

At K = 1 this is P1X's P1×_A. For families the correction is the *trace norm* of the K×K cross matrix σ, which is stronger than its Frobenius norm.

*Proof.*

1. **Covariance.** Under (M,O,O′), S ↦ det(O)·MSMᵀ on the u-side and S ↦ det(O′)·MSMᵀ on the v-side. Also ⟨MSMᵀ, MS′Mᵀ⟩_det = det(M)²⟨S,S′⟩_det. So σ is multiplied by one common factor of modulus |det M|². Therefore the normal form of (R3) applies.

2. **The correction in normal form.**
   - S(u0,u) = (adj U − U)ε = 2X⁰ε.
   - S(v0,v) = Λ(εYᵀ − Yε)Λ = −2ΛY⁰εΛ.
   - Using adj(ABC) = adj C adj B adj A, adj ε = −ε and εΛ⁻¹ε = −Λ, this gives σ_kl = 4 s_kl with s_kl := Tr(X_k⁰ΛY_l⁰Λ⁻¹).

   (fax_proof_check.py "sig": σ = ±4s to 5·10⁻¹⁵.)

   So the theorem is: ‖A‖₁ + ‖s‖₁ ≤ RHS of (*).

3. **Reduce to one family and one contraction.**
   - As in §2, remix the Y-family by the unitary that realises ‖A‖₁. Then s ↦ s̃Qᵀ.
   - So ‖A‖₁ + ‖s‖₁ = Re Σ_k Tr(X_kΦ_k) for some unitary 𝐆, where

       Φ_k := Z_k† + Σ_l 𝐆_lk (Z_lH)⁰,  Z_l = ΛY_lΛ,  H = Λ⁻².

   - This uses Tr(X_k(Z_lH)⁰) = Tr(X_k⁰ΛY_lΛ⁻¹) = s_kl.

4. **Split each term.** Take f, κ_i, P_k, O_k as in §2, and δ_l := Tr(HJZ_l) = Tr(Λ⁻¹JΛY_l). In the f-basis:
   - the diagonal of Z_lH has traceless part (δ_l/2)J, because (ZH)_11 − (ZH)_22 = Tr(JZH);
   - so (Z_lH)⁰ = (δ_l/2)J + R_l, where R_l is the f-off-diagonal part of Z_lH.

   Set

     N_k := P_k† + Σ_l 𝐆_lk R_l,  E_k := O_k† + ½(Σ_l 𝐆_lk δ_l) J.

   Then Φ_k = N_k + E_k, and E_k is traceless.

5. **D-part.**
   - Re Σ Tr(X_k⁰E_k) ≤ √(Σ‖X_k⁰‖²) · √(Σ‖E_k‖²).
   - Off-diagonal and diagonal parts are orthogonal, and ‖𝐆‖ ≤ 1, so

       Σ‖E_k‖² = Σ‖O_k‖² + ½‖𝐆ᵀδ‖² ≤ Σ‖O_k‖² + ½‖δ‖² = Σ‖Y_k⁰‖²,

     where the last equality is Lemma 2.3 summed. **The diagonal part of the correction uses exactly the budget that the D-cost identity left over.**

6. **Energy part.**
   - Re Σ_k Tr(X_kN_k) = Re Σ_{k,i} (f_i†N_k)(X_kf_i) ≤ √(Σ_{k,i}κ_i‖X_kf_i‖²) · √(Σ_{k,i}κ_i⁻¹‖f_i†N_k‖²).
   - Row i of N_k has the diagonal entry conj(z_{k,ii}) and the off-diagonal entry Σ_l𝐆_lk (Z_lH)_ij (j ≠ i). Since ‖𝐆‖ ≤ 1,

       Σ_k‖f_i†N_k‖² ≤ Σ_k ( |⟨v_k, Λf_i⟩|² + |⟨v_k, Λ⁻¹f_j⟩|² ),  v_k := Y_k†Λf_i.

   - The vectors Λf_i and Λ⁻¹f_j are **orthogonal**, since ⟨Λf_i, Λ⁻¹f_j⟩ = ⟨f_i,f_j⟩ = 0.
   - They also have **equal norms**: ‖Λ⁻¹f_j‖² = (Λ⁻²)_jj = (adj Λ²)_jj = (Λ²)_ii = ‖Λf_i‖².
   - So the bracket is ≤ ‖v_k‖²‖Λf_i‖², and Σ_k‖v_k‖² = κ_i.
   - Hence Σ_{k,i}κ_i⁻¹‖f_i†N_k‖² ≤ Σ_i‖Λf_i‖² = TrΛ². Rows with κ_i = 0 vanish identically.

7. **Combine.** Adding steps 5 and 6 gives the theorem. ∎

(fax_proof_check.py checks every link on 3000 families, K ≤ 4:
- the realised value equals ‖A‖₁ + ‖s‖₁ to 3·10⁻¹⁵;
- Φ = N + E holds and E is traceless;
- the D-budget, the energy budget, the orthogonality and the equal norms hold, all up to rounding.)

**Lemma 3.2 (family AB term, PROVED).**

*Setting.* At d = 2, L_AL_B = |ε_Aε_B⟩⟨ε_Aε_B|. Let w(x,y) := ⟨ε_Aε_B|x⊗y⟩, which is bilinear. Then:
- ζ_AB(u0,u,v0,v) = conj(w(u0,v)) · w(u,v0);
- E^{AB} = |w|².

*Statement.* With μ_kl := w(u0,v0)w(u^k,v^l) − w(u^k,v0)w(u0,v^l):
- μ_kl = (τ_kl + σ_kl)/4, by P1X Lemma 7.1 applied to X = [u0,u^k], Y = [v0,v^l];
- ‖Z_AB‖₁ ≤ √(E^{AB}_0 E^{AB}_1) + ‖μ‖_F.

*Proof.*
1. Z_AB = ab†, with a_k = w(u^k,v0) and b_l = w(u0,v^l). It has rank one, so ‖Z_AB‖₁ = ‖a‖‖b‖ = ‖abᵀ‖_F.
2. abᵀ = w(u0,v0)·[w(u^k,v^l)] − μ.
3. Apply the triangle inequality. ∎

(fam2.py checks the identities; amah1_d2_check.py checks the bound.)

**Theorem 3.3 (AMAH₂(1) at d_A = d_B = 2, strong split form, PROVED for all K).**

  Σ_S ‖Z_S‖₁ ≤ D^A_UD^A_V + D^B_UD^B_V + Σ_S √(E^S_0E^S_1) ≤ D_UD_V + √(e0(1)·E1(1)),

with e(1) = E^A + E^B + E^{AB}.

*Proof.*
1. Add Theorem 3.1 at A, its mirror at B, and Lemma 3.2.
2. ‖μ‖_F ≤ ¼(‖τ‖_F + ‖σ‖_F) ≤ ¼(‖τ‖₁ + ‖σ‖₁), so the corrections cancel.
3. Finish with Cauchy–Schwarz, as in Corollary 2.4. ∎

**Corollary 3.4 (AMAH₂(t) for all t ∈ [0,1] at d = 2, all K, PROVED).**
- agentAMAH2 Prop 1 (affinity) combined with Corollary 2.4 and Theorem 3.3 gives the result.
- The affinity argument goes through verbatim with unitaries 𝐔_S in place of the phases θ_{S,k}. So the trace-norm form holds too:

  Σ_S t^{|S|}‖Z_S‖₁ ≤ t D_UD_V + √(e0(t) E1(t)).

(amah1_d2_check.py: on 1500 random families, including near-equal anchors and families close to u0, every link has nonnegative gap: FAx 1.5·10⁻², FBx 3.5·10⁻², AB 7·10⁻⁵, final 8·10⁻². fax_adv.py: adversarial runs of the split t = 1 statement and of family P1×_A (K = 2, 3) give minimum relative slack ≥ −10⁻¹⁶ to 6·10⁻⁸.)

---

## 4. What does not transfer to d = 3 (status: open)

For d = 3, AMAH₂(0) is PROVED (Corollary 2.4). AMAH₂(1) at d = 3 is not proved here. P1X's d = 3 route needs three family ingredients.

1. **Plane decompositions.** These are exact for families, so no new statement is needed.

2. **A family single-plane P1× at (d_A, d_B) = (2,3), with an arbitrary B-plane ω.**
   - **PROVED** when ω and ω′ are the B-supports of the compressed anchors: support restriction (R2) leaves Z_A and S_ω unchanged and lowers the right side, so Theorem 3.1 applies.
   - **NUMERICAL** for arbitrary planes (fp84.py).
   - P1X's two-point construction V_± = 2^{−1/2}[e0 ± αe2, e1 ± βe2] does **not** extend to families: the best (α, β) gives Σ_±‖(V_±ᵀG_kV_±)_k‖ / ‖(G_k)_k‖ up to 1.044 (f2p.py).

3. **A family version of the Schmidt-adapted AB bound (P1X Lemma 8.2).**
   - For K = 1, the antisymmetric part Ξ lives in Λ²A⊗Λ²B and has a Schmidt decomposition. This removes the six off-diagonal plane blocks.
   - For K ≥ 2, the analogous object carries an extra Λ²(C^{1+K}) index. A simultaneous diagonalisation is then generically unavailable.
   - This is CONJECTURE-level reasoning, not a proof of impossibility.

---

## 5. Verification scripts

| Script | What it checks |
|---|---|
| fp1_nf.py | Brute-force FP1 (swap operators) at d = 2; normal-form formulas with U0 = I, V0 = Λ |
| mx_equiv.py | (MX) is 2×FP1 at Φ; the equal-anchor normal form is GL-equivalent to (MX) |
| mx_proof_check.py | Every link of Theorem 1.3 |
| star_check.py | Lemma 2.2: (*) against brute-force FP1 |
| dc_sym2.py | Lemma 2.3, symbolic coefficient tables |
| fp1_proof_check.py | Every link of the proof of (*), including Lemma 2.3 pointwise and summed |
| fam2.py | Family tools at d = 2: ζ_S, E^S, D^A, D^B, S, T, σ, τ; μ = (τ+σ)/4 |
| fax_proof_check.py | Every link of Theorem 3.1 |
| amah1_d2_check.py | Theorem 3.1 (A and B), Lemma 3.2, Theorem 3.3 and AMAH₂(1), on general anchors (brute force) |
| fax_adv.py, fax_var.py | Adversarial family P1× (variants: Frobenius or trace norm, diagonal or full) |
| fp1p_adv.py, q_adv.py, gp_split.py, candA.py | Exploration: adversarial general-anchor FP1; sufficient conditions (Q) and candidate A that led to the proof |
| split3.py, fp84.py, f2p.py, ab3.py | d = 3 numerics (§4) |
