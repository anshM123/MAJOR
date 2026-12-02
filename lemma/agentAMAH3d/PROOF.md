# Agent AMAH3d: proof of AMAH₂(1) at d = 3 (in fact for all d_A, d_B and all K)

This file proves:

- **Theorem 1 (FS: family full-trace-norm P1× at (2, d_B)).** For d_A = 2, every d_B ≥ 2, all anchors and all K:

    ‖Z_A‖₁ + ¼‖𝕄̂‖₁ ≤ D^A_U D^A_V + √(E^A_0 E^A_1),

  where 𝕄̂ is the (K·#planes)×(K·#planes) matrix of det-pairings of S-matrices over **all** B-planes of an orthonormal basis (§1.1). At d_B = 2 this is agentMX Thm 3.1. As corollaries it contains family single-plane P1× for **arbitrary** B-planes (the brief's idea (i)) and P1X's numerically observed "full trace-norm P1× at (2,3)".
- **Theorem 2 (AMAH₂(1), strong split form, all d_A, d_B ≥ 2, all K).** In particular at d_A = d_B = 3 for K = 2, 3.
- **Corollary 3.** AMAH₂(t) for all t ∈ [0,1], all d, all K (trace-norm form). K = 1 gives AH₂(t) for all d.

The idea that removes the obstruction in agentMX §4: do **not** Schmidt-diagonalise Ξ. Prove a P1× whose correction already contains *all* B-planes (Theorem 1). Then the AB term can be bounded with all nine (in general all) plane-pair blocks, by the trivial d = 2 argument per block, and no simultaneous diagonalisation is needed.

Every step was checked numerically. Run scripts as `python3 -I <script>` from `lemma/agentAMAH3d/`. §4 lists the checks.

---

## 0. Conventions

Same as agentMX §0 and agentAMAH2 §0: L_A = I − F_A, L_B = I − F_B, L_AB = L_A L_B; ζ_S(u0,u,v0,v) = ⟨u0⊗v|L_S|u⊗v0⟩; E^S(x,y) = ⟨xy|L_S|xy⟩; D^A(x,y)² = ½⟨xy|(I−F_A)(I+F_B)|xy⟩, D^B symmetric, (D^A)² + (D^B)² = D²; Z_S[k,l] = ζ_S(u0,u^k,v0,v^l); (D^A_U)² = Σ_k D^A(u0,u^k)²; E^S_0 = E^S(u0,v0), E^S_1 = Σ_{k,l} E^S(u^k,v^l).

ε = [[0,1],[−1,0]]; for 2×2 matrices adj M = (Tr M)I − M = εMᵀεᵀ, M⁰ = M − (Tr M/2) I, ⟨P,Q⟩_det = Tr P Tr Q − Tr(PQ) = Tr(P adj Q). For 2×2 symmetric 𝒯 put

  **Q(𝒯) := −𝒯ε**, which is traceless (Tr(𝒯ε) = 𝒯₁₀ − 𝒯₀₁ = 0).

For d_A = 2, a vector u ∈ C²⊗C^{d_B} is a 2×d_B matrix U (rows A). Π(X,Y) := XᵀεY (d_B × d_B). Then (agentMX Lemma 0.2, valid for any d_B) ζ_A = ⟨Π(U0,V), Π(U,V0)⟩, E^A(x,y) = ‖Π(X,Y)‖², D^A(x,y) = ‖sym Π(X,Y)‖.

---

## 1. Theorem 1 (FS)

### 1.1 Statement

Let d_A = 2 and d_B ≥ 2. Fix an orthonormal basis of B and let 𝒫 be its set of coordinate planes β = {b < b′}. For a plane β let X_β denote the 2×2 submatrix of columns β, and

  S_β(X0, X) := X0_β ε X_βᵀ − X_β ε X0_βᵀ ∈ Sym²(C²).

Define the (K|𝒫|)×(K|𝒫|) matrix

  **𝕄̂[(k,β),(l,β′)] := ⟨S_β(U0,U_k), S_β′(V0,V_l)⟩_det.**

**Theorem 1.** ‖Z_A‖₁ + ¼‖𝕄̂‖₁ ≤ D^A_U D^A_V + √(E^A_0 E^A_1).

*Remarks.*
1. S(X0,X) := Σ_β S_β(X0,X) e_β ∈ Sym²A ⊗ Λ²B is basis-free, and changing the B-basis (separately on the u- and v-side) multiplies 𝕄̂ by unitaries Λ²O ⊗ 1. So ‖𝕄̂‖₁ does not depend on the bases, which may differ on the two sides (lemmas_check.py (f)).
2. **Pinching.** For orthogonal projections, Σ_j‖P_j M P′_j‖₁ ≤ ‖M‖₁. Hence for any bases and any matching β ↦ β′ of planes, Σ_β ‖σ_{β,β′}‖₁ ≤ ‖𝕄̂‖₁, where σ_{β,β′} is the K×K block with entries ⟨S_β(U0,U_k), S_β′(V0,V_l)⟩_det. In particular, for **any** pair of planes ω ⊂ B_u, ω′ ⊂ B_v, ‖Z_A‖₁ + ¼‖σ_{ω,ω′}‖₁ ≤ RHS. This is the family single-plane P1× at (2,3) for arbitrary planes (previously NUMERICAL, fp84.py in agentMX), and at K = 1 it is P1X's "full trace-norm P1× at (2,3)" (previously NUMERICAL).
3. At d_B = 2 there is one plane and Theorem 1 is agentMX Theorem 3.1 (σ = 𝕄̂).
4. The constant ¼ is sharp in the sense that ¼ → 0.3 fails (fs.py, slack −0.2).

### 1.2 Reductions and normal form

**Covariance.** Under (M, O, O′) ∈ GL(2)_A × U(B_u) × U(B_v), U ↦ MUO, V ↦ MVO′, every term (‖Z_A‖₁, ‖𝕄̂‖₁, D^A_UD^A_V, √(E0E1)) is multiplied by |det M|². For 𝕄̂: S_β(MX0,MX) = M S_β Mᵀ and ⟨MSMᵀ, MS′Mᵀ⟩_det = det(M)²⟨S,S′⟩_det, plus Remark 1. The statement is homogeneous of degree 1 in v0. (lemmas_check.py (f): 2·10⁻¹³.)

**Normal form.** For rank-2 anchors, choose M, O, O′ and a scaling so that, with m := d_B − 2,

  U0 = [I 0], V0 = [Λ 0], Λ = diag(λ, 1/λ) (real, det Λ = 1).

Rank-deficient anchors follow by continuity. Write U_k = [U′_k P_k] and V_l = [V′_l Q_l] with P, Q ∈ C^{2×m}, and set

  X_k := adj U′_k, x_k := εᵀP_k ∈ C^{2×m}, Y_l := Λ⁻¹V′_l, y_l := Λ⁻¹Q_l ∈ C^{2×m},
  X̂_k := [X_k ; x_kᵀ] ∈ C^{(2+m)×2}, Ŷ_l := [Y_l  y_l] ∈ C^{2×(2+m)}.

**Lemma 1.1 (normal-form formulas).**
- (N1) Z_A[k,l] = Tr(X_k Λ Y_l† Λ).
- (N2) E^A(u^k,v^l) = ‖X̂_k Λ Ŷ_l‖², and E^A_0 = Tr Λ².
- (N3) D^A(u0,u^k)² = ‖X_k⁰‖² + ½‖x_k‖², and D^A(v0,v^l)² = ‖Y_l⁰‖² + ½‖y_l‖².
- (N4) ¼‖𝕄̂‖₁ = ‖𝒩‖₁. Here 𝒩 has rows (k,ρ) and columns (l,β), with ρ, β ∈ {•} ∪ {(b,r) : b ∈ {0,1}, r ≤ m}. The **v-items** are
  - T_{l,•} := Λ Y_l⁰ ε Λ,
  - T_{l,(b,r)} := Λ sym(ε e_b y_{l,r}ᵀ) Λ,

  all symmetric 2×2. Then

  𝒩[(k,•),(l,β)] = Tr(X_k Q(T_{l,β})),  𝒩[(k,(b,r)),(l,β)] = x_{k,r}ᵀ T_{l,β} e_b.

*Proof.*
1. Π(U0,V) = [[εV′, εQ],[0,0]] and Π(U,V0) = [[U′ᵀεΛ, 0],[PᵀεΛ, 0]]. So ζ_A only sees the 2×2 blocks, and (N1) is agentMX Lemma 2.2.
2. (N2): X = adj U′ = εU′ᵀεᵀ gives U′ᵀ = εᵀXε, so U′ᵀεΛŶ = −εᵀXΛŶ and ‖U′ᵀεΛŶ‖ = ‖XΛŶ‖ (as in agentMX Lemma 2.2). Also Pᵀε = xᵀεᵀε = xᵀ, so the last m rows of Π(U,V) = UᵀεΛŶ are xᵀΛŶ.
3. (N3): sym of [[εU′, εP],[0,0]] has norm² ‖sym εU′‖² + ½‖P‖² = ‖X⁰‖² + ½‖x‖². On the v-side, ΛεΛ = ε gives ‖Y⁰‖² + ½‖εy‖².
4. (N4): the S-matrices are as follows.
   - Plane {0,1}: S_u = ±2X⁰ε and S_v = ±2ΛY⁰εΛ.
   - Plane {b, 2+r}: S_u = 2 sym(e_b P_rᵀ) = ±2ε sym(e_{1−b} x_rᵀ) εᵀ, and S_v = 2Λ sym(e_b y_rᵀ)Λ = ±2Λ sym(ε e_{1−b} y_rᵀ)Λ, using εe_{1−b} = ±e_b.
   - Planes inside the ⊥-space: S_u = S_v = 0.

   With adj 𝒮 = −ε𝒮ε for symmetric 𝒮:
   - ⟨−2X⁰ε, 2T⟩_det = 4 Tr(X Q(T));
   - ⟨2ε sym(e_c xᵀ) εᵀ, 2T⟩_det = 4 xᵀ T e_c.

   So 𝕄̂ = D₁(4𝒩)D₂ after relabelling {1−b, 2+r} ↔ (b,r), with D_i diagonal ±1 matrices and zero rows and columns for ⊥⊥ planes. ∎

(nf23.py and fs_proof_check_gen.py: (N1)–(N3) agree with the definitions to 8·10⁻¹⁶ for m = 1, 2, 3. lemmas_check.py (a): 𝕄̂ = D₁(4𝒩)D₂ entrywise to 4·10⁻¹⁶. corr_const: ‖𝒩‖₁ = ¼‖𝕄̂‖₁ to 3·10⁻¹⁶.)

### 1.3 Two identities

Let f = (f₁, f₂) be any orthonormal basis of C², J := f₁f₁† − f₂f₂†, 𝒥 := Λ⁻¹JΛ (so Tr 𝒥 = 0 and adj 𝒥 = −𝒥), and (i, j) = (1,2) or (2,1). Facts used below:
- ΛεΛ = ε, Λε = εΛ⁻¹, εΛε = −Λ⁻¹;
- ⟨Λf_i, Λ⁻¹f_j⟩ = 0 and ‖Λf_i‖ = ‖Λ⁻¹f_j‖ (agentMX §3, step 6).

**Lemma 1.2 (items).** Let T_• = ΛY⁰εΛ, and for an orthonormal basis (h₁, h₂) of C² and y ∈ C², let T_c := Λ sym(εh_c yᵀ)Λ. Write d(𝒯) := Tr(J Q(𝒯)). Then:
- (a) Q(T_•) = ΛY⁰Λ⁻¹. Hence d(T_•) = Tr(𝒥Y) =: δ, and Q(T_•)_{ij} = f_i†ΛYΛ⁻¹f_j.
- (b) d(T_c) = −h_cᵀ 𝒥 y, so Σ_c |d(T_c)|² = ‖𝒥y‖².
- (c) Q(T_c)_{ij} := f_i† Q(T_c) f_j = −(f_i†Λy)(h_cᵀΛ⁻¹f_j). So Σ_c |Q(T_c)_{ij}|² = ‖Λf_i‖² |f_i†Λy|².
- (d) For any symmetric 𝒯 and g_c := εᵀf_c: 𝒯 g_c = Q(𝒯) f_c.

*Proof.*

(a) −ΛY⁰εΛε = ΛY⁰Λ⁻¹. Also Tr(JΛY⁰Λ⁻¹) = Tr(𝒥Y⁰) = Tr(𝒥Y), and f_i†Λ(TrY/2)Λ⁻¹f_j = 0.

(b) Q(T_c) = −½Λ(εh yᵀε + y hᵀ)Λ⁻¹, using Λ…Λε = Λ…εΛ⁻¹. So

  d = −½[yᵀε𝒥εh + hᵀ𝒥y],

and ε𝒥ε = −(adj 𝒥)ᵀ = 𝒥ᵀ.

(c) The entry is

  f_i†Q f_j = −½[(f_i†εΛ⁻¹h)(yᵀΛεf_j) + (f_i†Λy)(hᵀΛ⁻¹f_j)].

- Write Λy = a_i f_i + a_j f_j. Then yᵀΛεf_j = a_i f_iᵀεf_j.
- εᵀf̄_i ⊥ f_i, so εᵀf̄_i = θf_j with θ = conj(f_iᵀεf_j). Hence f_i†εΛ⁻¹h = θ hᵀΛ⁻¹f_j.
- θ·f_iᵀεf_j = |det[f₁ f₂]|² = 1.

So both terms are equal, and f_i†Qf_j = −a_i hᵀΛ⁻¹f_j. Summing over the orthonormal basis h gives |a_i|²‖Λ⁻¹f_j‖² = |a_i|²‖Λf_i‖².

(d) 𝒯εᵀf_c = −𝒯εf_c. ∎

(lemmas_check.py (b), (b2), (c), (c2), (d), (d2), (e): all to ≤ 4·10⁻¹⁵, for random f, h, Λ.)

**Lemma 1.3 (D-cost identity at (2, d_B)).** Let Ĉ := Σ_l Ŷ_lŶ_l† and let f be an eigenbasis of W := ΛĈΛ. Set Z_l = ΛY_lΛ, O_l = its f-off-diagonal part, and δ_l = Tr(𝒥Y_l). Then

  D_V² = Σ_l (‖Y_l⁰‖² + ½‖y_l‖²) = Σ_l (‖O_l‖² + ½|δ_l|² + ½‖𝒥y_l‖²),

where ‖𝒥y_l‖² = Σ_r ‖𝒥y_{l,r}‖².

*Proof.*
1. Sum agentMX Lemma 2.3 over l. With η := f₁†Λ⁻²f₂ and C := Σ Y_lY_l†,

     Σ‖Y_l⁰‖² = Σ‖O_l‖² + ½Σ|δ_l|² + 2Re(η̄ (ΛCΛ)₁₂).

2. Since W is f-diagonal, (ΛCΛ)₁₂ = −Σ_{l,r} a₁ā₂, where a_i = f_i†Λy_{l,r}.
3. For each y = y_{l,r}: ‖y‖² = (Λy)†Λ⁻²(Λy) = h₁|a₁|² + h₂|a₂|² + 2Re(η ā₁a₂), with h_i = (Λ⁻²)_{ii}. Therefore

     ½‖y‖² − 2Re(η̄ a₁ā₂) = ½(Ja)†H(Ja) = ½‖Λ⁻¹JΛy‖². ∎

(fs_proof_check(_gen).py "Dcost_id": 3·10⁻¹⁵, for m = 1, 2, 3.)

### 1.4 Proof of Theorem 1

**Step 0 (realisation).**
- ‖Z_A‖₁ + ‖𝒩‖₁ = Re Tr(G Z_A) + Re Tr(𝒢 𝒩) for unitaries G (K×K) and 𝒢.
- Remix the v-family by G: (Y_l, y_l) ↦ Σ conj(G_{lk})(Y_l, y_l). This leaves D_V, Ĉ and E^A_1 unchanged, maps 𝒩 to 𝒩 times a unitary on its columns, and turns Re Tr(GZ_A) into Re Σ_k Tr(X_k Z_k†), with Z_k = ΛY_kΛ.
- So it suffices to bound, for an arbitrary **contraction** 𝒢,

    Re Σ_k Tr(X̂_k Φ̂_k),  Φ̂_k := [Φ_k | φ_k],
    Φ_k = Z_k† + Q(𝒯̃_{k,•}),  φ_{k,r} = Σ_b 𝒯̃_{k,(b,r)} e_b,
    𝒯̃_{k,ρ} := Σ_{l,β} 𝒢_{(l,β),(k,ρ)} T_{l,β}.

  This uses Tr(X̂Φ̂) = Tr(XΦ) + Σ_r x_rᵀφ_r.

**Step 1 (basis).** Let f be an eigenbasis of W = ΛĈΛ, with eigenvalues κ_i = Σ_l ‖Ŷ_l†Λf_i‖². Let g_c := εᵀf_c, an orthonormal basis. Replacing 𝒢 by 𝒢·(1 ⊕ ⊕_r R), with R_{bc} = conj(g_c)_b unitary, keeps it a contraction 𝒢′ and gives 𝒯̃′_{k,(c,r)} with

  φ_{k,r} = Σ_c 𝒯̃′_{k,(c,r)} g_c = Σ_c Q(𝒯̃′_{k,(c,r)}) f_c  (Lemma 1.2(d)).

Every receiver now applies Q. Receiver • keeps the whole traceless matrix; receiver (c,r) keeps its f_c-column, in the r-th ⊥ slot.

**Step 2 (split).** Write diag_f / off_f for the f-diagonal and f-off-diagonal parts. For a traceless M, diag_f M = (Tr(JM)/2) J. Define:
- the **D-part**: E_k := O_k† + diag_f Q(𝒯̃_{k,•}) (traceless) and η_{k,r} := Σ_c (f_c†Q(𝒯̃′_{k,(c,r)})f_c) f_c;
- the **energy part**: N̂_k := Φ̂_k − [E_k | η_k].

Then Re Σ Tr(X̂_kΦ̂_k) = Re Σ_k[Tr(X_k⁰E_k) + Σ_r x_{k,r}ᵀη_{k,r}] + Re Σ_k Tr(X̂_kN̂_k).

**Step 3 (D-part).** By Cauchy–Schwarz with (N3), the D-part is at most D^A_U · (Σ_k ‖E_k‖² + 2Σ_{k,r}‖η_{k,r}‖²)^{1/2}.
- ‖E_k‖² = ‖O_k‖² + ½|d(𝒯̃_{k,•})|², since diagonal and off-diagonal parts are orthogonal.
- 2‖η_{k,r}‖² = ½Σ_c |d(𝒯̃′_{k,(c,r)})|², since Q_cc = ±d/2.
- d is linear and 𝒢′ is a contraction, so Σ_{k,ρ}|d(𝒯̃′_{k,ρ})|² ≤ Σ_{l,β}|d(T_{l,β})|². By Lemma 1.2(a, b) this equals Σ_l(|δ_l|² + ‖𝒥y_l‖²).
- So the bracket is ≤ Σ‖O_l‖² + ½Σ|δ_l|² + ½Σ‖𝒥y_l‖² = D_V² (Lemma 1.3).

D-part ≤ D^A_U D^A_V.

**Step 4 (energy part).** Re Σ_k Tr(X̂_kN̂_k) = Re Σ_{k,i}(f_i†N̂_k)(X̂_kf_i). By Cauchy–Schwarz this is

  ≤ √(Σ_{k,i} κ_i‖X̂_kf_i‖²) · √(Σ_{k,i} κ_i⁻¹‖f_i†N̂_k‖²),

and the first factor is √E^A_1 by (N2). Fix a row i (j the other index) and put v̂_l := Ŷ_l†Λf_i ∈ C^{2+m}, so Σ_l‖v̂_l‖² = κ_i. In the orthonormal coordinates (f_i, f_j, ⊥_1..⊥_m), row i of N̂_k is

  ( conj(z_{k,ii}),  Q(𝒯̃_{k,•})_{ij},  (Q(𝒯̃′_{k,(j,r)})_{ij})_r ).

- **First entry.** z_{k,ii} = ⟨v̂_k, (Λf_i, 0)⟩.
- **Other entries.** Their k-sum of squares is ≤ Σ_{l,β}|Q(T_{l,β})_{ij}|², because 𝒢′ is a contraction. By Lemma 1.2(a, c) this equals

    Σ_l [ |⟨v̂_l,(Λ⁻¹f_j,0)⟩|² + Σ_r |⟨v̂_l,(0, ‖Λf_i‖e_r)⟩|² ].

- **Bessel.** The 2+m vectors (Λf_i,0), (Λ⁻¹f_j,0), (0,‖Λf_i‖e_r) are pairwise orthogonal with common norm ‖Λf_i‖. So

    Σ_k‖f_i†N̂_k‖² ≤ κ_i‖Λf_i‖².

  (If κ_i = 0, every entry of the row vanishes.)

Hence Σ_{k,i}κ_i⁻¹‖f_i†N̂_k‖² ≤ Σ_i‖Λf_i‖² = Tr Λ² = E^A_0, and the energy part is ≤ √(E^A_0E^A_1).

**Step 5.** Add Steps 3 and 4. ∎

(fs_proof_check.py (m = 1) and fs_proof_check_gen.py (m = 1, 2, 3), 300–400 families each, K ≤ 4, scales over 3 decades, near-u0, near-(2,2), rank-deficient Y and y = 0, at the maximising unitaries and at random contractions:
- realised value = ‖Z_A‖₁ + ¼‖𝕄̂‖₁ to 1.3·10⁻¹⁵;
- receiver change (Step 1) exact to 1.4·10⁻¹⁵;
- E traceless;
- D-cost identity to 3·10⁻¹⁵;
- D-budget gap ≥ −1·10⁻¹³ (it is tight for unitary 𝒢, as it must be);
- energy-budget gap ≥ +3·10⁻¹⁰;
- zero-κ rows vanish to 2·10⁻¹⁶;
- chain gap ≥ +2·10⁻⁴.)

---

## 2. Theorem 2: AMAH₂(1), strong split form, all d_A, d_B, all K

**Theorem 2.**

  Σ_{S∈{A,B,AB}} ‖Z_S‖₁ ≤ D^A_UD^A_V + D^B_UD^B_V + Σ_S √(E^S_0E^S_1) ≤ D_UD_V + √(e0(1)·E1(1)).

**Plane decompositions** (agentMX R1, agentP1X §8.1). Fix orthonormal bases of A and B and their coordinate planes α, β. Let x^α := (P_α†⊗1)x, which is (2, d_B) data (P_α the 3×2, in general d_A×2, isometry onto α), and let x^J be the coordinates of (P_αP_α†⊗Q_βQ_β†)x in the bases of α and β, which is (2,2) data for J = (α,β). Because

  L_A = Σ_α 2|ω_α⟩⟨ω_α| ⊗ 1  and  L_AB = Σ_{α,β} |ε_αε_β⟩⟨ε_αε_β|,

the following hold exactly:
- Z_A = Σ_α Z_A(·^α), E^A_{0,1} = Σ_α E^A_{0,1}(·^α), and (D^A_{U,V})² = Σ_α D^A_{U,V}(·^α)²;
- Z_AB = Σ_J Z_AB(·^J), and E^{AB}_{0,1} = Σ_J E^{AB}_{0,1}(·^J);
- the mirror statements for B.

Let σ_J and τ_J be the K×K matrices ⟨S(u0^J,u^{k,J}), S(v0^J,v^{l,J})⟩_det and ⟨T(·),T(·)⟩_det of the (2,2) data (agentMX §3).

**A-side.**
1. Apply Theorem 1 to each (2, d_B) slice α, then the pinching of Remark 2: ‖𝕄̂(·^α)‖₁ ≥ Σ_β ‖σ_{(α,β)}‖₁ ≥ Σ_β ‖σ_{(α,β)}‖_F. Note that σ_{(α,β)} is the β-diagonal block of 𝕄̂(·^α).
2. Sum over α, use ‖Z_A‖₁ ≤ Σ_α‖Z_A(·^α)‖₁, and apply Cauchy–Schwarz over α:

     ‖Z_A‖₁ + ¼Σ_J‖σ_J‖_F ≤ D^A_UD^A_V + √(E^A_0E^A_1).

**B-side.** The same with u ↦ uᵀ, which swaps A ↔ B and S ↔ T:

  ‖Z_B‖₁ + ¼Σ_J‖τ_J‖_F ≤ D^B_UD^B_V + √(E^B_0E^B_1).

**AB.**
1. For each J, Z_AB(·^J) = a^J b^{J†} has rank one, with a_k = w(u^k,v0) and b_l = w(u0,v^l).
2. So ‖Z_AB(·^J)‖₁ = ‖a^J b^{Jᵀ}‖_F ≤ |w00^J|·‖W^J‖_F + ‖μ_J‖_F, where μ_J = w00^J W^J − a^J b^{Jᵀ} = (τ_J + σ_J)/4. This is agentMX Lemma 3.2, applied to the (2,2) data of block J.
3. Sum over all J (triangle inequality) and apply Cauchy–Schwarz:

     ‖Z_AB‖₁ ≤ √(E^{AB}_0E^{AB}_1) + Σ_J ‖μ_J‖_F ≤ √(E^{AB}_0E^{AB}_1) + ¼Σ_J(‖σ_J‖_F + ‖τ_J‖_F).

**Sum.** Adding the three bounds, the corrections cancel. This gives the first inequality. The second follows from Cauchy–Schwarz with (D^A)² + (D^B)² = D², and Σ_S√(E^S_0E^S_1) ≤ √(ΣE_0·ΣE_1). ∎

*Why this avoids the obstruction.* The AB bound uses **all** plane-pair blocks J, including the six off-diagonal ones at d = 3. It needs no Schmidt basis of Ξ, and the bases are arbitrary. The price is a correction on every block, which Theorem 1 pays for, because its correction covers every B-plane at once.

(amah3_check.py, d = 3, and amah_d_check.py, d = 3, 4, 5: brute force from 81×81, 256×256 and 625×625 swap operators, with random or identity plane bases on each site, K ≤ 3, Bell-near, overlap, near-u0 and product-like anchors. Every link holds:
- decompositions exact to 4·10⁻¹⁵ (energies 5·10⁻¹² absolute);
- μ_J = (τ_J+σ_J)/4 to 1.5·10⁻¹⁴;
- FS gap ≥ +0.035;
- pinching gap ≥ +0.012;
- the A-side, B-side and AB bounds, Σ_J‖μ_J‖ ≤ corrections, the split, and AMAH₂(1) all hold with gap > 0.)

---

## 3. Corollary 3

**AMAH₂(t) for all t ∈ [0,1], all d_A, d_B and all K**, in the trace-norm form Σ_S t^{|S|}‖Z_S‖₁ ≤ tD_UD_V + √(e0(t)E1(t)).

This follows from agentAMAH2 Prop. 1 (affinity in t, run with unitaries 𝐔_S as in agentMX Cor. 3.4), together with AMAH₂(0) (agentMX Cor. 2.4, all d) and Theorem 2.

K = 1 is AH₂(t), so **AH₂(t) holds for all d**. This answers the d ≥ 4 question left open in agentP1X and in the AUDIT: the new route needs neither decomposability of 2-vectors nor a two-point lemma.

---

## 4. Verification scripts

| Script | What it checks |
|---|---|
| lib.py | torch helpers for (2,3) data |
| nf23.py | (2,3) normal form against the definitions; rank 𝕄̂ ≤ 3 |
| lemmas_check.py | Lemma 1.1 (N4) entrywise; Lemma 1.2 (a)–(d); covariance of all terms |
| fs_proof_check.py | every link of §1.4 at d_B = 3 |
| fs_proof_check_gen.py | every link of §1.4 at d_B = 3, 4, 5 (m = 1, 2, 3), including normal form (N1)–(N3) |
| split23.py | optimal-split SOCP (cvxpy), used to explore the split |
| fs.py, fs_gen.py, ff.py | adversarial L-BFGS for Theorem 1 (FS), its fixed-basis form FF, and sharpness of ¼ |
| amah3_check.py, amah_d_check.py | every link of Theorem 2, brute force at d = 3, 4, 5 |
| adv_split3.py, adv_split_d.py | adversarial strong split at d = 3 (K = 2, 3) and d = 4 (K = 1, 2) with Bell, product, overlap, spectator, near-u0 and free seeds |
| adv_amah_t.py | adversarial AMAH₂(t) at d = 3 for t = 0.3, 2/3, 1 |

Outputs: *.out in this folder.
