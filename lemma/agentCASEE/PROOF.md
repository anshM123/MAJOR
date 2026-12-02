# Agent CASEE: proofs (structural lemmas for case (E); no proof of the case-(E) step)

**What this file is.** It proves the exact identities and structural lemmas found while working on case (E), and the refutation of the natural chains. It does **not** prove the case-(E) inductive step. That remains OPEN; see RESULTS.md.

Every statement below was checked numerically. The scripts are named at each statement; run them as `python3 -I <script>` from `lemma/agentCASEE/`.

**Notation.** As in agentLIFT/PROOF.md §0:
- t = 2/3 throughout. Lemmas 1–4 hold for every t > 0; Corollary 6 needs t ≤ 1/√2.
- z^A_S(a0,a1,b0,b1) = t^{|S|}⟨a0⊗b1|L_S|a1⊗b0⟩ and e_A(x,y) = ⟨xy|Ẽ_A|xy⟩.
- The peeled site is c, and A = [n]∖{c}.
- Slices: u0 = Σ_f|f⟩α_f, v0 = Σ_g|g⟩β_g, u1 = Σ_f|f⟩u_f, v1 = Σ_g|g⟩v_g, in any orthonormal basis of C^d at c.
- For S' ⊆ A, write L' := t^{|S'|}L_{S'}.

---

## Lemma 1: exact peeling identities for arbitrary anchors (PROVED)

**Statement.** For every S' ⊆ A:

- (a) **Non-c sectors.** z_{S'} = X_{S'} := Σ_{f,g} z^A_{S'}(α_f, u_f, β_g, v_g) for S' ≠ ∅. This is the inert-ancilla term: c is an ancilla on both copies.
- (b) **c-sectors (Binet–Cauchy form).** z_{S'∪c} = t(X_{S'} − Y_{S'}), where Y_{S'} := Σ_{f,g} z^A_{S'}(α_f, u_g, β_f, v_g). Here Y is a mixed-anchor term: anchor operator Ω' = Tr_c|v0⟩⟨u0| = Σ_f|β_f⟩⟨α_f|, with the pair-1 letters summed coherently.
- (c) **Antisymmetric-plane form.**
  z_{S'∪c} = t Σ_{f<g} ⟨Φ_{fg}|L'|Ψ_{fg}⟩,
  with Φ_{fg} := α_f⊗v_g − α_g⊗v_f and Ψ_{fg} := u_f⊗β_g − u_g⊗β_f. These are the c-antisymmetric parts of u0⊗v1 and u1⊗v0 in the plane (f,g).
- (d) **Symmetric/antisymmetric form.** Let N^{s/a}_{S'} := ⟨u0v1|P^c_{s/a}⊗L'|u1v0⟩. Then z_{S'} = N^s_{S'} + N^a_{S'} and z_{S'∪c} = 2t N^a_{S'}.
- (e) **Energies** (agentLIFT (F2)). For a ∈ {0,1}, with (x,y) = (u0,v0) or (u1,v1):
  e_a = Σ_{f,g} e_A(x_f, y_g) + t Σ_{f<g} ‖x_f⊗y_g − x_g⊗y_f‖²_{H_A}.

**Proof.**
1. We have L_{S'∪c} = (I − F_c)⊗L_{S'}.
2. In ⟨u0⊗v1|I_c⊗L'|u1⊗v0⟩, the copy-1 letters (u0, u1) are matched and so are the copy-2 letters (v1, v0). This gives X.
3. With F_c instead, the bra letters (f of u0, g of v1) are matched with the swapped ket letters (g of u1, f of v0). This gives Y. Together, steps 2–3 prove (a) and (b).
4. For (c): I − F = 2P_a, and for x = Σ|fg⟩X_{fg} and y = Σ|fg⟩Y_{fg},
   ⟨x|2P_a|y⟩ = Σ_{f<g}⟨X_{fg} − X_{gf}|Y_{fg} − Y_{gf}⟩.
   Apply this with X_{fg} = α_f⊗v_g and Y_{fg} = u_f⊗β_g.
5. (d) follows from I = P_s + P_a and I − F = 2P_a. (e) is (F2). ∎

*Check:* t_secform.py checks (a), (b) and (e) (error ≤ 10⁻¹¹); t_lemmas.py checks (c) and (d) (error 2·10⁻¹⁷).

**Special cases.**
- Theorem B is the case Y ≡ 0.
- In Theorem A, X and Y share the letter-0 term, which cancels.
- In OVL, every Φ_{fg} is a product tensor.

---

## Lemma 2: general-K Minkowski inequality, and ancilla absorption (PROVED)

**Lemma 2.** Let u0 = Σ_{k=1}^K |k⟩⊗α_k ∈ C^K⊗A, and let R ⪰ 0 on C^K⊗A have blocks R_{kl}. Then

  Σ_k √(‖α_k‖² Tr R_{kk} − ⟨α_k|R_{kk}|α_k⟩) ≤ √(‖u0‖² Tr R − ⟨u0|R|u0⟩).

*Proof.*
1. Put a_k = ‖α_k‖², T_k = Tr R_{kk}, x_k = ⟨α_k|R_{kk}|α_k⟩ and φ_k = a_kT_k − x_k ≥ 0.
2. Since R ⪰ 0, |⟨α_k|R_{kl}|α_l⟩| ≤ √(x_k x_l). So
   RHS² = (Σa)(ΣT) − Σ_{kl}⟨α_k|R_{kl}|α_l⟩ ≥ (Σa)(ΣT) − (Σ_k√x_k)².
3. The vectors (√φ_k, √x_k) ∈ R² have norms √(a_kT_k). By the triangle inequality and then Cauchy–Schwarz,
   (Σ√φ_k)² + (Σ√x_k)² ≤ (Σ_k √(a_kT_k))² ≤ (Σa)(ΣT).
4. Combining steps 2 and 3 gives the claim. ∎

agentLIFT proved the case K = 2 (its "two-slice inequality").

**Proposition 2′ (matrix-anchor AMAH with inert ancillas is equivalent to AMAH).**

*Set-up.* Let K and L be inert ancillas: never swapped, K on copy 1 and L on copy 2. Take:
- matrix anchors U0 = Σ_k|k⟩α_k and V0 = Σ_l|l⟩β_l;
- a family X_m ∈ K⊗A and Y_m ∈ L⊗A.

Let z^{in}_S(U0,X,V0,Y) := Σ_{k,l} z^A_S(α_k, X_k, β_l, Y_l) and e^{in}(X,Y) := Σ_{k,l} e_A(X_k, Y_l).

*Claim.* If AMAH_m holds for every slice pair (α_k, β_l), then

  Σ_m Σ_{S≠∅} |z^{in}_S(U0, X_m, V0, Y_m)| ≤ t √(Σ_m‖U0∧X_m‖²) √(Σ_m‖V0∧Y_m‖²) + √(e^{in}(U0,V0) · Σ_{m,m'} e^{in}(X_m, Y_{m'})).   (AAMAH)

A sharper intermediate form, with the D-part and the energies sliced, holds as well. The converse direction is the case K = L = 1.

*Proof.*
1. Apply the triangle inequality over (k,l), then AMAH_m for each (k,l) with the family (X_{m,k}, Y_{m,l})_m.
2. Then apply Cauchy–Schwarz over (k,l) to the energy terms.
3. Bound the D-part with Lemma 2, using R = Σ_m X_mX_m^* (and likewise on the v-side). ∎

*Check:* t_lemmas.py checks Lemma 2 on 2·10⁴ random instances, K ≤ 4 (minimum relative slack 0, attained at K = 1). t_aamah.py runs adversarial AAMAH with K = 3, L = 2 and a 2-member family: minimum relative slack 2.5·10⁻¹¹ at |A| = 1, and 10⁻¹⁵ at |A| = 2.

**Consequence.** Read literally, Route 1 of the brief asks for "AMAH with a matrix anchor carrying the Schmidt index as an inert ancilla". That hypothesis is **not** stronger than AMAH. It can only bound c-sectors after they are written as sums of product-type members. Lemma 3 shows such a rewriting is impossible exactly in case (E).

---

## Lemma 3: case (E) forces Schmidt-rank-2 c-plane tensors (PROVED)

**Set-up (one-sided normal form).** Take v0 = |0⟩⊗β (a product at c), u0 = Σ_f|f⟩α_f, and the c-basis {0, 1, …}. By Lemma 1(c),

  z_{S'∪c} = t Σ_{k≠0} ⟨Φ_k|L'|u_k⊗β⟩,  with Φ_k := α_k⊗v_0 − α_0⊗v_k ∈ A⊗A.

**Statement.**
- (i) Φ_k has Schmidt rank ≤ 1 across the two copies for every v1 **iff** α_k ∈ Cα_0 or α_0 = 0.
- (ii) Hence every c-plane tensor is a product for every pair-1 vector **iff** one of the following holds:
  - u0 is a product at c (u0 = a⊗α: cases (L), (V), (V′));
  - α_0 = 0, i.e. orthogonal supports (case (O)).
- (iii) The two-sided version: Φ_{fg} is rank ≤ 1 for all v1 iff α_f ∥ α_g; Ψ_{fg} is rank ≤ 1 for all u1 iff β_f ∥ β_g.

*Proof of (i).*
- (⇐) If α_k = λα_0, then Φ_k = λα_0⊗v_0 − α_0⊗v_k = α_0⊗(λv_0 − v_k), a product. If α_0 = 0, then Φ_k = α_k⊗v_0.
- (⇒) If α_0 ≠ 0 and α_k ∉ Cα_0, choose v_0 and v_k linearly independent. Then α_k⊗v_0 − α_0⊗v_k is a sum of two products with independent left factors and independent right factors, so it has rank 2.

Parts (ii) and (iii) follow in the same way. ∎

*Check:* t_lemmas.py gives maximum rank 1 for the product and orthogonal anchors, and rank 2 for φ⁺ vs |00⟩, over random v1.

**Meaning.** In case (E), the c-sectors are pairings ⟨Φ|L'|Ψ⟩ with a Schmidt-rank-2 two-copy bra. The bra pairs a u0-slice with a v1-slice, which we call **X-pairing**. No single AH/AMAH_{n−1} instance has this form. Any chain through product-type hypotheses (AMAH, AAMAH, DMAH, FD) must first decompose Φ into products. The OVL "c-member" (α, u_q, β, v_e) exists precisely because Φ is a product there.

---

## Lemma 4: the u1 = u0 face (PROVED)

**Statement.** If u1 = λu0, then D_U = 0, and AH_n reads

  Σ_S |⟨u0v1|Ẽ_S|u0v0⟩| ≤ √(e(u0,v0) e(u0,v1)),  with Ẽ_S := t^{|S|}L_S ⪰ 0.

This always holds: apply Cauchy–Schwarz in each seminorm Ẽ_S, then Cauchy–Schwarz over S, using Σ_S Ẽ_S = Ẽ.

**Consequences.**
- On this face, by Lemma 1(c), the c-sector bra is P_a^c(u0⊗v1). That is exactly the c-swap tensor in the energy e(u0, v1).
- A chain is therefore exact on this face only if it keeps every Φ_{fg} intact, or splits it compatibly with the seminorms Ẽ_S.
- Splitting Φ into "orthogonal" and "spectator" parts is not compatible. Proposition 5 shows that it fails there by a uniform 12.5%. ∎

---

## Proposition 5: exact refutation of the orthogonal/spectator split, even arbitrarily close to Theorem B (PROVED)

**The split chain (T3E).** Keep the non-c sectors exactly. Bound each c-sector by triangle-splitting Φ_k into its orthogonal part α_k⊗v_0 and its spectator part α_0⊗v_k:

  LHS ≤ Σ_{S'≠∅}|z_{S'}| + t Σ_{S'} ( |Σ_k z^A(α_k,u_k,β,v_0)| + |Σ_k z^A(α_0,u_k,β,v_k)| ).

**Family.** Take n = 2, d = 3, and:
- u0 = γ|00⟩ + s|11⟩ with s = √(1−γ²), and v0 = |00⟩;
- u1 = u0 and v1 = a|00⟩ + b|11⟩ with a = cγ and b = √(1−a²).

**Exact formulas.** By Lemma 1, with A a single site:
- true LHS = 2ts²|a| + t²s|sa + γb|;
- split bound = (2t+t²)s²|a| + t²γs|b|;
- e0 = s²(2t+t²);
- e1 = 2t(1 − γ²a² − s²b²) + t²(1 − 2γ²a² − 2s²b² + (γa+sb)²);
- RHS = √(e0e1).

**Limit γ → 0 at fixed c.**
- LHS/γ → 2t|c| + t²|c+1|.
- split/γ → (2t+t²)|c| + t².
- RHS/γ → √((2t+t²)(2t(c²+1) + t²(c+1)²)).

At c = −2 and t = 2/3 these give LHS = 28/9, split = 4 and RHS = 32/9. So

  **split/RHS → 9/8 and LHS/RHS → 7/8.**

The split therefore fails by a uniform relative 1/8 for every γ > 0. At γ = 0 the anchor is the orthogonal case (O), where the split is exact. So no neighbourhood of Theorem B inside case (E) can be handled by this split. ∎

*Check:* t_splitcx.py scans a on a grid. The worst relative slack is −0.1255, −0.1255, −0.1254 and −0.1250 at γ = 0.3, 0.1, 0.01 and 0.001, attained at a ≈ −2.1γ.

---

## Corollary 6: unconditional AH₃ for anchors with an orthogonal site (PROVED, by combining earlier results)

**Statement.** Let d = 3 and t = 2/3. Suppose the anchors (u0, v0) on 3 sites have orthogonal c-marginal supports at some site c (equivalently Tr_c|v0⟩⟨u0| = 0). Then AH₃ holds for every u1, v1.

*Proof.* Apply agentLIFT Theorem B (single-member version) at c. It needs three inputs:
- AH₂ for the slice frames, which is PROVED for all frames (agentP1X, audited);
- H₂ for all frames, which is PROVED;
- t ≤ 1/√2. ∎

The family version would need AMAH₂, which is not proved for general anchors.
