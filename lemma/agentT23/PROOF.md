# Agent T23: proofs

These are partial results. **None of them proves CGSL₃(2/3) or AH₃(2/3) for general frames.**

What is proved:
- the sitewise statement for every frame that factorises across a cut separating the logical qubit L and some of the sites from the rest (Propositions 1 and 2);
- the exact threshold 3/4 on that class, and why it is 3/4;
- a d = 2 reduction of the whole sitewise family to four corner statements (Lemma 3);
- the u = v, common-diagonal-M case (Corollary 4′);
- an exact refutation of sitewise budgets for n ≥ 9 (Proposition 5).

Every step was checked numerically. Run the checks from `lemma/agentT23/` with `python3 -I -B <script>`. Their outputs are saved in `chk_prop1.out` and `chk_misc.out`.

## Conventions (as in agentAH3 / agentCG3)

- **Space.** Sites 1..n, each C^d. Two copies; F_j swaps the copies at site j.
- **Sector operators.** L_S = Π_{j∈S}(1 − F_j) ⪰ 0, and P_S = (U⊗V)† L_S (U⊗V).
- **g.** g(P) = r₂ + r₃ + r₄ − r₁ = inf_{|det M|=1} ℓ_S(UMV†). It is positively homogeneous, and g(I₄) = 2.
- **Patterns and components.**
  - Π_T = Π_{j∈T} P^a_j Π_{j∉T} P^s_j.
  - (D^K_U)² = 2⟨u₀u₁|Π_K|u₀u₁⟩ for K odd, with Σ_K (D^K)² = D_U² = 1 for orthonormal frames.
- **Budgets.**
  - Sitewise budget: B_site = Σ_j D^j_U D^j_V.
  - At n = 3, write B₃ = D^{ABC}_U D^{ABC}_V.
  - The **line budget** is B(t) = B_site + (4t − 3) B₃.
- **CGSL_n(t) with budget R.** For orthonormal frames,
  F(t) := Σ_{S≠∅} t^{|S|−1} g(P_S) ≥ −2R.
  - CGSL implies the separated form (SEP) and the AH form with the same R (agentAH3).
  - B_site ≤ D_U D_V by Cauchy–Schwarz, so the sitewise statement is stronger than CGSL.

---

## Proposition 1: one-site core ⊗ arbitrary spectator (any d, 2 ≤ n ≤ 5, 0 < t ≤ 3/4)

**Setting.**
- Site A carries orthonormal 2-frames a = (a₀, a₁) and b = (b₀, b₁).
- φ and χ are arbitrary unit vectors on the other m = n − 1 sites. They may be entangled, and they may differ from each other.
- The frames are u_k = a_k ⊗ φ and v_k = b_k ⊗ χ.

**Claim.**
- For 0 < t ≤ 3/4: F(t) ≥ −2B_site.
- At n = 3 also F(t) ≥ −2B(t), the line budget.
- The constant 3/4 is sharp. Family F4 (below) violates the claim for every t > 3/4.

**Proof.**

1. **Factorisation.** L_S and the two-copy vector both factorise between A and the rest. So
   P_S = c(S∖A) · P^core_{S∩A}, with c(R) := ⟨φχ|L_R|φχ⟩ ≥ 0 and c(∅) = 1.
   - P^core_∅ = I₄, so its g is 2.
   - P^core_A gives g_A := g(P^core_A).
   - Since g is homogeneous:
     F(t) = Σ_{R≠∅} 2c(R) t^{|R|−1} + Σ_R c(R) t^{|R|} g_A = 2e/t + g_A(1 + e),
     where e := Σ_{R≠∅} t^{|R|} c(R) ≥ 0. [chk_prop1: fact, cR]
2. **Bound on g_A.** g_A ≥ −2. This is CGSL₁ (Ptolemy): ℓ_A(C) = ‖C‖² − |Tr C|² ≥ ‖C‖² − ‖C‖₁² = −2σ₁σ₂ = −2|det M| for C = aMb† of rank ≤ 2. [gA]
   Hence F(t) ≥ 2e(1 − t)/t − 2.
3. **The budget.** u₀⊗u₁ = (a₀⊗a₁) ⊗ (φ⊗φ), and φ⊗φ is symmetric under the total swap, so every odd pattern on the rest vanishes. Hence:
   - the only sitewise component is K = {A};
   - B_site = √(σ_φ σ_χ), with σ_φ := ⟨φφ|⊗_{rest} P^s|φφ⟩ (because 2⟨a₀a₁|P^a|a₀a₁⟩ = 1).
   - It remains to show (1 − t)e/t ≥ 1 − √(σ_φ σ_χ).
4. **Spectator energy.**
   - e/t ≥ Σ_{j∈rest} c_j, since c(R) ≥ 0.
   - c_j = 1 − ⟨φχ|F_j|φχ⟩ = 1 − Tr[ρ^φ_j ρ^χ_j] ≥ 1 − q_j, where q_j := √(P_j P′_j) and P_j = Tr(ρ^φ_j)², P′_j = Tr(ρ^χ_j)² (Hilbert–Schmidt Cauchy–Schwarz). [cj]
   - Hence LHS ≥ (1 − t) Σ_j (1 − q_j).
5. **Budget deficit.**
   - Only even patterns T ≠ ∅ carry weight in φ⊗φ, and each has |T| ≥ 2. So
     1 − σ_φ = Σ_{T≠∅} ⟨φφ|Π_T|φφ⟩ ≤ ½ Σ_j ⟨φφ|P^a_j|φφ⟩ = ¼ Σ_j (1 − P_j). [eps]
   - So σ_φ ≥ X := (1 − m/4) + ¼ Σ_j P_j, and likewise σ_χ ≥ Y.
   - For m ≤ 4, X, Y ≥ 0 [Xpos]. Cauchy–Schwarz on the vectors (√(1 − m/4), ½√P_j) then gives
     √(σ_φ σ_χ) ≥ √(XY) ≥ 1 − ¼ Σ_j (1 − q_j). [sqrtCS]
6. **Conclusion.** 1 − √(σσ′) ≤ ¼ Σ_j (1 − q_j) ≤ (1 − t) Σ_j (1 − q_j) whenever 1 − t ≥ ¼, i.e. t ≤ 3/4. ∎ [final]
7. **Line budget, n = 3.** Here P_B = P_C =: P and P′_B = P′_C =: P′, and:
   - (D^A_U)² = (1 + P)/2 and (D^{ABC}_U)² = (1 − P)/2;
   - √((1 + P)(1 + P′)) ≥ 1 + s and √((1 − P)(1 − P′)) ≤ 1 − s, where s = √(PP′);
   - 4t − 3 ≤ 0.

   Therefore 1 − B(t) ≤ ½(1 − s) + ((3 − 4t)/2)(1 − s) = 2(1 − t)(1 − s) ≤ (1 − t)(c_B + c_C) ≤ (1 − t)e/t. ∎ [line3]

**Where 3/4 comes from.** Each spectator site j carries positive sector energy c_j ≥ 1 − q_j. Its mixedness costs at most ¼(1 − q_j) of the budget. The weights pay for this exactly when 4(1 − t) ≥ 1.

**Sharpness, family F4 (any d).** Take u_k = |k⟩⊗φ⁺ and v_k = |k⟩⊗φ⁻, where φ^± are orthogonal maximally entangled states on BC, e.g. φ⁻ = Σ_i ω^i|ii⟩/√d. Then:
- x = Tr[ρ_B ρ′_B] = 1/d, o = 0, c_B = c_C = 1 − 1/d, c_BC = 1 − 2/d, P = 1/d;
- F(t) = 2e/t − 2(1 + e), with e = 2t(1 − 1/d) + t²(1 − 2/d).

At d = 2 this gives:
- F(t) = −2t, B_site = 3/4, B₃ = 1/4;
- equality in the line budget for every t;
- violation of the sitewise budget exactly for t > 3/4.

At d = 3 the qutrit F4 has threshold (√21 − 3)/2 = 0.791. The qubit F4 embedded in d = 3 still caps the threshold at 3/4. [fam4.out, sepfam.out: the SEP and pooled-AH forms have the same threshold 3/4 on F4.]

---

## Proposition 2: two-site core ⊗ one-site spectator (n = 3, d ∈ {2, 3}, 0 ≤ t ≤ 1)

**Setting.** u_k = x_k⊗φ and v_k = y_k⊗χ, with {x_k} and {y_k} orthonormal 2-frames on AB, and φ, χ unit vectors on C.

**Claim.** F(t) ≥ −2B_site.

**Proof.**
1. **Factorisation.** As in Proposition 1, g_S = c(S∩C) · g^core_{S∖C}, with c_C = 1 − |⟨φ,χ⟩|². Hence
   F(t) = (1 + t c_C) · Core(t) + 2c_C, with Core(t) := Σ_{∅≠S′⊆AB} t^{|S′|−1} g^core_{S′}.
2. **The budget.** φ⊗φ is symmetric at the single site C, so the components of the full frame are those of the core. Hence B_site = D^A_x D^A_y + D^B_x D^B_y =: B′ ≤ 1, and B₃ = 0.
3. **Core statement.** CGSL₂(t) with sitewise budget, Core(t) ≥ −2B′, holds for all t ∈ [0, 1]:
   - it is affine in t;
   - t = 0 is P1 at each site (at n = 2, D^{j|rest} = D^j);
   - t = 1 is GSL′ (agentP1X Theorem 2, d = 2, 3, audited by agentAUDIT).
4. **Conclusion.** F + 2B′ ≥ 2c_C(1 − tB′) ≥ 0. ∎ [chk_misc: Prop2 identity error 6·10⁻⁹, budget identity 7·10⁻¹⁶, min final +1.13]

Together with Proposition 1: at n = 3, every frame (ψ, φ) that is a product across a common cut (L ∪ X | X^c), X ≠ ∅, satisfies CGSL₃(t) with the sitewise budget for t ≤ 3/4.

---

## Lemma 3: d = 2 interpolation (exact)

1. **Concavity in t.** At d = 2, g(P_{123}) = −2|det UᵀE V| ≤ 0 (agentCG3 / agentAH3 Lemma C) [chk_misc: max g₁₂₃ = −0.003 < 0]. So F(t) + 2B(t) is concave in t, because B(t) is affine. Hence the line statement on [0, a] follows from its two endpoints.
2. **Level weights.** More generally, the set of valid (w₂, w₃, c) is convex for the statement
   Σ_j g_j + w₂Σ_{jk} g_jk + w₃ g₁₂₃ ≥ −2(B_site + cB₃).
   The region {max(w₂, w₃) ≤ a, c ≥ 4max(w₂, w₃) − 3} is the convex hull of four corners (plus increasing c):
   - (0, 0, −3) = FO♯;
   - (a, 0, 4a − 3);
   - (0, a, 4a − 3);
   - (a, a, 4a − 3).

   *Proof.* A point (m, w₃ ≤ m, 4m − 3) lies on the segment between (m, 0, ·) and (m, m, ·). That segment is (m/a) times the a-edge plus (1 − m/a) times FO♯. ∎
3. So CGSL₃(2/3) with budget B_site − ⅓B₃ follows from the four corners at a = 3/4 (or a = 0.8). All four are NUMERICAL (RESULTS §2).

---

## Lemma 4: Bloch form of the components (d = 2, n = 3); Corollary 4′

**Lemma 4.** Let ψ = Σ_k u_k⊗|k⟩_L/√2, so ρ_L = I/2. Write:
- a_j = |⟨σ⃗_j⟩|², the local Bloch length of site j;
- τ_j = ‖T_{jL}‖², the squared norm of the correlation matrix between site j and L.

Then:
- (D^j_U)² = (3 − a_j + a_k + a_l + τ_j − τ_k − τ_l)/8;
- (D^{ABC}_U)² = (Σ_j τ_j − Σ_j a_j − 1)/8.

*Proof.* (D^K)² = Tr[Π_K(C⊗C)] with C = UU†, expanded in Paulis, then simplified with the purity relations of the pure 4-qubit state ψ. [chk_misc: error 4·10⁻¹⁶]

So the whole first-order statement FO♯ depends only on the three 2-qubit marginals ρ_{jL} (and σ_{jL}).

**Corollary 4′ (u = v, one common M_S = diag(α, β) for every sector, any t ∈ [0, 1]).** Write p_T = Tr[Π_T(C⊗C)] with C = αu₀u₀† + βu₁u₁†. Then:
- ℓ_S(C) = 2^{|S|} Σ_{T⊇S} (−1)^{|T|} p_T;
- the budget term is 2αβ(D^K)² = 2p_K.

So the line inequality becomes exactly
  (4 + 4t)[Σ_{jk} p_jk − κ(t) p₁₂₃] ≥ 0, with κ(t) = (3 + t + 2t²)/(1 + t) ≤ 3 on [0, 1].

The single-site terms cancel identically for the sitewise coefficient. Moreover
  Σ_{jk} p_jk − 3p₁₂₃ = (Tr C)²(3 − Σ_j ‖T_{jL}‖²)/8 ≥ 0
by the star monogamy inequality (proved in agentCGSL/star.py). ∎

[chk_misc: identity error 4·10⁻¹⁵; star identity 4·10⁻¹⁶]

At κ = 3 this is GHZ-tight. With c = 0 the same reduction gives the threshold t² ≤ 3/4.

---

## Proposition 5: sitewise budgets fail at t = 2/3 for n ≥ 9 (exact)

For GHZ_n, u = v = (|0ⁿ⟩, |1ⁿ⟩), at any d ≥ 2:
- P_S restricted to {|01⟩, |10⟩} is diag(1, 1) when S ≠ [n], so g = 0;
- for S = [n] it is rank one, maximally entangled, so g = −2;
- every odd component has (D^K)² = 2^{1−n}.

Hence F(t) = −2t^{n−1} and B_site = n·2^{1−n}. The sitewise statement holds iff t^{n−1} ≤ n·2^{1−n}, i.e. t ≤ t_n := n^{1/(n−1)}/2.

| n | t_n |
|---|---|
| 3 | 0.866 |
| 4 | 0.794 |
| 5 | 0.748 |
| 6 | 0.716 |
| 7 | 0.692 |
| 8 | 0.673 |
| 9 | 0.658 < 2/3 |

As n → ∞, t_n → ½.

- The same frame gives the same condition in the SEP and pooled-AH forms: all ζ_S = 0 except ζ_{[n]}, and all E^S_a = 0.
- So **no sitewise budget proves AH_n(2/3) for n ≥ 9**.
- The t-weighted component budget Σ_K t^{|K|−1} D^K D^K passes GHZ_n for every n, because (1+t)ⁿ ≥ (1−t)ⁿ + (2t)ⁿ.

[chk_misc: exact values at n = 3, 4 agree with the formula; table up to n = 11]

---

## Identity 6 (d = 2): what the line budget must pay

Write:
- Exc₁ = Σ_j g_j + 2B_site − 6B₃, the FO♯ excess;
- Exc₃ = Σ_{S≠∅} g_S + 2D_U D_V, the G₃ excess;
- CSgap = D_U D_V − Σ_K D^K_U D^K_V ≥ 0.

Then, for every t:

  F(t) + 2B(t) = (1 − t)Exc₁ + t·Exc₃ + 2t(1 − t)|det UᵀE V| − 2t·CSgap.

*Proof.* F = (1 − t)G₁ + tG₃ − t(1 − t)g₁₂₃, and 2B(t) = (1 − t)(2B_site − 6B₃) + 2tΣ_K D^K D^K. ∎

So with the line budget, the only quantity to pay for is the Cauchy–Schwarz misalignment between the component profiles of U and V. On F1 (where Exc₃ = 0) it is paid by the first-order excess. This is possible exactly while (1 − t)√3 ≥ t(2 − √3), i.e. t ≤ √3/2.
