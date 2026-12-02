# Agent OVR: the operator-valued pattern law, the anchor theorem, and what blocks an operator Lemma R

What this file proves, for **all n, all local dimensions d ≥ 2**:

- **Proposition 0.** The operator-valued pattern law Q_T, the identities it obeys, and the reformulation AH_tw ⟺ g(A) ≥ −2tB_t. It is checked against agentTWB's code.
- **Proposition 2 (CE_tw).** g(A) = 2·min over orthonormal bases of (√(ab) − |z|).
- **Lemma 1 (anchor lemma).** If P ⪰ 0 and P|00⟩ = 0, then g(P) = −2|⟨01|P|10⟩| **exactly**.
- **Theorem 1 (common product anchor).** If span U ∩ span V contains a product vector, then CGSL_tw(t), and hence AH_tw(t), hold for every t ∈ (0, 1]. Every sector value and the AH value are given in closed form. The bound is attained on a whole manifold of single-excitation frames, which contains the W-core and one-site frames.
- **Corollary 2.** CGSL_tw and AH_tw hold on (any anchored core of any size) ⊗ (any spectator pair) for t ≤ 1/√2, so at t = 2/3. This uses agentTWB Theorem A and agentSLT Theorem 1.
- **Proposition 3 (exact refutations).** The level, parity, tail and linear-minorant splits of A by pattern level |T| (the brief's ideas (i) and (ii)) all fail on GHZ_n, and the level, parity and tail splits fail by an exponential factor. Closed forms are given. Any regrouping of levels loses GHZ_n's cross-level cancellation.
- **Proposition 4.** The K1 split (an anchored site plus an operator-valued spectator) and its exact anchored part.
- **Proposition 5.** On orthogonal-site frames, AH_tw is **exactly** a four-state scalar inequality (O1) that contains SL_t and the anchored case. Remark 5.2 explains why Lemma R plus Cauchy–Schwarz controls the wrong pairing.

**Case (E) in general is NOT proved.** The remaining gap is stated at the end.

Every step is checked numerically. Run the checks from `lemma/agentOVR/` as `python3 -I <script>`:

| script | output | what it checks |
|---|---|---|
| `chk_reform.py` | `chk_reform.out` | Prop 0 |
| `chk_anchor.py` | `chk_anchor.out` | Lemma 1, Theorem 1 |
| `chk_k1.py` | `chk_k1.out` | Cor 2, Prop 4, Prop 5 |
| `chk_refute.py` | `chk_refute.out` | Prop 2, Prop 3 |
| `chk_fourstate.py` | `chk_fourstate.out` | Prop 5 |

The tag [..] after a step names the line of the `.out` file that checks it.

## Conventions

These follow agentTWB/PROOF.md and agentTWB/twb.py.

**Swaps and projectors.**
- F_R swaps the two copies on the sites R, and P^{s/a}_j = (1 ± F_j)/2.
- Π_T = ⊗_{j∈T}P^a_j ⊗_{j∉T}P^s_j = 2^{−n}Σ_R(−1)^{|R∩T|}F_R.

**Frames and compressions.**
- U = (u₀, u₁) and V = (v₀, v₁) are orthonormal frames. A 4×4 matrix X has entries X_{(kl),(k'l')} = ⟨u_kv_l|·|u_{k'}v_{l'}⟩, with the basis ordered 00, 01, 10, 11.
- Q_T := (U⊗V)†Π_T(U⊗V) and P_S := (U⊗V)†L_S(U⊗V), where L_S = ⊗_{j∈S}(1−F_j).

**The function g.**
- g(P) := inf_{|det M|=1}⟨vec M|P^Γ|vec M⟩, with Γ the partial transpose on the second (V) index. So (P^Γ)_{(kl),(k'l')} = P_{(kl'),(k'l)}.
- This equals Wootters' r₂ + r₃ + r₄ − r₁ (agentCGSL). It is concave and 1-homogeneous, hence superadditive.

**Wedges and the budget.**
- a_U := (u₀⊗u₁ − u₁⊗u₀)/√2, and σ^U_K := (D^K_U)² = 2⟨u₀u₁|Π_K|u₀u₁⟩ for odd K.
- B_t := Σ_{K odd} t^{|K|−1}√(σ^U_Kσ^V_K).

**Constants and the statements.**
- λ := 1 + 2t, κ := (1−t)/t, and h(k) := λ^k − 1.
- CGSL_tw(t): F := Σ_{S≠∅}t^{|S|−1}g(P_S) ≥ −2B_t.
- AH_tw(t): g(Σ_{S≠∅}t^{|S|−1}P_S) ≥ −2B_t.

---

## Proposition 0 (reformulation; PROVED)

(a) {Q_T} is a POVM: Q_T ⪰ 0 and Σ_TQ_T = I₄. [chk_reform [a], [psd]]

(b) Σ_T(−1)^{|T|}Q_T = (U⊗V)†F_{[n]}(U⊗V) = (O⊗O†)·SWAP, where O_{kl} = ⟨u_k|v_l⟩. [b]

(c) Σ_{T∋j}Q_T = (U⊗V)†P^a_j(U⊗V) = ½P_{{j}}. [c]

(d) A := Σ_{S≠∅}t^{|S|}P_S = Σ_T h(|T|)Q_T. [d]

(e) AH_tw(t) ⟺ g(A) ≥ −2tB_t. The excess −g(A)/(2t) − B_t equals agentTWB's AH excess. [e: 1·10⁻⁸, the round-off of g]

(f) σ^U_K = ⟨a_U|Π_K|a_U⟩ for odd K. The law σ^U lives on odd K and sums to 1. [f]

*Proof.*
- (a) Π_T ⪰ 0 and Σ_TΠ_T = 1.
- (b) Σ_T(−1)^{|T|}Π_T = ⊗_j(P^s_j − P^a_j) = F_{[n]}. Also ⟨u_kv_l|F|u_{k'}v_{l'}⟩ = ⟨u_k|v_{l'}⟩⟨v_l|u_{k'}⟩.
- (c) Σ_{T∋j}Π_T = P^a_j, and L_{{j}} = 2P^a_j.
- (d) Σ_{S≠∅}t^{|S|}L_S = ⊗_j(1 + t(1−F_j)) − 1 = ⊗_j(P^s_j + λP^a_j) − 1 = Σ_T(λ^{|T|} − 1)Π_T.
- (e) Use homogeneity of g.
- (f) F_{[n]}Π_K = (−1)^{|K|}Π_K. So for odd K, Π_K(u₁u₀) = −Π_K(u₀u₁), and ⟨a_U|Π_K|a_U⟩ = 2⟨u₀u₁|Π_K|u₀u₁⟩. ∎

In this language, agentSLT's Lemma R is the special case of a one-site core. The 4×4 A then equals eI + 2t(1+e)|ε⟩⟨ε|, and only the scalar law of |T ∩ spectator| survives.

## Proposition 2 (CE_tw, basis form; PROVED)

  g(A) = 2·min_{orthonormal bases of span U, span V} ( √(a b) − |z| ),

where a = ⟨u₀v₀|Â|u₀v₀⟩, b = ⟨u₁v₁|Â|u₁v₁⟩, z = ⟨u₀v₁|Â|u₁v₀⟩, and Â := Σ_Th(|T|)Π_T.

So AH_tw(t) ⟺ |z| ≤ tB_t + √(ab) in **every** pair of orthonormal bases. B_t is basis-independent.

*Proof.*
1. Write M = W₁ diag(σ₀, σ₁) W₂ᵀ (SVD). Then (W₁⊗W₂)†A^Γ(W₁⊗W₂) = ((W₁⊗W̄₂)†A(W₁⊗W̄₂))^Γ, which is A in the rotated bases.
2. For diagonal M, ⟨vec M|A^Γ|vec M⟩ = σ₀²a + σ₁²b + 2σ₀σ₁Re z.
3. Minimise over σ₀σ₁ = 1 and over the phases. ∎ [chk_refute [C1]: 6·10⁻¹⁵]

## Lemma 1 (anchor lemma; PROVED, with equality)

Let P ⪰ 0 on C²⊗C² with P|00⟩ = 0, and put c := P_{01,10}. Then

  **g(P) = −2|c|.**

*Proof.*

**Notation.** Write m = vec M = (m₀₀, m₀₁, m₁₀, m₁₁). Write the entries of P as a = P_{01,01}, b = P_{10,10}, γ = P_{11,11}, e = P_{01,11} and f = P_{10,11}.

1. **Expansion.** Since row and column 00 of P vanish, expanding (P^Γ)_{(kl),(k'l')} = P_{(kl'),(k'l)} gives

   ⟨m|P^Γ|m⟩ = a|m₀₁|² + b|m₁₀|² + γ|m₁₁|² + 2Re(c m̄₀₀m₁₁) + 2Re(e m̄₀₁m₁₁) + 2Re(f̄ m̄₁₀m₁₁).

2. **Identity.** Put θ := arg m₁₁ and w := (0, m₀₁, m̄₁₀e^{2iθ}, m₁₁). Comparing term by term, using m₁₁ = e^{2iθ}m̄₁₁:

   ⟨m|P^Γ|m⟩ = ⟨w|P|w⟩ + 2Re( c e^{2iθ} · conj(det M) ). [chk_anchor [L1id]: 3·10⁻¹³]

   The terms in e and f match exactly. The c-term of ⟨w|P|w⟩ is 2Re(c m̄₀₁m̄₁₀e^{2iθ}), and the difference is 2Re(c e^{2iθ}(m̄₀₀m̄₁₁ − m̄₀₁m̄₁₀)).

3. **Lower bound.** ⟨w|P|w⟩ ≥ 0. So ⟨m|P^Γ|m⟩ ≥ −2|c||det M|, and therefore g(P) ≥ −2|c|. If m₁₁ = 0, any θ works.

4. **Upper bound.** Take M = diag(s e^{iψ}, 1/s). Then ⟨m|P^Γ|m⟩ = γ/s² + 2Re(c e^{−iψ}) → −2|c| as s → ∞, with ψ chosen so that the last term is −2|c|.

So g(P) ≤ −2|c|. ∎ [chk_anchor [L1]: min(g + 2|c|) = −5·10⁻¹³ over 4000 random P; [L1eq]: |g + 2|c|| ≤ 1.4·10⁻⁶, the round-off of Wootters' square roots]

**Remark.** P|00⟩ = 0 is the only hypothesis. The entries e and f, i.e. the whole u₁v₁ row, play no role. For a general P, the 00-row prevents this. See Remark 5.2 and the gap.

## Theorem 1 (common product anchor; PROVED for all n, d and t ∈ (0, 1])

**Statement.**

Let U, V be orthonormal 2-frames on (C^d)^{⊗n}. Suppose u₀ = v₀ = z = ⊗_j z_j is a product vector. Equivalently, span U ∩ span V contains a product vector; both statements are invariant under orthonormal changes of basis.

Fix orthonormal bases {|a⟩_j}_{a=0}^{d−1} with |0⟩_j = z_j. Write |x⟩ = ⊗|x_j⟩ and supp x := {j : x_j ≠ 0}. Expand u₁ = Σ_x c_x|x⟩ and v₁ = Σ_x d_x|x⟩, where c₀ = d₀ = 0.

Then for every t ∈ (0, 1]:

1. g(P_S) = −2|Σ_{supp x = S} d̄_x c_x| for every S ≠ ∅;
2. g(A) = −2|Σ_x d̄_x c_x (−t)^{|x|}|, the exact AH value;
3. F ≥ −2Σ_x|c_x d_x| t^{|x|−1} ≥ −2B_t.

So **CGSL_tw(t) and AH_tw(t) hold**.

*Proof.*

**[A1] Zero row.** F_j(z_j⊗z_j) = z_j⊗z_j, so L_S(z⊗z) = 0 for S ≠ ∅. Hence P_S|00⟩ = 0, and likewise A|00⟩ = 0. P_S ⪰ 0 because L_S ⪰ 0. [chk_anchor [A1]: 2·10⁻¹⁵]

**[A2] The cross entry.** (P_S)_{01,10} = ⟨z v₁|L_S|u₁ z⟩ = Σ_{x,y} d̄_y c_x Π_j⟨0 y_j|L^{(j)}|x_j 0⟩, where L^{(j)} = 1 − F for j ∈ S and 1 otherwise.
- ⟨0b|a0⟩ = δ_{a0}δ_{b0} and ⟨0b|F|a0⟩ = δ_{ab}.
- So each factor is δ_{a0}δ_{b0} for j ∉ S, and −δ_{ab}[a ≠ 0] for j ∈ S.
- Hence (P_S)_{01,10} = (−1)^{|S|}Σ_{supp x = S} d̄_x c_x. [A2: 1·10⁻¹⁵]
- Summing with weights t^{|S|} gives A_{01,10} = Σ_x d̄_x c_x(−t)^{|x|}.
- Lemma 1 then gives items 1 and 2.

**[A3] The wedge law.**
- a_U = Σ_x c_x(|0x⟩ − |x0⟩)/√2.
- F|0x⟩ = |x0⟩ and F_{[n]}Π_K = (−1)^{|K|}Π_K, so for odd K, Π_K a_U = √2 Σ_x c_xΠ_K|0x⟩.
- Site by site, P^a|00⟩ = 0 and P^{s/a}|0a⟩ = (|0a⟩ ± |a0⟩)/2. So Π_K|0x⟩ = 0 unless K ⊆ supp x, and then ‖Π_K|0x⟩‖² = 2^{−|x|}.
- For x ≠ x′ the vectors Π_K|0x⟩ and Π_K|0x′⟩ are orthogonal. At a site where x_j ≠ x′_j their factors lie in the orthogonal spaces span{|0a⟩, |a0⟩} and span{|0a′⟩, |a′0⟩} (or |00⟩).
- Hence

  σ^U_K = Σ_x |c_x|² 2^{1−|x|} [K ⊆ supp x],

  and likewise for V with d_x. [A3: 7·10⁻¹⁶]

**[A4] Triangle inequality.** F ≥ −2Σ_S t^{|S|−1}Σ_{supp x=S}|c_x||d_x| = −2Σ_x|c_xd_x| t^{|x|−1}. [A4: ≥ 0 exactly]

**[A5] Budget.**
- By Cauchy–Schwarz, √(σ^U_Kσ^V_K) ≥ Σ_x|c_xd_x| 2^{1−|x|}[K ⊆ supp x].
- So B_t ≥ Σ_x|c_xd_x| 2^{1−|x|}Σ_{K⊆supp x, |K| odd} t^{|K|−1} = Σ_x |c_xd_x| 2^{−|x|}((1+t)^{|x|} − (1−t)^{|x|})/t.
- Finally (1+t)^k − (1−t)^k ≥ (2t)^k for k ≥ 1 and t ∈ [0, 1]. This is superadditivity of y ↦ y^k on [0, ∞) at 1−t and 2t, and it is strict for k ≥ 2 and t < 1.
- So 2^{−k}((1+t)^k − (1−t)^k)/t ≥ t^{k−1}, and B_t ≥ Σ_x|c_xd_x|t^{|x|−1}. [A5, A5b]

**Conclusion.** [A4] and [A5] give CGSL_tw. AH_tw follows by superadditivity (agentTWB Prop 0), or directly from item 2. [T1: CGSL and AH slacks ≥ 0 on 45 random anchored frames, n = 2..6 at d = 2 and n = 2..4 at d = 3, random local bases, dense and sparse u₁, v₁, six values of t] ∎

**Equality (PROVED).** Take t ∈ (0, 1).
- **Necessary condition.** Equality forces c_xd_x = 0 for every |x| ≥ 2, by strictness in [A5].
- **Sufficient condition.** Every **single-excitation anchored frame with parallel site amplitudes** gives equality in CGSL_tw at every t. These are u₁ = Σ_{j,a≠0}c_{j,a}|a at j⟩ and v₁ = Σ_{j,a}μ_jc_{j,a}|a at j⟩ (normalised), with μ_j ∈ ℂ arbitrary.
  - At d = 2 this means **every** pair u₁ = Σ_jα_j|1_j⟩, v₁ = Σ_jβ_j|1_j⟩.
  - The AH slack is then exactly 2t(Σ_j‖c_j‖‖d_j‖ − |⟨v₁|u₁⟩|). [A7: |F + 2B_t| ≤ 2·10⁻⁸; AH formula to 2·10⁻¹⁵]
- **Known families.** The W-core (agentTWB's new tight family) and the one-site frames are the points α = β of this manifold. GHZ_n is reproved, with slack → 0 only as t → 1. [A6]

**Consequence for the tight set.** Every frame that agentTWB's adversarial searches found tight at t = 2/3 is anchored, hence covered by Theorem 1. These are the one-site frames and the W-core. The asymptotically tight F1-W family is product-cut, hence covered by agentSLT.

## Corollary 2 (anchored core ⊗ spectator; PROVED for t ≤ 1/√2, so at t = 2/3)

Let (U_c, V_c) be anchored on any set C of sites, and let φ, χ be arbitrary unit vectors on the rest. Then U_c⊗φ, V_c⊗χ satisfy CGSL_tw(t) and AH_tw(t) for every t ≤ 1/√2.

*Proof.*
1. The core satisfies CGSL_tw(t) by Theorem 1.
2. The spectator pair satisfies SL_t by agentSLT Theorem 1.
3. Apply agentTWB Theorem A. The reduction iterates over further product cuts. ∎ [chk_k1 [C2]: 24 frames, slacks ≥ 0.61 / 1.61]

This adds the anchored frames, of any size and entangled across every internal cut, to the list of cores in agentSLT Corollary 2. That list previously had one-site, two-site (d ≤ 3) and GHZ cores.

---

## Proposition 3 (exact refutations of pattern-level splits; PROVED)

**(3a) GHZ_n law.** Take u = v = (|0ⁿ⟩, |1ⁿ⟩). Write ε for the singlet projector and ψ⁺ for the projector onto (|01⟩ + |10⟩)/√2, both on span{01, 10}.
- Q^{(k)} := Σ_{|T|=k}Q_T = 2^{1−n}C(n,k)·(ε if k is odd, ψ⁺ if k ≥ 2 is even).
- g(xε + yψ⁺) = −|x − y|.

So any grouping 𝒢 of levels with nonnegative coefficients loses the alternating cancellation Σ_k(−1)^kC(n,k)h(k) = (−2t)ⁿ.

**(3b) Closed forms at GHZ_n.** These are excesses, so > 0 means the split fails. Here B_t = ((1+t)ⁿ − (1−t)ⁿ)/(2ⁿt). [chk_refute [R1]: numeric = closed form to 2·10⁻¹⁴, n = 3..8]
- **True AH:** t^{n−1} − B_t < 0.
- **Level split** Σ_k h(k)g(Q^{(k)}), and the **parity split** g(A_even) + g(A_odd): ((1+t)ⁿ − 1)/t − B_t. At t = 2/3 this is +4.58, +9.35, +17.2, … for n = 3, 4, 5, …. REFUTED for every n ≥ 2.
- **Tail / partial-sum split** 2tΣ_mλ^{m−1}g(S_m), with S_m = Σ_{|T|≥m}Q_T: (1+t)^{n−1} − B_t. REFUTED for every n.
- **Linear-minorant split (brief idea (i)).**
  - The split: A = Φ + R with Φ = 2t(I−Q_∅) + 2tλ(N − (I−Q_∅)), N = Σ_T|T|Q_T, and R = Σ_{k≥3}r_kQ^{(k)} with r_k = h(k) − 2t − 2tλ(k−1) ≥ 0.
  - Values: g(Φ) = −2^{3−n}t² and g(R) = −2^{1−n}|(−2t)ⁿ − 4t²|.
  - Excess: t^{n−1} + 2^{3−n}t·[n odd] − B_t (for t ≥ ½).
  - At t = 2/3 it fails at n = 3. Exactly: g(Φ) = −4/9, g(R) = −28/27, B_t = 31/36, excess = **+1/4**. [R2]
  - Adversarially it also fails at n = 4 (+0.240, at the GHZ₂⊗0 seed). [adv1.out]

**(3c) Per-part budgets of idea (i).**
- **The remainder against its own budget is REFUTED.** g(R) ≥ −2tΣ_{|K|≥3}t^{|K|−1}D^KD^K fails:
  - GHZ₃: −28/27 vs −4/27;
  - recombination frame at n = 3: excess +7/9, with zero |K| = 3 budget;
  - adversarial excesses +0.78 / +1.69 / +2.54 / +0.89 at n = 3, 4, 5 (d = 2) and n = 3 (d = 3).
- **The first-order part survives.** g(Φ) ≥ −2tΣ_jD^j_UD^j_V holds at n = 3, 4, 5 (d = 2) and n = 3 (d = 3), with max excess ≤ 1.5·10⁻⁸ (NUMERICAL, adv1.out). Its t → 0 limit is the AH form of FO♯, which is still open for u ≠ v (agentPOL).

**(3d) Other splits tried, all REFUTED.**
- **Schur split.** g(A) ≥ −C(vv†)/a − 2|(A − vv†/a)_{01,10}| with v = A|00⟩. It fails on common-anchor frames (+4.58 at n = 3) and loses 2e on every spectator frame.
- **The "Π^C_∅ ⊗ Â_R" split at an anchored site.** It loses 2e on every spectator frame. g(e(I−|ε⟩⟨ε|)) = e, not 3e. The worst case found is +1.78 at n = 3.

**Conclusion of Prop 3.** The parity cancellation of GHZ_n lives *across* pattern levels. Any nonnegative regrouping 𝒢 of levels replaces |(−2t)ⁿ| by Σ_{G∈𝒢}|Σ_{k∈G}(−1)^kC(n,k)h(k)| ≥ (2t)ⁿ, and every regrouping tested fails. So an operator Lemma R cannot be a level-by-level lift of the scalar one. In the excitation variables of Theorem 1, by contrast, the cancellation is automatic: Σ_{T⊆x}(−1)^{|T|}h(|T|)2^{−|x|} = (−t)^{|x|}.

## Proposition 4 (K1 split: anchored site + operator-valued spectator)

**Class K1.** u₀ = |0⟩_c⊗φ and v₀ = |0⟩_c⊗χ, where φ, χ are arbitrary on R = [n]∖c and u₁, v₁ are arbitrary. K1 contains:
- all one-site-core spectator frames (agentSLT);
- all anchored frames (Theorem 1);
- F1-W.

**Identity (PROVED).** Split A = A_Y + A_Z, where:
- A_Y := (U⊗V)†(1_c⊗Â_R)(U⊗V), with site c inert;
- A_Z := 2t(U⊗V)†(P^a_c⊗G_R)(U⊗V), with G_R := ⊗_{j∈R}(1+2tP^a_j).

Then:
- A_Z|00⟩ = 0, because P^a_c|00⟩ = 0; [chk_k1 [P4a]]
- (A_Z)_{01,10} = −t Σ_{f≠0}⟨φ χ_f|G_R|φ_f χ⟩, where u₁ = Σ_f|f⟩φ_f and v₁ = Σ_f|f⟩χ_f. [P4b]

So, by Lemma 1 and superadditivity,

  g(A) ≥ g(A_Y) − 2t|Σ_{f≠0}⟨φχ_f|G_R|φ_fχ⟩|.   (K1-chain)

In the spectator case A_Y = eI and the chain is exact.

**NUMERICAL.** The K1-chain implies AH_tw on K1 adversarially:
- n = 3, 4, 5 (d = 2) and n = 3 (d = 3) at t = 2/3;
- n = 4 at t = 0.7 and 0.75;
- max excess ≤ −1.7·10⁻⁸, tight on the spectator families. [adv2.out, chk_k1 [P4c]]

**OPEN.** A lower bound on g(A_Y). This is an "inert-ancilla" AH quantity and is not covered by any proved statement.

## Proposition 5 (orthogonal-site class O1: AH_tw is a four-state scalar inequality; PROVED reduction)

**Setting.** Take u_k = |k⟩_c⊗φ_k and v_k = |k⟩_c⊗χ_k, with φ₀, φ₁, χ₀, χ₁ arbitrary unit vectors on m = n − 1 sites. Put:
- G := ⊗_j(1+2tP^a_j);
- p := φ₀⊗χ₁ and q := φ₁⊗χ₀;
- e_{kl} := ⟨φ_kχ_l|G − 1|φ_kχ_l⟩.

**The matrix A.** A_Y = diag(e₀₀, e₀₁, e₁₀, e₁₁), and A_Z is supported on span{01, 10} with (A_Z)_{01,10} = −t⟨p|G|q⟩. So A is an X-state with A_{00,11} = 0.

**The budget.** Let π^U and π^V be the pattern laws of φ₀⊗φ₁ and χ₀⊗χ₁. Then

  B_t = Σ_{E even}t^{|E|}√(π^U_Eπ^V_E) + Σ_{E odd}t^{|E|−1}√(π^U_Eπ^V_E).

**Reduction.** By the X-state concurrence formula,

  AH_tw ⟺ (O1)  t|⟨p|G|q⟩| ≤ tB_t + √(e₀₀e₁₁).

[chk_k1 [P5], chk_fourstate [F1], [F2]: excess = (O1 gap)/t to 2·10⁻¹⁵]

**Special cases.** (O1) contains:
- SL_t, at φ₀ = φ₁ and χ₀ = χ₁ (proved, agentSLT);
- the anchored orthogonal-site case, at φ₀ = χ₀ a product (proved, Theorem 1).

**NUMERICAL.** Adversarial results for m = 2..6 (d = 2) and m = 2 (d = 3) are in RESULTS.md. Max gap ≤ 0, tight only at the one-site frame.

**Remark 5.2 (the pairing obstruction).**

1. **What Lemma R and Cauchy–Schwarz give.** With G = 1 + Â, Â ⪰ 0, Cauchy–Schwarz gives |⟨p|Â|q⟩| ≤ √(e₀₁e₁₀). These are the energies of the **same** pair (p, q). Combined with agentSLT's Lemma R on those pairs [chk_fourstate [F3]], this reduces the inequality

   (O1p)  t|⟨p|G|q⟩| ≤ tB_t + √(e₀₁e₁₀)

   to the clean four-state statement

   (S)  |⟨φ₀|φ₁⟩⟨χ₀|χ₁⟩| ≤ B_t + κ√(e₀₁e₁₀).

   (S) is SL_t when φ₀ = φ₁ and χ₀ = χ₁. [F4: O1p-gap ≤ t·S-gap] (S) is NUMERICAL for m ≤ 5 at d = 2 and m = 2 at d = 3; (O1p) is NUMERICAL for m ≤ 4.

2. **What AH needs.** AH, which is (O1), needs the energies e₀₀ and e₁₁ of the **complementary** pair (a, b) = (φ₀χ₀, φ₁χ₁). (O1p) is not an AH instance for any frame. Relabelling χ₀ ↔ χ₁ turns its cross entry into ⟨a|G|b⟩, not ⟨p|G|q⟩.

3. **Why the scalar case hides this.** In the scalar case all four pairs coincide, so SLT never had to transfer energy between pairings.

4. **How Theorem 1 handles it.** Theorem 1 handles the transfer exactly when the complementary energy vanishes (a = 0). There the budget pays alone, through the excitation expansion.

**Proposition 5.3 (half-spectator frames; PROVED reduction).**

**Setting.** u_k = |k⟩⊗φ and v_k = |k⟩⊗χ_k. So U is a product across c|R, and V is in general entangled across it. Then a = φχ₀ = q and b = φχ₁ = p, so the obstruction disappears.

**Reduction.** Since π^U = s (the law of φ⊗φ, even E only), B_t = B_ν := Σ_{E even}t^{|E|}√(s_Eν_E), where ν is the law of χ₀⊗χ₁. Cauchy–Schwarz gives |⟨φχ₁|Â|φχ₀⟩| ≤ √(e₀e₁), with e_k := e(φ, χ_k). This yields

  O1-gap ≤ t·S1-gap,  (S1)  |⟨χ₀|χ₁⟩| ≤ B_ν + κ√(e(φ,χ₀)e(φ,χ₁)).

[chk_fourstate [F5]]

So **AH_tw on half-spectator frames ⟸ (S1)**. (S1) is a three-state SL_t: at χ₀ = χ₁ it is exactly SL_t. It is NUMERICAL for m ≤ 6 (d = 2, t = 2/3), at m = 4 for t = 1/√2, and for m ≤ 3 (d = 3); see RESULTS.md.

**REFUTED: the purity reduction of (S1).** Replace κe_k by agentSLT's lower bound 1 − √(s_∅s^{(k)}_∅), and B_ν by √(s_∅ν_∅). The resulting statement is

  (S30)  |⟨χ₀|χ₁⟩| ≤ √(s_∅ν_∅) + √((1 − √(s_∅s⁰_∅))(1 − √(s_∅s¹_∅))).

It holds at m = 2 and fails at m = 3 (+0.0067) and m = 4: φ = |0000⟩, χ₀, χ₁ in `cx_S30_m4.npy`, gap **+0.032**. At that same point (S1) has gap −0.92 and AH has gap −1.0. [F6]

The reason is that Lemma R's bound κe ≥ 1 − max(p₀, √(1−μ)) saturates at 1, while the true κe is large for entangled χ_k. A proof of (S1) needs a three-state Lemma R that keeps the linear growth Λ(s, μ) = h₁s + D(μ − s), not only its truncation.

---

## What is proved for all n, and the single remaining gap

**PROVED (all n, all d):**
- Theorem 1: CGSL_tw(t) and AH_tw(t) for every t ∈ (0, 1] whenever span U ∩ span V contains a product vector. Exact sector and AH values are given, and the equality manifold contains the W-core and the one-site frames.
- Corollary 2: (anchored core) ⊗ (any spectator) at t ≤ 1/√2.
- Combined with agentSLT and agentTWB, the following are all proved at t = 2/3 for every n:
  - every frame on which AH_tw / CGSL_tw is known to be tight or asymptotically tight;
  - every frame that is a product across a common cut with a covered core;
  - every frame whose spans share a product vector.

**The single remaining gap (energy-floor transfer).** Let ε(U,V) := min over unit u₀ ∈ span U and v₀ ∈ span V of ⟨u₀v₀|Â|u₀v₀⟩. Then ε = 0 iff the spans share a product vector, which is Theorem 1. What remains is CE_tw (Proposition 2) for frames with ε(U,V) > 0 that are not product across a common cut:

  |⟨u₀v₁|Â|u₁v₀⟩| ≤ tB_t + √(⟨u₀v₀|Â|u₀v₀⟩⟨u₁v₁|Â|u₁v₁⟩) in every orthonormal basis.

That is, the cross entry must be paid by the budget together with the energies of the **complementary** pair (Remark 5.2).

The smallest open instance with the full operator structure is the four-state inequality (O1). It is NUMERICAL, interpolates SL_t (proved) and the anchored case (proved), and is tight only at the one-site frame for m ≤ 6.

Inside (O1), the first sub-target in which the pairing obstruction is absent is the three-state SL_t (S1), on half-spectator frames. Proving it requires a Lemma R that keeps the linear growth of e, not the truncated bound refuted by (S30).
