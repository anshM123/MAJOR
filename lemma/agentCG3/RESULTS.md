# Agent CG3: CGSL₃ — results

Labels: **PROVED** (written out in PROOF.md or proved below, with every step checked numerically), **NUMERICAL** (adversarial search), **CONJECTURE**, **REFUTED**.

## Verdict

**CGSL₃ is NOT proved.** Three things are proved:

1. **PROVED: G₁ (the t → 0 Bernstein vertex) at d = 2, for EVERY n.**
   - Statement: Σ_j g(P_j) ≥ −½√(Σ_jC(ρ_{jL})²)√(Σ_jC(σ_{jL})²) ≥ −2D_UD_V.
   - Proof: the P1 roof with the exact Wootters value, plus the Osborne–Verstraete (n-qubit CKW) monogamy theorem, plus Cauchy–Schwarz (PROOF.md).
   - This is the first all-n result in the CGSL / AH_n(0) chain.
   - The first-order part of CGSL is a monogamy statement for the logical qubit L.
2. **PROVED: at d = 2 and n = 3, CGSL₃(t) for all t ∈ [0,1] ⟺ G₁ and G₃.** So CGSL₃ at qubit sites reduces exactly to **G₃ = CGSL₃(1)**. The middle vertex G₂ is redundant at d = 2 (§1).
3. **PROVED (reformulation): g(P_S) = 2^{|S|}(‖τ_S‖₁ − 2‖τ_S‖_op).** Here τ_S = (Π_S⊗Π_S)Ψ is a complex symmetric matrix bilinear in (ω_U, ω_V). The subset chain L_{S∪j} = L_S(I − F_j) is the compression τ_{S∪j} = Q_jτ_SQ_jᵀ (§3).

**Status of the other pieces.**
- At d = 3, G₁ reduces to a compressed CKW inequality (CONJECTURE, numerically tight).
- G₂ and G₃ are NUMERICAL only. Every candidate lemma tested for them is refuted (§4).
- No counterexample to CGSL₃ or to any profile was found (§2).

## 1. t-structure (Task 1)

- For a fixed frame, F(t) := Σ_S t^{|S|−1}g(P_S) = A + Bt + Ct², with C = g(P₁₂₃).
- **d = 2: C ≤ 0 always (PROVED).**
  - At d = 2, L₁₂₃ = |εεε⟩⟨εεε| has rank one, so P₁₂₃ = nn† has rank one.
  - Then g(P₁₂₃) = −C(n) = −2|det N| ≤ 0 (agentAH3 Lemma C).
  - So each F is concave on [0,1]. The infimum over frames of concave functions is attained at the endpoints. **CGSL₃(t) ∀t ⟺ G₁ ∧ G₃.**
  - topsign.py: max rank P₁₂₃ = 1, max g(P₁₂₃) < 0 over 200 random frames.
- **d = 3: C takes both signs** (max g(P₁₂₃) = +0.556, rank 4). So the full Bernstein triangle G₁, G₂, G₃ is needed, in agreement with agentAH3 Lemma A.
- **n = 4, d = 2:** g(P_top) ≤ 0 still, but the t² coefficient Σ_{|S|=3} g can be positive (+0.18). So F is a cubic of no fixed shape.

## 2. Profiles and t-values, adversarial (NUMERICAL; adv.py)

All runs are joint L-BFGS over the frame and an independent M_S ∈ SL(2) per sector. The value reported is the exact Σ w_S g(P_S) at the optimum. The claim is ≥ −2.

| n | d | statement | starts | min Σ w g |
|---|---|---|---|---|
| 3 | 2 | G₁, G₂, G₃ | 12 each | −1.99999999 (all tight) |
| 3 | 2 | t = 0.5, 2/3, 0.8 | 12 each | −1.99999998 (tight) |
| 3 | 3 | G₁, G₂, G₃ | 8 (+8 for G₂, G₃) | −1.99999998 (tight) |
| 3 | 3 | t = 0.5, 2/3 | 8 | −1.99999996 / −1.99999998 |
| 4 | 2 | G₁, G₂, G₃, G₄ | 8 each | −1.99999995 … −1.99999998 |
| 4 | 2 | t = 2/3 | 6 | −1.99999998 |

**There is no violation anywhere.** The minimisers are tight at −2.

**Exact sector values on the tight families** (fams.py, n = 3, d = 2):

| family | singles | pairs | triple | G₁ | G₂ | G₃ |
|---|---|---|---|---|---|---|
| one-site u_k = v_k = \|k00⟩ | −2, 0, 0 | 0, 0, 0 | 0 | −2 | −2 | −2 |
| GHZ (\|000⟩, \|111⟩) | 0, 0, 0 | 0, 0, 0 | −2 | 0 | 0 | −2 |
| F2 = \|k⟩⊗Φ⁺ | −2, 1, 1 | −1, −1, 2 | −2 | 0 | 0 | −2 |
| F1 (\|k⟩⊗Φ⁺ vs \|k⟩⊗b) | −2, 1, 1 | −1, −1, 0 | 0 | 0 | −1 | −2 |
| recombination | 2, 2, −2 | 2, −2, −2 | −2 | 2 | 1 | −2 |
| Bell pair ⊗ \|0⟩ | 0, 0, 0 | −2, 0, 0 | 0 | 0 | −1 | −2 |

- Only the one-site family is tight at every t.
- Every family is tight at t = 1. **G₃ is the hard vertex.**
- Positive single and pair sectors are essential: in F1 and F2 they carry +2.

## 3. Structural facts (PROVED)

**(a) τ-formula.** Let ω_U = u₀⊗u₁ − u₁⊗u₀, and let Ψ[(h₁,h₁′),(h₂,h₂′)] = ω_U[h₁,h₂]·ω_V[h₁′,h₂′] be the realigned ω_U⊗ω_V. Let 𝒲_S be the subspace of (u-copy)⊗(v-copy) that is antisymmetric on the site pairs in S, with orthonormal basis {w}. Then

  τ_S[w,w′] = vec(w)ᵀΨ vec(w′),  g(P_S) = 2^{|S|}(‖τ_S‖₁ − 2‖τ_S‖_op).

- *Proof:* P_S = 2^{|S|}Σ_w n_w n_w† with n_w[k,l] = ⟨w|u_k v_l⟩. The Takagi values of Nᵀ(σ_y⊗σ_y)N are the r_i, and Cauchy–Binet gives n_wᵀ(σ_y⊗σ_y)n_{w′} = −ω_Uᵀ(W⊗W′)ω_V.
- taucheck.py: error ≤ 1.5·10⁻⁸ at d = 2 (square-root round-off at rank-deficient P) and 10⁻¹⁴ at d = 3, for n = 2, 3.
- Consequences:
  - τ_{S∪j} is the compression of τ_S onto Λ² at site j, so σ_i(τ_{S∪j}) ≤ σ_i(τ_S).
  - σ₁(τ_S) = 2max_{X∈𝒲_S, ‖X‖=1}|det(UᵀXV)| ≤ 1.

**(b) Swap picture.** Up to partial transposes and the factor 2^{|S|}, P_S is the two-qubit state on the logical registers (L_u, L_v) obtained by projecting each site pair in S of ψ⊗φ onto the singlet and discarding the rest. g = r₂+r₃+r₄−r₁ is minus its concurrence, or ≥ 0 when that state is separable. So **CGSL_n is a weighted multi-site entanglement-swapping inequality.** Its RHS is −½C_{L|H}(ψ)C_{L|H}(φ).

## 4. Candidate inequalities (Task 2): tested first, all refuted

| candidate | test | result |
|---|---|---|
| Submodularity g(P_{S∪j}) ≥ g(P_S) + g(P_j) + c | submod.py, adversarial | **REFUTED** for any useful c. The best c is ≤ −2.83 (n=3, d=2, S={0}), −2.00 (S={0,1}), −2.84 / −3.66 (d=3). A −2 budget cannot absorb that. |
| Negative-only sector bounds g(P_S) ≥ −½C_{L\|S}(ρ_{SL})C_{L\|S}(σ_{SL}) (roof), used for G₂ or G₃ | exact on F1 | **REFUTED as a route.** On F1 the chain gives G₂ ≥ −2 + ½(−2 −2 + 0) = −4, but the true value is −1. The positive singles (+1, +1) cannot be dropped. The bound itself is true (CGSL₂(1) on pure components plus the roof), but useless beyond G₁. |
| "Uniform monogamy" Σ_{\|K\|=2} τ_{L\|K} ≤ 2τ_{L\|123} (would give G₂ through pair brackets with an ancilla) | pairmono.py, roofs by optimisation | **Numerically FALSE** (ratio 1.28–1.31; m = 1 control 0.87 ≤ 1). Not rigorous: the roofs are optimisation upper bounds. The rigorous lower bound pmlb.py only gives 0.72. |
| Strengthened CKW Σ_jτ_{Lj} + \|⟨ψ\|σ_y^{⊗4}\|ψ*⟩\|² ≤ τ_{L\|ABC} (the u = v CGSL form of FO♯ through the chain) | sckw.py; exact | **REFUTED, exactly**: ψ = Φ⁺_{AL}⊗Φ⁺_{BC} (family F2) gives ratio 2. FO♯ itself survives because g_B = g_C = +1. |
| Kraus/measurement reduction of the qutrit cCKW to Osborne–Verstraete | proof attempt | loses a factor (d−1)² = 4 |

**Consequence.** The only lemmas that survive are the P1-roof bound (sharp per sector) and monogamy. They prove exactly G₁. Any proof of G₂ or G₃ must keep the positive parts of the single and pair sectors, i.e. the ‖τ_S‖₁ term. This agrees with agentAH3: component-diagonal budgets fail at G₃ (F1).

## 5. G₁ at d = 3 (CONJECTURE, conditional proof)

- PROVED: g(P_j) ≥ −½Σ_{π⊂site j}C(ρ^π_{jL})C(σ^π_{jL}) for any orthonormal basis of site j (PROOF.md §6). Adversarially, g1adv3.py gives min +8·10⁻¹⁰.
- CONJECTURE (cCKW): Σ_jΣ_πC(ρ^π_{jL})² ≤ 4det ρ_L for qutrit sites with a fixed basis.
  - It is an identity at n = 1.
  - ckw3.py, adversarial: max ratio 0.99998 (n = 2), 0.99999997 (n = 3).
- cCKW ⇒ G₁ at d = 3 for all n.

## 6. Task 4

CGSL₃ did not fall. There is no counterexample, so nothing was checked for AH₃.

## 7. Recommendations

1. **d = 2:** the whole of CGSL₃ is now G₃ = Σ_S g(P_S) ≥ −2.
   - By §3(a), at d = 2 that is Σ_j g_j + Σ_{j<k} g_jk − 2|det N| ≥ −2, with det N = ω_UᵀΛ²(ε^{⊗3})ω_V.
   - The natural next attack is a multi-swap monogamy inequality that keeps the positive parts. It should be tested on F1, F2, recombination and Bell, which are all tight at t = 1.
2. **d = 3:** prove cCKW. A 2⊗3⊗N analogue of the Osborne–Verstraete key lemma would suffice.
3. **General n, d = 2:** G₁ is done for all n. The other Bernstein vertices G_m (m ≥ 2) need positive-part control.

## Files (run with `python3 -I <script>` from lemma/agentCG3/)

- **Library and checks.**
  - core.py: frames, P_S, g, profile weights.
  - sanity.py: P_S and ℓ against brute-force partial traces; g = inf.
- **Searches and tests.**
  - adv.py: adversarial CGSL / profile search (batch1.sh, batch2.sh → batch1.out, batch2.out).
  - fams.py: the tight families.
  - topsign.py: §1.
  - taucheck.py: §3(a).
- **G₁ proof checks.** g1chain.py, g1adv.py, g1adv3.py, ckw3.py (ckw3_n3d3.out).
- **Refutations.**
  - submod.py: submodularity.
  - pairmono.py, pmlb.py: uniform monogamy (pm_3_2_*.npy).
  - sckw.py: strengthened CKW.
- **Saved optimisers.** best_*.npy.
