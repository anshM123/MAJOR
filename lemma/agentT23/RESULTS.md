# Agent T23: CGSL₃ / AH₃ at t = 2/3 with sitewise budgets. Results

Labels:
- **PROVED**: in PROOF.md, with every step checked numerically.
- **NUMERICAL**: adversarial L-BFGS search over the frame with the exact g, plus structured seeds.
- **CONJECTURE**.
- **REFUTED**: an exact counterexample.

## Verdict

**CGSL₃(2/3) and AH₃(2/3) are NOT proved for general frames.** This run did four things:

1. **Measured the room at t = 2/3 exactly.** A new binding family, F4, explains it.
2. **Proved the sitewise statement on every frame that factorises across a common cut.** This class contains all the binding families except GHZ. The proof also shows where 3/4 comes from.
3. **Reduced the d = 2 problem to four corner statements.**
4. **Showed that the sitewise argument cannot work for general n at t = 2/3.** GHZ_n is an exact counterexample for n ≥ 9.

Notation:
- F(t) = Σ_{S≠∅} t^{|S|−1} g(P_S), for orthonormal frames.
- B_site = Σ_j D^j_U D^j_V.
- B₃ = D^{ABC}_U D^{ABC}_V.
- c denotes the coefficient of B₃ in the budget.

## 1. How much room t = 2/3 leaves (NUMERICAL; `adv.py`, log in `all_runs.out`)

**The room is set by one family.**

  **F4:** u_k = |k⟩⊗Φ⁺_{BC}, v_k = |k⟩⊗Φ⁻_{BC}.

Its exact sector values are:
- singles (−2, 1, 1);
- pairs (−1, −1, 0);
- triple 0.

So F(t) = −2t, with B_site = 3/4 and B₃ = 1/4.

F4 is the same type of frame as F1 and F2, but its spectators are *orthogonal* maximally entangled states. It was not in the earlier family lists.

**Thresholds at n = 3** (statement F(t) ≥ −2(B_site + cB₃); the excess must be ≤ 0):

| statement | d = 2 | d = 3 |
|---|---|---|
| t = 2/3, c = 0 | holds (−1.7·10⁻⁸; tight only at one-site frames) | holds (−1.1·10⁻⁸) |
| t = 2/3, c = −1/3 | **holds, sharp** (−2.7·10⁻⁹); c = −0.5 fails by exactly 1/24 (F4) | holds (−1.9·10⁻⁹) |
| t = 3/4, c = 0 | **holds, sharp** (−5.7·10⁻⁹) | holds (−5.6·10⁻⁹) |
| t = 0.76 / 0.8, c = 0 | fails by exactly t − 3/4 (F4) | (F4 embedded) |
| line c = 4t − 3 at t = 0, 0.3, 0.5, 2/3, 3/4 | holds; each one sharp (c − 0.05 at t = 0.5 fails by 0.0125) | t = 0.7 holds |

**The same threshold in the weaker forms (exact on F4, `sepfam.out`).** The SEP and pooled-AH forms with the sitewise budget also have threshold exactly **3/4** on F4. So 3/4 is the sitewise threshold in all three forms.
- agentAH3's "DKt holds to 0.8" is consistent with this: DKt contains t²B₃.
- At t = 2/3, F4 has slack 1/6 in CGSL form and 0.056 in AH form. The one-site frames are the only tight frames.

**Answer to "why t = 2/3 has room".**
- The sitewise budget works up to t* = 3/4.
- At t = 2/3 it even carries a negative triple coefficient, down to c* = −1/3.
- The sharp line c(t) = 4t − 3 joins the two ends:
  - at t = 0 it is agentAH3's FO♯ (c = −3);
  - at t = 3/4 it is c = 0.
- F4 is tight on the whole line. GHZ and F2 are tight on the "triple" edge.
- The mechanism is Proposition 1: 4(1 − t) ≥ 1.

**F1 does not bind here.** agentAH3's family F1 binds only at √3/2. Every component-diagonal budget dies there.

**Larger (w₂, w₃) region (NUMERICAL, d = 2).** For the level-weight statement
  Σ_j g_j + w₂Σ_{jk} g_jk + w₃g₁₂₃ ≥ −2(B_site + cB₃),
the region {max(w₂, w₃) ≤ 0.8, c ≥ 4max(w₂, w₃) − 3} is valid. All four corners hold:
- (0, 0, −3);
- (0.8, 0, 0.2);
- (0, 0.8, 0.2);
- (0.8, 0.8, 0.2).

The same is true at 0.75 with c = 0, and G₂ = (½, 0) holds with c = −1, which is sharp (c = −1.1 fails by 0.025).

**Where the region stops.** The flat statement (1, t, t) fails at t = 0.85. The maximiser there is a one-site-core frame with a *partially* entangled spectator, i.e. a deformed F1.

## 2. Proved pieces (PROOF.md)

**Proposition 1: one-site core ⊗ arbitrary spectator.** (PROVED; any d, 2 ≤ n ≤ 5, t ≤ 3/4, sharp)
- The class is u_k = a_k⊗φ, v_k = b_k⊗χ, with φ, χ arbitrary and possibly entangled on the other sites.
- Result: F(t) ≥ −2B_site, and at n = 3 also with the line budget.
- Proof:
  - the sector sum factorises as 2e/t + g_A(1 + e);
  - the spectator singles carry energy c_j ≥ 1 − √(P_jP′_j);
  - the spectators' mixedness lowers D^A by at most ¼Σ_j(1 − √(P_jP′_j)) (even-pattern counting, then Cauchy–Schwarz);
  - so 4(1 − t) ≥ 1 is exactly what is needed.
- F4 shows that 3/4 is sharp.
- The class contains the families onesite, F1, F2 and F4.

**Proposition 2: two-site core ⊗ one-site spectator.** (PROVED; n = 3, d = 2, 3, all t)
- It follows from CGSL₂ with the sitewise budget, which is GSL′ (agentP1X, audited) plus P1, together with the factorisation F = (1 + tc_C)Core + 2c_C.
- Propositions 1 and 2 together give CGSL₃(t ≤ 3/4) with the sitewise budget for **every frame pair that is a product across a common cut** (L ∪ X | X^c).
- The open case is exactly the "case (E)" situation: ψ or φ entangled across every such cut (GHZ, recombination, generic frames).

**Lemma 3: interpolation.** (PROVED, d = 2)
- g₁₂₃ ≤ 0, so F(t) + 2B(t) is concave.
- The valid (w₂, w₃, c) region is convex.
- Hence CGSL₃(2/3) with budget B_site − ⅓B₃ follows from **four corner statements**:
  - FO♯;
  - (a, 0, 4a − 3);
  - (0, a, 4a − 3);
  - (a, a, 4a − 3), for any a ∈ [2/3, 0.8].

  Equivalently, the line on [0, 3/4] follows from FO♯ together with the t = 3/4 sitewise statement.
- All corners are NUMERICAL. They are tight on F4 or GHZ, so they are not easier than the target. They do, however, separate the pair sectors from the triple sector.

**Lemma 4 and Corollary 4′.** (PROVED)
- At d = 2 the components have closed forms in the Bloch data with L:
  - (D^j)² = (3 − a_j + a_k + a_l + τ_j − τ_k − τ_l)/8;
  - (D^{ABC})² = (Στ − Σa − 1)/8.
  So FO♯ depends only on the three marginals ρ_{jL}.
- The case u = v with a common positive-diagonal M_S reduces to Σ p_jk ≥ κ(t)p₁₂₃ with κ ≤ 3. The singles cancel exactly for the sitewise coefficient. The star monogamy inequality (agentCGSL) then proves this case of the line statement for all t ∈ [0, 1].

**Proposition 5: general n.** (PROVED, exact; REFUTES the general-n sitewise route)
- GHZ_n gives F(t) = −2t^{n−1} and B_site = n2^{1−n}.
- So the sitewise statement holds only for t ≤ n^{1/(n−1)}/2:

| n | threshold |
|---|---|
| 4 | 0.794 |
| 5 | 0.748 |
| 8 | 0.673 |
| 9 | **0.658 < 2/3** |
| n → ∞ | → ½ |

- The pooled-AH and SEP forms give the same condition. Direct check: `ghzn.py`, giving F + 2B_site = −0.0077 at n = 9.
- **So t = 2/3 has no general-n sitewise proof.**
- A t-weighted component budget Σ_K t^{|K|−1}D^KD^K passes GHZ_n for every n. It is the natural candidate for general n (CONJECTURE, untested beyond n = 3).

**Identity 6.** (PROVED, d = 2) With the line budget,

  F + 2B = (1 − t)Exc(FO♯) + t·Exc(G₃) + 2t(1 − t)|det N| − 2t·(D_UD_V − Σ_KD^KD^K).

The only thing the line budget has to pay for is the Cauchy–Schwarz misalignment of the component profiles of U and V. On F1 it is paid by the FO♯ excess, which is possible exactly up to √3/2.

## 3. n = 4 (NUMERICAL, d = 2, 2–4 random starts plus 10 structured seeds; weak)

- t = 2/3 with the sitewise budget holds (−2·10⁻⁸).
- With b₃ = −1/3 on the four |K| = 3 components it also holds (−3·10⁻⁹).
- t = 3/4 with the sitewise budget holds, tight on F4⊗|0⟩ (−1.3·10⁻⁸).
- Exact values for the n = 4 families are in `fam4n.out`: GHZ₄ gives b₃ ≥ −0.41, F4⊗|0⟩ gives b₃ ≥ −1/3.
- So n = 4 looks like n = 3. The first structural change is GHZ₅ (threshold 0.748 < 3/4), and sitewise fails at 2/3 from n = 9.

## 4. Per-sector lemmas (brief, step 2): what is and is not available

- **No single sector or single pair admits a sitewise budget:**
  - single site: F2 gives ratio 4/3;
  - pair with ancilla: F1 gives −2 < −√3.
- Only sums over sites work: G₂ with c = −1, FO♯, and the corners.
- **In every binding family the positive parts are spectator sectors with g_S = 2c(S) ≥ 0.**
  - Proposition 1 shows that these, weighted by t^{|S|−1}, pay the triple-odd deficit, and do so exactly when t ≤ 3/4.
- Every proved per-sector tool except Lemma C uses the full wedge D_UD_V or the merged D^{j|rest}. These include P1 (with or without merged ancilla), the Wootters roof with Osborne–Verstraete, and CGSL₂ with an ancilla. Roof (negative-only) bounds fail on F2 at every t.
- **Therefore a sitewise proof of the general case needs a new cross-site lemma with a negative D^{ABC} term.** FO♯ is the minimal such lemma: it is the t = 0 corner, it is a statement about the marginals ρ_{jL} (Lemma 4), and its u = v, M = I shadow is the star inequality.

## 5. Recommendations

1. **Prove FO♯ at d = 2 in CGSL form.** It is now known to be a corner of the whole valid region, and by Lemma 4 it is a 2-qubit-marginal problem. Natural tools are the Lorentz form g_j = inf_Λ[Λ₀₀ − Tr(Ŝ_jᵀΛR̂_j)] and anticommuting families.
2. **Close the gap between product and entangled cuts.** Propositions 1 and 2 settle all frames that are a product across a common L-cut. A reduction of entangled-cut frames to these is the missing step. It would also be the case-(E) step of the induction programme.
3. **Use DKt for general n.** For n ≥ 5, use budgets with t-weighted higher components (DKt) instead of sitewise ones.

## Files (run `python3 -I -B <script>` from lemma/agentT23/)

- **Library and searches.**
  - lib.py: P_S, g, components and families for n = 3, 4 and any d.
  - adv.py: adversarial search with level weights and budget.
  - insp.py: inspect a maximiser.
  - core1.py: search within the Proposition 1 class.
- **Proof checks.**
  - chk_prop1.py → chk_prop1.out: Proposition 1 step by step.
  - chk_misc.py → chk_misc.out: Proposition 2, Lemma 4, Corollary 4′, star identity, GHZ_n, g₁₂₃ ≤ 0, Identity 6.
  - ghzn.py → ghzn.out: Proposition 5, direct check up to n = 10.
- **Families.**
  - fam_table.py, fam4.py, fam4n.py, sepfam.py (→ .out): exact family values in CGSL, SEP and AH forms.
- **Logs and maximisers.**
  - all_runs.out: every adversarial result.
  - adv_*.npy: maximisers (small).
