# Agent TWB: the t-weighted component budget for general n. Results

Labels:
- **PROVED**: in PROOF.md, with every step checked numerically (`chk_proofs.out`, `f1w.out`, `pf1.out`).
- **NUMERICAL**: adversarial L-BFGS over the frame with the exact g. Seeds are structured families with noise, random frames, and random frames with fixed overlap angles θ = 0.3 and 1.0.
- **CONJECTURE**.
- **REFUTED**: an exact counterexample.

## The statement tested (checked against agentT23 / agentAH3 "DKt")

For orthonormal 2-frames U, V on n sites:

  CGSL_tw(t): F(t) := Σ_{S≠∅} t^{|S|−1} g(P_S) ≥ −2 B_t,  with B_t := Σ_{K odd} t^{|K|−1} D^K_U D^K_V.

- The AH version uses g(Σ_S t^{|S|−1}P_S), i.e. one shared M.
- The SEP version uses Σ_S t^{|S|−1}δ_S ≤ B_t.
- "Excess" means −F/2 − B_t. It must be ≤ 0.

**Admissibility (PROVED, Proposition 0).**
- B_t ≤ Σ_K D^K_U D^K_V ≤ D_UD_V by Cauchy–Schwarz.
- So CGSL_tw(t) ⇒ CGSL(t) ⇒ AH(t). Also CGSL_tw ⇒ AH_tw, by superadditivity of g.
- At n = 2 the budget is the sitewise one. At n = 3 it is B_site + t²B₃, which is weaker than agentT23's sharp line budget B_site + (4t−3)B₃, since t² ≥ 4t − 3.

## Verdict

1. **At t = 2/3 the candidate holds in every test.** This covers n = 3, 4, 5, 6 at d = 2 and n = 3 at d = 3, adversarially, and every structured family up to n = 10. (NUMERICAL)
   - It is tight only on the one-site frames and on a new tight family, the "W-core" (one-excitation) frames u = v = (|0ⁿ⟩, |W_n⟩). These are tight at every t.
   - GHZ_n passes for every n and t (PROVED).
2. **But t = 2/3 is not far from the edge, and t = 3/4 is false for general n.**
   - The family F1-W_m (u_k = |k⟩⊗W_m, v_k = |k⟩⊗|0^m⟩) has exact excess t − √((m+1)/(2m)).
   - So the t-weighted budget, and in fact **every component-diagonal budget**, fails for t > √(n/(2(n−1))). (PROVED)
   - This threshold is 0.75 at n = 9, and 3/4 fails from n = 10 on.
   - It decreases to **1/√2 = 0.7071** as n → ∞.
   - At n = 3 a deformed F1 lowers the threshold to **(√7−1)/2 = 0.8229**. (PROVED)
   - The adversarial numerics agree with these family values (§2). At n = 3 the failure at 0.83 has exactly the family's excess; at n = 4 and 5 the statement holds just below the F1-W bound.
   - So the general-n room at t = 2/3 is 2/3 vs 1/√2, an excess of −0.040 in the limit.
3. **Proof structure.**
   - **Spectator reduction (PROVED, Theorem A).** On every frame that is a product across a common cut, U_c⊗φ and V_c⊗χ, the statement is *exactly* the core statement plus a two-state "spectator lemma" SL_t for (φ, χ). SL_t is also necessary, via one-site cores. This holds at every n and in both the CGSL and AH forms. Its proof is pure inclusion–exclusion: c(Q) = ⟨φχ|L_Q|φχ⟩, 1 + e = Σ_T q_T(1+2t)^{|T|}, B = B_core·B_spec.
   - **SL_t is PROVED for t ≤ ½ at every m and d** (Theorem B, a Cauchy–Schwarz on subsystem purities).
   - **SL_t is PROVED for t ≤ ¾ whenever m ≤ 4d/(d−1)**, i.e. up to 8 qubits (Theorem C). This range is sharp, because F1-W₉ fails.
   - **Hence PROVED:** at t = 2/3 the candidate holds on every (≤ 2-site core) ⊗ (spectator on ≤ 8 qubits) frame, at d = 2, 3, in CGSL and AH form (Corollary D).
   - **CONJECTURE:** SL_t holds for all m iff t ≤ 1/√2. This would give the t = 2/3 product-cut case for every n.
   - **A per-component lemma does not exist in the naive form (REFUTED).** The only additive split is into pattern blocks Q_T, by superadditivity. It fails badly: GHZ₃ gives pattern-route slack −9.2 against true slack +0.83, and even patterns already have g(Q_T) < 0 (Bell ⊗ 0: −0.5). Only the |T| = 1 block obeys its own budget, g(Q_{j}) ≥ −D^jD^j, which is tight on W-core. So the components cannot pay their own sectors separately; the cancellations between sectors are essential, as agentCG3 and agentG3Q found for G₃.
   - For general n, the u = v common-M shadow reduces to a pattern inequality Σ_T c_t(|T|)p_T ≥ 0, in which the singles cancel exactly (identity PROVED). It is NUMERICAL for n ≤ 5, and PROVED at n = 3 via the star inequality.

**Bottom line.** Use t = 2/3, not 3/4, for general n. The candidate survives every test there. The product-cut part of a proof reduces to SL_{2/3}, which is proved up to 8 spectator qubits and conjectured for all m. The generic (entangled-cut, case (E)) frames remain open, exactly as for CGSL itself.

## 1. Numerics at t = 2/3 (CGSL form, budget B_t)

| n | d | starts | max excess | log |
|---|---|---|---|---|
| 3 | 2 | 8 random + 2 overlap + 13 families | −2.5·10⁻⁶ | batch1.out |
| 3 | 3 | 6 random + 2 overlap + 13 families | −2.7·10⁻⁹ | batch2.out |
| 4 | 2 | 6 random + 2 overlap + 15 families | −1.4·10⁻⁶ | batch1.out |
| 5 | 2 | 3 random + 2 overlap + 24 families | −6.3·10⁻⁹ | batch1.out |
| 6 | 2 | 2 random + 2 overlap + 27 families (400 iterations) | −3.0·10⁻⁸ | batch2.out |
| 5, 6 | 2 | W-core / F1-W seeds with noise 0.1 | −5.5·10⁻⁴, −1.2·10⁻³ (not converged; negative) | batch5.out |
| 4, 5 | 2 | 150 random directions × 3 sizes around each tight family | all < 0; W-core decreases linearly (a corner) | tightpert.py |

- **Structured families** (`famtab_t23.out`, n = 3..6; `bigfam.out`, n = 5, 7, 9; `f1w.out`, up to n = 10). Every family has excess ≤ 0 at 2/3.
- **The AH and SEP forms take the same value as CGSL on every family** (famtab).
- **Adversarial runs in the other forms:** AH form at n = 3 gives max excess +4.6·10⁻⁹, which is round-off at a tight one-site point; SEP form at n = 4 gives −1.3·10⁻⁹ (batch6.out).
- **Families used:** onesite, GHZ_n, recombination, Bell⊗0, F1/F2/F4 with Bell, GHZ, W, BB and BB′ spectators, GHZ_k core ⊗ F4/GHZ spectators, W-core, Dicke, and W⊗W.

## 2. The range of t

**Upper bounds (PROVED, exact families).**
- At n = 3 the binding family is the deformed F1. It gives (√7−1)/2 = 0.8229 for every component-diagonal budget.
- For n ≥ 4 the binding family is F1-W_{n−1}, with threshold √(n/(2(n−1))).

**Adversarial results (NUMERICAL).**

| n | upper bound (family) | adversarial result |
|---|---|---|
| 3 (d = 2) | 0.8229 (deformed F1) | holds at 0.8 (−1.2·10⁻⁶) and 0.82 (−1.1·10⁻⁶); **fails at 0.83 (+2.2·10⁻⁴ = family value)** |
| 3 (d = 3) | 0.8229 (embedded) | holds at 0.8 (−6·10⁻⁷) |
| 4 | 0.8165 (F1-W₃) | holds at 0.8 (−2.9·10⁻⁷) and 0.81 (−4.3·10⁻⁷) |
| 5 | 0.7906 (F1-W₄) | holds at 0.75 (2 random + 2 overlap + families, −6.2·10⁻⁹) and 0.78 (families, −3.9·10⁻⁸) |
| 6 | 0.7746 (F1-W₅) | holds at 2/3 (−3·10⁻⁸) and at 0.75 (30 family seeds, 400 iterations, −1.7·10⁻⁸; batch7.out) |
| 7, 8, 9 | 0.7638, 0.7559, 0.7500 | families only |
| 10 | 0.7454 < 3/4 | **3/4 REFUTED** (excess +0.00464, direct n = 10 evaluation) |
| ∞ | → 1/√2 = 0.7071 | |

**Small t.** The statement holds at t = 0.3 and 0.5 (n = 3) and at t = 0.5 (n = 4), with max excess ≤ −5·10⁻⁸ (batch6.out). So, numerically, at n = 3, 4 the candidate holds on the whole interval [0, threshold], tested at 0.3, 0.5, 2/3, 0.8, 0.81/0.82.

**Comparison with the sitewise budget.**
- The sitewise budget fails at 2/3 for n ≥ 9 on GHZ_n (agentT23 Proposition 5).
- The t-weighted budget repairs GHZ for all n.
- F1-W is not repaired by any reweighting of components, because V is a product. It caps every component-diagonal budget at 1/√2 for general n.
- So t = 2/3 is (with this family list) the natural general-n point. t = 3/4 is not.

## 3. Spectator lemma SL_t (two-state inequality; necessary and sufficient on product-cut frames)

**Statement.** (1−t)e/t ≥ 1 − Σ_{E even} t^{|E|}√(s_E s′_E), where:
- e = Σ_{Q≠∅}t^{|Q|}⟨φχ|L_Q|φχ⟩;
- s and s′ are the pattern distributions of φ⊗φ and χ⊗χ.

**Proved cases.**
- t ≤ ½: every m and d (Theorem B).
- t ≤ ¾: m ≤ 4d/(d−1) (Theorem C).
- φ = χ: every t (factor-2 margin).

**Numerical searches (`sl.py`; structured plus random seeds).**

| m (d) | t tested | max gap | comparison |
|---|---|---|---|
| 2 (2) | 0.82 / 0.8235 | −6·10⁻¹⁰ / +1.8·10⁻⁶ | perturbative threshold 0.8229 |
| 3 (2) | 0.81 | −2·10⁻⁹ | W₃ threshold 0.8165 |
| 4 (2) | 0.785 / 0.80 | −6·10⁻¹⁰ / +7.4·10⁻³ | W₄ threshold 0.7906 |
| 2 (3) | 0.82 | −8·10⁻¹⁰ | |
| 5 (2) | 0.70 / 0.765 | −5·10⁻¹⁰ / −8·10⁻¹⁰ | W₅ threshold 0.7746 |

- **Large m, Dicke-symmetric χ with φ = |0^m⟩** (`slsym.py`, m up to 64, at most 4 excitations): W is the optimum. There is no violation at t = 0.70, and the violation at t = 0.72, m = 32 equals the W value.
- **CONJECTURE.** sup_m(threshold of SL) is attained only asymptotically, and SL_t holds for all m iff t ≤ 1/√2.

**Evidence that W is extremal.** For product φ, the ratio [1 − √(s′_∅)]/Σ_j(1 − λ_max(ρ′_j)) has maximum 1/4 (perturbative) for m ≤ 4 (`ratio.py`). W_m exceeds 1/4 only for m > 8, and tends to 1 − 1/√2.

**Refuted strengthenings.**
- The "(★)" bound √(s_∅s′_∅) ≥ q_∅ + κΣ_j q_{j}: the pair GHZ_m^± (X basis) forces κ ≤ 1/m.
- Midpoint convexity e(φ,χ) ≥ ½(e(φ,φ) + e(χ,χ)): (Φ⁺, Φ⁻) gives c₁₂ = 0 < 1.
- "s_∅ ≥ 4^{−A}" (A = ¼Σ(1−P_j)), which would have given exactly 1/√2: random 8-qubit states violate it (s ≈ 0.2 < 0.25).

## 4. Per-component lemma (brief, step 2)

The pattern identity Σ_S t^{|S|−1}P_S = Σ_T w_t(|T|)Q_T holds, with Q_T = (U⊗V)†Π_T(U⊗V) and w_t(k) = ((1+2t)^k − 1)/t. Superadditivity gives the only additive split, F ≥ Σ_T w_t(|T|)g(Q_T).

**Results (`pattern.py`).**
- |T| = 1 blocks satisfy g(Q_{j}) ≥ −D^j_UD^j_V. This is NUMERICAL and tight (W-core).
- |T| = 3 blocks reach g/DD = −14.6, where −0.05 would be needed.
- Even blocks reach −0.5 (Bell⊗0) and −0.125 (F4-GHZ, n = 4).
- The route's total slack is negative on every non-trivial family (GHZ₃: −9.17 vs true +0.83). **REFUTED.**

**Parity.** Sectors S and components K with "matching parity" do not decouple either. The binding families (F1-W, deformed F1) have all their deficit in the K = {core} component paid by **positive spectator sectors of all sizes**, via e = Σ_Q t^{|Q|}c(Q). The inclusion–exclusion that works is the spectator factorisation of Theorem A, not a per-component one.

## 5. Recommendations

1. **Prove SL_t at t = 2/3 (or ≤ 1/√2) for all m.** It is a clean inequality between two pure states (purities Tr ρ_R², Tr ρ′_R² and overlaps Tr ρ_Rρ′_R over all R). Theorems B and C give the regimes t ≤ ½ and m ≤ 8. The asymptotically extremal case is (W_m, |0^m⟩), and perturbatively it is (|00⟩, partially entangled pair). A proof needs a bound on the subsystem-averaged purity s_∅ that is not of single-site type, since that type fails at m > 8.
2. **Case (E)** (entangled across every cut) is untouched. It is the same open core as CGSL. W-core is a new tight family there, tight at every t, and it should be added to every seed list.
3. For general n, prefer t ≤ 2/3. Any statement at t ≥ 1/√2 with a component-diagonal budget is false for large n.

## Files (run `python3 -I <script>` from lemma/agentTWB/)

- **Library.**
  - twb.py: general-n P_S and D^K via reduced operators and butterfly transforms; CGSL / AH / SEP excess.
  - fams.py: families for general n.
  - chk_lib.py: checked against agentT23 brute force.
- **Searches.**
  - adv.py: adversarial search (batch*.sh → batch*.out); best_*.npy are maximisers (small).
- **Families and exact refutations.**
  - famtab.py → famtab_t23.out;
  - bigfam.py → bigfam.out;
  - f1w.py → f1w.out;
  - pf1.py → pf1.out;
  - tightpert.py.
- **Spectator lemma.** sl.py, slinsp.py, slsym.py, ratio.py, star.py, starinsp.py.
- **Proof checks.** chk_proofs.py → chk_proofs.out.
- **Shadow and pattern route.** shadow.py, pattern.py.
