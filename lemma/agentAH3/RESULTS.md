# Agent AH3: does the AH₂ global method extend to n = 3? Results

Labels: **PROVED** (written out in PROOF.md, with every step checked by `chk_lemmas.py`), **NUMERICAL** (adversarial search), **CONJECTURE**, **REFUTED** (an explicit, exactly evaluated counterexample).

## Verdict

**AH₃ is not proved here.** The AH₂ method does **not** extend cleanly to n = 3. Two separate facts block it:

1. **The endpoint strategy breaks.** At n = 2, AH₂ followed from the endpoints t = 0 and t = 1 by affinity, together with a sector-wise GSL′ whose budget was component-diagonal (Σ_K D^K D^K). At n = 3:
   - F(t) has degree 2 in t, so finitely many on-curve t-values never suffice (Lemma A(iv)).
   - The t = 1 vertex (G₃ = T₃ = AH₃(1) = CGSL₃(1)) **cannot be proved by any argument whose budget is component-diagonal**. Family F1 is an exact counterexample for every t > √3/2 at d = 2 (t > 0.887 at d = 3), even in the pooled AH form.
   - So the P1X template — sitewise P1× bounds, pairing corrections that cancel, then a final component-wise Cauchy–Schwarz — cannot reach G₃. That vertex needs the full D_U D_V, a Cauchy–Schwarz over the whole 2-vector ("P1-with-merged-ancilla"-type terms).
2. **The single-site lemmas are too weak, or too strong.**
   - P1 with ancilla overcounts the D^{ABC} component three times.
   - The natural sitewise sharpening of P1 is false (F2, ratio 4/3).
   - The sum over sites does hold with a *smaller* budget than the sitewise one. That requires a genuinely cross-site first-order lemma (FO♯ below), which does not exist yet.

**What survives (NUMERICAL).**
- At fixed t = 2/3, a component-diagonal sector statement holds at d = 2 and d = 3, both in GSL/CGSL form (independent SL(2) per sector) and in separated form. It even holds **with no D^{ABC} budget at all**.
- The Bernstein profiles G₁ and G₂ also hold with sitewise budgets.
- So a P1X-style proof is still conceivable for G₁, G₂ and directly at t = 2/3, but not through G₃.

## 1. The t-structure (PROVED, Lemma A)

**AH_n(t)/t is a polynomial of degree n − 1 in t.**
- At n = 3 its t² coefficient is ℓ₁₂₃(C₁₂₃), which takes both signs.
- So it is neither convex nor concave.

**Interpolation vertices.**
- t^{|S|−1} = Σ_k p_k(t)·1[|S| ≤ k], with p_k ≥ 0. So AH_n on all of [0,1] follows from the n truncations T_k: Σ_{|S|≤k} ℓ_S ≥ −2σ₁σ₂.
- At n = 3 the minimal vertex set is the Bernstein triangle (1,0,0), (1,½,0), (1,1,1). These are exactly the coordinator's profiles G₁, G₂, G₃. (1,½,0) is where the tangents at t = 0 and t = 1 meet.
- No finite set of t-values of AH itself suffices (Jensen's inequality on the moment curve).

## 2. Which budgets hold (d = 2 unless stated)

Notation:
- δ_S = |ζ_S| − √(E^S_0 E^S_1).
- "SEP" is the separated form Σ w_S δ_S ≤ R (the (II′)-type statement that GSL′ proves).
- "CGSL" uses the exact SL(2) sector infimum g(P_S) (the coordinator's lemma; I re-checked it against brute force, error 4·10⁻⁹, `cgsl.py check`).
- Budgets:
  - DD = D_U D_V;
  - DK = Σ_{K odd} D^K D^K;
  - Dc = Σ_j D^j D^j + c·D^{ABC}D^{ABC};
  - DKt = Σ_K t^{|K|−1} D^K D^K.
- Ratios are max LHS/RHS, so ≤ 1 means the statement holds. "Excess" is normalised and must be ≤ 0.

| Weights (levels 1,2,3) | Budget | Form | Result | Script |
|---|---|---|---|---|
| t = 2/3 (1, t, t²) | DD | AH, SEP, GSL | holds (tight only at one-site frames) | adv, adv2, gsl |
| t = 2/3 | DKt; Dc0 | SEP (d = 2, 3), GSL, CGSL (d = 2, 3) | **holds**: 0.9999999998; CGSL excess −8·10⁻⁸ (d = 2), −8·10⁻⁷ (d = 3) | robust, gsl, cgsl |
| t = 2/3 | Dc−1 | SEP | **fails**, excess +0.067. So the sharp ABC coefficient at t = 2/3 lies in [−1, 0] | diffadv |
| t = 0.75, 0.8 | DKt | SEP | holds | robust |
| t = 0.85 | DKt | SEP | **fails** (1.0027) | robust |
| t = 0.9, 1 | DK | SEP | **fails** (1.004, 1.032) | adv2, homot |
| T₃ = G₃ = (1,1,1) | DK | AH (pooled!) | **fails** (1.0717; F1 gives exactly 2/(1+√3/2)) | robust, chk_lemmas |
| T₃ = G₃ | DK | CGSL | **fails** (excess +0.143 at d = 2, +0.183 at d = 3) | cgsl |
| T₃ = G₃ | DD | SEP, GSL, CGSL | holds | adv2, gsl, cgsl |
| T₂ = (1,1,0) | DK | SEP; AH | **fails** (1.03; 1.0718) | adv2, robust |
| T₂ | DD | AH, SEP | holds | adv |
| (1,1,2/3) | Dc1, Dc2, Dc3 | SEP | **fails** (+0.066): pair sectors need energy from single sectors | diffadv |
| G₂ = (1,½,0) | DD; DK; Dc0 | CGSL (d = 2 and d = 3) | **holds** (excess −2·10⁻⁶ to −1.5·10⁻⁴; not tight to machine precision; few starts) | cgsl |
| G₁ = T₁ = (1,0,0) | DD; DK; Dc0 | SEP (robust, d = 2 and d = 3), GSL | holds | robust, gsl |
| G₁ | **Dc−3** (FO♯) | SEP (robust, d = 2 and d = 3), GSL, CGSL (d = 2 and d = 3) | **holds** (SEP −9·10⁻¹¹ and −6·10⁻¹⁰; GSL −3·10⁻⁹; CGSL −1·10⁻⁹ and −1·10⁻⁷) | diffadv, gsl, cgsl |
| G₁ | Dc−5 | SEP | fails (forced by F3: c ≥ −3) | diffadv, chk_lemmas |
| single site {A} | Dc0, Dc0.5 | SEP | **fails** (4/3 exactly, F2; 1.154) | adv2 |
| pair of sites {A, B}, C as ancilla | Ds01c0 | SEP (robust, d = 2 and d = 3) | **holds** | robust |

## 3. New statements suggested by the numerics

**CONJECTURE FO♯ (sharp first order, n = 3).**

  Σ_{j=1}^{3} δ_j ≤ Σ_j D^j_U D^j_V − 3·D^{ABC}_U D^{ABC}_V.

- It holds in GSL/CGSL form as well (independent SL(2) per site).
- NUMERICAL at d = 2 and d = 3.
- The constant −3 is sharp: it is attained by u = v = (|000⟩, |111⟩) and by u = v = |k⟩⊗Φ⁺.
- FO♯ is stronger than AH₃(0) = G₁.
- **Consequence for the budget.** The first-order part has *spare* D^{ABC} budget, while the t = 1 part needs more than any component-diagonal budget gives. Any interpolation-free proof at t = 2/3 must trade between the two.

**Pair version (NUMERICAL).** δ_A + δ_B ≤ D^A D^A + D^B D^B, with C acting as an arbitrary ancilla that enters only through the sitewise-symmetric D's. The single-site version is false (F2).

**Monogamy form of the U = V, no-phase case (identity PROVED, inequality NUMERICAL).** In that case FO♯ is equivalent to

  Σ_{j∈{A,B,C}} ‖T_{jL}‖² ≤ 3

for pure 4-qubit states Ψ ∈ A⊗B⊗C⊗L, with L the logical qubit. Equivalently, Σ_j P_j − 2Σ_{j<k} P_{jk} + 3P_{123} ≥ 0 for rank-2 states ρ.
- The maximum found numerically is 3.0000000.
- Equality holds for |0000⟩, GHZ₄ and Bell⊗|00⟩.
- The inequality fails at rank 3 for d = 3.

This is the simplest piece of the "global first-order lemma" that case (E) needs.

**FO₄ (n = 4 qubits, budget = singles only): holds (NUMERICAL, weak, 4 starts).**

## 4. Lemmas PROVED (PROOF.md)

- **A. t-structure.** Truncation and Bernstein decompositions; necessity of off-curve vertices.
- **B. Weight distribution, all n and d.** ℓ_S(C) = Σ_R (1−d)^{|S∖R|}‖C_R‖², where C_R is the part of C that is traceless exactly on R.
- **C. Top sector at d = 2, all n.** ℓ_{[n]}(XWY†) ≥ −2|det XᵀEY|, with det XᵀEY = Σ_{K odd} π_K and |π_K| ≤ D^K D^K. This extends P1X Lemma 7.1 to all n. The top sector involves every component.
- **D. Twirled Ptolemy, all n and d.** The Ptolemy inequality holds for every operator in the cone 𝒦 = cone{(K⊗K)†P^a(K⊗K)}. This cone contains every singleton pattern Π_{j} = P^a_j ⊗ P^s_{others, sitewise}, but not P^a⊗P^a⊗P^a, and nothing on the symmetric subspace. So the even and triple patterns must cancel across patterns: the (|000⟩, |111⟩) frame forces this.
- **Explicit families F1, F2, F3** (closed forms for general d in PROOF.md). F1 is the coordinator's refutation 5a in explicit qudit form.

## 5. Answer to the coordinator: can CGSL₃ or the profiles be proved by the P1/P1×/GSL machinery?

**G₃ (CGSL at t = 1): not by that template.**
- In F1 the excess over every component-diagonal budget is exactly 1 − √((1+1/d)/2) > 0 at t = 1.
- The pairing corrections in P1X are LU-invariant bilinear or sesquilinear forms, which pair only within a component (Schur). So they cannot help.
- **What works on F1.** P1 at A with the *merged* ancilla BC gives D^{A|BC}_U D^{A|BC}_V = D_U D_V there. So a proof of G₃ would have to use merged-ancilla P1 terms for the singles plus a final Cauchy–Schwarz over the whole 2-vector.
- **The difficulty.** Merged-ancilla P1 terms count the ABC component three times (Σ_j (D^{j|rest})² = D² + 2(D^{ABC})²; the coordinator's item 5c). The pair and triple sectors would then have to pay back 2(D^{ABC})² with positive corrections. No candidate for those corrections is known.

**G₁ and G₂: compatible with the template (NUMERICAL).**
- Both hold with sitewise budgets. G₁ even holds with −3·D^{ABC}D^{ABC}.
- But single-site P1-type lemmas cannot give G₁ (F2). A cross-site first-order lemma is needed, and its simplest case is the 4-qubit monogamy inequality above.

**Recommended route.**
- Do not use the Bernstein interpolation for a component-wise proof: it requires G₃.
- Instead:
  1. prove FO♯ (or G₁ with budget Dc0) by a genuinely multi-site argument, starting with the monogamy inequality Σ_j ‖T_{jL}‖² ≤ 3;
  2. attack CGSL₃(2/3) directly with sitewise budgets. It holds with Dc0, so the D^{ABC} component is never needed at t = 2/3.
- Alternatively, prove G₃ with a non-diagonal (merged-ancilla) budget.

**General-n structure suggested.**
- D² = Σ_{K odd}(D^K)².
- The top sector uses all components (Lemma C).
- Component-diagonal budgets are valid only below a threshold t*(n, d) < 1 (√3/2 at n = 3, d = 2 from F1, possibly lower; 0.85 already fails in SEP form).
- The first-order part carries negative budget on |K| ≥ 3. F3 forces Σ_{k odd} C(n,k)·c_k ≥ 0.

## 6. Files (run with `python3 -I <script>` from this folder)

- **Core and checks.**
  - core.py: definitions and self-checks.
  - chk_lemmas.py: verifies Lemmas A–D and families F1–F3.
- **Searches.**
  - adv.py: AH ratio.
  - adv2.py: SEP ratio, with budgets DD/DK/Dc/Ds/DKt.
  - diffadv.py: difference form, for negative c; set NSITES for n.
  - robust.py: structured seeds and 5 angles.
  - gsl.py: SL(2) per sector, by optimisation.
  - cgsl.py: exact g(P_S), plus `check`.
  - homot.py, tcurve.py: homotopy in t.
- **Other tools.**
  - patt.py: pattern quantities and pattern Ptolemy.
  - wdist.py: Lemma B.
  - purity.py, mono4.py: the monogamy form.
  - perpair.py: shows that the per-pair 2×2 bound fails while the sum holds.
  - abcheavy.py, insp.py: inspection.
- **Logs.** rob*.out, gsl_runs*.out, cgsl_runs*.out, fo3.out, sepc.out.
- **Saved maximisers.** The small .npy files.
