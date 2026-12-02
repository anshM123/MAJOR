# Agent AH2: results on AH₂ (two copies, two qutrit sites)

**Bottom line:** AH₂ is NOT fully proved. It is reduced, rigorously, to a single endpoint inequality at t = 1, the "phased L1". The opposite endpoint, t → 0, is PROVED via a new lemma P1 (a Ptolemy inequality for one site with an ancilla), valid in all dimensions. No counterexample to AH₂ exists in any test.

Proofs are in PROOF.md. Scripts are in this folder; run them as `python3 -I <script>`.

## PROVED

1. **Reformulation (Lemma 1.1).** AH₂(t) is equivalent to

   t ℓ_A(A+λ_A B) + t ℓ_B(A+λ_B B) + t² ℓ_AB(A+λ_AB B) ≥ −2tσ₁σ₂

   for rank-one A = αu0v0†, B = βu1v1† and all unit phases. Here ℓ_S(C) = Σ_{K⊆S}(−1)^{|K|}‖Tr_K C‖² and σ₁σ₂ = |αβ|D_U D_V, which is independent of the phases.

2. **Linearity in t (Corollary 1.2).** After dividing by t, the inequality is affine in t. So AH₂(0) and AH₂(1) together imply AH₂(t) for every t ∈ [0, 1], in particular for t = 2/3.

3. **Theorem P1 (one-site Ptolemy with an ancilla), any d_A and d_B:**

   |⟨u0v1|L_A|u1v0⟩| ≤ D^A_U D^A_V + √(⟨u0v0|L_A|u0v0⟩⟨u1v1|L_A|u1v1⟩)

   with (D^A_U)² = ½⟨u0u1|(I−F_A)(I+F_B)|u0u1⟩. Equivalently, ‖Tr_A C‖² ≤ ‖C‖² + 2D^A_U D^A_V for rank-2 C. This refines ‖Tr_A C‖₂ ≤ ‖C‖₁.

   The proof has four steps:
   - a logical register, which turns the statement into a quadratic inequality in the B-marginals ρ, σ on A⊗C²;
   - compression of the A-antisymmetric projector to 2-planes, which reduces to d_A = 2;
   - von Neumann (|Tr C| ≤ ‖C‖₁) for pure states;
   - an Uhlmann/Wootters (Takagi) decomposition, which shows the convex roof of √Q is at most √Q(ρ).

   The proof chain was also checked numerically end to end (verifyR2.py).

4. **AH₂(0), i.e. AH₂ to first order in t (Corollary 2.1):**

   |ζ_A| + |ζ_B| ≤ D_U D_V + √((E^A_0+E^B_0)(E^A_1+E^B_1)).

   This follows from P1 at both sites and Cauchy–Schwarz, using (D^A)² + (D^B)² = D².

5. **Hence the gap is exactly one statement.** AH₂ at t = 2/3 (and every t ≤ 1) follows from **AH₂(1) = "phased L1"**: for rank-one A, B and C_S = A + λ_S B,

   ‖Tr₁C₁‖² + ‖Tr₂C₂‖² + ‖Tr₁C₃‖² + ‖Tr₂C₃‖² ≤ ‖C₁‖² + ‖C₂‖² + ‖C₃‖² + |TrC₃|² + 2σ₁σ₂.

   With C₁ = C₂ = C₃ this is exactly the proved L1 lemma, i.e. H₂.

## NUMERICAL (all no-violation, L-BFGS adversarial, normalised slack)

| Statement | Dimensions | Minimum slack |
|---|---|---|
| AH₂(2/3) | qutrits, non-orthogonal fixed overlaps | ~5e−9 (no violation) |
| AH₂(1) | d = 2, 2×3, 3, 4 | ~1e−9 |
| AH₂(0) | qutrits | 4e−10 |
| P1 | dims 2×2 up to 4×3 | ~1e−9 |

- AH₂(t) FAILS for t > 1: the adversarial minimum is −(t−1) at t = 1.5, 2, 3. So t = 1 is the natural endpoint.
- **(II′), the separated form, is stronger than AH₂(1) and conjectured:**

  |ζ_A|+|ζ_B|+|ζ_AB| ≤ D^A_U D^A_V + D^B_U D^B_V + √(E^A_0E^A_1) + √(E^B_0E^B_1) + √(E^{AB}_0E^{AB}_1).

  - Adversarial minimum ~1e−9 at d = 2 and d = 3.
  - It is tight (slack 0) on the 4.1 example and its mirror, the Bell frame u0=v1=φ⁺, u1=v0=ψ⁺, and P⊗|a⟩⟨b_θ|.
  - It is also tight on a large non-degenerate family, where the needed amount equals the sum of the two P1 slacks (data2.py).
- **Test families** (families.py, t = 2/3):

  | Family | AH₂ slack |
  |---|---|
  | 4.1 and mirror | 2/9 |
  | Bell frame | 2/9 |
  | P⊗\|a⟩⟨b_θ\|, θ = 0.3 / 0.9 / 1.4 | 0.019 / 0.136 / 0.216 |
  | All 256 qubit-Bell frames | min 0 |
  | All 6561 qutrit Weyl (maximally entangled) frames | min 0 |
  | 3000 random non-orthogonal frames | min 0.064 |

  P1 and (II′) also hold on all of these families.

## Refuted intermediate routes (do not reuse)

- **Polydisc (independent phases per s/a sector).** The claim 2t|g_as| + 2t|g_sa| + (4t+4t²)|g_aa| ≤ RHS is FALSE.
  - Exact counterexample: u0 = v0 = |00⟩, u1 = v1 = |11⟩.
  - Then g_as = g_sa = −1/4, g_aa = 1/4, e = 0 and D = 1, so the slack is −(t+t²) = −10/9.
  - AH₂ itself holds there (z = (0, 0, t²)).
  - This means idea (i) of the brief, independent sector phases from symmetries, cannot work sector by sector.
- **Fixed split of the L_AB cross term between the two sites** (any fixed fraction, including the cut groupings L_A(I+L_B) | L_B) is FALSE.
  - 4.1 needs all of ζ_AB charged to site A; its mirror needs all of it charged to B. The defect is −c at weight c.
  - Even "one of the two cut groupings works" fails, at −1/2 (cg.py). A config there needs a 50/50 split.
- **The slice (orthonormal or Parseval frame) route to P1 with a general symmetric tensor** (Lemma K for arbitrary S ∈ W⊗Sym²) fails numerically, with excess +0.011 at k=2, w=3. P1 needs the special structure, which the marginal and Uhlmann proof uses.

## Remaining gap (single statement)

Prove AH₂(1), the phased L1 above, or the stronger (II′). The mechanism it must capture: the L_A L_B cross term ζ_AB is paid by unused slack of P1 at whichever site has energy. The two P1 slacks add exactly (II′ is tight with need = slack_A + slack_B).
