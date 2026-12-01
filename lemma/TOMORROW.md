# Plan for the next session

## Where things stand (s = 2/5 unless noted)
**Proved for every n:**
- symmetric range or symmetric co-range (Lemma S);
- block-symmetric ranges and Young-symmetrizer ranges (Theorem Y);
- product-vector planes (Schur complement), qubit-supported planes, the pure-odd sector, low-χ_f hypergraphs, and the matching case (s ≤ 9/20);
- Haar-typical planes, with probability → 1 (Theorem G plus concentration).

**Exact tools:** Q_m is separable for m ∉ {1,3}; PAR (separable removal of antisymmetric pairs); exact rank-preserving block removal.

**Open:** "exceptional" planes. These have no removable pair (pair flattening rank 9) and reductions that are not near maximally mixed. Equivalently, the parity-interference inequality (PI) is open. The multi-click / all-M step is separate and also open.

## Probe results (lemma/agentPROBE/PROBE.md)
- **(PI) is EQUIVALENT to EP** [proved]: with U_θ = P₊ + e^{iθ}P₋ on a pair, Y − X = min_θ q(U_θC), and U_θ preserves rank and norm. So (PI) is NOT a reduction. Decision-tree branches 1–2 below are void.
- **Numerical minima at s = 2/5:** μ_n = 0.2·0.6^{n−1}, the product value, at n = 3, 4, 5. Nothing negative anywhere.
- **Theorem G:** the slack is very negative at minimisers and worsens with n. Random planes should start to pass it around n ≈ 18–21 (extrapolated).
- **Middle census:** 62 stored points have no removable pair (flattening rank 9 on every pair). All have q_{2/5} ≥ 0.2‖C‖².
  - Three at n = 5 are EXACT zeros of q at s = ½ with no removable pair, saved in agentPROBE/middle_qhalf_zeros_n5.pt.
  - These are the sharpest test cases for any s = ½ argument.
- **Consequence:** the remaining route needs a mechanism other than pair-parity splitting. The most concrete option left is the hybrid Theorem G (item 3); the other is a genuinely new idea.

## Decision tree for tomorrow
1. **If PROBE shows (PI) holds for SOME pair in every C** (not every pair): the target is a pair-selection lemma. Pick the pair that maximises flattening deficiency or local support overlap, then prove (PI) for that pair using rank 2. Combined with exact pair removal, this gives an induction on n via a smallest counterexample, i.e. the single-click and all-M problem at once, since removal is exact for the full form, not just the slice.
2. **If (PI) fails for every pair at some C while q ≥ 0:** (PI) is too strong. Weaken it to a block version, e.g. a removable 3- or 5-site block chosen adaptively, or the hybrid Theorem G below.
3. **Hybrid Theorem G:**
   - split the sites into structured ones (S) and near-random ones (R);
   - remove S exactly with separable contractions;
   - apply Theorem G conditionally on the rank-2 residuals.

   Check numerically whether the conditional ε_J of the residuals is small at near-minimisers.
4. **Paper track (independent of the above):** write up the proved all-n classes and the no-go map. Target: PRA or Quantum.
   - Verify that the two Q₅ separability certificates are exact.
   - Settle the Tomar vs Wu–Zou dispute on three copies.
   - Reconcile the n = 4 minimiser structure with bosonic-sector-notes.

## Key files
- user_notes/*.md (all user theorems);
- STATUS.md;
- agentSYM, agentSYMCHK, agentSYM2 (symmetric results);
- agentSTRAT (no-go table);
- agentMC (robust slice bounds);
- agentUA (anchor counterexample).

## agentMID results (1 Dec, late)
- **The three n = 5 "middle" zeros at s = ½ are qubit spin-flip operators A·σ_y^{⊗5} up to local unitaries.** PROBE's "pair flattening rank 9" was a tolerance artefact; the true rank is 4. So they are covered by a proved class.
- **The 62 middle points have no genuinely new structure.**
  - 3 are those zeros.
  - 6 are qubit-supported.
  - 9 contain a product vector.
  - 19 are unconverged and drifting toward the spin-flip zeros.
  - 25 are well positive.
- **At s = 2/5 the minimiser set is M_n = {c·P_G ⊗ ⊗|a_j⟩⟨a_j|}** [numerical]. The Hessian kernel equals the tangent space of M_n, with gap (4/3)μ_n.
- **There is NO n-independent absolute slack** [proved]. P_G ⊗ |x⟩⟨x| ⊗ |0⟩⟨0|^{⊗(n−3)} is product-free yet has q = (19/9)μ_n.
- **Sharp conjecture:** q_{n,s} ≥ (1−2s)(1−s)^{n−1}‖C‖², with equality only on M_n.
  - This is the repo's sharp-margin conjecture M_k, which is equivalent to EP (agent M).
  - Proving it needs a one-site removal inequality q_n ≥ (1−s)·min q_{n−1}(C_α) for rank-≤2 pieces.

## agentHG results (hybrid Theorem G)
- **Theorem H [proved].** λ_min G_P ≥ λ_min Φ(ρ⁰) − min{d_J, d₁} for any reference frame state ρ⁰. The maximally mixed reference recovers Theorem G.
- **Reference margins c_ref:**
  - every reference: ≤ (13/15)^n;
  - product: inf μ_n;
  - product-ray: ≤ 0.6^n;
  - qubit: ≤ 0.8^n.
- **Coverage [proved]:** certified regions are tubes of radius ≤ 2.5·(13/15)^n around the proved classes, i.e. EXPONENTIALLY thin. The route is dead as a global argument.
- **Census correction:** 53 of the 62 middle points are within 1e−3 of the qubit or product-ray class. The 9 far points have no hidden removable pair, and 3 of them (class distance ≥ 1e−2) are not certified by any reference.
- **Status after today:** every perturbative or certificate route covers only proved classes plus thin tubes, or Haar-typical planes at n ≳ 20. The remaining open step is the one-site multiplicative removal q_n ≥ (1−s)·min q_{n−1}(C_α), which is equivalent to the full problem (sharp-margin M_k).

## agentREM results: one-site removal (the top lead for tomorrow)
- **V1, V2 and V3 all fail at s = 2/5, for n = 2, 3, 4.** They reduce to the repo's site-contraction inequality SCI, which now fails already at n = 2.
  - Worst SCI ratios: 0.899 (n = 2), 0.944 (n = 3), 0.966 (n = 4).
  - Every counterexample is qubit-supported, i.e. in a proved class, with q/μ_n ≈ 2.2–2.5.
  - All variants are tight on M_n and have the correct local order. The failures are global.
- **Two surviving targets. Each implies the sharp conjecture, and hence the whole problem, by induction.**
  - **GSCI (generalised site contraction)** — **TOP TARGET.** Contract site i TOGETHER with the logical qubit. The pieces are (AY)(BZ)† with A, B: ℂ²⊗ℂ³ → ℂ², so rank ≤ 2 is preserved.
    - It is weaker than SCI and tight on M_n.
    - It passes the SCI counterexamples: 1.41 at n = 3, 1.71 at n = 4. The worst seen is 1.011.
    - Next steps: (i) a strong adversarial search at n = 3, 4; (ii) test the exact cone identity that would prove it.
  - **SCI_κ:** R_n − μ_n ≥ κ(1−s)(m(C) − μ_{n−1}) with κ ≈ 0.8. The numerics are consistent, but there is no removal mechanism behind it.

## GSCI refuted by the user (1 Dec)
- **Counterexample (n = 3):** C = |a³⟩⟨a³| + |b³⟩⟨b³| with |⟨a,b⟩| = 1/2.
  - Every nonzero generalised contraction has R₂ ≥ 9/25.
  - The GSCI ratio is 63/65 < 1.
- **Coordinator check:** R₃(C) = 1701/8125 ≈ 0.20935, which matches (63/65)(3/5)(9/25) exactly. The conjecture still holds there, since μ₃ = 0.072.
- **Consequence:** every one-site removal into rank-≤2 contractions (SCI, V1, V2, GSCI) is dead. Only SCI_κ (κ ≈ 0.8) is left, and it has no mechanism behind it.

## Brief for an external agent: find a working route
**Goal.** At s = 2/5, prove R_n(C) ≥ μ_n = 0.2·0.6^{n−1} for every rank-≤2 C on (ℂ³)^{⊗n} and every n. Equality holds exactly on c·P_G ⊗ product.

**Proved tools:**
- symmetric, block-symmetric and Young ranges;
- Q_m separable for m ∉ {1,3}, giving exact rank-preserving block removal;
- product-vector planes (Schur complement);
- qubit-supported planes;
- Haar-typical planes (Theorem G).

**Dead routes:**
- one-site removal into rank-2 contractions: SCI, V1, V2 and GSCI (GSCI killed by the 63/65 counterexample);
- PI, which is equivalent to EP;
- universal anchors, which fail from n = 9;
- fixed-level convex relaxations;
- perturbation around the proved classes (the certified tubes shrink like (13/15)^n);
- absolute slack far from product.

**What a working route must do:**
- (1) be non-convex, or use a hierarchy whose level grows with n;
- (2) be tight on M_n, with slack (2/3)sin²θ·μ_n on the tilt;
- (3) survive |a³⟩⟨a³| + |b³⟩⟨b³| with |⟨a,b⟩| = ½, and the qubit-supported SCI counterexamples;
- (4) use rank ≤ 2 essentially.

**Ask:** propose a mechanism, or prove that inductions removing O(1) sites must fail.

## agentGS (final)
- **Counterexample confirmed exactly.** min_{i,A,B} R₂(C′) = 9/25, from the generalised eigenvalues {9/25, 21/25, 113/125}, so the GSCI ratio is 63/65.
- **SCI_κ at this point** holds for κ ≤ 62/65 ≈ 0.954, so κ = 0.8 is fine here.
- **No fixed single-site cone/SOS identity can prove GSCI for s > 1/3** [proved]. A U(2)×U(3) sector LP forces the remainder to vanish, which would require W to be separable. So any removal mechanism must be C-dependent.
- **Hard points live on a measure-zero set** whose slice spaces are only 2-dimensional (u^{⊗n}-type families). There is a closed form for C = Σ M_kl |u_k^{⊗n}⟩⟨v_l^{⊗n}|, which makes scans at any n cheap. This is a good stress family.

## The user's bounded-block no-go (1 Dec, taken as given)
- **Statement.** For every fixed k there are arbitrarily large n and rank-2 C (an open set, product-free, full local supports) such that R_n(C) < (3/5)^j R_{n−j}(C′) for EVERY generalised contraction C′ of every block of j ≤ k sites.
- **Construction.**
  - Choose e, p, q with ⟨e,p⟩ = ⟨e,q⟩ = √t and t − s⟨q,p⟩ = a·t·ζ, where a = 3/5 and ζ = e^{2πi/L}.
  - Take the span of the dyads between {e^{⊗m}, p^{⊗m}} and {e^{⊗m}, q^{⊗m}}. Every contraction stays inside this span.
  - The deficit is 1 − f_m = ρ^m|ζ^m − 1|²(1 + o(1)) with ρ = t²/b. For suitable (t, L) this gives f_M = 1 > f_{M+1} > … > f_{M+k}.
- **Exact 13-copy instance.** √t = 8/11 and ζ = (45+28i)/53 give F₁₃ < 1 − 23/10^{10} < min(f₁₁, f₁₂).
- **Extension.** The no-go extends to growing budgets k·log n = o(n), e.g. k = ⌊√n⌋.
- **Scope.** It kills SHARP scalar descent through slice spans, including positively weighted averages. These parents have R_n/μ_n → 3, so the conjecture is not refuted.
- **What can still evade it:**
  - inductions that carry signed cross terms;
  - inductions that spend part of the excess above μ_n, e.g. SCI_κ with κ < 1.

## The user's one-excitation results (1 Dec, taken as given)
Throughout, ran C (or co-ran C) ⊆ H₁, the one-excitation span over a product vacuum. Planes in H₁ can be product-free and can have full local support.
- **Single-click slice, every n.** Σ‖Tr_i C‖² ≤ 2‖C‖², so P₁ ≤ 2/3 and R_n ≥ 1/5 on the slice.
  - Proof: a vanishing-entry argument splits columns into h = 0, 1, 2 vacuum sectors; the score of each is bounded using two-letter Cauchy–Schwarz and the rank-2 pair-difference estimate.
- **Sharp margin R_n ≥ μ_n off the slice, any co-range, n ≤ 13.** All 55 interior (c, h) sectors pass exactly. Equality forces c = 1. The tilt slack is (2/3)μ_n sin²θ.
- **All-n sufficient condition.** max_i √det(V_i†V_i) ≤ 8/25 for the site blocks V_i of a range isometry.
- **First open sectors:** (c, h) = (7,7), (8,6), (9,5) at n = 14. At (8,6) the scalar constraints admit data scoring −1/162. That data is not realisable at rank 2, and it locates what the proof still loses.
- **Relation to the repo:** single-excitation-range/ left sectors 3 ≤ c ≤ n−2 open for general range planes. These results close the slice for all n and the sharp margin for n ≤ 13.

## Round 1 of the parallel chats: see user_notes/GPT_ROUND1.md
- **New all-n sharp-margin classes:**
  - planes containing a product vector or a singleton/dimer tensor (Task B);
  - W-type planes, product spans with an orthogonal local pair, and common product spans (Task D);
  - H₁ ranges with c ≤ 4, d_max ≥ 4/5, or at most one rank-2 block (Task C).
- **SCI_κ is still alive:** proved with κ = 2/15 on qubit-symmetric ranges, and κ → 1 on the bounded-block family.
- **The slice-dimension dichotomy is refuted.** No counterexample to EP was found.
- **Next targets:**
  - (a) SCI_κ on generic C-dependent ≤ 6×6 contraction spaces;
  - (b) replace the anchor factorisation in the pinned Schur invariant (B3) for planes with no product or dimer anchor;
  - (c) the H₁ two-heavy-site core;
  - (d) the Hadamard 4×4 inequality for independent product spans.

## Round 2: see user_notes/GPT_ROUND2.md
- **H₁ CLOSED at the sharp margin, all n** (C2). Phase-POVM absorption plus the shifted two-site core plus the rational selection certificate.
- **D2 product spans:** already covered by item 8. The NEW part is the leakage stability bound R ≥ μ_n(1 + (2/3)Σℓ_i).
- **B3 refuted** at n = 21 (GHZ anchor, test vector of large Schmidt rank). On some n = 22 planes every in-plane anchor fails. GHZ-trimer anchors are proved.
- **SCI_κ:** the twirled relaxation cannot prove it; a C-dependent spectral certificate works for generic n ≥ 4.
- **Hunt:** nothing below μ_n. The anchor-free three-component family has its minimum at 1.14μ (n = 3).
- **Next targets:**
  - (a) H_k ranges: extend the C2 phase-POVM absorption to k-excitation ranges, or to arbitrary ranges written over a product vacuum;
  - (b) rank-restricted B3: positivity of S_μ only on Schmidt-rank-≤2 test vectors;
  - (c) compatibility of the slice frames across sites for SCI_κ;
  - (d) the anchor-free three-component family at n = 3, which is the closest known approach to the sharp margin in a family the proofs do not cover.

## Round 3: see user_notes/GPT_ROUND3.md
- **B3₂ refuted** (n = 30, exact; every anchor fails at n = 31). B3₁ is equivalent to the problem for a fixed anchor, so it is a reformulation, not progress.
- **Naive H₂ absorption refuted** (negative residual; no vacuum choice fixes it). New: separated-pattern theorem and the exact excitation expansion.
- **K-product spans:** separation theorem (any K, any rank) plus the marker-site theorem.
- **Strongest lead: D3.3**, the physical-coefficient SCI certificate. It passes κ = 0.8 on 300/300 random samples and is tight at 62/65 on GSCI.
- **Conjecture D3-F** (κ = 4/5) would finish the problem by induction.
- **Next:** adversarial test of D3-F, then a proof; mixed-sign pair terms for H₂; a distance-constrained hunt.

## Round 4 (chat 1): see user_notes/GPT_ROUND4.md
- D3-F (κ = 4/5) is refuted by GHZ₃ (κ_eff = 5/9).
- The claimed "no κ ≥ 0" example uses rank-3 contractions outside the proof; it fails against the corrected rank-1 λ° (numerical check in agentD3F/).
- Exact identity: q_n = 8·E_U q_{n−1}(orthogonal-pair contraction) − q_{n−1}(Tr_i C)/15. So SCI = average versus minimum.

## Super-agent run 1: see user_notes/SUPER_RUN1.md
- **NEW all-n positivity:** at most 3 doubly-full sites ⇒ q ≥ μ_n/9 (via 2×3 PPT = separable plus the three-copy endpoint).
  - An H₁ core of any size is allowed.
  - Depends on arXiv 2611.00464 (three-copy endpoint), which must be checked.
- **Gap for q ≥ 0:** ≥ 4 doubly-full sites. Remaining items: the 4-copy endpoint, and the doubly-full core beyond H₁.

## Agents, 1–2 Dec (after limits reset)
- **agentTUBE:**
  - uniform Hessian confirmed;
  - tube radius ~0.73 (c = 1) for every n ≥ 3 numerically, with ≥ 1/2 certified;
  - exact quartic chart F = t²Q₂ + t³Q₃ + t⁴Q₄;
  - Lemma F (stability for X ⊗ |p⟩⟨q|, all n).
  - Gap: the cubic term with an entangled site 1.
- **agentSTI:** the stability-carrying induction is DEAD.
  - GHZ₃⁺ breaks every (c, φ).
  - PROVED no-go for any monotone distance profile, even n-dependent (GHZ chain y₅ = 1777/2187 < 1).
  - Cause: phase (GHZ₂⁺ vs GHZ₂⁻ have the same d, but R/μ = 13/3 vs 5/3).
- **agentSTI2 (running):** the strongest (d, β)-envelope induction, with β = trace-term size.
- **agentSTI2:** the (d, β)-envelope induction passes at n = 3 (GHZ₃⁺ LB/μ = 1.81), but is PROVABLY dead via the product chain Π_n = |0ⁿ⟩⟨0ⁿ|.
  - Every contraction is a multiple of Π_{n−1}, so the shortfall amplifies by 10/9 per level. With the n = 2 witness, death comes by n ≤ 12, 10 or 7.
  - Adding (all b_i, τ) only moves the problem up a level.
  - **Conclusion:** no finite-parameter descent via identity 12 (CONJECTURE, strongly supported).
- **Launched:** agentTUBE2 (close the uniform tube via the cubic term) and agentSCOUT (new global mechanism in the block-positivity form Z_μ = [(I − sF)^{⊗n} − μ] ⊗ F_L).
- **agentTUBE2:** no uniform cubic bound (Prop O: κ₃ grows like e^{0.008m} inside the Lemma F family), so the perturbative tube route is dead. Two-copy identity: the whole sign problem sits in ONE antisymmetric vector Φ_a = (u₀v₁ − u₁v₀)/√2. Next target: CONJECTURE CS-tube.
- **agentSCOUT:** no new mechanism survives.
  - Product-test domination dies (GHZ cancellation barrier); so do couplings and linear sector inequalities.
  - PROVED: n = 3 sharp margin conditional on the three-copy s = 1/2 endpoint (exact identity).
  - CONJECTURE FO_n: Σ_j‖Tr_jC‖² ≤ n‖C‖² + ½|TrC|², numerically true for n ≤ 5.
  - NUMERICAL: block-partition s = 1/2 endpoints imply the sharp 2/5 margin for n ≤ 5.
