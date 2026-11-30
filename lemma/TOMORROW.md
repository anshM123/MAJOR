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
