# User's result, 30 Nov 2026 (9): single-click slice bound under common support (taken as given)

Setting: the single-click slice, Tr_J C = 0 for every |J| ≥ 2. Write A(C) = Σ_i ‖Tr_i C‖²_F and m = dim(ran C + ran C*).

| n | hypothesis | P(exactly one click) ≤ |
|---|---|---|
| 4 | m ≤ 2 | 2/3 |
| ≥ 5 | m ≤ 3 | 1/3, sharp |

So for n ≥ 5 a slice counterexample must have ran C ∩ ran C* = {0}. The distributed W-type family is still allowed.

## Proof outline (n ≥ 5)
1. **Rank one on the slice.** For D = |x⟩⟨y|, ‖D‖² − A(D) = ⟨x⊗y, ∏_i(I − F_i)(x⊗y)⟩ ≥ 0. Every term with two or more swaps vanishes on the slice.
2. **Hermitian H with one positive eigenvalue.** Write H = |u⟩⟨u| − Σ_a |v_a⟩⟨v_a|.
   - For each pair of sites B, the positive and negative parts have the same marginal on B^c.
   - Unitary equivalence of purifications gives Kraus operators K_{B,a}, supported on B, with K_{B,a}u = v_a and Σ_a K*K = I.
3. **The five-site step.**
   - For disjoint pairs B and D, the operators commute, so K_{B,a}K_{B,b}u = K_{D,b}K_{D,a}u.
   - So [K_{B,a}, K_{B,b}]u changes sign along each edge of the disjoint-pair graph.
   - That graph contains the odd cycle 12, 34, 15, 23, 45, 12, so every commutator vanishes on u.
4. **Joint eigenbasis.** The K's commute on the support of u's marginal, and their channel fixes that faithful marginal. So there is an orthonormal joint eigenbasis, and disjoint pairs assign the same labels to the components u_z.
5. **Conclusion.** H is a sum of terms ∝ |u_z⟩⟨u_w| with z ≠ w.
   - Pair traces vanish on each term separately.
   - Singleton traces keep distinct (z, w) Frobenius-orthogonal.
   - So A(H) ≤ ‖H‖².
6. **Applying it to C.** If m ≤ 3, each nonzero Hermitian part of C is traceless of rank ≤ 3, so one sign has multiplicity 1. Applying the result to both parts gives A(C) ≤ ‖C‖², i.e. P₁ ≤ 1/3.

## Remaining gap
- m = 4: every Hermitian part Re(e^{iθ}C) has signature (2,2), and the purification argument needs a pure state on one side.
- At n = 4, Tomar's qutrit bound confines any unrestricted violation to 2/3 < P₁ ≤ 10000/14937 ≈ 0.66948.
- The user's full write-up, held by the user, also contains the four-copy argument, a sharpness example, and an exact four-qutrit matrix. That matrix shows a slice witness cannot always be split into two rank-one slice witnesses.
