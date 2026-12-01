# Round 6 chat prompts (paste SUPER_PROMPT.md first, then this block, then one task)

UPDATE (2 Dec):

ALSO DEAD:
- ANY single-site descent carrying finitely many parameters through identity 12. Distance-only dies at GHZ₃⁺ (proved no-go along the GHZ chain). (Distance, trace size) passes at n = 3 but dies through the product chain |0ⁿ⟩⟨0ⁿ|: every contraction is the same operator one level down, so any loss amplifies by 10/9 per level.
- A perturbative uniform tube via cubic/quadratic control. The cubic term grows like e^{0.008n} relative to the quadratic, even inside the factorised family where stability is proved.
- Product-test (Harrow–Montanaro) domination of sector weights. For GHZ_n the A- and S-sector masses are each about (5/3)ⁿ, while the margin is O(1): an exact cancellation barrier.
- s-independent couplings of swap-test counts; linear inequalities on sector weights built from lower-n lifts.

ALSO PROVED:
- Uniform normal Hessian at the equality cone: R/μ_n ≥ 1 + (4/3)d² + O(d³), uniformly in n. The normal-slice distance formula is exact for d ≤ 1/2.
- Lemma F: C = X ⊗ |p⟩⟨q| (X rank ≤ 2 on one site; p, q arbitrary entangled) has R ≥ μ_n(1 + (11/3105)d²), globally, for all n.
- If at most 3 sites are "doubly full" (range AND co-range locally 3-dimensional), then q ≥ μ_n/9 > 0. Proof: at the other sites the 2×3 compression of W is PPT, hence separable.
- Two-copy identity. With U = [u₀ u₁], V = [v₀ v₁]:
    q(UV†) = Σ_{c,c′} ⟨u_c⊗v_{c′} | 𝒲 | u_{c′}⊗v_c⟩,  𝒲 = ⊗_j(I − s·Swap_j) ⪰ 3μ_n.
  So (q − μ‖C‖²)/μ = (three logical-symmetric terms, each ≥ 0) − ⟨Φ_a, 𝒦Φ_a⟩,
  with 𝒦 = 𝒲/μ − 1 ⪰ 2 and Φ_a = (u₀⊗v₁ − u₁⊗v₀)/√2.
  THE WHOLE SIGN PROBLEM IS ONE ANTISYMMETRIC VECTOR.

---

## TASK P: pay for Φ_a
1. Write the three symmetric vectors Φ_s explicitly. Show that the target is
     Σ_s ⟨Φ_s, 𝒦Φ_s⟩ ≥ ⟨Φ_a, 𝒦Φ_a⟩ + (normalisation).
2. Rank 2 enters only through the fact that all four vectors are built from the same u₀, u₁, v₀, v₁. Find a NON-convex inequality relating ⟨Φ_a, 𝒦Φ_a⟩ to the symmetric terms. Ideas:
   - an operator Cauchy–Schwarz in a twisted inner product;
   - a 2×2 "logical" Gram matrix of 𝒦-inner products that must be PSD;
   - a Schur-complement determinant condition.
3. Test candidates on GHZ₃⁺, the GSCI pair a³, b³, C_k, ua† + vb†, the Dicke sign-flip family and the tilted spectator. Kill fast.

## TASK FO: prove FO_n
FO_n: Σ_j‖Tr_jC‖² ≤ n‖C‖² + ½|TrC|² for rank ≤ 2, for all n. Numerically true for n ≤ 5; tight on the equality family, the tilted spectator and GHZ_n⁻; false at rank 3. FO₂ is exactly the two-copy endpoint q_{2,1/2} ≥ 0.
1. Prove FO₃, then FO_n. The Fraser–Huber–Pozsgay–Vona two-factor inequality ‖tr₁C‖² + ‖tr₂C‖² ≤ r‖C‖² + (1/r)|trC|² may be a tool: apply it to cuts (j | rest).
2. Does FO_n plus the trace Cauchy–Schwarz plus the block-partition endpoints imply the sharp 2/5 margin? (A scout found that block-partition s = 1/2 endpoints imply it for n ≤ 5.)

## TASK BP: block-partition identity
Numerically (n ≤ 5), the sharp 2/5 margin is a nonnegative combination of:
- the trace Cauchy–Schwarz term 2‖C‖² − |TrC|²;
- the s = 1/2 endpoint forms q_{|B|,1/2} applied on blocks B of every partition (with the other blocks contracted).

At n = 3 the exact identity is
  (3/2)(q_{3,2/5} − μ₃‖C‖²)/(27/125) = (2/27)(2‖C‖² − |TrC|²) + (140/27)q_{3,1/2} + (10/27)Σ_j q^{(j|rest)}_{1/2}.
1. Find the closed-form all-n identity (coefficients as functions of the block sizes).
2. This would reduce the sharp 2/5 problem to the s = 1/2 endpoint for all n. Combined with Tomar's four/five-copy certificates (α ≥ −79/160 and α ≥ −9/20), check what is then proved unconditionally at n = 4, 5.
