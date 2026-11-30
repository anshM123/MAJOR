# User's results, 30 Nov 2026 (7): trace-norm trimming and complementary-sector extraction (taken as given)

Setting: s = 2/5, r = 1/5, Q_i = I − |Φ₃⟩⟨Φ₃| (separable), H_i is the Bell-hit indicator at site i, K = ΣH_i, p_i = E H_i.

1. GHZ-spectator obstruction to the raw Σp_i budget.
   - Construction: C ⊗ |g_m⟩⟨g_m|, with q(g_m g_m†) ≥ 2/3 for m even.
   - The margin stays ≥ 2δ₀/3, while the added sites have p_i = 1/9.

2. Signed weighted budget.
   - Exact formula: q_T^{(0)}/‖C‖² = E[(−r)^K 1_{K_T=0}].
   - Removal condition: if w(T) = E[r^K 1_{K odd, K_T>0}] < δ, a negative witness exists on T^c.
   - Since w(T) ≤ (1/5)Σ_T p_i, the condition Σ_T p_i < 5δ suffices.

3. Lossless trimming (Frobenius).
   - Removal cost: g_i = −E[(−1/5)^K H_i]. If g_i ≤ δp_i, site i can be deleted losslessly.
   - Bound: Σg_i ≤ (1+δ)/6. So some witness with at least the same margin has Σp_i ≤ (1+δ)/(6δ).

4. Trace-norm trimming.
   - Setup: C = UV† with ‖U‖² = ‖V‖² = ξ = ‖C‖₁; ρ = UU†/ξ, τ = VV†/ξ, ω_i = Tr(ρ_iτ_i)/3.
   - Hölder bound: Σ_α‖C_α‖₁² ≤ ξ²(1 − ω_i).
   - Result: a negative C_* exists with q/‖C_*‖₁² ≤ −δ/2 and Σ_i Tr(ρ_{*,i}τ_{*,i}) ≤ (2+δ)/(2δ) =: L_δ. The trace-relative margin never decreases along the way.

5. Complementary-sector extraction.
   - Construction: Helstrom projectors P_i, R_i = I − P_i, of ranks 1 and 2, with error e_i ≤ √(3Tr ρ_iτ_i). Then Σe_i ≤ √(3nL_δ).
   - Projection: ran onto configurations with at most h defects relative to ⊗P_i; co-ran onto configurations with at most h defects relative to ⊗R_i.
   - Error: q(C̃)/ξ² ≤ −η + 2√(√(3nL_δ)/(h+1)). With h = ⌈n^{3/4}⌉ the error is O_δ(n^{−1/8}).
   - Exact consequence: Tr_J C̃ = 0 whenever |J| > 2h.

6. Formal obstruction to scalar arguments.
   - Setup: three groups of m sites; P(K = 0,1,2,3) = (1/10, 3/5, 1/5, 1/10); clicked groups uniform, with one site per group.
   - Score E[(−1/5)^K] = −8/625, with E K = 13/10 and p_i = 13/(30m).
   - Constraints it satisfies: Pr(all of J hit) ≤ 2/3^{|J|}, FO1 (P₁ = 3/5 ≤ 2/3), and the trace-norm budget against a Bin(3,1/3) reference (checked exactly; the vertex values are 3503/67500, 739/22500, 39/2500, 0).
   - Yet every no-click contraction to ≤ 7 sites has positive score. This is not physical; the shared rank-2 factorisation must be used.

7. Status.
   - Proved: the weighted seven-site sufficient condition; lossless trimming; bounded SVD-marginal overlap; complementary-sector extraction; the sublinear-defect reduction (asymptotic).
   - Open: localising the remaining defects to seven sites; the full conjecture.

## Coordinator's note
- (5) puts a reduced witness on the 2h-click slice, Tr_J C̃ = 0 for |J| > 2h, with an extra line/plane sector structure.
- The §6 law has K ≤ 3, so it lives on the 3-click slice. The §5 law of NOCLICK_DESCENT.md has K ≤ 2, so it lives on the 2-click slice.
- Bounded-click EP at fixed M would therefore exclude both formal obstructions.
- For M → ∞ it contains EP_M itself: pad with |0⟩⟨1| spectators. So the line/plane sector structure is what must be exploited at growing M.
