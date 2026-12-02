# Agent P1X: results

**Status:** P1× at d = 2 is proved. The proof then extends to qutrit sites. The full proofs are in PROOF.md, with every step checked numerically. All scripts are in this folder; run them as `python3 -I <script>`.

Notation follows agentPL1.

## PROVED

1. **W2, a strengthening of P1× (d = 2).** For all X and Y:

     ℓ_A(XY†) ≥ −2(λ₁μ₁ + λ₂μ₂) + ½|⟨S_X, S_Y⟩_det|

   Here λ and μ are the singular values of T_X/2 and T_Y/2, sorted. The same bound holds with ½|Tr(C C̃)| in place of the S-term, where C̃ = (σ_y⊗σ_y)Cᵀ(σ_y⊗σ_y).
   - Since λ·μ ≤ ‖λ‖‖μ‖, this gives **P1×_A**.
   - Swapping A and B (T ↔ S) gives **P1×_B**.

   How the proof goes:
   - All terms are covariant under GL(2)_A × U(2)_B × U(2)_B × GL(2)_L. Using this, X is brought to the GHZ normal form |0 e₀ 0⟩ + |1 (c,s) 1⟩.
   - In that frame every term becomes explicit: ℓ_A = ‖Q‖² + ‖R‖² − 2c Re⟨P,U⟩, T_Y/2 = sym(PUᵀ − QRᵀ), and the S-term is s|P∧U − Q∧R|.
   - The inequality then follows from three facts:
     - (1+c)μ₁ + (1−c)μ₂ is a Ky Fan-type norm, so the triangle inequality applies;
     - for sym(PUᵀ), μ₁ + μ₂ = ‖P‖‖U‖ and μ₁ − μ₂ = |⟨P,U⟩|;
     - Cauchy–Schwarz, ‖P‖‖U‖ ≥ c|⟨P,U⟩| + s|P∧U|.
   - The proof in fact gives the slightly stronger right side −2λ·μ + s(|P∧U| + |Q∧R|).

2. **AH₂ at d = 2.**
   - The AB bound ℓ_AB ≥ −2|det β|, together with det β = ¼(⟨T,T⟩ + ⟨S,S⟩), P1×_A and P1×_B, gives GSL′.
   - GSL′ gives AH₂(1).
   - AH₂(1) and AH₂(0) (agentAH2 Corollary 2.1) give **AH₂(t) for all t ∈ [0,1]**, by linearity in t (agentAH2 Corollary 1.2).

3. **AH₂ at d = 3, including t = 2/3: GSL′ is proved at d = 3.** The steps are:
   - **Schmidt-adapted AB bound.** The L-antisymmetric part of the AB term is a tensor Ξ ∈ Λ²A⊗Λ²B. Write it in its Schmidt basis; at d = 3 every 2-vector is a plane. Then the 6 off-diagonal plane blocks contribute ≥ 0, so ℓ_AB ≥ −½Σ_{j=1}^{3}(|⟨T_{J_j}⟩| + |⟨S_{J_j}⟩|) over only 3 paired blocks.
   - **Two-point lemma.** For any complex symmetric 3×3 G and any plane ω, there are V_± with V₊V₊† + V₋V₋† = 1 and Λ²V₊ + Λ²V₋ = ω such that ‖V₊ᵀGV₊‖ + ‖V₋ᵀGV₋‖ ≤ ‖G‖. The pieces are V_± = 2^{−1/2}[e₀ ± αe₂, e₁ ± βe₂], with (|α|, |β|) ∝ (|g₁₂|, |g₀₂|) and suitable phases.
   - **Single-plane P1× at (d_A, d_B) = (2, 3).** For any planes ω, ω′ ⊂ B:

       ℓ_A ≥ −½‖T_X‖‖T_Y‖ + ½|⟨S_{X,ω}, S_{Y,ω′}⟩_det|

     This follows from the two-point lemma applied on each side, plus P1× at d = 2 applied to the 4 pairs of pieces.
   - **Assembly.** The plane decompositions ℓ_A = Σ_α ℓ_A(C_α), the single-plane bounds for the 3 Schmidt pairs (A and mirrored B), and Cauchy–Schwarz on the D's give GSL′ at d = 3. As at d = 2, this gives AH₂(1) and then **AH₂(t) for all t ∈ [0,1] at d = 3.**

## NUMERICAL (checked; not needed for the proofs)

All normalised slacks below come from adversarial L-BFGS runs.

| Statement | Result |
|---|---|
| P1× at d = 2 | min ≈ 1·10⁻¹² |
| W2 at d = 2 | min ≈ 3.5·10⁻¹² |
| W2 in the dual form | min ≈ 8·10⁻¹² |
| GSL′ at d = 3 (12 starts) | min ≈ 2.5·10⁻¹⁰ |
| GSL at d = 3 | min ≈ 5·10⁻¹⁰ |
| Full trace-norm P1× at (2, 3): ℓ_A + ½‖T_X‖‖T_Y‖ ≥ ‖s_Xᵀ s_Y‖₁ (equivalently, the sum over all 3 B-planes in any basis) | min ≈ 10⁻⁹; it holds for both self-dual and anti-self-dual pairings |
| Exact A↔L duality: (X, Y) ↦ (stacked adj Y, conj X) preserves ℓ_A and ‖T_X‖‖T_Y‖ and maps the S-term to the R-term ½\|Tr R_X R̄_Y\| = ½\|Tr C C̃\| | holds to machine precision |
| Bidegree-(2,2) identities: 4 det T(ψ,φ) = ⟨S,S⟩ + ⟨R,R⟩, and the analogous ones for det S_sym and det R_sym | residual 10⁻²⁷ |
| At d = 2, P1× and the Wootters bound −2c(ρ)c(σ) | neither implies the other; both hold |
| At W2 equality cases | λ ∝ μ |

## Refuted (do not reuse)

| Candidate | Result |
|---|---|
| W2 at (2,3) with the 3-plane sum or trace norm | −3.8·10⁻³ at λ = (⅓,⅓,⅓) in normal form, confirmed directly |
| Row-norm strengthening at d = 3 | −0.167 |
| Split S_s + S_k triangle at d = 3 | −0.088 |
| Monotonicity of the P1 slack under B-compression | −0.146 |
| Both corrections ½\|⟨S,S⟩\| + ½\|Tr CC̃\| at once | −0.25 |
| Triangle split \|4 det T(ψ,φ)\| + \|⟨R,R⟩\| | −1 |
| Bound with the canonical identification, ½\|Tr(T̄_X T_Y)\| | −0.5 |
| Fixed-Z (𝐲-independent) SDP certificate for P1 at d = 2 | infeasible |

## Open

- **d ≥ 4.** Two ingredients are specific to d = 3:
  - every 2-vector is decomposable, which the Schmidt-adapted AB step uses;
  - the plane's complement has dimension 1, which is where the two-point lemma lives.

  At d = 4 one would need a decomposable-adapted AB bound and a multi-point version of Lemma 8.3.
- **A conceptual proof of the trace-norm P1× at (2, 3).** It is not needed for the results above.

## Files

PROOF.md lists the verification scripts and what each one checks (§9). The main ones are:
- nform.py, verify_chain.py: d = 2;
- twopoint.py, advP.py, mono.py: Lemma 8.3 and Proposition 8.4;
- red3.py, chkDB.py, gsl3_chain.py, gslp3.py: d = 3.

core.py and magic.py are helper modules.
