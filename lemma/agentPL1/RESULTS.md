# Agent PL1: results on the phased L1 (AH₂(1))

**Status:** INCOMPLETE. This run was stopped early. There is no full proof, so there is no PROOF.md. The phased L1 is reduced, at d = 2, to one explicit lemma (P1×), which is numerically tight.

Scripts are in this folder; run them as `python3 -I <script>`. `pl.py` is the core module.

## Conventions (checked numerically, chk.py)
- ℓ_S(A+λB) = ℓ_S(A) + ℓ_S(B) + 2Re(λζ_S), where ζ_S = ⟨u0v1|L_S|u1v0⟩.
- σ₁σ₂ = √(Gram(u0,u1)·Gram(v0,v1)) = D_U·D_V.
- (D^A)² + (D^B)² = Gram.

These all agree with agentAH2.

## NUMERICAL: stronger statements that hold (adversarial L-BFGS, min slack ~1e−9 to 1e−11)

| Statement | What it says | Dims tested | Script |
|---|---|---|---|
| AH₂(1), (II′) | As in the brief | d = 2, 3 | adv.py |
| GU | The three phases may be any 2×2 unitaries W_S: C_S = X W_S Y† | d = 2, 3 | gu.py |
| GSL | W_S ∈ SL(2,C) arbitrary, i.e. any three rank-2 operators with the same second compound Λ²C up to phase. Bound −2σ₁σ₂ | d = 2, 3 | gsl.py |
| GSL′ | GSL with the sharper right side −2(D^A_X D^A_Y + D^B_X D^B_Y). Contains AH₂(1), (II′) and GSL | d = 2 | gslp.py |
| SVR | Common range, co-range and singular values | d = 2 | svfix.py |

- On generic AH₂(1) minimisers, arg ζ_A = arg ζ_B. The equality set is large: Hessian null space 20 of 32 at d = 2, of which 14 dimensions are trivial symmetries.
- Q2, the case λ_A = λ_B, is tight on every test family.

## PROVED (d = 2)
- **AB term.** ℓ_AB(XWY†) = ⟨N^T, N⟩ with N = βW† and β = XᵀJY, where J = σ_y⊗σ_y.
- Hence ℓ_AB(C) ≥ −2|det β|. The minimum over unitary W equals −2|det β| exactly (checked in gu2.py).
- Proof: with N = N_s + N_a, write det N = det N_s + m². Then 2|m|² ≤ 2|det N| + ‖N_s‖².
- **Cauchy–Binet split.** det β = a_Xᵀ𝒥a_Y + b_Xᵀ𝒥b_Y, where:
  - a is the (A-antisymmetric, B-symmetric) component of x0∧x1, with ‖a‖ = D^A;
  - b is the (A-symmetric, B-antisymmetric) component, with ‖b‖ = D^B;
  - 𝒥 = J⊗J.

  Explicitly, with T_U = U0ᵀεU1 − U1ᵀεU0 and S_U = U0εU1ᵀ − U1εU0ᵀ:
  - a_Xᵀ𝒥a_Y ∝ ⟨T_U, T_V⟩_det;
  - b_Xᵀ𝒥b_Y ∝ ⟨S_U, S_V⟩_det;
  - ⟨S, S'⟩_det = TrS·TrS' − Tr(SS').
- **The step from P1× to the result is proved.** If P1×_A and P1×_B (below) hold, then summing them with the AB bound and using the triangle inequality gives GSL′. GSL′ implies AH₂(1), (II′) and GSL at d = 2.

## CONJECTURE (the single remaining lemma at d = 2): P1×, a cross-sharpened P1
For every rank-2 C = XY† on C²⊗C²:

  ℓ_A(C) ≥ −½‖T_U‖‖T_V‖ + ½|⟨S_U, S_V⟩_det|,

and symmetrically ℓ_B(C) ≥ −½‖S_U‖‖S_V‖ + ½|⟨T_U, T_V⟩_det|.

- Equivalently: the P1 slack at site A is at least twice the B-site wedge pairing |b_Xᵀ𝒥b_Y|, and vice versa.
- Numerical evidence:
  - min slack ~1e−12 over 15 starts (p1cross.py, p1x_tight.py);
  - at GSL′ minimisers, P1×_A and P1×_B are both exactly tight (gslp_insp.py).
- At X = Y it reduces to the concurrence-sharp P1, 𝔅(ρ,ρ) ≥ −2C(ρ)², which is proved via Wootters.
- In three-qubit (A, B, L) language: S_U is the Wootters τ-matrix of ρ_BL, and the correction term is a polarised hyperdeterminant ("cross 3-tangle").
- This makes the brief's mechanism precise: the AB term draws on the sites' P1 slack, and the amount each site lends is set by the other site's wedge.

## Refuted (do not reuse)
| Candidate | Result |
|---|---|
| Aligned split: ℓ_A ≥ −2D^AD^A + 2\|a_Xᵀ𝒥a_Y\| (P1♯) | −0.5 normalised |
| Concurrence-sharpened AH₂(1) (CS2, CS2sep) | −0.014 / −0.033 |
| \|det β\| ≤ √(τ(Ψ)τ(Φ)) (fails on 4.1) | 1 vs 0 |
| Flipped P1 \|⟨L_AF_B⟩_x\| ≤ … | −0.25 |
| Sector P1 for the aa sector | −0.25 |
| Same singular values but different ranges (SVO) | −0.15 |
| Hermitian-SOS certificates for AH₁, P1, L1 (sos.py) | Gram matrix not PSD |

Sector P1 for the as and sa sectors (|g_as| ≤ √(G_asG_as) + √(E_asE_as)) does hold numerically.

## Open
1. Prove P1× at d = 2. Suggested routes:
   - the P1 marginal-and-decomposition proof, tracking the rank-2 roof slack (√Q − C);
   - or an SOS certificate at d = 2 (cvxpy with Clarabel/SCS is available).
2. General d. Compression gives ℓ_A = Σ_{i<j} ℓ_A^{(2,d)} and ℓ_AB = Σ_{(ij),(kl)} ℓ_AB^{(2,2)}, so ℓ_AB ≥ −2Σ_J |det N_J|. The general-d analogue of P1× needs a correction summed over B-pairs (kl). This is not tested.
