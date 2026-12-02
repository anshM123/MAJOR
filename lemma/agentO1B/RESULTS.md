# Agent O1B: results

**Labels.**
- **PROVED**: in PROOF.md, with every step checked in a `chk_*.out` file.
- **NUMERICAL**: adversarial L-BFGS search, logged in `adv.out`.
- **CONJECTURE**.
- **REFUTED**: exact counterexample.

t = 2/3 unless stated. gap > 0 means violated.

## 1. PROVED (all m, all d)

| result | statement | t-range | check |
|---|---|---|---|
| Theorem M | good U-pair (𝔊_c: (Pk) for c = 1/t, (P1) for c = 1, against every V) ⊗ orthogonal product flip (z₀ ⊥ z₁ at every site) is good; V entangled across the cut | c = 1/t: (0, 1]; c = 1: [½, 1] | chk_M [MZ] … [MC2] |
| Base B1 | every one-site pair is 1-good (agentO1 Prop 1) | (0, 1] | chk_M [MU] (base 'one') |
| Base B2 | every equal pair φ′₀ = φ′₁ (entangled) is (1/t)-good (agentS1 Thm 2) | (0, 1/√2] | chk_M [MU] (base 'eq') |
| Cor M.1 (1) | (Pk), hence (O1), for φ_k = z_k⊗φ′, any χ's | (0, 1/√2] | [PK], [O1] |
| Cor M.1 (2) | (P1) for φ₀ = z₀⊗a, φ₁ = z₁⊗b, any χ's | [½, 1] | [P1] |
| Cor M.1 (3) | (P1) for fully orthogonal product U-pairs, any χ's | [½, 1] | [P1] |
| Cor M.1 (4) | all of the above with U ↔ V exchanged | as above | symmetry, §0 |
| Cor M.2 | (Pk) ⊗ (P1) ⊆ (Pk) across product cuts, so M.1 ⊗ 𝒫 satisfies (O1) | (0, 1] | chk_M [TPK] |
| [PT] | Z = ⟨φ₀χ̄₀\|G^{T₂}\|φ₁χ̄₁⟩, e_kk = ⟨Ã_k\|G^{T₂}\|Ã_k⟩ − 1 | all | chk_R |
| [PL] | multi-site Plücker expansion Z = Σ_C t^{\|C\|}Y_C (bilinear; valid for complex qubits on (φ̄₀, φ₁, χ₀, χ̄₁)) | all | chk_R |
| [TL] | complex obstruction: U/V bonds of the Plücker network are measured by law(φ̄₀⊗φ₁), not π^U (equal iff real) | all | chk_R |

**chk_M.out summary.**
- Coverage: 3234 instances; |K| ≤ 4 and |R| ≤ 3; d = 2, 3; seven χ-families.
- Identities: [MZ] ≤ 1.4·10⁻¹⁵.
- Step inequalities: max(lhs − rhs) ≤ 2.1·10⁻¹⁴ ([ME0], [ME1], [MB2], [MU], [MZc], [MC2]); [MB1] and [MC1] ≤ −3.5·10⁻⁷.
- Conclusions: [PK], [P1] and [O1] ≤ −6.6·10⁻⁷.
- Corollary M.2: [TPK] ≤ −2.3·10⁻⁴ (180 instances).

**Adversarial bug checks of Cor M.1 (`advM.py`, adv.out).** All gaps ≤ 0 up to optimiser precision:
- (P1) at **t = 1**, for |K| = 2 and 3 with no base, and for |K| = 1 with base 'one': gaps −1.5·10⁻¹⁰, −1.0·10⁻⁹, −1.7·10⁻¹¹.
- (P1) at t = 2/3, |K| = 2 with base 'one': gap −2.4·10⁻⁵.
- (Pk) with base 'eq': |K| = 1, |R| = 1 at t = 2/3: −5·10⁻¹⁰; |K| = 1, |R| = 2 at t = 1/√2: −2·10⁻⁹; |K| = 2, |R| = 1: −5·10⁻⁸;
  d = 3: −8·10⁻⁸.

**Holding at t = 1 is not a warning sign here.** The c = 1 classes contain no entangled half-spectator, which is what forces
t ≤ 1/√2 in general (see §2, REF-t1).

## 2. Refuted (exact; chk_R.out)

| statement | counterexample | gap |
|---|---|---|
| Plücker split: \|Y_∅\| ≤ B′ + c√ee and \|Σ_{C≠∅}t^{\|C\|}Y_C\| ≤ (1/t − c)√ee, for any c | m = 2, φ₀ = φ₁ = Ψ⁺, χ₀ = χ₁ = Φ⁺, t = 2/3. Exact values: Z = 5/3, Y_∅ = 5/9, complementary part = 10/9, e₀₀ = e₁₁ = 2/3 | 10/9 − 1 = **1/9** even at c = 0 |
| (O1) at t = 1 | m = 2, φ₀ = φ₁ = \|00⟩, χ₀ = χ₁ = Φ⁺ (half-spectator) | 1 − √3/2 = **+0.134** (t = 0.99: +0.118) |
| (O1) at t = 1, coordinator's instance (`cx_t1.py`) | reproduced | +3.53·10⁻³ (t = 0.99: −0.025; t = 2/3: −0.577) |
| (P1) for real qubit quadruples | Bell quadruple (agentO1) | +2/9 |

## 3. Candidate statements (NUMERICAL; adv.out)

| statement | results | label |
|---|---|---|
| (O1), real qubits | m = 2: −2.7·10⁻¹⁰ | NUMERICAL |
| (Pk), real qubits | m = 2: −1.9·10⁻¹⁰ | NUMERICAL |
| Y1(c = 1): \|Y_∅\| ≤ B′ + √(e₀₀e₁₁) (U/V-only Plücker part), real | m = 2: −1.5·10⁻¹²; c = 0.75: +0.167; c = 0.5: +0.333 | NUMERICAL (c = 1); not useful alone, because the complementary part is unbounded by energy (REF) |
| Yr(c): complementary Plücker part ≤ c√ee, real | c = 0.5, 0.75, 1: +0.889, +0.611, +0.444 | **REFUTED** (exact instance above) |
| **CONJECTURE P**: (Pk) for product U-pairs (φ₀, φ₁ products, χ's free) | t = 2/3: m = 2 (d = 2) −2.5·10⁻⁸, m = 3 −1.0·10⁻⁸, m = 4 −2.1·10⁻⁷, m = 2 (d = 3) −5.0·10⁻⁶; t = 1/√2, m = 3: −5.4·10⁻⁸ | NUMERICAL → CONJECTURE (t ≤ 1/√2) |
| same, t = 0.9 / t = 1 | m = 2: +0.034 / +0.134; (O1) at m = 3, t = 1: +0.209 | **REFUTED for t ≥ 0.9.** Expected, since the class contains half-spectators. Saved as `cx_Pk_prodphi_m2_d2_t0.9.npy` and `cx_O1_prodphi_m{2,3}_d2_t1.npy` |
| product-U-pair transfer matrix ν(c) (PROOF §2) | ‖ν‖ ≤ 1 (= 1 at c = 1) for t ∈ {½, 2/3, 1/√2, 0.9, 1}; entrywise \|ν\| has norm up to 1.29 | NUMERICAL (grid in c) |

## 4. Status

**PROVED (all m, d).**
- (O1), through (Pk) or (P1), for:
  - φ_k = z_k⊗φ′ with z₀, z₁ fully orthogonal products and φ′ arbitrary, at t ≤ 1/√2;
  - φ_k = z_k⊗(one-site pair), and fully orthogonal product U-pairs, at t ∈ [½, 1].
- In every case χ₀, χ₁ are arbitrary; also with U ↔ V exchanged; and tensored with 𝒫.
- In frame language: AH_tw for U = (GHZ-type core) ⊗ (arbitrary spectator), with V an arbitrary orthogonal-site frame.

**Single remaining gap.** Quadruples where neither pair is "common state up to an orthogonal product flip". The smallest
uncovered family is product U-pairs with intermediate overlaps at ≥ 2 sites, with V entangled (CONJECTURE P). The obstruction
is the singly-energetic coupling (1+t)c_js_j, paid only by a budget that is bilinear where Z is sesquilinear. This is the same
mismatch that kills the complex real-Plücker route.
