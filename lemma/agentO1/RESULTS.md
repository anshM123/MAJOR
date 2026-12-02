# Agent O1: results (four-state inequality (O1), orthogonal-site frames)

**Labels.**
- **PROVED**: in PROOF.md, with every step checked in a `chk_*.out` file.
- **NUMERICAL**: adversarial L-BFGS through autograd, using `adv.py`. Seeds are:
  - random, near-product, and product-parametrised starts;
  - structured quadruples built from {|0⟩, W, GHZ±, Dicke₂, Bell products, |1…1⟩, single excitation};
  - all saved counterexamples and extremisers of agentOVR (fs_*.npy, cx_S30_m4) and agentS1 (cx_Kb, cx_G, cx_S1R).
- **CONJECTURE**.
- **REFUTED**: exact counterexample.

**Modes.**
- `free`: all four states free.
- `prodphi`: φ₀, φ₁ products, χ's free.
- `prodall`: all four products.
- `prodchi0`: φ₀ and χ₀ products, φ₁ and χ₁ free.

`symo1.py` searches permutation-symmetric qubit quadruples at large m in the Dicke basis. It is exact, and is checked against the full computation to 1e−15.

Logs are in `batch1.out` … `batch8.out` and `batch_sym.out`. A gap > 0 means violated. t = 2/3 unless stated.

## 1. PROVED (all m, all d, every t ∈ (0, 1]; PROOF.md)

| result | statement | check |
|---|---|---|
| Lemma W (wedge Ptolemy) | \|⟨a\|b⟩⟨f\|c⟩ − ⟨a\|c⟩⟨f\|b⟩\| ≤ ‖a∧b‖‖c∧f‖ + ‖a∧c‖‖b∧f‖ (any Hilbert space) | chk_prod [W] +4e−14, [Wd] |
| Prop 1 (one site) | (P1) \|Z\| ≤ B′_t + √(e₀₀e₁₁), with B′_t = Σ_E β^{\|E\|}√(π^U_Eπ^V_E) and β = (2t−1)₊ | chk_prod [S], [P1] |
| Theorem T | (P1) ⊗ (P1) ⊆ (P1); (O1) ⊗ (P1) ⊆ (O1), across any product cut | chk_tensor [w], [T], [TP] (1134 pairs) |
| Theorem P | all-product quadruples satisfy (P1), hence (O1) | chk_prod [Z]–[O1] (576 instances, m ≤ 6) |
| Prop A | anchored quadruples (φ₀ = χ₀ product, or φ₁ = χ₁ product) satisfy (P1) | chk_tensor [id], [A] (392) |
| Corollary T | (O1) for Q₁ ⊗ Q₂, with Q₁ half-spectator or anchored or in 𝒫 (at t ≤ 1/√2) and Q₂ ∈ 𝒫 = ⊗-closure of {one-site, anchored}; equivalently AH_tw on these orthogonal-site frames, all n | chk_tensor [T] |
| Lemma C | \|⟨A₀\|Π_∅\|A₁⟩\|, \|⟨p\|Π_∅\|q⟩\| ≤ √(π^U_∅π^V_∅) | chk_s4 [C] |
| Prop S | \|⟨φ₀\|φ₁⟩⟨χ₀\|χ₁⟩\| ≤ √(π^U_∅π^V_∅) + √(e₀₀e₁₁)/(2t), using complementary energies only; this is the κ-form for t ≤ ½ | chk_s4 [S1], [S2], [S], [Sk] |

Adversarial confirmation of the proved statements (bug check):

| statement | mode | m (d) | max gap |
|---|---|---|---|
| (P1) | prodall | 2 (2) | −2.8e−12 |
| (P1) | prodall | 3 (2) | −5.4e−11 |
| (P1) | prodall, t = 1/√2 | 4 (2) | −1.1e−11 |
| (P1) | prodall | 5, 6 (2) | −1.9e−10, −1.6e−11 |
| (P1) | prodall | 2, 3 (3) | −1.4e−11, −8.3e−12 |
| (O1) | prodall | 2, 3, 4 (2); 2 (3) | −8.2e−10, −8.1e−10, −5.5e−10; −4.0e−10 |
| Prop S (S4w) | free | 2, 3 (2); 2 (3) | −8.1e−11, −1.3e−10; −1.8e−10 |
| Prop S (S4w) | prodphi | 4 (2) | −1.2e−9 |

## 2. Candidate statements tested (t = 2/3)

| statement | m=2 (d=2) | m=3 (d=2) | other | label |
|---|---|---|---|---|
| (O1) | (agentOVR −7e−10) | (agentOVR −2e−9) | symmetric qubits: m = 6 −3.4e−9, m = 8 −1.1e−8, m = 12 −4.2e−8, m = 16 −3.0e−7, m = 24 −8.8e−3 (not converged to the one-site point), m = 12 at t = 1/√2 −7.1e−8, m = 20 at t = 1/√2 −1.3e−3; prodphi (φ's products): m = 4 −1.8e−9, m = 5 −5.7e−9, m = 4 at t = 1/√2 −5.3e−9, m = 3 (d=3) −2.9e−9 | NUMERICAL |
| (Pk) \|Z\| ≤ B′_t + √(e₀₀e₁₁)/t | −1.4e−10 | −3.6e−10; −3.1e−10 at t = 1/√2 | −4.6e−10 (m=2, d=3) | NUMERICAL, stronger than (O1); tight on anchored GHZ |
| (P1), general quadruples | **+0.2222** | | | **REFUTED**: φ₀=φ₁=χ₀=χ₁ = Bell pair, gap (1−β²)/4 = 2/9 exactly (chk_s4 [REF]) |
| (P1), φ₀, χ₀ products (TPA) | −2.0e−11 | −4.5e−10 | m = 4: −1.2e−9; m = 2 (d=3): −1.7e−10 | NUMERICAL → CONJECTURE (TPA) |
| (S4) \|o_Uo_V\| ≤ B_t + κ√(e₀₀e₁₁) | −1.0e−10 | −2.2e−10; prodphi −2.7e−10 | | NUMERICAL |
| (S4e) with √(π^U_∅π^V_∅) | −1.1e−10 | −1.6e−10 | | NUMERICAL; PROVED for t ≤ ½ (Prop S) |
| (S4′) \|o\| ≤ B_even − (2t−1)B_odd + κ√ee | −7.9e−11 | −1.6e−10; prodphi −1.4e−9 | | NUMERICAL (with AH_m it implies (O1)_{m+1}) |
| (AQ) \|⟨p\|Â\|q⟩\| ≤ √ee + 2tB_odd | −8.8e−12 | −2.9e−11 | | NUMERICAL (⟺ general AH_m) |
| (AQ1) \|⟨p\|Â\|q⟩\| ≤ (B_t − √(π∅π∅)) + √ee | **+0.1667** | **+0.1667** | | **REFUTED**, exact: m = 1, φ₀=χ₀=\|0⟩, φ₁=χ₁=\|1⟩, gap t − ½ |
| (AQh) same with √ee/(2t) | **+0.444** | | | **REFUTED** |
| Osplit (agentOVR) | −1.3e−10 | | | NUMERICAL |
| (CG) CGSL_tw on O1 frames | −1.7e−10 | −5.5e−10; prodphi −1.0e−9 | | NUMERICAL |

Saved counterexample files: `cx_AQ1_free_m2_d2.npy`, `cx_AQ1_free_m3_d2.npy`, `cx_AQh_free_m2_d2.npy`,
`cx_P1_free_m2_d2.npy` (4 × d^m complex vectors φ₀, φ₁, χ₀, χ₁). The exact ones are reproduced in `chk_s4.out` [REF].

**Lessons.**
1. Splitting (O1) into "overlap ⟨p|q⟩" and "cross energy ⟨p|Â|q⟩" with separate budgets always fails. In the anchored case the overlap vanishes and the whole budget must pay the cross energy (AQ1, AQh).
2. The Ptolemy transfer works per site and keeps energy coefficient 1, hence (P1). (P1) fails as soon as one block is an entangled one-site frame (Bell), where only the SLT κ-slack helps.
3. The two mechanisms (Ptolemy: pairing transfer; SLT: entanglement) are complementary. Theorem T glues them across product cuts, but not inside one entangled block.

## 3. Final status

**PROVED (all m, n, d; t ∈ (0, 1], in particular t = 2/3):**
- (P1), and hence (O1), on 𝒫 = ⊗-closure of {one-site quadruples, anchored quadruples}. This includes all product quadruples.
- (O1) on (half-spectator ∪ anchored ∪ 𝒫) ⊗ 𝒫 for t ≤ 1/√2.
- Equivalently, AH_tw holds on the corresponding orthogonal-site frames u_k = |k⟩φ_k, v_k = |k⟩χ_k, for every n.
- Prop S: complementary-pair bound on the overlap.

**Single remaining gap.** (O1) for 𝒫-irreducible quadruples that are not half-spectator. It is NUMERICAL, with no violation, and tight only at the one-site frame. The cleanest stronger target is (Pk). The next concrete step is the TPA conjecture.
