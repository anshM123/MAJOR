# Agent S1: results (three-state spectator inequality, one-sided product frames, t ≤ 1/√2)

Labels: **PROVED** (PROOF.md, each step checked in a `chk_*.out`), **NUMERICAL** (adversarial L-BFGS through
autograd, seeds = random / near-product / random-product + structured W, Dicke, GHZ±, Bell products, |0⟩, and
cx_S30_m4; φ fixed to |0…0⟩ (`prod`) AND free (`free`)), **CONJECTURE**, **REFUTED** (explicit counterexample).

Files: `s1lib.py` (quantities), `stmts.py` (statements), `adv.py` (three-state searches), `ahs.py` (AH_tw searches on
one-sided product frames), `chk_s1.py`/`chk_s1.out`, `chk_ah1.py`/`chk_ah1.out`, logs `adv_early.out`,
`batch1.out`, `batch2.out`, `batch3.out`, `batch4.out`; saved counterexamples `cx_*.npy`.

## 1. Main results (PROVED, all m / n, all d, every t ∈ (0, 1/√2]; sharp)

| result | statement | check |
|---|---|---|
| **Theorem 2 (S1⁺)** | \|⟨χ₀\|χ₁⟩\| ≤ √(s_∅ν_∅) + (κ/2)(√(e₀e₁) + Re ŵ) ≤ B_ν + κ√(e₀e₁) = (S1) | `chk_s1.out` [P2]–[P6], [S1]: 1080 triples, m = 2..7 (d=2), m = 2,3 (d=3), 5 values of t; all slacks ≥ −4·10⁻¹⁵ |
| Corollary 2.1 | AH_tw on all half-spectator frames u_k = \|k⟩φ, v_k = \|k⟩χ_k, every n | `chk_s1.out` [AH] |
| **Theorem 4** | AH_tw on all frames U = (a₀⊗φ, a₁⊗φ) (one-site core), V arbitrary — and U ↔ V; strong form g(A) ≥ −2t√(σ^U_{c}σ^V_{c}) | `chk_ah1.out` [T4id]–[T4d], [T4] |
| Theorem 3 | \|⟨φ₀\|φ₁⟩⟨χ₀\|χ₁⟩\| ≤ B_t + (κ/2)(√(e₀₀e₁₁) + √(e₀₁e₁₀)) (pairing average) | `chk_ah1.out` [T3] |
| sharpness | for t > 1/√2, (S1) fails at (\|0^m⟩, W_m, W_m), gap t − √((m+1)/(2m)) (= F1-W) | `chk_s1.out` [SH] (+0.0084 at t = 0.75, m = 10) |

**Proof idea of Theorem 2 (one line).** 4αβ Π_∅(χ₀⊗χ₁) = Π_∅(ψ₊⊗ψ₊) − Π_∅(ψ₋⊗ψ₋) with ψ_± = αχ₀ ± βχ₁; apply
agentSLT's Theorem 1 (ST_t) to the pair (φ, ψ₊); its energy α²e₀ + β²e₁ + 2αβRe w is exact (linear growth kept);
AM–GM in α/β gives the geometric mean. The refuted purity reduction (S30) is never used.

**Proof idea of Theorem 4.** For U = C²_c⊗φ, ⟨vec M|A^Γ|vec M⟩ = tΣ‖η‖² − t‖ζ‖² + (1+t)ΣE(η) − tE(ζ) exactly
(η_{k,i} = Σ_l M̄_{kl}χ_{l,i}, ζ = η₀₀ + η₁₁); AM–GM + Theorem 2 on (η₀₀, η₁₁) + Π_∅(η₀₀η₁₁ − η₀₁η₁₀) =
conj(det M)Π_∅D finish it with only the K = {c} budget term.

## 2. Candidate lemmas tested adversarially before the proof (t = 2/3)

Max gap found (> 0 = counterexample). `prod` = φ = |0…0⟩ fixed, `free` = φ optimised too. Logs: `adv_early.out`,
`batch1.out`.

| statement | m=2 (d=2) | m=3 | m=4 | m=5 | d=3 | label |
|---|---|---|---|---|---|---|
| (S1e) √(s_∅ν_∅) instead of B_ν | −1.6·10⁻¹¹ / −8.9·10⁻¹¹ | −7.9·10⁻¹¹ / −8.0·10⁻¹¹ | −7.9·10⁻¹¹ / −1.8·10⁻¹⁰ | | | was NUMERICAL → **PROVED** (Thm 2) |
| (K) \|o\| − √(s_∅ν_∅) ≤ 1 − √(1 − μ_r), μ_r = Σ\|T\|√(q⁰_Tq¹_T) | −1.9·10⁻¹⁰ / −8·10⁻¹⁰ | −8.8·10⁻¹⁰ / −1.8·10⁻⁹ | | | −4.3·10⁻⁹ (m=2) | NUMERICAL (not needed) |
| (Kg) K with √(μ₀μ₁) | −1.7·10⁻¹⁰ / −8.7·10⁻¹⁰ | −1.9·10⁻⁹ / −2.5·10⁻⁹ | | | | NUMERICAL |
| (K2) s_∅ν_∅ ≥ \|o\|²(1 − μ_r) | −1.6·10⁻¹⁰ | −1.8·10⁻⁹ (prod) | −1.6·10⁻⁸ / −8.3·10⁻⁹ | −3.1·10⁻⁹ (prod) | −4.5·10⁻⁹ (m=2) | NUMERICAL |
| (K2g), (K2c), (Ka) variants | ≤ −9·10⁻¹¹ | ≤ −9·10⁻¹⁰ | | | | NUMERICAL |
| (Kb) s_∅ν_∅ ≥ \|o\|²(1 − \|⟨φχ₀\|N\|φχ₁⟩\|) | −4·10⁻¹⁰ | −2.6·10⁻⁹ (prod) | **+0.031 (free)**, −6·10⁻⁹ (prod) | | −1.6·10⁻⁹ | **REFUTED** (`cx_Kb_free_m4_d2.npy`) |
| (H) \|o\| − Σ_Th_T\|c_T\| ≤ √(s_∅ν_∅) | | | −3.1·10⁻⁹ (prod) | −7.3·10⁻⁸ (prod) | | NUMERICAL (implies S1e; not needed) |
| (Hr) same with r_T = √(q⁰_Tq¹_T) | | | −2.0·10⁻¹⁰ | −1.1·10⁻⁹ | | NUMERICAL |
| (S1R) linearised S1: Re(ō Σ(1−h_T)c_T)/\|o\| ≤ B_ν | −2.7·10⁻¹¹ | **+0.206** (prod) | | | | **REFUTED**: φ=\|000⟩, χ₀/₁ = √(½+δ)\|000⟩ ± √(½−δ)\|111⟩ (gap → +0.20, `chk_s1.out` [REF]) |
| (G) \|c_∅ + (2t−1)Σ_{\|T\|=1}c_T\| ≤ √(s_∅ν_∅) | | −9.8·10⁻¹⁰ | **+2.2·10⁻⁴** | **+3.6·10⁻⁴** | | **REFUTED** at m = 4: φ = \|0000⟩, χ₀ = χ₁ = cos θ\|0000⟩ + sin θ\|1111⟩ (θ = 0.1: +1.6·10⁻⁴) — already an SLT instance |
| (G) with γ = √2 − 1 | | | **+8.3·10⁻⁴** | | | **REFUTED** |

Lesson: every *linear* (in the pattern amplitudes c_T) or *separately truncated* (S30) reduction fails; the working
proof keeps the energy as an exact quadratic form of a superposition and only then takes geometric means.

## 3. Adversarial confirmation of the proved statements (bug check; logs `batch2.out`, `batch3.out`, `batch4.out`)

(S1⁺) = Theorem 2's strongest form, max gap (must be ≤ 0 up to round-off):

| m | d | t | φ | max gap |
|---|---|---|---|---|
| 2 | 2 | 2/3 | free / prod | −3.2·10⁻¹¹ / −2.3·10⁻¹¹ |
| 3 | 2 | 2/3 | free / prod | −4.5·10⁻¹¹ / −1.1·10⁻¹¹ |
| 4 | 2 | 2/3 | free | −1.4·10⁻¹⁰ |
| 2 | 3 | 2/3 | free | −1.1·10⁻¹¹ |
| (more in `batch2.out`) | | | | |

(S1) itself and AH_tw on one-sided product frames (`ahs.py`, one-site core, V free; excess ≤ ~10⁻⁸ is the
round-off of g, AH being tight at the one-site frame):

| search | n or m | d | t | φ | max value | 
|---|---|---|---|---|---|
| (S1⁺) adv.py | m = 3 (d=3) / 5 / 4 at t=1/√2 / 3 at t=1/√2 | 3 / 2 / 2 / 2 | 2/3 … 1/√2 | prod / prod / prod / free | −7.0·10⁻¹¹ / −8.0·10⁻¹¹ / −4.8·10⁻¹¹ / −2.2·10⁻¹¹ (`batch2.out`) |
| (S1) adv.py | m = 3 | 3 | 2/3 | free | −6.4·10⁻¹¹ |
| (S1) adv.py | m = 5 / 6 | 2 | 2/3 | prod | −2.3·10⁻¹⁰ / −1.6·10⁻⁹ |
| AH_tw, ahs.py, one-site core | n = 3 | 2 | 2/3 | free | +1.8·10⁻⁸ (g round-off; tight at the one-site frame) |
| AH_tw, ahs.py, one-site core | n = 4 | 2 | 2/3 | free / prod | +8.8·10⁻⁹ / −5.7·10⁻⁶ |
| AH_tw, ahs.py, one-site core | n = 5 | 2 | 2/3 | prod | −1.4·10⁻⁵ |
| AH_tw, ahs.py, one-site core | n = 2 / 3 | 3 | 2/3 | free / prod | +8.7·10⁻⁹ / −5.1·10⁻⁸ |
| AH_tw, ahs.py, one-site core | n = 3 | 2 | 1/√2 | free | +1.6·10⁻⁸ |
| strong form −g/(2t) − √(σ^U_cσ^V_c), ahs.py | n = 3 / 2 (d=3) / 4 at 1/√2 | 2 / 3 / 2 | 2/3, 2/3, 1/√2 | free / free / prod | +1.9·10⁻⁸ / +5.5·10⁻⁹ / −5.1·10⁻⁶ (`batch4.out`) |
| AH_tw, ahs.py, **two-site** core (not covered by Thm 4) | n = 3 | 2 | 2/3 | free | −1.0·10⁻⁷ (NUMERICAL) |

All positive values are ≤ 2·10⁻⁸, the round-off of the Wootters-form g (agentOVR reports the same 10⁻⁸ floor);
the exact chain of Theorem 4 is verified without g-round-off in `chk_ah1.out` (identity to 6·10⁻¹⁴).
Further (`batch3.out`): (S1) adv.py m = 7 (d=2, prod) −3.2·10⁻⁹; m = 4 at t = 1/√2 (free) −3.5·10⁻¹⁰;
AH_tw one-site core n = 4 (d=2, prod) −5.0·10⁻⁸. No search of a proved statement returned a gap above round-off.

## 4. What is proved for all m, and the single remaining gap

**PROVED (all m, n, d; every t ≤ 1/√2, in particular t = 2/3; sharp):** (S1) and (S1⁺) for all three-state
configurations; AH_tw on every half-spectator frame; AH_tw on every frame one of whose two spans is
(2-dim subspace of a single site) ⊗ (fixed vector on the rest), the other span arbitrary; the pairing-averaged
four-state inequality.

**Remaining gap: (O1)** on orthogonal-site frames u_k = |k⟩φ_k, v_k = |k⟩χ_k with φ₀ ≠ φ₁ *and* χ₀ ≠ χ₁:
t|⟨φ₀χ₁|G|φ₁χ₀⟩| ≤ tB_t + √(e(φ₀,χ₀)e(φ₁,χ₁)) (NUMERICAL, agentOVR, m ≤ 6). The superposition method yields only
the pairing average (Theorem 3); the cross energy ⟨φ₀η₁₁|Â|φ₁η₀₀⟩ must be paid by the complementary energies plus
the odd (wedge) budget, which is how the anchored case (agentOVR Thm 1) works — an interpolation between that
mechanism and Theorem 2/4 is what is missing.
