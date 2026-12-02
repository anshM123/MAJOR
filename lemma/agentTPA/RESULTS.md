# Agent TPA: results

**Labels.**
- **PROVED**: proved in PROOF.md, with every step checked in `chk_tpa.out`.
- **NUMERICAL**: adversarial L-BFGS through autograd. Starts:
  - random starts;
  - near-anchored starts (χ₀ ≈ φ₀);
  - structured seeds with φ₁, χ₁ ∈ {Z, W, GHZ±, Dicke₂, Bell products, single excitations, |1…1⟩, random} and
    χ₀ = φ₀ rotated by small, large, single-site or two-sided angles.
- **CONJECTURE**.
- **REFUTED**: exact counterexample.

Gap > 0 means violated.

**Scripts** (run from anywhere as `python3 -I <script>`):

| script | what it does |
|---|---|
| `tpalib.py` | quantities; wraps agentO1/o1lib, which is cross-checked there against brute force |
| `adv.py` | modes tpa (φ₀, χ₀ products), tpa3, tpafix, tpareal, free |
| `advx.py` | bug-check of the proved classes |
| `thresh.py` | continuation in t from a seed |
| `symtpa.py`, `symscan.py` | permutation-symmetric qubit TPA quadruples at larger m (Dicke basis, via agentO1/symo1) |
| `explore.py` | split statements RS, Z0 |
| `chk_tpa.py` → `chk_tpa.out` | proof checks |

Logs: `batch1.out` (TPA), `batch2.out` (proved classes), `batch3.out` (near t = 1), `thr_*.out`, `symscan_m3.out`.

## 1. PROVED (all m, d; every t ∈ (0, 1])

| result | statement | check |
|---|---|---|
| Lemma 2 | (P1)/(Pk)/(O1) for all χ₁ ⟺ v ∈ Σ_Eω_E√π^U_E N_E^{1/2}Ball + κ′√e₀₀Ĥ^{1/2}Ball, where Z = ⟨χ₁\|v⟩ | [VF] 2e−15 |
| Lemma 1 | one-site triples, explicit certificate from the Lemma W split | [W1] |
| Lemma A′ | anchored triples, explicit certificate | [TP] |
| **Theorem 1** | 𝒯^X ⊗ 𝒯^{P1} ⊆ 𝒯^X (X = P1, Pk, O1), with χ₁ arbitrary (entangled across the cut) | [TP] 56 triples, certificates to 1e−15 |
| Cor 1.1 | TPA whenever φ₁ or χ₁ is a product | [TP]; advx tpa3 |
| Cor 1.2 | (O1) for (φ,φ,χ₀)⊗(𝒯^{P1}), χ₁ arbitrary, t ≤ 1/√2 | [TPO] 480, max −0.32; advx hs |
| **Lemma 3** | t(Σ_y‖f_y∧g_y‖)² ≤ e(f,g), any ONB of the spectator (Ptolemy for the chordal metric) | [PT], [PI], [XI], [OP], [EN] |
| **Theorem 2** | (P1) for φ₀ = a⊗z, χ₀ = c⊗z (z product), φ₁, χ₁ arbitrary | [S1] 350, max −6.5e−3; advx tpa1s |
| **Cor 2.1** | TPA when φ₁ or χ₁ is a product over blocks containing ≤ 1 non-anchored site each | advx split |

Bug-check of the proved classes (`batch2.out`). These run at t = 1 as well, where TPA in general is false:

| mode | m (d) | t | max gap |
|---|---|---|---|
| tpa1s (Thm 2) | 2 (2) | 1 | −7.7e−11 |
| tpa1s | 3 (2) | 1 / 2/3 | −5.9e−6 / −9.7e−6 |
| tpa1s | 4 (2) | 1 | −1.9e−4 |
| tpa1s | 2 (3) | 1 | −1.9e−10 |
| split (Cor 2.1) | 3 (2) | 1 / 2/3 | −8.6e−10 / −2.0e−10 |
| tpa3 (Cor 1.1) | 3, 4 (2) | 1 | −2.1e−10, −4.2e−9 |
| hs (Cor 1.2, O1) | 3 (2) / 2 (3) | 1/√2 / 2/3 | −1.8e−9 / −1.1e−9 |

## 2. TPA and related statements (NUMERICAL / REFUTED)

| statement | class | m (d) | t | max gap |
|---|---|---|---|---|
| (P1) = TPA | tpa | 2 (2) | 0.3, 0.5, 2/3, 1/√2, 0.9 | −6.4e−12, −1.3e−11, −1.1e−11, −5.3e−12, −5.2e−12 |
| | tpa | 3 (2) | 2/3, 1/√2, 0.9 | −8.7e−11, −4.9e−11, −9.4e−11 |
| | tpa | 4 (2) | 2/3, 0.8 | −8.2e−11, −1.4e−10 |
| | tpa | 5 (2) | 2/3 | −4.1e−10 |
| | tpa | 2 (3) | 2/3 | −1.8e−11 |
| | tpa | 3 (3) | 2/3 | −2.9e−11 |
| | tpa | 2 (2) | 0.95 | −8.1e−12 |
| | tpa (direct adversarial) | 2 (2) | 0.99 | **+1.33e−3** |
| | **tpa** | **2 (2)** | **1.0** | **+3.678e−3** (REFUTED) |
| | tpa | 2 (3) | 1.0 | +3.664e−3 |
| | tpa | 3 (2) | 1.0 | +4.170e−3 |
| | thresh continuation | 2 (2) | 0.99 / 0.985 / 0.98 / 0.975 / 0.95 | +1.3e−3 / +2.9e−4 / −2e−8 / −4e−9 / −9e−10 |
| | thresh (m=2 seed⊗\|0⟩) | 3, 4 (2) | 0.98 … 0.85 | ≤ −1e−7 |
| | symmetric (real) | 2, 3, 4, 6 | 1.0 | +3.7e−3, +4.2e−3, +2.5e−3, +3.1e−4 |
| | symmetric | 3 | 0.995 / ≤ 0.99 | +1.1e−3 / ≤ 0 (*) |
| | exactly orthogonal products (θ = π/2) | 2 | 1.0 … 0.97 | ≤ −2e−11 |
| (Pk) | tpa | 2 (2) | 0.99 / 0.95 | −9.0e−9 / −3.5e−8 (NUMERICAL) |
| (O1) | tpa | 2 (2) | 0.99 | −1.1e−6 (NUMERICAL) |
| (Pk), (O1) | thresh on TPA class | 2 (2) | 1.0 / 0.995 | +3.68e−3 / −9.6e−3 (Pk), −1.1e−2 (O1) |
| 3-product (Cor 1.1) | tpa3 | 2 (2) | 1.0 | −2.7e−12 |
| (RS) \|Z − Z_∅\| ≤ √(e₀₀e₁₁), real | tpafix | 1 / 2 / 3 (2) | 2/3 | +4e−14 / **+0.139** / +0.137 — REFUTED for m ≥ 2 |
| (Z0) \|⟨χ₁\|⊗V_jD\|φ₁⟩\| ≤ B′ | tpafix | 2, 3 | 2/3 | ≤ −1e−11 (immediate) |
| (P1S) sector-split TPA | tpa | 2 (2) | 2/3 | −5.1e−11 (NUMERICAL) |
| EN₁ = Lemma 3 (weights t^{\|y\|}) | free f, g | m = 2,3,4 (d=2), 2,3 (d=3) | 0.3 … 1 | ≤ −2e−12 (now PROVED, weights 1) |
| EN₂ (two-site block) | free | 3, 4 (2) | 2/3 | **+0.133** REFUTED |
| (P) multi-site energy Ptolemy | free | 2 (2), 3 (2), 2 (3) | 2/3, 1 | **+2.2, +4.0, +5.9, +2.2** REFUTED (m = 1: −9e−15, true) |

(*) Values +2…+5·10⁻⁸ at θ ≈ 10⁻⁸ in `symscan_m3.out` are round-off of e₀₀ ≈ tθ² in the Dicke-basis code.
Brute-force recomputation of these points gives gaps −3·10⁻⁸.

**Explicit counterexample (REFUTED, t = 1).** m = 2, d = 2, c = (cos 1.18, sin 1.18), with:
- φ₀ = |00⟩,
- χ₀ = c⊗c,
- φ₁ ∝ (1, −0.36, −0.36, 0.33),
- χ₁ ∝ (−0.13, 0.05, 0.05, 1).

At t = 1 the (P1) = (Pk) = (O1) gap is +3.53e−3 (brute force; `cx_exact_t1.npy`, [REF]). The optimised point
`cx_P1_tpa_m2_d2_t1.000.npy` gives +3.678e−3 at t = 1 and +1.18e−3 at t = 0.99.

## 3. Final status

- **PROVED (all t ∈ (0, 1]):** Theorem 1 (one-sided tensor stability), Lemma 3 (energy–Ptolemy), Theorem 2 (one
  non-anchored site). From these:
  - TPA whenever φ₁ or χ₁ separates the non-anchored sites (Cor 2.1);
  - (O1) for half-spectator ⊗ 𝒯^{P1}, with χ₁ arbitrary (t ≤ 1/√2).
- **REFUTED:** TPA for t ∈ [0.985, 1], every m ≥ 2; (Pk) and (O1) at t = 1.
- **NUMERICAL:** TPA at t ≤ 0.9.
- **Remaining gap:** TPA at t ≤ 1/√2 when both φ₁ and χ₁ entangle two non-anchored sites. A proof must be t-sensitive.
