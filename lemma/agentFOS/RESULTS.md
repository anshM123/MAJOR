# Agent FOS: FO♯ at d = 2 as a Pauli/Bloch problem. Results

Labels:
- **PROVED**: in PROOF.md, with every step checked numerically.
- **NUMERICAL**: adversarial L-BFGS search plus families.
- **CONJECTURE**.

## Verdict

**FO♯ for general frames is NOT proved.** Here FO♯ means: CGSL form, u ≠ v allowed, independent SL(2) in every sector.

What this run did:
1. **An exact closed form for every sector value g_j in Bloch data (Lemmas 1–2).**
   - g_j is a Lorentz infimum.
   - After the boost is minimised in closed form, it becomes a minimum over one orthonormal basis of each frame.
   - Consequence: CGSL at first order is the same statement as SEP with independent bases at each site, g_j = −2 max δ_j.
2. **A proof of FO♯ in full CGSL generality for every pair of locally unbiased frames (Theorem A).** These are frames with a_j = a′_j = 0, i.e. Tr_{¬j}Π_{span} = I at every site.
   - The class contains all the binding families GHZ, F2, F4 and F4ψ.
   - The proof is short: a per-site Lorentz bound, a reverse Cauchy–Schwarz in 1+1 dimensions, and star monogamy.
3. **An exact identification of what remains when a ≠ 0.** The leftover is a "boost gain" ½(√(1−α₊·β₊) − √(1−α₋·β₋))² at each site.
   - At u = v it turns FO♯ into a strict strengthening of the star inequality, the refined star RS (Proposition B).
   - First-order a-bounds are refuted numerically.

## 1. PROVED (PROOF.md)

- **Lemma 1 (Lorentz form, all frames).**
  g_j = inf_{Λ∈SO⁺(1,3)} Σ_μ η_μ Σ_ν (RΛᵀ)_{μν}S_{μν}, with R_{μν} = ⟨σ_μ^{(j)}σ_ν^{(L)}⟩_ψ.
- **Lemma 2 (basis form, orthonormal frames).** The minimum over the boost rapidity is explicit:
  g_j = min_{q∈S², O∈SO(3)} [√((1−α₊·β₊)(1−α₋·β₋)) − Σ_{k=1,2}(Tq_k)·(T′Oq_k)], with α_± = a ± Tq and β_± = a′ ± T′Oq.
  - Equivalently g_j = −2 max δ_j over the orthonormal bases of span U and span V and the phase.
- **Theorem A (FO♯ for locally unbiased frames).**
  - Per-site bound: g_j ≥ 1 − ‖T′_jᵀT_j‖_* ≥ 1 − √(τ_jτ′_j).
  - Writing τ_j = 4(D^j)² − c² with c = √((3 − Στ)/2) (real by star), reverse Cauchy–Schwarz gives √(ττ′) ≤ 4DD′ − cc′.
  - Summing leaves 3cc′ + (c² + c′²)/2 ≥ 0.
  - The proof is tight exactly on star-tight frames with matched D-profiles: F2, F4, GHZ.
- **Proposition B (u = v).** FO♯(U,U) ⇒ RS: for every choice of basis per site,
  Σ_j[τ_j + ¼(C^j₀ − C^j₁)²] ≤ 3, where C^j_k is the j|rest concurrence of u_k.
  - The converse holds given the diagonal fact (D1), which is NUMERICAL to 6·10⁻¹⁵.
  - RS ⊋ star.
- **Useful identities (all frames).**
  - m_j = τ_j − |a_j|² = t^j_⊥ − α^j₀·α^j₁ in any basis.
  - (D^j)² = (m_j + c²)/4, i.e. m_j = 4(D^j)² − c², with c² = 1 − 4X² = (3 − Σm)/2 ≥ 0 by star.

## 2. NUMERICAL

All runs are in `all_runs.out`, using `adv.py`.

| statement | result |
|---|---|
| FO♯, general frames (22 starts, two seeds) | min excess −3·10⁻¹⁵ |
| FO♯ at u = v (18 starts) | min −4·10⁻⁹ (roundoff of the clamp) |
| families (`chk0.py`) | GHZ, F2, F4, F4ψ, onesite and GHZvs0 are tight (0); F1 +1.73, Bell +2, recomb +4 |

## 3. Where the general proof stops, and refuted shortcuts

**What breaks.** With a ≠ 0, a boost of the logical qubit lowers g_j below the rotation value 1 − a·a′ − ‖T′ᵀT‖_*. By Lemma 2 the loss at a basis is ½(√P − √Q)², with P, Q = 1 − α_±·β_±.
- At u = v the accounting is exact: per site, FO♯ needs Σ_j(2|a_j|² + κ_j) ≤ 4c² = 2(3 − Στ) + 2Σ|a|², i.e. Σκ ≤ 2(3 − Στ). This is RS.
- So a proof for general a needs a monogamy statement that controls the boost gains by the star slack 3 − Στ.

**Refuted shortcuts (all NUMERICAL counterexamples).**

| shortcut | result |
|---|---|
| First-order a-bound g_j ≥ 1 − a·a′ − ‖T′ᵀT‖_* − \|Tᵀa′\| − \|T′ᵀa\| (`lb2`) | FO♯ with it fails by −0.669; at u = v the matching "Σ(τ + \|Tᵀa\|) ≤ 3" reaches 3.297 (`star2.py 1`) |
| Per-site split Δ_j ≥ −S/3 (`split`) | fails by −0.833. Minimiser: ψ = F2-type and φ product at site A (a′_A unit), where g_A = 0 through an infinite boost. Cross-site transfer is essential once a ≠ 0. |
| Scalar chain with only (τ_j, \|a_j\|) and simple constraints (`scal1.py`) | fails (−3.44), so the general case needs genuine 4-qubit constraints beyond star |
| FO♯ ≥ λΣ\|a\|² for some λ > 0 (`advpen.py`) | false: the onesite frame (product spectators, \|a\| = 1) is tight |

## 4. Recommendations

1. **Prove RS.** It is a single-state 4-qubit monogamy inequality: Σ_jτ_j + ¼Σ_j max over bases of (C^j₀ − C^j₁)² ≤ 3.
   - In two-copy language, the correction is (√G₀₀ − √G₁₁)², with G the Gram matrix of P^a_j on Sym²(span U). It is the odd (linear-in-n) part of the spin-1 quadratic n ↦ ‖P^a_j(x_n⊗x_n)‖².
   - Anticommuting families alone do not see it: local σ_b^{(j)} commutes with every σ^{(j′)}σ^{(L)} for j′ ≠ j.
2. **Then the bilinear version.** For all frames, FO♯ excess = Σ_jΔ_j + S, where:
   - Δ_j := g_j − 1 + 4D^j_UD^j_V − cc′;
   - S := 3 + 3cc′ − 2ΣD^jD^j − 6XX′ ≥ 3cc′ + (c² + c′²)/2 ≥ 0. This is PROVED for all frames, by the algebra of Theorem A step S6, since c² = (3 − Σm)/2 ≥ 0 by star.

   Theorem A is exactly the statement Δ_j ≥ 0 when a = 0. In general Δ_j can be negative (−1 at the split minimiser), so what remains to prove is Σ_jΔ_j ≥ −S. RS is its u = v case.
3. **Cover more ground with existing results.** Theorem A covers locally unbiased frames, and agentT23 Props 1–2 cover frames that are a product across a common cut. These two classes contain every known binding family.

## Files

Run with `python3 -I <script>` from `lemma/agentFOS/`.

- **Libraries.**
  - `fos.py`: numpy library — Bloch data, g via P_j, components, families.
  - `tfos.py`: torch library — exact excess, the lb2 and split variants, u = v.
- **Checks.**
  - `chk0.py`: cross-check against agentT23 and family values.
  - `chk1.py`: Lemma 1 check.
  - `chk_basis.py` → `chk_basis.out`: Lemma 2, and (D1) at u = v.
  - `chk_A.py` → `chk_A.out`: Theorem A, steps S3–S6.
  - `chk_uv.py` → `chk_uv.out`: the Proposition B identities.
- **Searches.**
  - `adv.py {exact|uv|lb2|split} nstarts [seed]` → `all_runs.out`; maximisers saved as `adv_*.npy`.
  - `advpen.py`: the a-penalty test.
  - `star2.py`: refined-star relaxations.
  - `scal0.py`, `scal1.py`: scalar chains.
  - `insp.py`: inspect a maximiser.
