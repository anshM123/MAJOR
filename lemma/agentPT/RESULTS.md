# Agent PT: results

**Verdict: CONJECTURE PT is FALSE.**
- Exact counterexamples exist at n = 4, 5, 7 and 9. They are qubit-supported, real and rank 2. The n = 5 one is a rank-2 projector with small integer entries.
- By spectator padding, PT then fails for every n ≥ 4.
- Worse, the weakened version PT_c (τ-weight c instead of 1/3) fails for every fixed c < 1 once n is large. Numerically the required weight tends to 1.
- No proof was attempted, since the refutation succeeded.

Notation follows BRIEF.md: s = 2/5, r = 3/5, μ_n = rⁿ/3, K = (U⊗W)†𝒲(U⊗W), q = Tr(KF), A = ⟨ψ⁻|K|ψ⁻⟩.

---

## 1. Exact reformulation (PROVED)

**Lemma 1.** Let B = [b₁ b₂ b₃] with b_j = vec(σ_j ε)/√2 and ε = iσ_y. The b_j form the real Cartesian (spin-1) basis of Sym(ℂ²⊗ℂ²). Put R := Re(B†KB), a real symmetric 3×3 matrix. Then for every c ≤ 1:

  max over frames of [⟨ξ₀ξ₀|K|ξ₀ξ₀⟩ + ⟨ξ₁ξ₁|K|ξ₁ξ₁⟩ + c⟨τ|K|τ⟩] = Tr(P_sym K) − (1−c)·λ_min(R).

*Proof.*
- {ξ₀ξ₀, ξ₁ξ₁, τ} is an orthonormal basis of Sym, so the bracket equals Tr(P_sym K) − (1−c)⟨τ|K|τ⟩.
- Under V ∈ U(2), τ_V ↔ Vσ_xV^T/√2 = det V · Σ_j m_j b_j, with m = R_V ẑ.
- SU(2) → SO(3) is onto, so {τ_V} is exactly {phase · Σ m_j b_j : m ∈ S² real}.
- For real m, m^T (B†KB) m = m^T R m. ∎

**Consequences.**
- **PT ⟺ λ_min(R) ≤ (3/2)·q**, i.e. min over frames of ⟨τ|K|τ⟩ ≤ (3/2)q. This is BRIEF form (a), since q′ = 2⟨τ|K|τ⟩.
  - The PT slack used below is (3q − 2λ_min(R))/(μ_n N).
  - This equals 3·(LHS − A)/(μ_n N), and also (5q − (λ₂+λ₃−λ₁))/2 in the twist form (b). The last identity was checked numerically against agentDIR/ptstruct.py; it amounts to G = T·I − 2R.
- **PT_c ⟺ λ_min(R)/q ≤ 1/(1−c).** Define ρ_n := sup λ_min(R)/q over rank-2 C on n sites. Then the least valid weight is c*_n = 1 − 1/ρ_n.
  - c = 1 gives S ≥ A, i.e. q ≥ 0 (frame-free).
  - Any fixed c < 1 would still give q ≥ (1−c)(3/2)μ_n N > 0, enough for NPT bound entanglement. Section 4 shows this hope fails too.

**Lemma 2 (PROVED). PT_c is false for every c < 1/3, at every n.**
- At the equality set C = P ⊗ |0…0⟩⟨0…0|, q = μ_n N.
- Always λ_min(R) ≥ rⁿN/2 = (3/2)μ_n N, because ⟨τ|K|τ⟩ ≥ rⁿ‖(U⊗W)τ‖² = rⁿN/2.
- So (1−c)λ_min > q whenever c < 1/3. The weight 1/3 has no slack to spend.

**Lemma 3 (PROVED). Spectator padding preserves PT failure.**
- Replace C by C ⊗ |a⟩⟨b| with ‖a‖ = 1, U by U⊗a and W by W⊗b.
- Then K is multiplied by ⟨a⊗b|(I−sSwap)|a⊗b⟩ > 0 and N by ‖b‖². The frames are unchanged.
- So λ_min(R)/q is invariant. Hence ρ_n is nondecreasing in n, and a counterexample at n₀ gives one at every n ≥ n₀ (qubit or qutrit sites).

---

## 2. Exact counterexamples (PROVED: exact integer / ℚ(√ρ) arithmetic, `exactlib.py`)

How a certificate works:
- X = [x₀, x₁] has Gaussian-integer columns that are exactly orthogonal, with ‖x₀‖² = a and ‖x₁‖² = b. Y is Gaussian-integer and C = XY†.
- K is computed exactly: 5ⁿ𝒲 = ⊗(5I − 2Swap) is an integer operator. The congruence diag(1, t, 1/t, 1) with t = √(b/a) leaves everything in ℚ(t).
- "PT fails" is certified by checking that all three leading principal minors of R − (3/2)q·I are positive. Signs in ℚ(t) are decided exactly.
- rank C = 2 is certified by a, b > 0 and det(Y†Y) > 0.
- Every example was also re-checked by an independent float code (`fverify.py` / `verify.py`). That code uses:
  - 𝒲 as the explicit subset sum Σ_J (−s)^{|J|} Swap_J;
  - q from the partial-trace definition Σ_J (−s)^{|J|}‖Tr_J C‖², agreeing with Tr(KF) to 10 digits;
  - brute-force Nelder–Mead over U(2) frames of the original PT left-hand side.

### n = 4 (smallest n found): `cex4.py`
- C = (|x₀⟩⟨x₁| + |x₁⟩⟨x₀|)·X^{⊗4}, with
  - x₀ = −7|1100⟩ + 2|0011⟩ + 3(|0110⟩+|1010⟩) − 3(|0101⟩+|1001⟩)
  - x₁ = 7|0010⟩ − 3(|0001⟩+|0100⟩+|1000⟩)
- C is real, rank 2, and proportional to a partial isometry.
- Exactly, R/(μN) = diag(147335/30438, 147335/30438, ·). So λ_min(R)/(μN) = 147335/30438 ≈ 4.84050.
- (3/2)q/(μN) = 146860/30438 ≈ 4.82489, and q/(μN) = 146860/45657 ≈ 3.217. The target holds.
- PT slack = −0.0312·μN (float brute force: LHS − A = −0.0104·μN).

### n = 5, a rank-2 projector: `cex5.py`
- C = |v⟩⟨v| + |Fv⟩⟨Fv|, with F = X^{⊗5} and
  - v = 3|10011⟩ − |00111⟩ + |01011⟩ + |01101⟩ − |01110⟩ + |10101⟩ − |10110⟩ − |11001⟩ + |11010⟩ + |11100⟩
- Up to a local-Z gauge and relabelling, v = 2|11100⟩ + Σ_{|s|=3}|s⟩: a "spiked Dicke" vector.
- Exactly, R = (9967/1458)·μN·I (isotropic).
- q/(μN) = 983/243 ≈ 4.045, so (3/2)q/(μN) = 983/162 ≈ 6.068 < 6.836 = λ_min(R)/(μN).
- λ_min/q = 9967/5898 ≈ 1.690. PT slack = −1.536·μN.

### Symmetric projector family, odd n: `cexsym.py n f`
- Take k = (n+1)/2, s* = 1^k0^{n−k}, v = Σ_{|s|=k} f(|s∧s*|)|s⟩ and C = |v⟩⟨v| + |Fv⟩⟨Fv|.
- R is exactly scalar at these points.
- n = 7, f = (3,2,3,12): λ_min/(μN) = 22297/1458, q/(μN) = 5659/729, λ_min/q = 1.970.
- n = 9, f = (2,1,1,2,10): λ_min/(μN) = 463771/13122, q/(μN) = 100681/6561, λ_min/q = 2.303.

### Generic n = 4, 5, 6 certificates
- Complex numerical minimisers, rounded at scale 1000 and certified with `certify.py`. Files: `data/cert_n{4,5,6}_d2.npz`.
- Exact PT slacks: −0.029 (n = 4), −0.512 (n = 5), −2.741 (n = 6), all in units of μN.

Together with Lemma 3: **PT fails for every n ≥ 4, for qubit-supported and hence also qutrit operators (PROVED).**

---

## 3. Where PT holds (NUMERICAL)

- **n ≤ 3:** no violation. Over 50 L-BFGS starts at n = 3 (d = 2 and d = 3, plus the sector, flip and projector ansätze), the minimum slack is exactly 0 and λ_min/q is exactly 1.5. This matches the earlier agentDIR runs at n = 1, 2, 3.
- **Why earlier searches reported min slack 0 at n = 4, 5:**
  - There is a large, strongly attracting tight manifold: R isotropic, λ_min/q = 3/2, mostly partial isometries.
  - R is triply degenerate there, so λ_min is nonsmooth and L-BFGS stalls.
  - Switching to a soft-min (a valid lower bound for λ_min) fixes this: `search.py … softratio`.
- **Violations at n = 4 are thin:** best λ_min/q = 1.5199, found only in the Hamming-sector ansatz (2,1,3,2) (`searchQ.py`).

---

## 4. How badly PT fails: ρ_n = sup λ_min(R)/q

All values are lower bounds, from the best constructions found.

| n | best ρ_n found | min valid τ-weight c*_n ≥ | q/(μN) at that point | source |
|---|---|---|---|---|
| ≤3 | 1.5 (tight) | 1/3 | – | searches |
| 4 | 1.5199 | 0.342 | 3.23 | sector (2,1,3,2), n=4 cert |
| 5 | 1.6899 (exact 9967/5898) | 0.408 | 4.05 | projector, exact |
| 6 | 1.8134 | 0.449 | 5.18 | unrestricted complex |
| 7 | 2.0733 | 0.518 | 6.55 | unrestricted complex |
| 9 | 2.3032 (exact) | 0.566 | 15.3 | symmetric projector |
| 11 | 2.598 | 0.615 | 30.8 | symmetric projector (NM) |
| 21 | 6.750 | 0.852 | 1.2e3 | spiked Dicke (exact K) |
| 41 | 23.24 | 0.957 | 7.1e6 | spiked Dicke (exact K) |
| 61 | 35.80 | 0.972 | 1.1e11 | spiked Dicke (exact K) |
| 101 | 59.83 | 0.983 | 4.1e19 | spiked Dicke (exact K) |

**The spiked Dicke family** (`spikegf.py`):
- u₀ = a|s*⟩ + b·D_k, u₁ = Fu₀, C = |u₀⟩⟨u₀| + |u₁⟩⟨u₁|, with the optimum at a ≈ (0.58–0.70)·b·√C(n,k).
- K is computed exactly by a generating function. The per-site polynomial is m = (1+PR)(1+QT) − s(1+PT)(1+QR), and the coefficients of m_A^k m_B^{n−k} are extracted in exact integers.
- The code was validated against brute force at n = 5, 7, 9, 11 (agreement to 1e−14).
- Growth is about 0.6 per site, i.e. linear in n (NUMERICAL).

**Status.**
- **PROVED (exact K at each listed n):** a frame inequality λ_min(R) ≤ αq + βμ_nN fails for every α < 59.8 and β < (59.8 − α)·4·10¹⁹ (the n = 101 member). Fixed-weight versions of PT therefore cannot be rescued by adding a constant multiple of μ_nN.
- **CONJECTURE:** ρ_n → ∞, roughly linearly. Then for every fixed c < 1, PT_c fails at large n, and no single-τ-direction frame inequality with an n-independent weight can give q ≥ 0.

**Structural remarks (NUMERICAL).**
- All violators lie far from the equality set, with q/(μN) growing roughly like (√2)ⁿ. They are no threat to the Werner target: PT is simply too strong away from equality.
- In the SVD frame of the violators, K has the "X-shape" diag(α, β, β, α) + γ(|01⟩⟨10| + h.c.), with γ < 0 large. This comes from charge conservation: u₀ and u₁ lie in adjacent Hamming sectors, and so do w₀ and w₁.
- Violation is then equivalent to A > (7/3)α, where α = q((Uξ)(Wξ)†) is the rank-one dyad value. So the antisymmetric term is large while every τ-direction stays large too.
- Hamming-weight Dicke spreading is what makes A grow faster than the τ-energies.
- The PT′ counterexample family is now moot, since PT itself fails.

---

## 5. Answers to the brief's tasks

1. **Refute PT at n ≥ 6.**
   - Done, at n = 6 directly (exact certificate, slack −2.74μN) and for all n ≥ 4 via Lemma 3.
   - Small explicit exact examples exist at n = 4, 5, 7 and 9.
   - PROVED.
2. **Prove PT.** Not applicable: PT is false.
3. **Smallest τ-weight c.**
   - c < 1/3 is false at every n (PROVED, Lemma 2).
   - c = 1/3 works for n ≤ 3 (NUMERICAL).
   - At n ≥ 4 the least valid weight is c*_n = 1 − 1/ρ_n: at least 0.342 (n = 4), 0.408 (n = 5), 0.449 (n = 6), and tending to 1 (≥ 0.983 at n = 101).
   - c*_n → 1 is CONJECTURE, supported numerically by exact-K data to n = 101.

**Implication for the programme.**
- The route "proved bound q + (λ₂+λ₃−λ₁) ≥ 6μN plus a frame inequality" cannot be closed by any fixed-weight τ-frame inequality.
- A replacement must be non-linear in (q, μN), or must use more of K than the τ-block minimum. One example is an inequality that only has to hold near the equality set, since all violators have q/μN ≫ 1.

## Files
- **Core library**
  - `ptlib.py`: evaluator plus analytic gradient. Modes: slack, ratio, soft.
  - `exactlib.py`: exact certificate engine.
  - `fverify.py`, `verify.py`: independent float checks.
- **Certificates:** `cex4.py`, `cex5.py`, `cexsym.py`, `certify.py` (rounding of numerical minimisers).
- **Searches**
  - `search.py`: general.
  - `searchQ.py`: Hamming sectors.
  - `searchF.py`: flip ansatz (x₀x₁ᵀ + x₁x₀ᵀ)X^{⊗n}.
  - `searchP.py`: projector ansatz.
  - `symfam.py`, `symeval.py`, `symopt.py`: symmetric family.
  - `spikegf.py`: exact large-n spiked Dicke.
- **Data:** `data/` holds the minimisers (.npy), certificates (.npz) and logs (.out). All are small (404 KB total).
