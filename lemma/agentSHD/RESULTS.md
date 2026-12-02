# agentSHD: results (u = v shadow, rank-2 C, all n)

Labels: PROVED (proof in PROOF.md, checked line by line in `chk.out`) / NUMERICAL / CONJECTURE / REFUTED (exact counterexample).

## Verdict

- **T1 (SV_n for PSD rank-2 C) is NOT proved for all n.**
  - It is PROVED for all n and all d on two classes:
    - (P) the range contains a product vector;
    - (Sp) a common spectator on top of a proved core.
  - It is REDUCED (PROVED implication) to a one-step inequality MON_{n,d}. MON_{3,2} is the already-proved star inequality.
- **T2 (TWB Prop F) is PROVED for all n on (P) and (Sp).** It is open on case (E): 2-planes with no product vector and no spectator factor. The MON route fails for T2 (REFUTED).
- **T3 (SV_n for Hermitian indefinite rank-2 C) is PROVED for all n on (P) and (Sp).** It is NUMERICAL elsewhere, with large slack: ratio ≤ 0.46.
- **Extremal structure (NUMERICAL).** In every adversarial run the worst frame is GHZ±_m ⊗ product, and those frames lie in class (P).

## 1. Proved

| # | statement | where |
|---|---|---|
| 1.1 | (5/3)^n[q_n(C) − (3/5)^n(α²+β²−(4/3)αβ)] = Σ_T c1(\|T\|)p_T. The brief's pattern form is verified. Hermitian indefinite C: SV_n ⟺ Σ c3 p ≥ 0. | ID1 |
| 1.2 | T2 ⇒ T1, since c1 − c2 = 2(t − t^k)[k odd] ≥ 0. | ID3 |
| 2.1 | p_T = α²s(u0) + β²s(u1) + 2αβ q(u0,u1) (self laws on even T; q(odd) = ½). Hence T1/T2 ⟺ Q ≥ −√(SS′), and T3 ⟺ Q ≤ √(SS′), for every orthonormal frame. | ID2, ID5 |
| 3.1 | Thinning lemma: π product ⇒ Φ_c(ππ†, ww†) = Σ_x\|w_x\|² g_c(#excited x). Closed forms: g2 = (−t)^m + ((1+t)^m−(1−t)^m)/2^m ≥ 0, g1 = t + (−t)^m ≥ 0, g3 = (−t)^m − t ≤ 0, for t ∈ [0,1]. | THIN1–4 |
| P | **Theorem P.** If range(C) contains a product vector, then T1, T2 (C ⪰ 0) and T3 (C Hermitian indefinite) hold for all n, d and t ∈ [0,1]. Indeed Φ(C) ≥ Φ(ww†) ≥ 0, where C = γππ† + ww†. | P1–P3 |
| P′ | Φ_{c1}, Φ_{c2} ≥ 0 on every separable PSD operator (any rank), and on separable + rank-one. | P4 |
| Sp | **Theorem Sp.** C = C_c⊗φφ† (φ arbitrary) ⇒ Φ(C) ≥ E[λ^M]Φ(C_c). This holds for T1 (t ≤ 1), T2 (t ≤ √3/2) and T3. Cores covered: 1 site, 2 sites (any d; T3 via SV₂), 3 qubits (star), any core in (P), and iterates. | SP1–SP4 |
| 6.1 | Qubits: Σ(−λ)^{\|T\|}p_T = K_n(ρ) = Σ_P((1−t)/2)^{#I}((1+t)/2)^{#σ}(TrPρ)², a positive-definite form. T1 ⟺ K_n(ρ) ≥ K_1(diag(α,β)) (spectral minimisation, equality at diag(α,β)⊗\|0…0⟩). | Q1 |
| 6.2 | One-site split identity Φ1_n(ρ) = Φ1_{n−1}(A) + Φ1_{n−1}(B) + 2·step. | IND1 |
| 6.3 | **Measurement-monotonicity reduction (any d).** Φ1_n(C) − E_{j, 2-design basis}Σ_aΦ1_{n−1}(⟨a\|C\|a⟩_j) = Σ_T c1(\|T\|)((d−1)n+2\|T\|)/((d+1)n) p_T. Hence **T1_{n−1} ∧ MON_{n,d} ⇒ T1_n**. MON_{3,2} = (280/9)(P₂ − 3P₃) = star inequality (proved). | IND2, IND3, MON1, MON3 |

## 2. Numerical

**Adversarial T1/T2 (`adv.py` → `adv.out`).**
- Coverage: d = 2 at n = 3..7 and d = 3 at n = 3, 4; starts random, GHZ±, Dicke, W-core; 2 seeds × 3 restarts each.
- The worst −Q/√(SS′) equals max_{m≤n} r_GHZ(m) to 6 digits [ADV]:
  - T1: 0.7778, 0.7778, 0.9088, 0.9265, 0.9649 (n = 3..7);
  - T2: 0.8333, 0.8333, 0.9539, 0.9588, 0.9873.
- r_GHZ(m) → 1 but stays < 1. These are relative ratios; in the qubit K-form the absolute slack at GHZ is 1/3.

**Named families (`fams.py` → `fams.out`, n = 3..7).**
- Families: GHZ, GHZ±, W-core, W/Dicke₂, Dicke₀/ₙ, Bell^{⊗k} pairs, a perturbed no-product frame, random, and the qutrit cyclic code.
- No violation of T1, T2 or T3.

**Other numerical results.**
- T3 adversarial (`adv.py … T3`): max Q/√(SS′) = 0.200 (n = 3), 0.456 (n = 4, 5), 0.100 (d = 3, n = 3).
- General non-normal M, u = v (`genM.py`): min slack ≥ −1e−8 at n = 2, 3 (d = 2, 3) with σ₂/σ₁ ∈ {0.3, 0.6, 1}. Minima are tight only on trivial frames.
- Pattern forms at higher rank, qubit sites (`ranktest.py`, `conjQ.py`): T2 and T1 pattern forms hold for every rank at n ≤ 5. This is CONJECTURE Q (K_n(ρ) ≥ (1+t)Trρ² − t for all n-qubit states).
- MON_{n,d} for T1 (`mond.py`, `montest.py`, MON4): min ≈ 0 (≥ −1e−8) at d = 2, n = 4..7 (rank 2, and every rank for n ≤ 6), and at d = 3, n = 3, 4.
- Down inequality |T|p_T ≤ Σ_{j∈T}p_{T∖j}: holds for |T| = 3 (n ≤ 5, d = 2, 3); fails for |T| = 5.

## 3. Refuted (exact)

| claim | counterexample |
|---|---|
| pattern forms hold at rank 3 | C = 1₃/3 ⊗ Φ₃ (n = 3, d = 3): T2 = −20/81, T1 = −40/243 |
| star generalises: \|T\|p_T ≤ Σ_{j∈T}p_{T∖j} for all odd T | [[5,1,3]] code projector, T = [5]: −5/64 |
| up-neighbour p_T ≤ avg_{j∉T}p_{T∪j} | GHZ₃⊗\|0⟩: p₁₂₃ = 1/16 > p₁₂₃₄ = 0 |
| fixed-site induction step ≥ 0 | Φ⁺⊗1/2, site 3: −5/27 (any basis) |
| product lemma for entangled π (Ω_π ⪰ 0) | λ_min(Ω) = −1.81 (W₄), −2.78 (GHZ⁺₄), −0.83 (Bell⊗00) |
| enumerator LP (A, B, shadow ≥ 0, rank-2 constraints) proves T1 | n = 3 LP min −0.370 (true 0); same with L-split enumerators |
| MON for c2 (T2) | GHZ₃⊗\|0⟩, n = 4: −5/18 (the T1 version is +5/27) |
| LU-invariant termwise Cauchy–Schwarz certificate | infeasible for n ≥ 3 (`cert1.py`); any such certificate must vanish on product states, hence is 0 |

## 4. Remaining gap (single statement)

**MON_{n,d} (n ≥ 4; n ≥ 3 at d ≥ 3):** for every PSD C of rank ≤ 2 on (C^d)^{⊗n},

  Σ_T c1(|T|)·((d−1)n + 2|T|)·Tr[Π_T(C⊗C)] ≥ 0.

Equivalently: Φ_{c1} does not increase on average when a uniformly random site is measured in a Haar-random basis.

- With Theorem 6.3 this gives SV_n for all PSD rank-2 C and all n.
- It is not LP-implied, so a proof needs operator (anticommutation-type) structure, as the n = 3 star proof does.
- For T2 there is no such reduction. The open set is exactly case (E) (no product vector, no spectator factor). There the CONJECTURE "GHZ± frames are extremal" holds numerically.

## Files

- `shd.py`: library.
- `chk.py` → `chk.out`: all proof checks.
- `adv.py`, `adv_batch.sh` → `adv.out`: adversarial T1/T2/T3.
- `fams.py` → `fams.out`.
- `omega.py`: Ω_π.
- `lp1.py`, `lp2.py`, `lpmon.py`, `mon.py`, `cert1.py`, `transport.py`: LP and transport experiments.
- `down.py`, `conjQ.py`, `ranktest.py`, `step3.py`, `montest.py`, `mond.py`, `genM.py`.
