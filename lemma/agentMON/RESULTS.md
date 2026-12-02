# agentMON: results (closing the PSD rank-2 case for all n via MON)

Labels: PROVED (proof in PROOF.md, checked in chk.out / thinmon.out / lpref.out) / NUMERICAL / CONJECTURE / REFUTED (exact).

## Verdict

- **T1_n for all n is NOT proved.** The gap is narrowed to one statement: **MON_{n,d} on 2-planes containing no product vector**
  (n ≥ 4 for qubits; n ≥ 3 for d ≥ 3, where n = 3 reduces further to the qudit star STAR_d).
- **New all-n theorems:** (i) Theorem P_MON: MON_{n,d} holds on every plane containing a product vector (all n, d) — this
  covers every extremal frame ever found for T1 or MON (GHZ±_m ⊗ product); (ii) the one-site block identity (any n, d);
  (iii) qubit-site SL(2) covariance and the GM-equivalence: the weakest fixed-site measurement step is *equivalent* to T1_n;
  (iv) the Haar-compression transfer lemma: every rank-2 qubit pattern inequality transfers to qudits with weights ρ_d^{|T|}.
- **n = 3, all d:** T1_3 and MON_{3,d} follow from STAR_d (P_2 ≥ 3P_3). PROVED: P_2 ≥ ((d+1)/(d−1))P_3 (for d = 3: 2 vs the needed
  7/3 vs the conjectured 3). So T1_3 for qutrits is still open, but only by the factor 7/6.
- **Refuted route:** Pauli uncertainty relations (all anticommuting families) + purity/pattern/shadow constraints prove T1_3 and
  MON_3 for qubits but provably cannot prove T1_4 or MON_4 (certified LP point, value −35/162).

## 1. PROVED

| # | statement | check |
|---|---|---|
| P_MON | range(C) ∋ product vector ⇒ MON_{n,d}(C) ≥ 0, all n, d ≥ 2. Thinning weights g_w(m) = (d−1)n(t+(−t)^m) + m(t − λ(−t)^{m−1}) ≥ 0 (odd m ≥ 3: ≥ m[4/3 − 3(2/3)^{m−1}]) | PMON, THINMON, THINMON2 |
| BLK | Φ1_n(C) = Σ_aΦ1(C_aa) − tΣ_{a≠c}B(C_aa,C_cc) + (1+t)Σ_{a≠c}B(C_ac,C_ca) + 4t(1+t)p_{j\|rest}, any basis at any site, any d | BLK (2e−12) |
| SL2 | qubit site j: p_T(gCg†) = \|det g\|²p_T(C) for T ∋ j | SL2 |
| GM | qubit site, fixed basis: Φ1(gCg†) = (αy²+γy+β)/y on the torus orbit; so T1_n ⟺ Φ1_n(C) ≥ (√Φ1(C_00) − √Φ1(C_11))² for all C (given T1_{n−1}) | GM |
| S1 | T1_3 = (40/9)(P_2 − (7/3)P_3); MON_{3,d} = (40/9)[(3d+1)P_2 − (7/3)(3d+3)P_3]; STAR_d ⇒ T1_3 ∧ MON_{3,d} | STARALG (exact) |
| S2 | P_2 − 3P_3 = ¼Σ_k[Trρ_k² + Trρ_L² − 2Trρ_kL²] (qubit purification L) | PUR |
| C | E p_T(QCQ) = κ_a^{\|T\|}κ_s^{n−\|T\|}p_T(C), Q = ⊗ Haar rank-2 projectors, κ_a = 2/(d(d−1)), κ_s = 6/(d(d+1)) | COMP1 (exact), COMP2 (MC) |
| C1 | transfer: qubit-valid Σ_T w_T p_T ≥ 0 ⇒ Σ_T w_T ρ_d^{\|T\|} p_T ≥ 0 on (C^d)^n, ρ_d = (d+1)/(3(d−1)) | from C |
| C2 | P_2 ≥ ((d+1)/(d−1))P_3 for rank-2 PSD on (C^d)^{⊗3} | COMP3 |

## 2. NUMERICAL

| statement | evidence | file |
|---|---|---|
| MON_{n,2}, n ≤ 9; MON_{n,3}, n ≤ 5 (rank 2) | adversarial min ≥ −1e−8 (L-BFGS, random/GHZ/W-core starts) | advmon.py → adv_big.out |
| T1 at d=2 n=8, d=3 n=5 | adversarial min ≥ −1e−8 | adv_big.out |
| MON extremal frames are GHZ±_m⊗product | scale-free ratio search: max −Q/√(SS′) = r_GHZ^{MON}: 0.9722 (n=4), 0.9446 (6), 0.9744 (7) at d=2; 0.9333 (3), 0.9074 (4) at d=3; never > r_GHZ | advratio.py → ratio.out, ghzratio.out |
| MON asymptotically tight on GHZ_n | r_GHZ^{MON} = 0.99996 at n = 20, → 1 (exact rationals); MON stays > 0 | ghzratio.out |
| T1 ratio at d=3 | 0.7778 (n=3,4) = r_GHZ, as for qubits | ratio.out |
| STAR_d, rank 2 | adversarial min +1e−9 (d = 2, 3, 4); ratio max 1.000000 (GHZ equality) at d = 3; qutrit families (GHZ, W, Dicke-type, [[3,1,2]]_3, random) all > 0 | advstar.py, advratio.py, fams3.py → num.out, ratio.out, fams3.out |
| operator star M(φ) = Σ_k(2φ_kL − φ_k − φ_L) ⪯ 0 for all states φ, d = 2, 3 | max λ_max = −2e−9 | advM.py → num.out |
| Σ_k D_k ≤ 0 also for mixed global states (rank 1, 2, 6), qubit L | max −4e−9 … −1e−6 | advD.py → num.out |
| code planes ([[5,1,3]], Steane, Shor, [[4,2,2]] sub, ⊗Bell/⊗\|0⟩) | T1, MON large positive (far from extremal) | codes.py → codes.out |
| Pauli-uncertainty LP for STAR with 4-dim sites | ≈ −0.49 after constraint generation (heuristic separation); U(4)-twirled version −0.38 | lpstar.py, lpcoarse.py → num.out |

Weaker one-site steps (best site, best basis, C-adapted bases, POVMs, non-uniform weights) all hold numerically because MON does;
by Proposition GM the weakest fixed-site/fixed-basis step is equivalent to T1_n, so no weaker step buys anything without a new
mechanism.

## 3. CONJECTURES

- **STAR_d**: P_2 ≥ 3P_3 for rank-≤2 PSD C on (C^d)^{⊗3}, all d (⇒ T1_3, MON_{3,d}). Tight on GHZ and one-site⊗product.
- **M (operator star)**: Σ_{k=1}^{3}(2φ_kL − φ_k − φ_L) ⪯ 0 for every state φ on H_1H_2H_3 ⊗ C²_L (⇒ STAR_d). True for qubit sites
  (anticommuting cliques); non-decomposable (REF3).
- **GHZ extremality for MON**: sup over frames of −Q/√(SS′) for MON = sup_m r_GHZ^{MON}(m) < 1.

## 4. REFUTED (exact)

| claim | counterexample |
|---|---|
| star / T1 forms PSD on indefinite rank-2 X | X = \|000⟩⟨000\| − \|011⟩⟨011\|: P_2 − 3P_3 = −1/2, Φ1 = −20/9 |
| STAR / MON_{3,3} / T1_3 without rank 2 | 1₃/3 ⊗ Φ₃: −1/9, −3.95, −0.165 |
| decomposable (PPT-type) certificate for the operator star | impossible: G = A + B^Γ forces B = 0 (pattern (∅, L sym)), and G has eigenvalue −6 |
| Pauli uncertainty (all anticommuting families) + purity + pattern + shadow constraints prove T1_4 / MON_4 | certified LP point A* (k,e) = (1, 1/2, 10/3, 4, 5, 6, 8/3, 6, 0, 7/2): T1 = −35/162, MON = −175/81, exact max anticommuting clique weight 1 |
| same constraints with qutrit-sized (4-dim) sites prove STAR | LP ≈ −0.49 (NUMERICAL separation) |
| operator star with a qutrit L | +0.444 (advD.py d=3, dL=3) |

## 5. Single remaining gap

**MON_{n,d} for rank-2 PSD C whose range contains no product vector** (n ≥ 4 at d = 2; n ≥ 3 at d ≥ 3, where n = 3 is implied by
STAR_d and is proved up to the factor (d+1)/(d−1) vs 3). With agentSHD Thm 6.3 + Theorem P + Theorem P_MON this would give T1_n
(SV_n for PSD rank-2 C) for every n and d.

## Files (run with `python3 -I`, from lemma/agentMON/)

- `mlib.py` library; `chk.py` → `chk.out` (all proof checks); `thinmon.py` → `thinmon.out`; `lpref.py` → `lpref.out`;
  `ghzratio.py` → `ghzratio.out`.
- Searches: `advmon.py` (→ adv_big.out), `advratio.py` (→ ratio.out), `advstar.py`, `advD.py`, `advM.py`, `advherm.py`, `lpstar.py`,
  `lpcoarse.py` (→ num.out), `codes.py` (→ codes.out), `fams3.py` (→ fams3.out).
- LP exploration: `lpfam.py` (families + LP), `lpdual.py` (n = 3 dual certificate), `lpac.py`, `lpcg.py` (earlier variants).
- Saved points: `adv_*.npy`, `ratio_*.npy`, `fam_*.npy`, `lpstar_fams_*.npy` (all < 2 MB).
