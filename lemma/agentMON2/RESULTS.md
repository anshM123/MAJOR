# agentMON2: results

Labels: PROVED (proof in PROOF.md, checks in chk.out / lp.out) / NUMERICAL / CONJECTURE / REFUTED (exact).

## Verdict

- **Target (1) DONE: Conjecture M (operator star) is PROVED for every local dimension** (any m ≥ 3 sites of arbitrary,
  possibly different dimensions, any mixed state, qubit L). Proof: Latin-rectangle split into three Clifford families
  Ω_j = Σ_b σ_b^L ⊗ O_b with O_b on distinct sites, Ω_j² = 1⊗ΣO_b², and ‖Ω_j‖ ≤ ½ from the anticommuting reflections
  σ_b^L ⊗ (2|x_b⟩⟨x_b| − 1). Consequences: **STAR_d (P_2 ≥ 3P_3) for all d, hence T1_3 and MON_{3,d} for all d** (the
  missing factor 7/6 for qutrits is closed), and all block stars.
- **Target (2): new n-site inequality GS_n** = Σ_k(−1)^kC(k,2)P_k = ¼Σ_{i<j}[f(ijL) − f(iL) − f(jL) + f(L)] ≥ 0
  ("the averaged purity sequence of C is convex at its top end"). NUMERICAL for d = 2, n ≤ 7 and d = 3, n ≤ 5; exactly
  tight on every GHZ_m⊗product plane (m ≠ 2) and one-site frame; PROVED on class P and for n = 3 (= STAR).
  **GS_4 ⇒ T1_4 and MON_{4,d} for all d (PROVED, exact).** So the PSD rank-2 case is proved for n ≤ 3 and reduced to
  the single inequality GS_4 at n = 4.
- **Target (3) not reached:** for n ≥ 5 the GS/STAR families (all blocks, purifiers, measurements, SLOCC damping, plus the
  T1_{<n} induction hypothesis) provably cannot give T1_5 or MON_5 (certified LP point). The [[5,1,3]] code plane marks
  the missing "top-pattern" monogamy.

## 1. PROVED

| # | statement | check |
|---|---|---|
| OS | Σ_{k=1}^m(2φ_kL − φ_k − φ_L) ⪯ 0, any dims, m ≥ 3, any state; sharp (GHZ_3, one-site ⊗ product) | OS1–OS5 |
| OS1 | STAR_d: P_2 ≥ 3P_3 for rank-2 C on any H_1⊗H_2⊗H_3; T1_3 = 40/9[(P2−3P3) + (2/3)P3], MON_{3,d} = 40/9[(3d+1)(P2−3P3) + (2d−4)P3] | OS6, OS7 |
| OS2 | block stars Σ_k[f(B_k) + f([n]) − 2f([n]∖B_k)] ≥ 0 for disjoint blocks (rest traced); qubit-site centres for d = 2 | (Theorem OS) |
| BP | operator relaxations WLOG in span{F_X}, LU/S_n-symmetric, gauge F_X ≡ F_{X^c}; LP over n+1 gauge parameters | cutlp.py |
| G1 | GS_n = Σ_{i<j}h_ij = ¼Σ[f(ijL)−f(iL)−f(jL)+f(L)] = C(n,2)/4·Δ²b_0; qubits: ¼Σ[Tr ρ_ijρ̃_ij − Tr ρ_ijLρ̃_ijL] | GS1, GS6 |
| G2 | Φ1 = Σ_{m≥2}2^m(t+(−t)^m)H_m, H_m = Σ_k(−1)^{k−m}C(k,m)P_k (H_2 = GS) | GS2 (exact) |
| G3 | T1_4 = 40/9 GS_4 + 80/27 P3 + 160/81 P4; MON_{4,d} = 40/9(x+4)GS_4 + 80(x−3)/27 P3 + (160x+9920)/81 P4, x = 4(d−1) | GS3 (exact) |
| G4 | g_GS(m) = ¼[m=2] ⇒ GS ≥ 0 on class P; GS = 0 on GHZ_m⊗product (m ≠ 2) | GS4, GS5 |
| LP4 | P* = (9/16, 7/48, 3/16, 5/48, 0) satisfies all patterns, mixedness and (proved) block/measured stars at n=4, but T1_4 = −20/81, MON_4 = −335/81, GS_4 = −1/8 | lp.out |
| LP5 | P* = (1/3, 5/24, 5/12, 0, 0, 1/24) satisfies all GS_m (blocks, any qubit purifier, measured), T1_{m<5} induction rows, patterns, mixedness at n=5, but T1_5 = −680/729, MON_5 = −6100/243 | lp.out |

## 2. NUMERICAL

| statement | evidence | file |
|---|---|---|
| GS_n ≥ 0 (rank 2) | adversarial min GS/ΣP_{k≥1}: d=2: 3e−11, 2e−9, 1e−8, 1.6e−7, 7e−6 (n=3..7); d=3: 3e−9, 3e−8, 7e−5 (n=3,4,5) | gs_adv.out |
| GS on families | GHZ±_m⊗0, all Dicke pairs, W-core, [[5,1,3]], random, n ≤ 7: min −3e−16 | gs_fam.out |
| qubit purity sequence fully convex | Δ²a_m ≥ −1e−8 for all m, n = 4, 5, 6 (rank 2), n = 4 rank 3 | conv_6_2.out, advconv.py |
| qubit GS operator gauge M_n block-positive | n = 3, 4, 5, d = 2: min ≥ −3e−16 (fails d=3, n=3: −2/3) | opcheck_gs.out |
| MON/STAR block-positive at large gauge | MON_{3,2}, MON_{3,3}, MON_{4,2} (penalty direction) | cutlp.py, cut_*.log |
| per-site split of qubit GS (GS = ½Σ_jΓ(Tr_jΨΨ†), Γ = Σ_{U odd}(−1)^{[L∈U]}\|U∖L\|p_U) fails termwise | min Γ/mass −0.29, −0.35, −0.43 (m = 3, 4, 5 factors) | gamma.py |
| top-pattern bound at n = 5 | max P_5/(P_2 + 3P_3 + 3P_4) = 1/30 at [[5,1,3]] | ratio5.py, ratio5b.py |

## 3. CONJECTURES

- **GS_n** (all n, d): Σ_{i<j}[f(ijL) − f(iL) − f(jL) + f(L)] ≥ 0 for pure Ψ on n sites ⊗ qubit L. n = 4 ⇒ T1_4, MON_4.
- (qubits only) convexity of the whole averaged purity sequence a_m of rank-2 C.
- n = 5 top-pattern inequality P_2 + 3(P_3 + P_4) ≥ 30P_5 (tight at [[5,1,3]]); its general-n form is unknown.

## 4. REFUTED (exact)

| claim | counterexample |
|---|---|
| GS for rank 3 | 1₃/3⊗Φ₃ (n=3, d=3): −1/9 |
| GS for mixed sites⊗L states (any gauge of the scalar) | f(12L)−f(1L)−f(2L)+f(L) = −1/4 at Φ⁺_{1L}⊗½; gauges A–D of GS_4 fail at rank 2 (mixgs.py) |
| block positivity of Σ_{i<j}P^a_iP^a_jF_L | φ = Φ⁺_{1L}\|0…⟩, χ = Φ⁺_{1L}\|10…⟩: −1/8 (all n ≥ 2) |
| convexity of the purity sequence for qutrits | Φ₃⊗Φ₃ (n=4): a_3−2a_2+a_1 = −4/27 |
| H_4 ≥ 0; T1_5 − (40/9)GS_5 ≥ 0 | [[5,1,3]] code plane: −5/64; −85/243 |
| operator star with m = 2 sites | Φ⁺_{1L}⊗\|0⟩: λ_max = ½ |
| (block, measured) stars ⇒ T1_4/MON_4/GS_4 | LP4 point |
| GS + stars + T1 induction (+ any purifier, damping) ⇒ T1_5/MON_5 | LP5 point |

## 5. Single remaining gap

MON_{n,d} (equivalently T1_n given T1_{n−1}) for n ≥ 4 on planes with no product vector. At n = 4 it is implied by GS_4
(one clean inequality, tight on all GHZ planes); for n ≥ 5 a new monogamy controlling the top odd pattern P_n
(extremal: [[5,1,3]]-type code planes) is needed in addition.

## Files (python3 -I, from lemma/agentMON2/)

- `olib.py` library (operator relaxations, seesaw oracle); `chk.py` → `chk.out` (all PROVED checks); `lpsummary.py` → `lp.out`.
- Operator star: `famnorm.py` (discovery test of the family bound), `t3.py`, `opcheck.py` → `opcheck_gs.out`, `bpcheck.py`.
- Gauge LPs: `cutlp.py` (MON; logs cut_3_3.log, cut_4_2.log), `cutgs.py`, `cutgs0.py` (GS; cutgs0_5_2.log).
- GS numerics: `advgs.py`, `advlin.py`, `gsnum.py` → `gs_fam.out`, `gs_adv.out`; `advconv.py` → `conv_4_3.out`, `conv_6_2.out`;
  `mixgs.py`, `gamma.py` (+ `gamchk.py`: identity GS = ½Σ_jΓ_j, err 1e−16), `ratio5.py`, `ratio5b.py`.
- LP relaxations: `blocklp.py`, `blocklp2.py`, `plp.py` … `plp5.py`, `convlp.py`, `convlp2.py`, `dual.py`, `pdual*.py`.
