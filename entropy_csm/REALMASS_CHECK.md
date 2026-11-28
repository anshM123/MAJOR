# Real-mass F-theorem check of the BBP T_M family

Script `realmass_check.py`. Outputs are in `realmass_check_output.txt` and `realmass_extra_output.txt`.

## Verdict

**Every T_M point that violated the 7/8 criterion fails the F-theorem along BBP's own real-mass flow.**
- **N_c ≥ 3 at N_f = 3N_c+2:** the other side's claim is confirmed.
- **U(2) N_f=8:** it passes their two-step daughter test, but fails the intermediate one-monopole step by ΔF = −0.38.

Every T_M point that survives the whole chain has C_T/C_T(Higgs-free) ≥ 0.915, so none of them violates the conjecture.

**The c_S/C_T counterexample candidates from SCAN_MONOPOLE.md and CANDIDATE_U2.md are withdrawn.**

## The flow, and why the F-theorem applies

The flow is T_M[N_c, N_f] → OS[N_c, N_f−1] → T₀[N_c, N_f−2] (BBP 1703.08460, end of §4.1 and §7). OS is the one-monopole theory, W = V₋.

**Step 1: one flavour gets m_Q = +t, m_Q̃ = −t.**
- In BBP's convention the effective masses are σ − m − t for Q and −σ − m + t for Q̃, which have opposite signs.
- The induced gauge CS level is ½(−1) + ½(+1) = 0, so no CS term is generated.
- The mixed gauge–R term is −(R_Q − 1) ≠ 0. It acts as an imaginary FI shift that lifts one monopole, so W → V₋.
- The axial sum Σ(m + m̃) is unchanged, consistent with U(1)_A being broken in T_M.
- Modulo the gauged baryonic U(1), this is a genuine SU(N_f)² Cartan real mass.
- BBP check that the divergent prefactors match, so the flow lands in the trivial vacuum.

**Step 2: a second flavour gets the opposite masses.** This restores U(1)_A × U(1)_T and gives T₀.

**F-theorem applicability.**
- Real masses are relevant (Δ = 2), Lorentz invariant and unitary. The Casini–Huerta F-theorem therefore requires F_UV > F_IR in the selected vacuum.
- A decoupled TQFT in the IR would only add log D ≥ 0 to F_IR.
- If the W = V₋ coupling were instead irrelevant in OS, the IR would be T₀[N_f−1]. That has larger F, because it is the unconstrained maximum: for example F(T₀[2,7]) = 12.381 > F(OS[2,7]) = 11.927.
- **So any F(T_M[N_f]) < F(OS[N_f−1]) is a robust obstruction.**

**How OS was computed.** F-maximised over R_Q together with the topological mixing η, along R[V₊] = 2.
- The mixing machinery reproduces BBP's dual for U(1) N_f=2 to 1e-10 in both F and C_T.
- The maxima are interior.
- All operators satisfy unitarity: R[V₋] ≥ 1.2 and mesons ≥ 0.7.

## Results

Columns:
- F(OS) is at N_f−1 flavours.
- F(T₀ at 1/2) and F(T₀ max) are ordinary SQCD with N_f−2 flavours, at R = 1/2 and F-maximised.
- "T_M→OS" is the one-monopole step; "T_M→T₀" is the other side's two-step daughter test.
- 7/8 ratio is C_T(T_M)/C_T(Higgs-free), from SCAN_MONOPOLE.md; violation means below 0.875.

| N_c | N_f | F(T_M) | F(OS) | F(T₀ at 1/2) | F(T₀ max) | T_M→OS | T_M→T₀ | 7/8 ratio |
|---|---|---|---|---|---|---|---|---|
| 1 | 4 | 3.630 | 2.790 | 1.838 | 1.934 | ok | ok | 1.103 |
| 1 | 5 | 4.032 | 3.664 | 2.773 | 2.838 | ok | ok | 0.915 |
| 1 | 6 | 4.238 | **4.323** | 3.630 | 3.679 | **FAIL** | ok | 0.773 |
| 2 | 5 | 8.810 | 6.627 | 3.466 | 4.722 | ok | ok | 1.224 |
| 2 | 6 | 10.255 | 8.815 | 6.161 | 6.875 | ok | ok | 1.067 |
| 2 | 7 | 11.052 | 10.522 | 8.318 | 8.817 | ok | ok | 0.932 |
| 2 | 8 | 11.545 | **11.927** | 10.255 | 10.638 | **FAIL** | ok | 0.822 |
| 2 | 9 | 11.873 | **13.120** | **12.071** | 12.381 | **FAIL** | **FAIL** | 0.732 |
| 3 | 7 | 17.894 | 14.958 | 9.011 | 11.815 | ok | ok | 1.164 |
| 3 | 8 | 19.743 | 17.984 | 13.191 | 15.032 | ok | ok | 1.044 |
| 3 | 9 | 20.931 | 20.513 | 16.636 | 18.017 | ok | ok | 0.939 |
| 3 | 10 | 21.747 | **22.692** | 19.743 | 20.849 | **FAIL** | ok | 0.849 |
| 3 | 11 | 22.334 | **24.607** | **22.651** | 23.574 | **FAIL** | **FAIL** | 0.773 |
| 3 | 12 | 22.772 | **26.314** | **25.426** | 26.218 | **FAIL** | **FAIL** | 0.709 |
| 4 | 11 | 33.629 | 33.619 | 27.726 | 30.452 | ok (margin 0.011) | ok | 0.942 |
| 4 | 12–15 | 34.79–36.90 | 36.58–43.88 | 32.05–43.71 | 34.31–45.21 | **FAIL** | FAIL from N_f = 13 | 0.866–0.693 |
| 5 | 14–18 | 50.64–54.23 | 53.59–65.82 | 47.16–66.94 | 51.02–69.35 | **FAIL** | FAIL from N_f = 15 | 0.878–0.682 |

**The other side's claim is confirmed.** At N_f = 3N_c+2, F(T_M) is below the ordinary daughter even at the trial point R = 1/2:

| N_c | F(T_M) | F(T₀ at R=1/2) |
|---|---|---|
| 3 | 22.334 | 22.651 |
| 4 | 36.352 | 39.979 |
| 5 | 53.577 | 62.245 |

For U(2) N_f=8 the two-step test passes (11.545 > 10.638), as they say. But the one-monopole step fails: 11.545 < 11.927. The OS[2,7] maximum is a genuine interior maximum (F = 11.834, 11.913, 11.927, 11.902, 11.809 at R_Q = 0.44, 0.46, 0.473, 0.49, 0.51). This is their "one-monopole test", and it is not conditional on anything beyond the F-maximisation of OS.

**Survivors of the whole chain:** (1,4), (1,5), (2,5), (2,6), (2,7), (3,7), (3,8), (3,9) and (4,11). The last passes only by 0.011. Their ratios are 0.915–1.224, all ≥ 7/8, so **none of them violates the bound.**

Empirically, the real-mass obstruction switches on at a ratio of about 0.93 or below. The obstruction removes exactly the region where the moduli-space argument would give R > 1.

## Point 3: U(2) N_f=8 — monopole coupling non-zero, or axial symmetry restored?

- **The Ising chain alone cannot tell.** Its last UV value is F = 48.60 (T_{V+ΦQQ̃} ⊕ σ). That is above both candidate endpoints, T_M at 11.545 and plain SQCD T₀[8] at 14.071, so the F-theorem allows either.
- **Relevance cannot tell either.** At T_M the monopole term is exactly marginal by construction, R = 2. Whether it is marginally relevant or irrelevant is not fixed by any argument I have. Symmetry-breaking marginal couplings are generically marginally irrelevant (Green et al.), but that argument is made at a CFT with the symmetry, and T₀ at R_Q = 5/8 is not a CFT.
- **The real-mass test does discriminate.**
  - T_M at F = 11.545 cannot flow to OS[2,7] at 11.927, so T_M with R_Q = 5/8 is inconsistent.
  - The restored-symmetry endpoint T₀[8] is fully consistent: T₀[8] (14.071) → T₀[7] (12.381) → T₀[6] (10.638).
  - So the evidence favours the other side's alternative (a): the monopole coupling flows to zero, and the IR of U(2) N_f=8 with W = V₊ + V₋ is plain SQCD.
  - That theory has C_T = 127.3, so the moduli argument gives only R ≥ 98/127.3 = 0.77. There is no violation.

## Remaining assumptions

- Standard real-mass vacuum selection (the trivial vacuum, as BBP check).
- The F-theorem for the massive deformation.
- F-maximisation picking the superconformal R-charge of OS. No accidental symmetries were found.

All of these are the standard assumptions that the counterexample claim itself relied on. Within them, **no BBP T_M point survives as a counterexample.**
