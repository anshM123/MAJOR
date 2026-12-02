# agentEXT RESULTS: extremal reduction for T1 and AH_tw

Labels: **PROVED** (full proof in PROOF.md, checked by `chk_ext.py` → `chk_ext.out`), **NUMERICAL**, **CONJECTURE**,
**REFUTED** (exact counterexample). Run every script as `python3 -I <script> args` inside `lemma/agentEXT/`. Converged
points are saved in `pts/`.

## Headline

| # | Statement | Status |
|---|---|---|
| 1 | **Theorem R.** For all n ≥ 3 and d ≥ 2, the T1 ratio r = −Q/√(SS′) has singular boundary = {a frame vector is a product}. There limsup r ≤ 2/3 (sharp), while sup r ≥ 7/9. So max r is attained at interior critical points, T1_n ⟺ max r ≤ 1, and **T1_n ⟸ T1_{<n} ∧ GM_n**. | **PROVED** (PROOF §1) |
| 2 | **GM_n**: some global maximiser of r has a product vector in its span or a common spectator. | **NUMERICAL** (d = 2, n ≤ 7; d = 3, n ≤ 5): every maximiser found is GHZ_m ⊗ product |
| 3 | GHZ_m ⊗ product and **every Dicke pair (D_k, D_l)** are exact critical points of r. The Dicke pairs are outside P ∪ SPEC. | **PROVED** (symmetric criticality, PROOF §2) |
| 4 | "Every critical point of r with r > 0 lies in P ∪ SPEC" | **REFUTED**: (W₃, W̄₃), r = 3/4 |
| 5 | "Local-SLOCC stationarity + local-SLOCC second-order conditions force the class" | **REFUTED** (numerically exact): Dicke pairs are SLOCC-maximal saddles |
| 6 | Every non-class critical point found is a saddle, and its unstable directions (after a kick) lead to class-P maxima. | **NUMERICAL** |
| 7 | Qubit orbit formula Φ1(gCg†) = Φ1_{n−1}(Tr_j[(g†g⊗1)C]) + det(g†g)Δ_j(C), and the singlet form of Φ1. | **PROVED** |
| 8 | "Every local maximum of the AH_tw ratio lies in anchored ∪ product-cut" | **REFUTED** at n = 2 (Bell family, R′ = 5/6, d = 2, 3) |
| 9 | Every near-tight AH_tw frame found (R′ → 1) is anchored. | **NUMERICAL** (n = 2, 3, 4) |

## 1. PROVED steps: `chk_ext.py` → `chk_ext.out`

| tag | content | numerical check |
|---|---|---|
| W1 | Σ_T c1Π_T = ⊗(−t + (1+t)F) − (1+t)F_[n] + t, and the Â weights | err 1.8e−15 |
| THIN | W(ππ†) = diag g(\|E(x)\|) ⪰ 0 | err 1.3e−15 |
| GROW | exact quartic S(cπ + εa); s(a) = 2Σ\|a_x\|²h(\|E(x)\|) ≥ 40/9; min_{m≥2} h = 20/9, min_{m≥2} g = 10/27 | err 1.5e−15 |
| V1 | W(ww†)π = κπ for w ∈ V_1(π) | 3e−16 |
| ONE | one-site forms X, A, B; leading-order lemma −X − 2√(AB) ≤ t√(s s) | numerical sup 0.6666666666 = t, attained by spectator data |
| SPEC1 | r ≡ t on (one-site core) ⊗ (arbitrary spectator) frames | 1e−15 |
| CLAIMF | \|⟨a\|W(π′π′†)\|π⟩\| ≤ K(\|c₁\|η + η²), and Q ≥ kη² | ratio ≤ 0.60 at scales 10⁻¹…10⁻³ |
| SC | \|grad r\| at GHZ_m ⊗ 0 (n = 3..6; LU-rotated; d = 3) and all Dicke pairs (n = 3..6) | ≤ 4.3e−15 |
| SC | (W₃, W̄₃): S = S′ = 40/27, Q = −10/9, r = 3/4; max_π‖Pπ‖² = 3/4; no spectator | exact to 1e−12 |
| ORB | qubit orbit formula; Δ_j(gCg†) = \|det g\|²Δ_j(C) | 1e−15, 2e−14 |
| AFORM | Φ1 = Σ_{\|S\|≥2}(−1)^{\|S\|}((1+t)^{\|S\|} − 1 − t)Tr(C_SC̃_S) for qubits | 4e−16 |

**Boundary values** (`bl_test.py` → `bl_test.out`): sup r over frames at distance ε from the boundary point.

| (n, d) | (π, W-type), ε = 10⁻¹ | ε = 10⁻² | ε = 10⁻³ | one-site frame |
|---|---|---|---|---|
| (3, 2) | 0.183 | 0.0186 | 0.0019 | 0.66667 at every ε |
| (4, 2) | 0.203 | 0.0209 | 0.0021 | 0.66667 at every ε |
| (3, 3) | 0.183 | 0.0186 | 0.0017 | 0.66667 at every ε |

This agrees with Proposition 1.6: limsup ≤ 0 in case (b) and limsup = t in case (c).

## 2. T1: local / global maxima of r (`crit_t1.py n d max N seed` → `max_n*_d*.out`)

L-BFGS + BFGS polish from random frames. "class P" means ε = min_{u∈span}⟨uu|Â|uu⟩ = 0 and the alternating
product-overlap equals 1.

| n, d | starts | endpoints | value | class | r_GHZ |
|---|---|---|---|---|---|
| 3, 2 | 6 | all GHZ₃ | 7/9 = 0.777778 | P | 7/9 |
| 3, 3 | 40 | all GHZ₃ (qubit embedding) | 7/9 | P | |
| 4, 2 | 40 | all GHZ₃ ⊗ \|0⟩ | 7/9 | P (spectator 1) | GHZ₄ = 3/4 is a saddle |
| 4, 3 | 25 | all GHZ₃ ⊗ \|0⟩ | 7/9 | P | |
| 5, 2 | 40 | all GHZ₅ | 259/285 = 0.908772 | P | |
| 5, 3 | 10 | all GHZ₅ | 0.908772 | P | |
| 6, 2 | 25 | all GHZ₆ | 63/68 = 0.926471 | P | |
| 7, 2 | 13 | all GHZ₇ | 55/57 = 0.964912 | P | |

- No run ended at a point outside class P.
- Max r = max_m r_GHZ(m) < 1 in every case. This agrees with agentSHD's GHZ-extremality conjecture.

**Morse indices of the class-P critical points** (ascent directions; `hess` computations in `slocc_dirs.out`):

| point | n = 3 | n = 4 | n = 5 |
|---|---|---|---|
| GHZ₃ ⊗ 0 | local max | local max | local max (non-global) |
| GHZ₄ ⊗ 0 | — | saddle, 8 ascent directions | saddle, 10 ascent directions |
| GHZ₅ | — | — | local max |

## 3. T1: critical points of every index

### Levenberg–Marquardt search (runs at n = 4 and at d = 3 were stopped early for time; mostly non-convergent) for zeros of grad r (`newton_t1.py`; outputs `nt_n3_d2.out`, `nt_n4_d2*.out`, `nt_n3_d3.out`)

**n = 3, d = 2.** 32 starts, of which 19 converged to |grad| < 1e−12:
- 11 at GHZ₃ (r = 7/9, local max, P);
- 7 on the (W₃, W̄₃) orbit (r = 3/4, index 2, **OUT**);
- 1 at r = −0.2884 (index 8, OUT; trivial value, Q > 0).

There are **no other critical points with r > 0**.

Critical points with r ≤ 0, outside the classes, have a trivial value. One was found earlier in crit0 mode: two GHZ-class
vectors, r = −1/3, with a plane of max product overlap 1/2.

**n = 4, d = 2.** A non-symmetric saddle:
- r = **0.7510095718**, index 2, |grad| = 8e−14;
- single-site spectra (0.392, 0.608) at three sites and (0.497, 0.503) at the fourth;
- max product overlap 0.99963, so **OUT**;
- file `pts/nt_n4_d2_s1_0.npy`.

### Dicke pairs (`dicke_crit.py` → `dicke_crit.out`; `dicke_big.py` → `dicke_big.out`)

All Dicke pairs are exact critical points (PROVED). Those with r > 0 and 1 ≤ k < l ≤ n−1 are OUT (PROVED). Values and
ascent indices:

| n | pair | r | ascent directions |
|---|---|---|---|
| 3 | (D₁, D₂) | 3/4 | 2 |
| 4 | (D₁, D₂) | 0.694365 | 5 |
| 4 | (D₂, D₃) | 0.694365 | 5 |
| 5 | (D₁, D₂) | 0.678401 | 6 |
| 5 | (D₂, D₃) | 22/27 | 2 |
| 5 | (D₁, D₄) | 0.143519 | 42 |
| 6 | (D₂, D₃) | 0.810372 | |
| 7 | (D₃, D₄) | 0.859915 | |
| 8 | (D₄, D₅) | 0.864676 | |
| 9 | (D₄, D₅) | 0.890756 | |

The best Dicke value always stays below max_m r_GHZ(m):

| n | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|
| max_m r_GHZ(m) | 0.778 | 0.778 | 0.909 | 0.926 | 0.965 | 0.976 | 0.987 |

### Unstable manifolds (`unstable.py` → `unstable.out`, `unstable2.py` → `unstable2.out`)

Perturb along each ascent eigenvector, then ascend:

| start | where the ascent ends |
|---|---|
| (D₁, D₂), n = 3 | GHZ₃ (P) in all 4 runs |
| (D₂, D₃), n = 5 | GHZ₅ (P) in all 4 runs |
| saddle 0.751010, n = 4 | GHZ₃ ⊗ 0 (P) in all 4 runs |
| (D₁, D₂), n = 4 | the symmetric ascents stop at further OUT saddles, then kicks reach GHZ₃ ⊗ 0 (P) in 6/6 |

The OUT saddles met from (D₁, D₂) at n = 4 are r = 0.7508974970 (index 3) and r = 0.6947284766 (index 4).

### SLOCC directions (`slocc_dirs.py` → `slocc_dirs.out`, `slocc_finite.py` → `slocc_finite.out`)

Hessian of r restricted to δU = (Σ_jX_j)U, X_j ∈ gl(2):

| point | full-Hessian top eigenvalue | SLOCC-restricted top eigenvalue |
|---|---|---|
| (D₁, D₂), n = 3 | +0.25 | **0** |
| (D₁, D₂), n = 4 | +0.52 | **0** |
| (D₂, D₃), n = 4 | +0.52 | **0** |
| (D₁, D₂), n = 5 | +1.38 | **0** |
| (D₂, D₃), n = 5 | +0.60 | **0** |
| (D₁, D₄), n = 5 | +8.14 | **0** |
| (D₃, D₄), n = 5 | +1.38 | **0** |
| GHZ₄, n = 4, 5 | | +0.054 (8 SLOCC ascent directions) |

Finite SLOCC moves (120 random g, scales 0.02–0.6) at the Dicke pairs:

| point | best change in r | orbit local max from g = 1 |
|---|---|---|
| (D₁, D₂), n = 3 | −5.6e−4 | +6e−16 |
| (D₁, D₂), n = 4 | −3.9e−4 | +1e−15 |
| (D₂, D₃), n = 5 | −1.0e−3 | −2e−7 |
| (D₁, D₂), n = 5 | −2.8e−4 | −1e−10 |
| (D₂, D₃), n = 6 | −4.3e−4 | −2e−5 |
| (D₃, D₄), n = 6 | −9.5e−4 | −5e−7 |

So the Dicke pairs are **local maxima of r on their local-SLOCC orbit, but saddles of r**.

### The normalisation N = Φ1/(TrC)² is degenerate (`orbit_t1.py` → `orbit_t1.out`)

Minimising N over the local GL(d)ⁿ-orbit of random rank-2 C (n = 3, 4 at d = 2; n = 3 at d = 3) always drives some g_j
singular (cond 10⁷–10¹²). The limit is a one-site frame with N = 0. So "orbit infimum at the boundary" is automatic for
N, and says nothing.

## 4. AH_tw (`crit_ah2.py` → `ah2_n*_d*.out`; `ah_hess.py` → `ah_hess.out`)

The basis form R′ = |z|/(tB_t + √(ab)) was maximised from random starts.

| n, d | endpoints |
|---|---|
| 2, 2 | 13 at **R′ = 5/6 exactly, OUT** (a = b = 2/3, \|z\| = 10/9, B_t = 1; ε(U,V) ∈ [0.005, 0.51]); 7 at R′ → 1, ANCH |
| 2, 3 | 12 at R′ = 5/6, OUT; 3 at R′ → 1, ANCH |
| 3, 2 | 30 runs (two seeds): 23 at R′ = 106/121 = 0.876033 (the GHZ₃ frame, U = V, ANCH), 7 at R′ → 1 (ANCH); **no OUT and no CUT** |
| 3, 3 | 10 runs, all ANCH (0.876033 or → 1) |
| 4, 2 | 5 runs, all at R′ = 0.924092 (GHZ₄ frame, ANCH) |

- **Hessian at the 5/6 points (`ah_hess.out`, 12 points):** max eigenvalue ≤ 1e−8, no positive eigenvalue, and a large
  null space (20 / 28 zero eigenvalues: gauge plus a flat family). So these are (degenerate) **local maxima outside
  anchored ∪ cut**.
- The value 5/6 is the Bell frame u₀ = v₁ = φ⁺, u₁ = v₀ = ψ⁺ of agentSV NOTES.
- AH₂ is PROVED elsewhere, so this refutes only the local-maximum version of the structure approach for AH.
- Near-tight frames (R′ > 0.999) were always ANCH, with span U ≈ span V. This agrees with the agentOVR equality manifold.

A first attempt with the g-form R = −g(A)/(2tB_t) (`crit_ah.py`, `ah_n3_d2.out`) converges badly, because g is
non-smooth. Its endpoints were all ANCH with R ≥ 0.98.

## 5. What remains

- **T1:** GM_n alone (Theorem R). Any proof of GM_n must use non-local ascent directions:
  - first-order conditions do not suffice: Dicke pairs and further OUT saddles are critical;
  - local-SLOCC second-order conditions do not suffice: Dicke pairs are SLOCC-maximal.
- **AH_tw:** the tight set {R′ = 1} must lie in anchored ∪ product-cut. Its local-maximum strengthening is false.

## Files

- `ext.py`: library (cross-purity tensors, T1 and AH_tw functionals, class tests).
- `chk_ext.py`, `chk_ext.out`: proof checks.
- `crit_t1.py` (max / crit modes), `newton_t1.py`, `neb_t1.py` (mountain-pass; aborted for time, `neb_g3swap_n4.out`
  partial): T1 searches.
- `dicke_crit.py`, `dicke_big.py`: Dicke-pair critical points.
- `slocc_dirs.py`, `slocc_finite.py`: SLOCC analysis.
- `unstable.py`, `unstable2.py`: unstable-manifold runs.
- `bl_test.py`: boundary values.
- `orbit_t1.py`: the N normalisation.
- `crit_ah.py`, `crit_ah2.py`, `ah_hess.py`: AH_tw.
- `pts/`: converged points (.npy, small).
