# agentMID: what the "middle" zeros and near-minimisers are

Labels: **[proved]** (argument given here), **[numerical]**, **[conjecture]**.
Inputs taken as TRUE: user_notes (all), agentS22 §2, agentLOC.
Only this directory was written. Nothing was committed. No background jobs are left running.
Scripts copied: `plib.py` (from agentPROBE, unmodified). Everything else is new.

## 0. Verdict

1. **The three n = 5 exact zeros at s = ½ are NOT outside the proved classes.** [numerical, strong]
   - At every site, the range and co-range local supports are the SAME 2-plane G_i (third local eigenvalue ≤ 6e−14 for the PV points, ≤ 5e−12 for the skew point; principal angles between ran/coran supports = 0).
   - After the local unitary ⊗U_i taking G_i → span{0,1}, each is a **qubit spin-flip operator C = A·σ_y^{⊗5}, A antisymmetric of rank 2**: ‖Sym(Cσ_y^{⊗nT})‖/‖C‖ = 1e−8, 6e−9, 8e−7, and leakage out of the qubit block is 1e−14 … 6e−12.
   - So they lie in "qubit-supported planes" (proved) up to local unitary. The two PV-seeded points also contain a product vector in ran C (product-vector theorem, also proved).
   - **PROBE's "pair flattening rank 9" is a tolerance artefact.** The pair flattening singular values are (1.0, 0.99, 0.016, 0.004, then ≤ 8e−8). The tail is √(1e−14), i.e. numerical leakage; the true rank is 4.
2. **The 62 "middle" points split as follows** [numerical, `m1.py`, `m2.py`]:

   | class | # | q_{1/2}/‖C‖² | q_{2/5}/‖C‖² |
   |---|---|---|---|
   | A: LU-qubit spin-flip zeros | 3 | ≤ 4e−12 | 0.2000 |
   | B: LU-qubit-supported planes (proved), q > 0 | 6 | 5e−7 … 0.48 | ≥ 0.200 |
   | C: product vector in ran C or ran C* (proved) | 9 | 0.10 … 0.94 | ≥ 0.281 |
   | D: near an LU-qubit spin-flip zero | 19 | 2e−6 … 0.045 | ≥ 0.200 |
   | E: other | 25 | ≥ 0.066 | ≥ 0.2525 |

   - In class D, q_{1/2}/‖C‖² ≈ (0.5–0.66)·d², where d² = leakage + spin-flip defect². Two exceptions near PV junctions have ratios 0.07 and 0.18. These are unconverged optimiser points sliding into the Λ-family below; nothing new.
   - Class E points are far from every zero, with q_{1/2} ≥ 0.066 and q_{2/5} ≥ 1.26·0.2.
3. **The zero set of q_{n,½} on rank ≤ 2 is a union of two explicit families** [proved that they are zeros; numerical that there is nothing else].
   - **(Z1) Λ-family:** LU·{A σ_y^{⊗n} : A antisymmetric, qubit-supported, rank 2}. No slice condition is needed (§1).
   - **(Z2) Isotropic-factor family:** X^{(i)} ⊗ D with q₁(X) = 0, e.g. P_G ⊗ (any rank-one D). This includes the user's spectator family and LOC's "spectator leakage" branch.
   - Random-start minimisation of q_{1/2} at n = 3 (16 starts) and n = 4 (10 starts) always reached Z1 or Z2. The one exception was an unconverged point at 6e−10 lying 8e−5 from Z1.
4. **At s = 2/5 the minimiser is product type** [numerical].
   - 23 of 24 random starts (n = 3, 4, 5) and PROBE's minimisers (n = 3–6) land on M_n = {c P_G^{(i)} ⊗ ⊗_{j≠i}|a_j⟩⟨a_j|} (dist² ≤ 1e−12).
   - The other start ended at the product saddle P_G ⊗ |a⟩⟨a| ⊗ |a⟩⟨a^⊥| (value μ_n/0.6).
   - **The minimum is Morse–Bott with relative gap exactly 4/3, for n = 2, 3, 4, 5:**
     - the Hessian kernel equals T M_n, of dimension 4n + 2;
     - the smallest nonzero eigenvalue is (4/3)μ_n (§3).
5. **"Far from product ⇒ big (absolute) slack" is FALSE** [proved, exact family]. Product-free planes at Segre distance d = 1/√2 (both ran C and ran C*) still have q/‖C‖² = (19/9)μ_n → 0 exponentially (§4). Only a *relative* (multiplicative) slack can hold.

## 1. The Λ-family is an exact zero family at s = ½ [proved]

- **Single-qubit identity.** For a 2×2 matrix X, σ_y Xᵀ σ_y = adj X = (Tr X)I − X. Hence the qubit compression of W_{1/2} is
  w(X) = X − ½(Tr X)I = ½(X − T X), with T X := σ_y Xᵀ σ_y.
  So **W_{1/2} restricted to qubits is the projector (1 − T)/2**, and q_{1/2} ≥ 0 on qubit-supported C at **any rank**.
- **Kernel.** W^{⊗n} = 2^{−n}Σ_S (−1)^{|S|}T_S, where the T_i commute and are involutions. If T_{[n]}C = εC, then T_{S^c}C = εT_SC. Pairing S with S^c, the terms cancel when ε(−1)^n = −1.
  - T_{[n]}C = −(−1)^nC ⟺ Cσ_y^{⊗nT} is antisymmetric, i.e. C = Aσ_y^{⊗n} with Aᵀ = −A.
  - Checked numerically at n = 2–5, ranks 2 and 4: q_{1/2} ≤ 2e−17 (`lam.py`).
- **Slice.** On the slice this reproduces S22 §2 (q_{1/2} = ‖C‖² − ½S₁). The slice is NOT needed for the zero.
- **Value at s = 2/5.** On random members of Λ, q_{2/5}/‖C‖² = 0.195, 0.179, 0.167 (n = 3, 4, 5). This is far above μ_n = 0.072, 0.043, 0.026.

## 2. Tangent space of the zero variety at the three zeros [numerical, `h1.py`, `h2.py`]

- **Procedure.** Project each zero exactly onto Z1: rotate, remove leakage, antisymmetrise, truncate to rank 2. Then take the Hessian of q_{1/2} on the rank-2 manifold in (X, Y) coordinates.
- **Result** (n = 5):
  - 150 zero eigenvalues, i.e. 8 gauge directions plus **142 = 2(2^{n+1} − 3) + 4n**.
  - Here 2^{n+1} − 3 = 61 is the complex dimension of decomposable 2-vectors in Λ²ℂ^{32}, and 4n = 20 counts the level-2 rotations (LU directions not in U(2)^n).
  - The C-space span of (LU tangent, qubit-sector kernel) equals ker H.
  - All leak-block zero modes are LU rotations.
  - Gap: 0.111 (PV points) and 0.199 (skew point), with ‖C‖² = 2.
- **Conclusion.** Near these points the zero set is the smooth 142-dimensional manifold LU·Λ₂, and q_{1/2} is Morse–Bott there. They are generic points of Z1, **not** junctions; LOC's degenerate junction is Z1 ∩ Z2 at P₂ ⊗ product.
- **Limits.** All of them sit in Z1, and two also contain a product vector.

## 3. s = 2/5: the product minimiser [numerical; `m4.py`, `pm.py`, `hp.py`]

- **Hessian.** Take F = q − μ_n‖C‖² at C₀ = P_G ⊗ |0^{n−1}⟩⟨0^{n−1}|, with ‖C₀‖ = 1 and the metric ‖δC‖². The spectrum divided by μ_n is rational with powers of 3 in the denominators:
  - kernel of dimension 4n + 2 = dim M_n (M_n is an LU orbit times ℂ*);
  - then **4/3** with multiplicity 4(n−1)²;
  - then 20/9, 10/3, 106/27, 4, 14/3, …

  The minimum relative gap 4/3 is the same for n = 2…5.
- **Exact soft curve.** The tilted spectator P_G ⊗ |a⟩⟨b_θ| ⊗ … gives slack/μ_n = (s/(1−s))sin²θ = (2/3)sin²θ, with d_M² = 1 − ((1+cos θ)/2)². This gives slope 4/3 at θ → 0, and the slack saturates at 2/3 when d_M² = 3/4.
- **Constrained minima** m(δ) = min{q/‖C‖² : d_M² ≥ δ} (`sd.py`, Danskin-type penalty; d_M² verified afterwards):

  | δ | n = 3: slack/μ_n | n = 4: slack/μ_n |
  |---|---|---|
  | 0.02 | 0.026 | |
  | 0.05 | 0.066 | 0.066 |
  | 0.1 | 0.133 | |
  | 0.2 | 0.251 | 0.240 |
  | 0.3 | 0.342 | |

  - **Reading the table.**
    - At n = 3 every entry lies on the tilted-spectator curve. For example, at d² = 0.2 the curve gives 0.2517 and at d² = 0.28 it gives 0.343 (`tilt.py`).
    - At n = 4 the δ = 0.2 minimum is slightly lower (0.240). So the relative slack is n-independent to 3 digits at δ ≤ 0.05 and only weakly n-dependent at δ = 0.2.
    - Spreading the tilt over k sites is worse, (1−d²)^{−4/3} − 1 as k → ∞, so the n = 4 improvement comes from some other mode.
  - **Unreliable entries.** For δ ≥ 0.5 the penalty search failed: it fell back onto M_n, or stopped at the entangled-spectator point (ratio 19/9, d² = 0.75), which is worse than the tilt curve. Those entries are not used.
  - **Absolute slack.** It is ≈ (4/3)δ·μ_n, which decays like 0.6^n.
  - **Coverage.** The constrained searches ran at n = 3 and 4 only; n = 5 and 6 did not fit the time budget. The n = 5 Hessian gap (4/3)μ₅ and the exact soft curve are n-independent, which covers the local regime.
- **Full-form product neighbourhood.**
  - Numerically q ≥ μ_n‖C‖² > 0 everywhere, so the *true* positivity neighbourhood is everything. The real question is which provable mechanism works.
  - Near M_n, q/‖C‖² − μ_n ≈ (4/3)μ_n·d_M² [numerical]. So any n-independent neighbourhood statement must be multiplicative in μ_n.

## 4. No absolute slack far from product [proved]

- **Family.** C_t = P_G ⊗ |x_t⟩⟨x_t| ⊗ |0⟩⟨0|^{⊗(n−3)}, with x_t = cos t|00⟩ + sin t|11⟩.
- **Value.** q factorises over tensor factors (W^{⊗n} is a product). Since q₂(|x⟩⟨x|) = 1 − 2s(1 − ½sin²2t) + s²,
  q(C_t)/‖C_t‖² = μ_n·[1 + s·sin²2t/(1−s)²].
  At t = π/4 and s = 2/5 this is (19/9)μ_n. Checked numerically at n = 3–6 (`fam.py`).
- **Product-freeness.** ran C_t = ran C_t* = G ⊗ x_t ⊗ |0…⟩. Every unit vector g ⊗ x_t ⊗ 0 has distance² sin²t from the Segre variety. So d(ran C) = d(ran C*) = sin t, up to 1/√2. That is far outside the 0.1937 slice radius, and outside every proved class:
  - not on the slice;
  - pair flattening rank on (2,3) is 2, but this is a removable pair only for ranks ≤ 6 or ≤ 3.

  Even so, q is exponentially small.
- **Consequence.** No inequality of the form "d(ran C), d(ran C*) ≥ r ⇒ q ≥ c(r)‖C‖²" with c(r) independent of n can hold. "Big slack far from product" holds only relative to μ_n.
- **Searches.** A Segre-constrained search at n = 3 (`sb.py`) found ratio 1.117 at d² ≈ 0.035, slightly below the family (1.15). The penalty search is unreliable at large r.

## 5. Conjectures

- **[conjecture Z½]** Every rank-≤2 zero of q_{n,½} lies in Z1 ∪ Z2: LU·Λ₂, or X^{(i)} ⊗ D with q₁(X) = 0 or with D itself a zero.
  - Support: the census at n = 3 and 4, and all 3 + 19 middle points.
  - Proving it would make s = ½ a rigidity statement: every zero is a qubit object or a tensor product.
- **[conjecture MP (multiplicative product law)]** For rank C ≤ 2 and s ≤ 2/5:
  q_{n,s}(C) ≥ (1−2s)(1−s)^{n−1}‖C‖²,
  with equality exactly on M_n, and with q/‖C‖² ≥ μ_n(1 + κ·d_M²) for some n-independent κ > 0 (numerically κ ≈ 4/3 locally, and ≥ 1.1 up to d_M² = 0.3).
  - It implies EP at s = 2/5 with margin.
  - It is self-similar: μ_n = (1−s)μ_{n−1}. A proof by induction needs a **one-site removal inequality**
    q_n(C) ≥ (1−s)·min_α q_{n−1}(C_α)
    for some rank-≤2 decomposition {C_α} with Σ‖C_α‖² = ‖C‖².
  - Since W is not PSD this cannot come from a separable decomposition of W alone. It needs the rank-2 structure jointly with one site (the "site ⊗ logical qubit" marginal of LOC §5).
  - Rank-one analogue [proved, trivial]: q(|x⟩⟨y|) = ⟨x⊗y, (I − sF)^{⊗n} x⊗y⟩ ≥ (1−s)^n.
  - At rank 2, q = Σ_S (1−s)^{n−|S|}(1+s)^{|S|} Q_S, where Q_S is the signed parity-sector weight of (a, b, c, d) = (u₁v₁, u₂v₂, u₁v₂, u₂v₁). Σ_S Q_S = ‖C‖², and only cross terms can be negative.
  - **What MP needs:** the negative part of {Q_S} must be dominated sector-by-sector after a (1−s)-discount per extra antisymmetric site. At the minimiser only Q_{{i}} = −½ is negative.

## Files

| file | contents |
|---|---|
| `midlib.py` | loaders, local supports, rotation, spin-flip test, product distances |
| `z1–z3.py` | invariants of the 3 zeros |
| `m1.py`, `m2.py` | census of the 62 middle points; logs `m1.log`, `m2.log` |
| `lam.py` | Λ-family check |
| `h1.py`, `h2.py` | Hessian at the zeros |
| `zc.py` | zero census at s = ½ |
| `m4.py`, `pm.py`, `hp.py` | s = 2/5 minimisers and Hessian |
| `sd.py`, `sb.py` | constrained slack searches |
| `fam.py` | exact product-free family |
