# agentPF: the even case of DCP through the pencil FO1 bound

Labels: **[proved]** (argument given here; the user notes and the repo's proved results are taken as TRUE), **[numerical]**, **[conjecture]**.
Only this directory was written. Nothing was committed. Background jobs were killed at the end.
Scripts copied from agentDCP (`cplib.py`, `dlib.py`, `esearch.py`, `examples.py`, `verify.py`, `exact_cex*.py`) are unmodified copies.

Notation as in DCP.md: C = s₁D₁ + s₂D₂ on the slice, ρ = s₂/s₁, h_k, g_k the k-click masses of D₁, D₂, m₁ = ⟨P₁D₁,P₁D₂⟩, 𝒫 = [[h₁,m₁],[m̄₁,g₁]], β_k = ‖B(x_k,y_k)‖², γ = D(D₁,D₂), M = DCP block. Even case: **η := −H₁ > 0**, and **κ := −H₂ = η/ρ²**.

## 0. Verdict

1. **Exact reformulation [proved].** Pencil FO1 ⟺ the single scalar inequality
   **9|m₁|² ≤ (2 − 3h₁)(2 − 3g₁) = (1 + β₁ − η)(1 + β₂ − κ)**
   ⟺ M ⪰ η·vvᵀ with v = (1, −1/ρ) ⟺ |γ + η/ρ|² ≤ (1+β₁−η)(1+β₂−κ). The diagonal conditions h₁, g₁ ≤ 2/3 always hold (rank-one endpoint).
2. **Pencil FO1 contains SC** (take X = C) [proved]. So it is at least as hard as SC itself in the even case.
3. **The weight tests do NOT suffice [proved].**
   - Every sector-diagonal PPT test (any mixture or product of weights w ∈ [−2,4], or anything else diagonal in the click sectors) is a nonnegative combination of the 2ⁿ swap-sign vertex tests w ∈ {−2,4}ⁿ (§3.1). Mixtures add nothing.
   - The user's 21-site pseudomoment passes **all** of them (exact check; min margin 5/42). It is in the even case (H₁ = −3/4) and has λ_max(𝒫) = 13/15 > 2/3.
   - The obstruction already exists at **n = 2**: the user's MATCHING item-4 object (p = 20/27, H₁ = −1/9). The full Gram + slice + vertex-test relaxation gives sup λ_max(𝒫) ≈ 0.788 (n = 2), 6/7 (n = 3), 8/9 (n = 4), 0.900 (n = 5) [numerical SDP].
   - Adding *descent* constraints from the proved rank-2 theorems (EP₂, Bharti–Gajjala–Haug, EP₃) through separable contractions still leaves **8/11** at n = 4 [numerical SDP]. So a proof needs genuine four-site tensor input, like SC itself.
4. **Extremal structure [proved family + numerical extremality].** The even-case maximisers of λ_max(𝒫) are an explicit **product family** (all four singular vectors are product vectors; §4):
   - λ_max(𝒫) = **Λ(η,κ) := (1/6)[2 + η + κ + √((η−κ)² + (1 + √(ηκ) + √((1−3η)(1−3κ)))²)]**.
   - Λ ≤ 2/3 is Cauchy–Schwarz for U = (1, √η, √(1−3η)) and V = (1, √κ, √(1−3κ)), with equality iff η = κ (ρ = 1).
   - For κ ≤ 0.3 this family reproduces every even-forced optimum of the full searches (DCP's n = 3, 4 values to 5–6 digits, and ours at n = 2, 3, 4, 5).
   - What FO1 "needs" at the extremum is an **angle triangle inequality** on the site vectors (Fubini–Study geometry of b_k, d_k). That is a tensor/geometric constraint, invisible to sector-Gram data.
   - Pencil FO1 holds on the whole family by the user's product-vector theorem.
5. **The sharp bound Λ is n = 2-specific [numerical].**
   - At n = 2, Λ(η,κ) is the exact even-case supremum: 12 gap searches give max(λ_max − Λ) ≤ 3e−7, which is penalty noise at the cap κ → 1/3.
   - At n = 3 and 4, λ_max(𝒫) ≤ Λ holds in every search with κ ≤ 0.2 (gap ≤ 0).
   - But near κ = 1/3 the bound is beaten, by +2.9e−3 (n = 3) and +5.4e−4 (n = 4), at points with β > 0 and a three-click sector (g₃ ≈ 0.005). Those points have λ_max ≈ 0.58–0.60, far below 2/3.
   - **[conjecture PF-Λ₀]** For κ ≤ κ₀ (κ₀ ≥ 0.2 numerically), λ_max(𝒫) ≤ Λ(η,κ) on the slice.
   - The coarse statement that does hold everywhere tested: **λ_max(𝒫) < 2/3 strictly whenever H₁ < 0 and ρ < 1**.
6. **Numerics [numerical].** n = 3, 4, 5, even case forced: no X in the pencil with ‖P₁X‖² > (2/3)‖X‖². The sup is 2/3, approached only as ρ → 1 or κ = −H₂ → 0. (Details in §5.)

## 1. The pencil in sector coordinates [proved]

Write X = αD₁ + βD₂, and set **τ = α − β/ρ** and **σ = β/s₂**. Then **X = τD₁ + σC**.
- Since C_K = 0 for |K| ≥ 2: **P_kX = τ·P_kD₁ for k ≥ 2**, so ‖P_kX‖² = |τ|²h_k.
- ‖X‖² = |α|² + |β|², because ⟨D₁,D₂⟩ = 0.
- ‖P₁X‖² = |α|²h₁ + |β|²g₁ + 2Re(ᾱβm₁) = (α,β)*𝒫(α,β).
- ‖P₀X‖² = ‖X‖² − ‖P₁X‖² − |τ|²Σ_{k≥2}h_k.

So **pencil FO1 ⟺ λ_max(𝒫) ≤ 2/3**, and in every pencil direction the higher sectors enter only through |τ|².

**Rank-one data.** 3h₁ = 1 − β₁ + η and 3g₁ = 1 − β₂ + κ (DCP §1.2).
- Hence 2 − 3h₁ = 1 + β₁ − η and 2 − 3g₁ = 1 + β₂ − κ.
- In the even case h₁ can exceed 1/3. But h₁ ≤ 2/3 always holds, by the identity below applied to the rank-one D₁ (whose endpoint form E(D₁) = ⟨x⊗y, ⊗(I − F/2) x⊗y⟩ is ≥ 0).
- So **pencil FO1 ⟺ 9|m₁|² ≤ (1 + β₁ − η)(1 + β₂ − κ)**.

**Link to DCP.** γ = −3m₁ − η/ρ. Writing p = √η and q = √κ (so pq = η/ρ):
- **DCP:** |γ|² ≤ (1+β₁)(1+β₂).
- **pencil FO1:** |γ + pq|² ≤ (1+β₁−p²)(1+β₂−q²), i.e. M ⪰ (p,−q)ᵀ(p,−q).
- In the even case the second implies the first (DCP Thm B).

**Endpoint identity.** For every X,
(2/3)‖X‖² − ‖P₁X‖² = (2/3)E(X) + (2/3)Σ_{|K|≥2}(1 − (−½)^{|K|})‖X_K‖², where E(X) = Σ_K(−½)^{|K|}‖X_K‖² = q_{n,1/2}(X).
- On the pencil the last sum is (2/3)|τ|²Σ_{k≥2}(1 − (−½)^k)h_k ≥ 0.
- So **pencil FO1 ⟸ EP on the pencil**.

**Corollaries [proved].** Pencil FO1 holds:
- (a) if ran C or ran C* contains a product vector. Every pencil X with αβ ≠ 0 has the same range and co-range as C, and the user's Schur-complement product theorem (SLICE_QUANTITATIVE §2) gives q_{n,1/2}(X) ≥ 0 without any slice hypothesis. If αβ = 0, X is rank one and EP is trivial.
- (b) if ran C = ran C* is spanned by two product vectors (Theorem N2), by the same argument;
- (c) if h₁ + g₁ ≤ 2/3 (DCP);
- (d) at n ≤ 3, since FO1 is known there (three-copy endpoint).

**Pencil FO1 ⇒ SC.** At (α,β) = (s₁,s₂) we get τ = 0 and X = C. So no relaxation that fails for SC can prove pencil FO1.

## 2. Where the extremum is, and what it needs

- At every numerical extremum (n = 2, 3, 4), β₁ = β₂ = 0 and the even constraint is active.
- The top eigenvector is close to (1,1)/√2, i.e. **X ≈ D₁ + D₂**, not the C direction. It has large higher sectors: |τ|² ≈ (1 − 1/ρ)²/2.
- Here FO1 reads 9|m₁|² ≤ (1−η)(1−κ). The value of |m₁| is set by the angle geometry of the site vectors (§4).

## 3. Weight tests (P) cannot certify the even case

### 3.1 The sector-diagonal PPT cone is generated by the vertex tests [proved]
- Let W = Σ_T c_T Π_T ⊗ (1−Π)_{T^c} (diagonal in click sectors). Then W^Γ = Σ_T c_T ∏_{i∈T}(F_i/3)∏_{i∉T}(1 − F_i/3).
- Its eigenvalues are indexed by ε ∈ {±1}ⁿ (sym/antisym at each site). The map c ↦ eigenvalues is the tensor power of R = [[2/3, 1/3],[4/3, −1/3]] (rows ε = +, −; columns i ∉ T, i ∈ T).
- R is invertible, so {c : W^Γ ⪰ 0} is a simplicial cone. Its extreme rays are tensor products of the per-site rays killing one row: (1,4) (w = 4) and (1,−2) (w = −2).
- So every sector-diagonal PPT operator is a nonnegative combination of ⊗(I − Π_i + w_iΠ_i) with w ∈ {−2,4}ⁿ (the swap-sign tests).
- Consequently:
  - the compressed condition (Σ_T c_T M_T)^Γ ⪰ 0 on ℂ²⊗ℂ² follows from the vertex ones;
  - **any mixture of weight vectors is no stronger than the vertex tests**;
  - for fixed ψ the test is multi-affine in w, so interior w ∈ [−2,4]ⁿ are never needed.

### 3.2 The 21-site pseudomoment passes all of them [proved, exact]
- Möbius inversion of G (Addendum 19) gives the sector data M_∅ = (2/15)P + ½Q, M_i = (13/315)P, M_ij = Q/420.
- Under the U⊗Ū twirl the vertex condition for aP + bQ is a + b ≥ 0 and 3b ≥ a.
- All 22 vertex classes (j sites at 4, 21−j at −2) pass, with minimum margin 5/42 (`pseudo_check.py`, exact fractions).
- On the pencil span{|00⟩,|11⟩}: 𝒫 = (13/15)·P|_span, so λ_max = 13/15. Also h₂ = 1/4, so H₁ = −3/4: the even case.
- **So the pseudomoment does not violate the weight tests, and those tests (with Gram positivity, the slice, rank-one positivity and the even sign) do not suffice.**

### 3.3 The full relaxation, small n [numerical SDP, `relax.py`, `relax2.py`]
**Variables** (torus-twirled and S_n-symmetrised, which is without loss of generality):
- A_k: 2×2 PSD on the pencil;
- c_k, d_k ≥ 0: the cross dyads.

**Constraints:**
- ΣA_k = I and Σc = Σd = 1;
- slice: A_k = μ_k uuᵀ with u ∝ (s₂, −s₁), for k ≥ 2;
- all vertex tests;
- H₁ ≤ 0.

| n | ρ = 1, base | ρ = 1, + descents EP₂/BGH/EP₃ | ρ = 0.5, base / +desc | ρ = 0.1, base / +desc |
|---|---|---|---|---|
| 2 | 0.788 (20/27 at X = C) | 2/3 | 0.803 / 2/3 | 0.775 / 2/3 |
| 3 | 6/7 | 2/3 | 0.803 / 2/3 | 0.775 / 2/3 |
| 4 | 8/9 | **8/11** | 0.803 / 0.726 | 0.775 / 0.723 |
| 5 | 0.900 | — | — | — |

- **Descent constraint [proved valid].** A rank-2 inequality R ⪰_{SR2} 0 on m sites (EP_m for m ≤ 3; BGH: 2w_∅ − w₁ − w₂ + ½w₁₂ ≥ 0), tensored with a separable W = ⊗(I + (w−1)Π), w ∈ {0,4}, on the other sites, gives Σ_T(∏_{i∈T∖R}w_i) f(T∩R) M_T ⪰ 0 on ℂ⁴.
  - Reason: a separable W contracts X into rank-≤2 operators on the remaining sites.
- At n = m the descents are just EP_n, so the value 2/3 there is trivial. At n = 4 they fail.
- **b₁ dependence** (ρ = 1, X = C; `logs/relax_b1.log`): the relaxation value is p₀(n) − c_n·b₁, with
  - n = 2: 20/27 − b₁;
  - n = 3: 6/7 − (9/7)b₁;
  - n = 4: 8/9 − b₁.

  It reaches 2/3 only when b₁ ≥ 2/27, 0.148 and 2/9 respectively. Mixing any physical point with b₁ > 0 into a b₁ = 0 obstruction keeps the value above 2/3, so Theorem M₀ (exact b₁ = 0) alone cannot close it. A **quantitative** M₀ (b₂ ≤ b₁ + (2/3)λ₊, MATCHING item 5) is needed.

## 4. The even-case extremal family [proved]

**Definition (n = 2; spectators |0⟩⟨1| embed it at any n).**
- Site 1: a₁ = |0⟩, a₂ = |1⟩.
- Site 2: real unit vectors at angles b₁ = 0, d₁ = θ₁, b₂ = φ, d₂ = φ + θ₂, with cos θ₁ = √(3η), cos θ₂ = −√(3κ), and φ = −(θ₂−θ₁)/2.
- x_k = a_k⊗b_k, y_k = a_k⊗d_k, and ρ = √(η/κ).
- Then Tr C = s₁cos θ₁ + s₂cos θ₂ = 0, so C is on the slice.

**Its data:**
- H₁ = −η and H₂ = −κ;
- β₁ = β₂ = 0;
- h₁ = (1+η)/3 and g₁ = (1+κ)/3;
- 3m₁ = ⟨b₂,b₁⟩⟨d₁,d₂⟩ + 2√(ηκ) = cos²((θ₂−θ₁)/2) + 2√(ηκ) = ½(1 + √(ηκ) + √((1−3η)(1−3κ))).

**Value.** λ_max(𝒫) = Λ(η,κ). This was checked against the generic sector code to 1e−6 (`exfam.py`, including an n = 3 embedding).

**Λ ≤ 2/3.**
- It is ⟺ 3m₁ ≤ √((1−η)(1−κ)).
- With U = (1, √η, √(1−3η)) and V = (1, √κ, √(1−3κ)), we have 3m₁ = ⟨U,V⟩/2 and ‖U‖²/2 = 1 − η.
- So Λ ≤ 2/3 is exactly Cauchy–Schwarz. Equality holds iff η = κ, i.e. ρ = 1. At ρ = 1 this is an SC-tight family with H < 0 for every κ ∈ (0, 1/3], extending P₂⊗|0⟩⟨1| (κ = 0).
- To first order the slack is (√κ − √η)²/2 = κ(1−ρ)²/2, in the determinant.

**Why it is extremal (the constraint FO1 needs).**
- In the family, |⟨b₁,b₂⟩⟨d₁,d₂⟩| ≤ cos²(Δ/2), with Δ = |θ₂ − θ₁|. This is the Fubini–Study triangle inequality ∠(b₁,b₂) + ∠(d₁,d₂) ≥ |∠(b₁,d₁) − ∠(b₂,d₂)|, together with the AM–GM step.
- The reduced optimisation over unit b_k, d_k ∈ ℂ^dim (dim = 2, 3, 4) returns the same value, so the real plane is optimal (`prodfam.py`).
- Sector-Gram data cannot see this angle constraint, which is why §3 fails.

## 5. Numerics [numerical]

All runs are even-forced (penalty H₂ ≤ −δ), with complex frames and final slice residual ≤ 1e−13 (relative to s₂²). Logs are in `logs/`.

| run | n | window ρ | δ | max λ_max(𝒫) | remark |
|---|---|---|---|---|---|
| esearch fo1 (console only) | 2 | [0, 0.1] / [0.4, 0.5] | 0.05 | 0.66290 / 0.66539 | = Λ; all four singular vectors exactly product |
| esearch fo1 | 3 | [0.5, 0.9] | 0.01 | 0.66666 (ρ = 0.9) | Λ(0.0081, 0.01) = 0.666658 |
| esearch fo1 | 3 | [0.9, 1] | 0.01 | 2/3 at ρ = 1 | SC-tight |
| DCP esearch fo1 | 3 | [0, 0.1], [0.1, 0.5] | 0.05 | 0.66290, 0.66539 | = Λ |
| DCP esearch | 4 | [0, 0.1], [0.3, 0.7] | 0.05 / 0.1 | 0.66290, 0.66540 | = Λ |
| gap (max λ_max − Λ), cap κ ≤ 0.332 | 2 | [0,1], [0,.3], [.3,.7], [.7,.95] | 0.01, 0.1 | gap ≤ 3e−7 (15 runs) | Λ sharp at n = 2 |
| gap, cap κ ≤ 0.332 | 3 | [0, 1], [0, 0.5] | 0.01, 0.1 | **+2.9e−3** at κ = 0.332, β ≈ (0.06, 0.03), λ_max = 0.598 | Λ not universal |
| gap, cap κ ≤ 0.2 / 0.1 | 3 | [0, 0.6] | 0.01 | gap ≤ −5e−8 (5 runs) | Λ holds |
| gap, cap κ ≤ 0.332 | 4 | [0, 1], [0, 0.7], [0.05, 0.3] | 0.01, 0.05 | +5.4e−4 at κ = 0.332 (λ_max 0.579); otherwise ≤ 1e−7 | |
| gap, cap κ ≤ 0.2 | 4 | [0, 0.6] | 0.01 | gap ≤ −5e−9 (2 runs) | Λ holds |
| esearch fo1, seed ABS §1 | 4 | [0, 1] | 0.02 | 2/3 at ρ = 1 (H₂ = −0.174) | SC-tight, even |
| esearch fo1, random | 5 | [0, 0.5] | 0.05 | 0.66204 at ρ = 0.037 (local; Λ there = 0.66240) | no violation |
| esearch fo1, seed skew n5 | 5 | [0, 1] | 0.02 | 2/3 at ρ = 1 (H₂ = −0.223) | SC-tight, even |

**Summary of §5.**
- No pencil direction ever exceeded 2/3 (n = 2, 3, 4, 5). With ρ < 1 every value was strictly below 2/3.
- The value 2/3 is reached only at ρ = 1, by SC-tight even-case points (ABS §1, skew, and the §4 family at η = κ).
- Every extremum had β₁ = β₂ = 0 and an active even constraint.
- n = 5 is thin: 2 runs of about 50 CPU-minutes each, on a shared machine.

## Files
- `relax.py`, `relax2.py`: the SDP relaxation, with optional descent constraints and a b₁ floor. Logs: `logs/relax_rho.log`, `logs/relax_b1.log`.
- `pseudo_check.py`: exact vertex-test check of the 21-site pseudomoment.
- `exfam.py`: the explicit extremal family against the generic sector code. `prodfam.py`: optimisation over the reduced family.
- `validate.py`: checks every relaxation constraint (vertex PT tests and descents) on physical slice points and random rank-2 operators. All hold to roundoff, and the extremal family saturates a vertex test.
- `esearch2.py`: esearch with mode `gap` (env KCAP caps κ) (max λ_max(𝒫) − Λ). `inspt.py`: sector and local-spectrum inspection of saved points.
- `esearch.py` and the other copied libraries are unmodified.
