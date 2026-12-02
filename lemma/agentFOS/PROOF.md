# Agent FOS: proofs

What this file proves:
- **Lemma 1 (Lorentz form).** The exact value of every first-order sector g_j in Bloch/Lorentz form. Valid for all frames.
- **Lemma 2 (basis form).** The same value after the boost has been minimised in closed form. Consequence: CGSL at first order is exactly SEP with an independent pair of orthonormal bases at each site.
- **Theorem A.** FO♯ in CGSL form (u ≠ v allowed, independent SL(2) per site) for every pair of **locally unbiased** frames, i.e. a_j = a′_j = 0 at every site.
- **Proposition B.** For u = v, FO♯ implies a "refined star" inequality, and is equivalent to it given the diagonal fact (D1), which is checked numerically only.

**FO♯ for general frames with a ≠ 0 is NOT proved** (see RESULTS.md §3).

Run every check from `lemma/agentFOS/` with `python3 -I <script>`; outputs are saved as `*.out`.

## Conventions

- Sites A, B, C (j = 1, 2, 3) and a logical qubit L.
- For an orthonormal frame U = (u₀, u₁) put ψ = (u₀⊗|0⟩_L + u₁⊗|1⟩_L)/√2. This is normalised, and ρ_L = I/2.
- R^{(j)}_{μν} = ⟨ψ|σ_μ^{(j)} σ_ν^{(L)}|ψ⟩ for μ, ν = 0..3. So R_{0ν} = δ_{ν0}.
- The local Bloch vector is a_j = (R_{i0})_{i=1..3}, and the correlation matrix is T_j = (R_{ik})_{i,k=1..3}.
- τ_j = ‖T_j‖²_F and m_j = τ_j − |a_j|².
- The same objects for V are written φ, S, a′, T′, τ′, m′.
- g_j = g(P_j) as in agentT23/lib.py.
- From agentT23 Lemma 4:
  - (D^j)² = (3 + m_j − m_k − m_l)/8;
  - X² := (D^{ABC})² = (Σm − 1)/8.
- **FO♯ (CGSL form):** Σ_j g_j + 2Σ_j D^j_U D^j_V − 6 X_U X_V ≥ 0.
- η = diag(1, −1, −1, −1).

`fos.py` reproduces agentT23's g and components: errors 1·10⁻¹⁵ and 6·10⁻¹⁶ (`chk0.py`).

---

## Lemma 1 (Lorentz form; all frames)

  g_j = inf_{Λ∈SO⁺(1,3)} 𝒱_j(Λ),  𝒱_j(Λ) := Σ_μ η_μ Σ_ν (RΛᵀ)_{μν} S_{μν}.

*Proof.*
1. agentCG3 §1 gives vec(M)†P_j^Γ vec(M) = ℓ_j(UMV†) = Tr[((1−F_j)⊗F_L)(ρ̃^M⊗σ̃)]. Here the marginals are those of Σ_k u_k|k⟩, which has norm² 2, and ρ̃^M = (I⊗Mᵀ)ρ̃(I⊗Mᵀ)†. With normalised marginals this is 4·Tr[…].
2. Insert F = ½Σ_μ σ_μ⊗σ_μ on the j- and L-copies. This gives 4Tr[((1−F_j)F_L)(ρ⊗σ)] = 2Σ_ν R_{0ν}S_{0ν} − Σ_{μν}R_{μν}S_{μν} = Σ_μ η_μ Σ_ν R_{μν}S_{μν}.
3. The map ρ ↦ (I⊗A)ρ(I⊗A)† with A ∈ SL(2,ℂ) sends R ↦ RΛ_Aᵀ, and A ↦ Λ_A is onto SO⁺(1,3).
4. A phase of M does not act, so |det M| = 1 reduces to SL(2,ℂ).
5. g = inf_{|det M|=1} ℓ_j. ∎

Checks: `chk1.py` minimises 𝒱_j over Λ by BFGS and reproduces g_j on 9 random sectors to 10⁻⁶. `chk_basis.py` reproduces it to 2·10⁻¹⁵ through Lemma 2.

## Lemma 2 (basis form; orthonormal frames)

Fix q ∈ S² and O ∈ SO(3), and put p = Oq. Complete q to an orthonormal frame (q, q₁, q₂), and set p_k = Oq_k. Define:
- α_± = a ± Tq and β_± = a′ ± T′p;
- V₁ = 1 − a·a′ − (Tq)·(T′p) and V₂ = a·T′p + a′·Tq.

Then

  g_j = min_{q,O} [ √((1 − α₊·β₊)(1 − α₋·β₋)) − Σ_{k=1,2} (Tq_k)·(T′p_k) ].   (2.1)

*Proof.*
1. **KAK decomposition.** Write Λ = diag(1,R₁)·B(n, ϑ)·diag(1,R₂), with γ = cosh ϑ and s = sinh ϑ. Then Λ₀₀ = γ, Λ_{0·} = s·q with q = R₂ᵀn, Λ_{·0} = s·p with p = R₁n, and the spatial block is Γ = O + (γ−1)pqᵀ with O = R₁R₂. So p = Oq.
2. **Substitute.** Then 𝒱 = V₀ + (γ−1)V₁ − sV₂, with V₀ = 1 − a·a′ − ⟨O, T′ᵀT⟩_F.
3. **The boost is bounded.** V₁ ± V₂ = 1 − α_∓·β_∓ ≥ 0, because α_± and β_± are (twice) conditional Bloch vectors, so their lengths are ≤ 1.
4. **Minimise over the boost.** For x = γ − 1 ≥ 0, inf_x [xV₁ − √(x² + 2x)|V₂|] = √(V₁² − V₂²) − V₁. The stationary point is (x+1)² = V₁²/(V₁² − V₂²). If V₁ = |V₂|, the infimum −V₁ is approached as x → ∞.
5. **Combine.** V₀ − V₁ = −Σ_{k=1,2}(Tq_k)·(T′p_k). ∎

**Interpretation.**
- Choosing q is choosing an orthonormal basis (u₊, u₋) of span U; choosing p is choosing a basis (v₊, v₋) of span V. Rotations of O about q fix the relative phase.
- In this language:
  - α_± are the site-j Bloch vectors of u_±;
  - 1 − α₊·β₊ = 2E₊, with E₊ = ⟨u₊v₊|L_j|u₊v₊⟩;
  - Σ_⊥ terms = Re(2e^{iθ}ζ), with ζ = ⟨u₊v₋|L_j|u₋v₊⟩.
- Hence **g_j = −2 max δ_j**, the maximum taken over the bases of span U and span V at site j and the relative phase. So FO♯ in CGSL form is the same statement as FO♯ in SEP form with **independent orthonormal bases at each site**.

Check: `chk_basis.py` → `chk_basis.out`. (2.1) minimised by Nelder–Mead equals g_j; max error 1.7·10⁻¹⁵ over 12 sectors.

---

## Theorem A (FO♯ for locally unbiased frames)

**Statement.** Let U and V be orthonormal frames on (ℂ²)^{⊗3} with a_j = a′_j = 0 for j = A, B, C. Equivalently, Tr_{¬j}(Π_{span U}) = Tr_{¬j}(Π_{span V}) = I for every j. Then

  Σ_j g(P_j) ≥ −2(Σ_j D^j_U D^j_V − 3 D^{ABC}_U D^{ABC}_V).

This holds with **independent SL(2) choices in every sector**, which is the full CGSL form. u ≠ v is allowed.

**Equality cases.** GHZ, F2, F4 and F4ψ all lie in this class and are tight. The class excludes only the trivial product spectators among the known binding families: onesite is covered by agentT23 Prop. 1.

*Proof.*

**S1 (sector value).** By Lemma 1, with a = a′ = 0 and R_{0ν} = S_{0ν} = δ_{ν0}:
  𝒱_j(Λ) = Λ₀₀ − ⟨Γ, N_j⟩_F, with N_j := T′_jᵀT_j and Γ the spatial block of Λ.

**S2 (rotation + boost).** As in Lemma 2, Γ = O + (γ−1)pqᵀ with O ∈ SO(3), p and q unit vectors, and γ = Λ₀₀ ≥ 1. So
  ⟨Γ, N⟩ ≤ ⟨O, N⟩ + (γ−1)pᵀNq ≤ ‖N‖_* + (γ−1)‖N‖_op.

**S3 (per-site bound).**
- ‖T‖_op ≤ 1, because |xᵀTy| = |⟨ψ|(x·σ)_j(y·σ)_L|ψ⟩| ≤ 1. So ‖N‖_op ≤ 1.
- Hence 𝒱_j(Λ) ≥ γ − ‖N‖_* − (γ−1) = 1 − ‖N‖_*.
- Hölder gives ‖T′ᵀT‖₁ ≤ ‖T′‖₂‖T‖₂. Taking the infimum over Λ:
  g_j ≥ 1 − ‖T′_jᵀT_j‖_* ≥ 1 − √(τ_j τ′_j).   (A.1)

**S4 (components).** With a = 0 we have m_j = τ_j. Lemma 4 gives τ_j = 4(D^j_U)² − c², where c := √(1 − 4X_U²) = √((3 − Σ_jτ_j)/2).
- c is real by the proved star monogamy Σ_jτ_j ≤ 3 (agentCGSL/star.py: the 27 operators σ_b^{(j)}σ_a^{(L)} split into three anticommuting 9-families, each with Σ⟨O⟩² ≤ 1).
- τ_j ≥ 0 gives 2D^j_U ≥ c.
- The same holds for V, with c′.

**S5 (reverse Cauchy–Schwarz in 1+1 dimensions).** For 2D ≥ c ≥ 0 and 2D′ ≥ c′ ≥ 0:
  (4DD′ − cc′)² − (4D² − c²)(4D′² − c′²) = 4(Dc′ − D′c)² ≥ 0, and 4DD′ − cc′ ≥ 0.
- Hence √(τ_jτ′_j) ≤ 4D^j_U D^j_V − cc′.

**S6 (sum).** By (A.1) and S5:
  Σ_j g_j + 2Σ_jD^jD^j − 6X_UX_V ≥ 3 + 3cc′ − 2Σ_jD^j_UD^j_V − 6X_UX_V.
- Cauchy–Schwarz and Σ_j(D^j)² = 1 − X² give Σ_jD^j_UD^j_V ≤ √((1−X²)(1−X′²)) ≤ 1 − (X² + X′²)/2.
- AM–GM gives 6XX′ ≤ 3X² + 3X′².
- So the right side is ≥ 1 + 3cc′ − 2X² − 2X′².
- Since 4X² = 1 − c², this equals 3cc′ + (c² + c′²)/2 ≥ 0. ∎

**Where each step is sharp.** Equality needs:
- c = c′ = 0, i.e. Στ = Στ′ = 3 (star-tight);
- X = X′;
- the D-profiles of U and V proportional;
- ‖T′ᵀT‖_* = √(ττ′) at each site.

F2, F4 and GHZ satisfy all four.

**Checks.** `chk_A.py` → `chk_A.out`. Random locally unbiased frames are generated by minimising Σ|a_j|² (residual |a| ≤ 1.1·10⁻⁹); there are 150 pairs plus the families GHZ, F2, F4, F4ψ and GHZvs0.

| step | quantity | result |
|---|---|---|
| S3 | 𝒱(Λ) − (1 − ‖T′ᵀT‖_*), random Λ including large boosts | min +0.012 |
| S3 | g_j − (1 − √(ττ′)) | min −1·10⁻¹⁵ |
| S4 | identity error | 9·10⁻¹⁶ |
| S4 | max Στ | 3.0 |
| S5 | 4DD′ − cc′ − √(ττ′) | min −4·10⁻¹⁶ |
| S6 | S − (3cc′ + (c²+c′²)/2) | min −2·10⁻¹⁶ |
| FO♯ | excess on all pairs | min +9·10⁻¹⁶ |

A random-frame check of the scalar chain without the quantum constraints, using only star-admissible τ, is in `scal0.py`. Its minimum is 5·10⁻⁸, at τ = τ′ with Στ = 3.

---

## Proposition B (u = v: FO♯ ⇒ a refined star inequality)

For a pure state ψ of ABCL with ρ_L = I/2, take any site j and any orthonormal basis (u₀, u₁) of the frame. Define:
- C^j_k = √(1 − |α^j_k|²), the j|rest concurrence of u_k;
- t^j_⊥ = Σ_i|⟨u₀|σ_i^{(j)}|u₁⟩|².

**Identities (any basis).**
- m_j = t^j_⊥ − α^j₀·α^j₁;
- 2t^j_⊥ − α^j₀·α^j₁ − C^j₀C^j₁ = 2τ_j − 1 + ½(C^j₀ − C^j₁)².

Check: `chk_uv.py` → `chk_uv.out`; errors 1.6·10⁻¹⁵ and 3.4·10⁻¹⁵.

**Claim (PROVED implication).** If FO♯ holds for (U, U), then for every choice of basis at each site:

  **(RS)** Σ_j [ τ_j + ¼ (C^j₀ − C^j₁)² ] ≤ 3.

*Proof.*
1. By (2.1) with O = I and p = q, g_j ≤ C^j₀C^j₁ − t^j_⊥.
2. FO♯ at u = v reads Σ_jg_j ≥ Σ_jm_j − 3.
3. Combine 1 and 2 with the identities. ∎

**Converse (CONDITIONAL).** Suppose that:

  (D1) at u = v the minimum in (2.1) is attained at O = I, i.e. g(ρ,ρ) = min_q[C₊(q)C₋(q) − t_⊥(q)].

(D1) is NUMERICAL: `chk_basis.py` gives error 6·10⁻¹⁵ on 12 sectors. Given (D1), FO♯ at u = v (with arbitrary per-site SL(2)) is **equivalent** to RS.

**Status of RS.**
- RS is a strict strengthening of star monogamy. The correction ¼(C₀ − C₁)² is the boost gain, which vanishes when a_j = 0 and for the basis (u₊, u₋) of a common q.
- RS is NUMERICAL, since it follows from FO♯ at u = v (adversarial minimum −4·10⁻⁹).
- Its first-order relaxation is false. Σ_j(τ_j + |T_jᵀa_j|) reaches 3.297 > 3 (`star2.py 1`).
