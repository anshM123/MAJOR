# AUDIT: hostile, independent audit of the AH₂ base-case proof chain (d = 3)

## Verdict

**AH₂ at d = 3 is PROVED, for every t ∈ [0,1] and in particular t = 2/3.** The open items below are presentation gaps, not mathematical ones.

- The one flagged gap was the numerically fitted constants in det β. That identity is now proved symbolically, and the constants (¼, ¼) are shown to be the only ones that work.
- I found no error in any step.
- None of my independent numerical checks, adversarial or structured, came out negative beyond roundoff (worst ≈ 10⁻¹⁵ relative).

Scope of the result:
- n = 2 sites only.
- Local dimension ≤ 3. The d = 3 proof uses two facts that hold only at d ≤ 3: every 2-vector in Λ²C³ is decomposable, and the complement of a plane is one-dimensional.
- AH₂ ⇒ H₂ by the triangle inequality. So H₂ now has a second proof that does not use SV₂/L1.

All code in this folder was written from the definitions in SUPER_PROMPT_SV.md. I did not import or reuse any of the authors' scripts. Run it as `python3 -I <script>` from this folder.

| Script | What it checks |
|---|---|
| acore.py | Definitions: swaps, Ẽ, z_S, e_a, D, and ℓ_S via explicit partial traces (operator side) |
| t1_defs.py | Ẽ expansion; polarisation (0.1); σ₁σ₂ = \|αβ\|D_UD_V for every phase; (D^A)² + (D^B)² = D²; Lemma 1.1 closed form against brute-force minimisation |
| t2_ah2adv.py | End-to-end adversarial AH₂, d = 3, from the definitions |
| t3_sym.py | **sympy proofs** of the identities that were only checked numerically |
| t4_lemmas.py | Adversarial checks of P1, W2, W2d, P1×_B, Prop 8.4, GSL′ (d = 3, arbitrary SL(2)), and phased L1 = AH₂(1) |
| t5_chain.py | Lemma 8.2 (my own Schmidt construction), the plane decompositions, every link of Theorem 2, and the two-point lemma 8.3 |
| t6_misc.py | P1 Steps 0–4 internals; Lemma 2.1 covariance of ℓ_A; L1 ingredients; adversarial L1 and SV₂ |
| t7_affine.py | Direct affinity-in-t check, and behaviour of g(t) on extremal frames for t ∈ [0.05, 1.5] |
| t8_entangled.py | AH₂ search restricted to entangled frames with fixed Schmidt spectra, so it cannot collapse to product cases |

---

## 1. Chain (1): SV₂ / L1 (agentSV/NOTES.md)

**What NOTES contains.** The text in NOTES is only an outline: "balanced factorisation; logical rotation; polarisation identity; S(xy†) ≤ ‖x‖²‖y‖² + |⟨x,y⟩|²". It is not a written proof.

**Reconstruction.** I rebuilt the proof as FHPV Theorem A at r = 2, following transfers/TRANSFERS5.md §2.2.

1. Factor C = Σᵢ xᵢyᵢ† with xᵢ†xⱼ = yᵢ†yⱼ = gᵢⱼ. Take X = UΣ^{1/2}Q and Y = VΣ^{1/2}Q.
   - Choose Q by Parker–Fillmore so that yᵢ†xᵢ = TrC/2 =: τ.
   - Write δᵢ = gᵢᵢ. Then Σδᵢ = ‖C‖_*.
2. Diagonal terms: ‖Φ(xᵢyᵢ†)‖² ≤ δᵢ² + |τ|², by the rank-one bound. Here Φ = (Tr₁, Tr₂).
3. Cross term:
   - Crossed polarisation gives ⟨Φ(x₁y₁†), Φ(x₂y₂†)⟩ = ⟨Φ(y₂y₁†), Φ(x₂x₁†)⟩. This is the swap identity ⟨t u|F₂|s v⟩ = ⟨u t|F₁|s v⟩, which follows from F₁F₂ = F.
   - Then Cauchy–Schwarz and the rank-one bound give |cross| ≤ δ₁δ₂ + |g|².
4. Combine:
   - ‖Φ(C)‖² ≤ (δ₁+δ₂)² + 2|τ|² + 2|g|².
   - ‖C‖² = δ₁² + δ₂² + 2|g|².
   - So RHS(L1) − bound = ½(δ₁ − δ₂)² ≥ 0.
5. SV₂ then follows from L1 and |TrC| ≤ ‖C‖_*, for s ≤ ½. I re-derived the algebra: the bound is (1−s)((1−s)(σ₁² + σ₂²) − 2sσ₁σ₂).

**Status: PROVED** once the steps above are written out.
- t6_misc.py checks the crossed polarisation (10⁻¹⁵) and the rank-one bound.
- Adversarial L1: max LHS/RHS = 0.9999999991, so the inequality is tight and not violated.
- Adversarial SV₂ at s = 0.2, 0.4, 0.5: minimum normalised gap ≥ +2·10⁻⁹.
- **Gap (presentation only):** NOTES should contain this written argument, not the outline.
- **Not on the AH₂ critical path:** AH₂ is proved without (1).

---

## 2. Chain (2): agentAH2/PROOF.md

**(0.1) and Lemma 1.1 (reformulation). PROVED; I re-derived both.**
- t1_defs.py confirms ℓ_S(A+λB) = |α|²E^S₀ + |β|²E^S₁ + 2Re(ᾱβλζ_S) to 10⁻¹⁵.
- It also confirms that σ₁σ₂ is phase-independent and equals |αβ|D_UD_V.
- The brute-force minimum over (|α|/|β|, three phases) matches the closed form (e₀+e₁)/2 − √(((e₀−e₁)/2)² + K²), with K = Σ|z_S| − tD_UD_V, in 24 out of 24 cases.

**Corollary 1.2 (affinity in t). PROVED.**
- For a fixed (frame, α, β, λ), the quantity ℓ_A + ℓ_B + 2σ₁σ₂ + tℓ_AB is affine in t. t7_affine.py confirms this directly from the definitions: deviation from an affine fit is 5·10⁻¹⁶.
- So g(t) = min over the parameters is concave, and g(0), g(1) ≥ 0 imply g ≥ 0 on [0,1].
- Direct check on the extremal frames:
  - g(t) ≥ 0 for t ≤ 1 and g(t) < 0 for t > 1.
  - The t > 1 failure comes from u₀ = v₀ = |00⟩, u₁ = v₁ = |11⟩. There z_AB = t², e = 0 and D_UD_V = 1, so AH₂(t) ⇔ t² ≤ t. This makes **t = 1 a sharp endpoint**, consistent with the claim.
  - Adversarial max R(t) = Σ|z|/(tDD + √(e₀e₁)): 1 + 8e−15 at t = 0.3, 1 + 4e−15 at t = 2/3, 1 + 4e−16 at t = 1, and 1.2000 at t = 1.2.

**Theorem P1 (any dimensions). PROVED.** I checked each step independently (t6_misc.py, all to ~10⁻¹⁵):
- Step 0: G_A(ψ) = (D^A_U)², and ⟨L_A⊗F_L⟩ = ℓ_A(C).
- Step 1: the marginal formulas 𝔅 = 2Σa(ρ_kl, σ_lk) and Q = a(ρ₀₀,ρ₁₁) − a(ρ₀₁,ρ₁₀).
- Step 2: the exact pair splitting Φ = Σ_{i<j}Φ₂.
- Step 4: the Takagi/Wootters decomposition. It reproduces ρ, satisfies Σ√Q(x_s) ≤ max λ ≤ √Q(ρ), and Π is rank one.
- Step 3 (pure states, d_B = 1) reduces to |TrC| ≤ ‖C‖₁. That reduction is correct.
- Adversarial P1 at (3,3), (2,3) and (3,2): max ratio = 1 ± 4·10⁻¹⁶, tight and not violated.

**Corollary 2.1 = AH₂(0). PROVED.** It is P1 at A plus P1 at B, followed by Cauchy–Schwarz, using (D^A)² + (D^B)² = D², which I verified.

---

## 3. Chain (3): agentP1X/PROOF.md

### Identities that the authors checked only numerically, now proved symbolically (t3_sym.py)

| Identity | Result |
|---|---|
| (S1) **det β:** det(XᵀEY) = ¼(⟨T_X,T_Y⟩_det + ⟨S_X,S_Y⟩_det), all of X, Y ∈ C²⊗C²⊗C² generic | Exact polynomial identity (residual 0). Solving for constants a, b in a⟨T,T⟩ + b⟨S,S⟩ gives the unique solution {a = ¼, b = ¼}. The flagged numerical caveat is **closed**. |
| (S2) ‖T_X‖² = 4(D^A_X)² at (2,2) and (2,3), and ‖S_X‖² = 4(D^B_X)² at (3,2) | Exact. Stated without proof in P1X §0, and used in Prop 8.4 and Theorem 2. |
| (S3) Lemma 4.1 (i)–(v), in normal form with s² = 1 − c² | All exact. Sign detail: ½⟨S_{X_c},S_Y⟩_det = −s(P∧U − Q∧R), and Tr CC̃ = 2s(P̄∧Ū + Q̄∧R̄). Both are harmless inside \|·\|. |
| (S4) Lemma 2.1: T ↦ det M det G · WTWᵀ, S ↦ det W det G · MSMᵀ, ⟨MSMᵀ, MS′Mᵀ⟩_det = det(M)²⟨S,S′⟩_det | Exact, for arbitrary matrices M, W, G. The ℓ_A covariance (\|det M\|² factor, W and W′ unitary) is checked numerically to 3·10⁻¹⁴ and also follows from L_A = \|ε⟩⟨ε\|⊗1. |
| (S5) Lemma 5.1(b): ‖sym PUᵀ‖² = ½(‖P‖²‖U‖² + \|⟨P,U⟩\|²), det sym PUᵀ = −¼(P∧U)², and the complex Lagrange identity | Exact. |

### Logic, checked line by line

**Lemma 3.1 (normal form).** Correct.
- Wording gap: "det(U₀ + zU₁) has discriminant = hyperdeterminant" should be stated for the homogeneous pencil det(xU₀ + yU₁). As written it misses the case where U₁ itself is rank one (a root at ∞).
- Two distinct projective roots still give two independent rank-one members, so the argument is unaffected.

**Lemma 5.1 and Theorem 1 (W2).** Correct.
- Φ_c is a maximum of real-linear functionals, so it is a seminorm. Von Neumann gives "≤", and Takagi gives equality.
- Steps (b)–(d) are exact algebra.
- Absorbing the scalar multiple of X_c into Y is legitimate.

**Lemma 7.1 and GSL′ at d = 2.** Correct.
- ⟨N,Nᵀ⟩ = ‖N_s‖² − 2|m|² ≥ −2|det N|.
- det N is SL(2)-invariant.
- The ¼ constants are now proved (S1).

**§8.1–8.2 (plane decompositions and Schmidt-adapted AB bound).** Correct.
- I built the Schmidt basis of Ξ ∈ Λ²A⊗Λ²B and the plane compressions myself (t5_chain.py, 400 instances with random SL(2) and unit-phase W_S, including near-degenerate X).
- In the Schmidt-adapted basis the off-diagonal m vanish to 6·10⁻¹⁵, and every off-diagonal block is ≥ 0.
- ℓ_AB = Σ blocks to 3·10⁻¹⁴, and |det N_J| = ¼|T_J + S_J| to 10⁻¹³.
- The ℓ_A, ℓ_B, D^A and D^B plane decompositions hold to 10⁻¹⁵.
- The common basis phase det(M)² det(W)² multiplies T_J and S_J alike, so |T_J + S_J| is well defined.

**Lemma 8.3 (two-point lemma).** Correct; I re-derived it by hand.
- The quadratic form [[4a²+2b², −2ab], [−2ab, 4b²+2a²]] has eigenvalues 2(a²+b²) and 4(a²+b²), with the minimum eigenvector at (b, a).
- I implemented the construction from the text: the constraints hold to 8·10⁻¹⁶.
- Max of (‖V₊ᵀGV₊‖ + ‖V₋ᵀGV₋‖)/‖G‖ is 1.000000000000 over 20 000 random and structured G, and also under Nelder–Mead.

**Prop 8.4 ((2,3) single-plane P1×).** Correct.
- The split ℓ_A = Σ_{±,±′} is exact. It resolves 1_B independently on the two copies with Σ K†K = conj(ΣVV†) = 1.
- Σ_± S_{X_±} = S_{X,ω} follows from Λ²-linearity.
- Adversarial check over (X, Y, ω, ω′): max ratio 1 + 2·10⁻¹⁶.

**Theorem 2 (GSL′ at d = 3).** Correct. The correction terms cancel via ½|S_J| + ½|T_J| ≥ ½|T_J + S_J|, and Cauchy–Schwarz finishes the proof.
- Every link is checked in t5_chain.py with no violation.
- Adversarial GSL′ with arbitrary (non-unitary) W_S ∈ SL(2), 30 starts: max ratio 1 − 6·10⁻¹⁶.

**GSL′ ⇒ AH₂(1).** Correct.
- X′ = X diag(α, β) and W_S = diag(λ^{−1/2}, λ^{1/2}) ∈ SL(2).
- D^A_{X′}D^A_Y + D^B_{X′}D^B_Y ≤ |αβ|D_UD_V.
- Adversarial phased-L1 = AH₂(1) at d = 3: max ratio 1 + 2·10⁻¹⁶.

**Hidden-assumption checks.**
- Normality: none. X and Y are arbitrary throughout.
- Conjugation conventions: T, S and N are holomorphic in Y, and ℓ is sesquilinear. They are consistent, as confirmed by the independent N-block identity.
- Larger relaxations: the proof proves something stronger than needed (GSL′ with arbitrary SL(2), and the separated D^A D^A + D^B D^B). That stronger statement is itself checked and holds.

---

## 4. End-to-end AH₂, d = 3, t = 2/3, from the definitions (t2_ah2adv.py, t8_entangled.py)

The objective is R = (|z_A| + |z_B| + |z_AB|)/(t‖u₀∧u₁‖‖v₀∧v₁‖ + √(e₀e₁)). Each optimum was re-evaluated with the independent numpy operator code.

**Fixed overlaps, structured seeds.**
- Overlap pairs (|⟨u₀,u₁⟩|, |⟨v₀,v₁⟩|): free, (0,0), (0.3,0.6), (0.7,0.2), (0.9,0.9), (0.5,−0.5).
- Seeds: Bell frames, GHZ₃ (two variants), 4.1, a product spectator, the alternating product frame, and random starts. Two seeds were used, about 450 L-BFGS runs in total.
- **max R − 1 = +3.8·10⁻¹⁵**, i.e. roundoff. The maximisers are product frames that reduce to the tight one-site case. AH₂ is sharp, and no violation was found.

**Entangled-only search.** Every vector has a fixed Schmidt spectrum: maximally entangled, Bell-like, (0.9, 0.4, 0.17), weak, or mixtures.
- Without constraints, the only R = 1 found is the trivial degenerate case u₁ ∥ u₀, v₁ ∥ v₀ (Cauchy–Schwarz equality).
- With D_U, D_V ≥ 0.5 enforced, max R = 0.958. Entangled frames keep strict slack.

**Documented exact values reproduced with my conventions.**
- Bell frame: Σ|z| = 10/9, slack = 2/9.
- 4.1: slack = 2/9.
- GHZ₃ frame: slack = 26/27.

---

## 5. Gaps and errors

**Errors found: none.**

**Gaps, all closed here or presentational:**

1. **det β = ¼(⟨T,T⟩ + ⟨S,S⟩).** Previously the constants were fitted numerically. **Closed**: t3_sym.py proves the identity symbolically and shows the constants are unique.
2. **‖T_X‖ = 2D^A_X (and the S version).** Previously asserted without proof. **Closed** symbolically, including at (2,3), where Prop 8.4 needs it.
3. **Lemma 4.1 (i)–(v) and the Lemma 2.1 transformation rules.** Previously checked only numerically. **Closed** symbolically. The ℓ_A part of Lemma 2.1 has a short analytic argument in the text.
4. **Lemma 3.1 wording.** Use the homogeneous pencil to cover det U₁ = 0. Cosmetic.
5. **SV₂/L1 in NOTES.md is an outline, not a proof.** The full FHPV-style r = 2 argument (§1 above) closes with remainder ½(δ₁ − δ₂)². It should be written into NOTES. It is not needed for AH₂.
6. **Scope.** The result is n = 2 and d ≤ 3 only. It does not extend to d ≥ 4, which would need a decomposable-adapted AB bound and a multi-point Lemma 8.3. It does not give AH_n for n ≥ 3. It is sharp at t = 1 and fails for t > 1.
