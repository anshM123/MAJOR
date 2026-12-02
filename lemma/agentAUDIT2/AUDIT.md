# AUDIT2: hostile, independent audit of the AMAH₂ proof (FS, Theorem 2, Corollary 3)

## Verdict

**PROVED.** AMAH₂(t) holds for all t ∈ [0,1], all d_A, d_B ≥ 2 and all K, in the trace-norm form, and so does AH₂(t) for all d. The open items in §6 are presentation gaps only. None of them is a mathematical error.

- **Errors found in the proof chain: none.** I checked every step of agentAMAH3d Theorem 1 (FS), Theorem 2 and Corollary 3 line by line, and also the two cited dependencies, agentAMAH2 Prop. 1 (affinity in t) and agentMX Cor. 2.4 (AMAH₂(0)).
- **Identities.** Every identity the proof relies on was either proved symbolically here with sympy, or proved by hand here (written out in §2), and also checked numerically.
- **Independent numerics.** I wrote all the code below from the definitions in agentLIFT/PROOF.md §0–1. I did not import or read the authors' scripts. None of the adversarial searches found a value above roundoff (worst max LHS/RHS − 1 = +0 / ≤ 10⁻¹⁵).
- **Sharpness.** FS, the strong split form and AMAH₂(t) are all *tight* on nondegenerate sets. FS reaches equality to 10⁻¹⁶ even for families of forced rank K with fixed nonzero overlap angles. A wrong step would therefore very likely have shown up as a violation.
- **Fit to Theorem A.** The statement proved is at least as strong as what agentLIFT Theorem A needs (§5).

Run everything as `python3 -I <script>` from `lemma/agentAUDIT2/`.

| Script | What it checks |
|---|---|
| core.py | Definitions, from scratch (torch): F_A, F_B, L_S, ζ_S, E^S, D, D^A, D^B, e(t), AMAH₂(t) LHS (diagonal and trace-norm forms), the Thm 2 split form, 𝕄̂, and FS |
| adv.py | L-BFGS ratio maximiser that keeps the best finite point; fixed-overlap parametrisation |
| t0_sanity.py | D^A² + D^B² = D²; e = tE^A + tE^B + t²E^AB against ⟨H − I⟩; Bell frame at t = 2/3 gives Σ\|z\| = 10/9 and slack 2/9, matching AUDIT1 |
| t1_fs.py, t1b_fs_inspect.py | FS random checks; covariance and basis invariance of ‖𝕄̂‖₁; adversarial FS (free and fixed overlap); structure of the tight points; 0.3 instead of ¼ |
| t2_sym.py | **sympy**: (N4) entrywise with a factorising sign pattern (m = 1, 2); MX Lemma 2.3; Lemma 1.3 per-y step; μ = (τ+σ)/4 |
| t3_fs_chain.py, t3c_fs_chain_dbg.py | My own step-by-step re-implementation of the FS proof (§1.2–1.4) from general (2, d_B) data, d_B = 2..5, K ≤ 4 |
| t4_split_chain.py | Every link of Theorem 2, brute force, with random or identity plane bases at (3,3), (2,3), (3,4), (4,4) |
| t5_adv.py | Adversarial: split form, AMAH₂(t) (trace and diagonal forms, t = 0.3, 2/3, 1), AMAH₂(0); 23 seed families |
| t6_inspect.py | Structure of the tight points of the AMAH-level searches |
| t7_lem_aff.py | Lemma 1.2 (a)–(d) and the Bessel facts; affinity of Q_t/t |
| t8_fs_oo.py | FS with forced family rank, fixed overlaps, near-u₀ seeds; d_B = 3, 4, 5 |

Outputs are in the *.out files.

---

## 1. Definitions: is the statement the right one?

I re-derived the definitions from agentLIFT/PROOF.md §0–1:
- e(x,y) = ⟨xy|Ẽ|xy⟩ with Ẽ = ⊗_j((1+t)I − tF_j) − I = tL_A + tL_B + t²L_AL_B;
- z_S = t^{|S|}⟨u₀⊗v|L_S|u⊗v₀⟩;
- ‖x∧y‖² is the Gram determinant.

agentAMAH3d/agentMX/agentAMAH2 use exactly these conventions: ζ_S = z_S/t^{|S|}, Z_S[k,l] = ζ_S(u₀,u^k,v₀,v^l), and D^A² + D^B² = D². I confirmed this numerically (t0_sanity.py: 2·10⁻¹³ and 6·10⁻¹⁴) and reproduced the published Bell-frame values.

Corollary 3 proves Σ_S t^{|S|}‖Z_S‖₁ ≤ tD_UD_V + √(e₀(t)E₁(t)). Since ‖Z‖₁ ≥ Σ_k|Z_kk|, this implies the AMAH_m of agentLIFT §1, whose left side is diagonal: Σ_k Σ_S |z_S(k)|.

---

## 2. Theorem 1 (FS), line by line

**Covariance and normal form (§1.2).**
- Π(MXO, MYO′) = det M·OᵀΠ(X,Y)O′. So Z_A, E^A and D^A·D^A all scale by |det M|². I checked this by hand.
- S_β(MX₀,MX) = M S_β Mᵀ and ⟨MSMᵀ, MS′Mᵀ⟩_det = det(M)²⟨S,S′⟩_det, using Tr(P adj Q) and adj(MQMᵀ) = adj Mᵀ adj Q adj M.
- **Remark 1 (basis invariance) is correct**, and the proof's one line can be made explicit:
  - S_γ(X₀O, XO) = Σ_{b<b′}(O_{bc}O_{b′c′} − O_{b′c}O_{bc′}) S_{bb′}(X₀,X), because the summand X₀_bX_{b′}ᵀ − X₀_{b′}X_bᵀ − X_bX₀_{b′}ᵀ + X_{b′}X₀_bᵀ is antisymmetric in (b,b′).
  - So the rows (columns) of 𝕄̂ transform by the unitary Λ²O (Λ²O′).
  - Numerically, the relative error is 1.9·10⁻¹⁴ (t1_fs.py).
- The normal-form construction is valid. M is a unitary-adjusted inverse of the anchor block, O and O′ come from SVDs, and v₀ is rescaled to det Λ = 1 (every term has degree 1 in v₀). I implemented it myself: every term transforms as claimed, to 1.9·10⁻¹⁵ (t3, "nf").
- **Rank-deficient anchors.** Every term (trace norms, Frobenius norms, √(E₀E₁)) is a continuous function of the data. Anchors of rank 2 are dense. The inequality is a closed condition. So continuity is legitimate. No hidden rank assumption remains: family members are arbitrary, and the chain check includes rank-one and y = 0 members.

**Lemma 1.1.**
- (N1)–(N3): re-derived by hand, e.g. Π(U₀,V) = [[εΛY, εΛy],[0,0]] and U′ᵀ = εᵀXε. Numerically 1·10⁻¹³ relative (t3 "N13").
- (N4): **proved symbolically** (t2_sym.py), m = 1, 2.
  - Every entry of 𝕄̂ equals ±4𝒩.
  - The sign pattern factorises as d₁(ρ)d₂(β). This is what makes ‖𝕄̂‖₁ = 4‖𝒩‖₁; a non-factorising sign pattern would have broken it.
  - S_u = S_v = 0 on ⊥⊥ planes.
  - For general m the sign depends only on b, through εe_{1−b} = ±e_b, so it factorises for all m.
  - Numerically ‖𝒩‖₁ = ¼‖𝕄̂‖₁ to 3.5·10⁻¹⁵ for d_B ≤ 5.

**Lemma 1.2 (a)–(d).** Re-derived by hand:
- (a) uses Λε = εΛ⁻¹;
- (b) uses ε𝒥ε = −(adj 𝒥)ᵀ = 𝒥ᵀ;
- (c) uses εᵀf̄_i = θf_j with θ·f_iᵀεf_j = |det[f₁ f₂]|² = 1, and ⟨Λf_i, Λ⁻¹f_j⟩ = 0, ‖Λ⁻¹f_j‖² = (adj Λ²)_jj = (Λ²)_ii.

Numerically ≤ 9·10⁻¹¹ absolute at entry scale up to ~10⁴, over 2000 random (f, h, Λ) (t7).

**Lemma 1.3.**
- agentMX Lemma 2.3 is **proved symbolically** here as a polynomial identity in (Z, Z̄, H) with det H = 1 (residual 0).
- The (2, d_B) step ½‖y‖² − 2Re(η̄a₁ā₂) = ½‖Λ⁻¹JΛy‖² is also proved symbolically (residual 0).
- The cross-term substitution (ΛCΛ)₁₂ = −Σa₁ā₂, which needs W to be f-diagonal, is correct.

**§1.4, Steps 0–5.** Checked by hand, and re-implemented independently in t3 at the maximising unitaries and at random contractions. 400 families, d_B = 2..5, K ≤ 4, including near-u₀ families, y = 0 and rank-one members.
- **Step 0.** The remix Y′_k = Σ_l conj(G_lk)Y_l is the correct conjugation, since Z_A is antilinear in v. 𝒩 ↦ 𝒩·(Ḡ⊗1) is unitary. The realised value equals ‖Z_A‖₁ + ‖𝒩‖₁ to 2.8·10⁻¹⁵.
- **Step 1.** 𝒢′ = 𝒢(1⊗(1 ⊕ R⊗1_m)) is again a contraction. φ is unchanged to 1.6·10⁻¹⁴.
- **Step 2.** The split is an exact identity (3.8·10⁻¹⁶). E_k is traceless.
- **Step 3.**
  - The D-cost identity holds (8·10⁻¹⁶).
  - The D-part ≤ D^A_UD^A_V, with relative gap ≥ +0.2 on all families.
  - The budget inequality Σ‖E‖² + 2Σ‖η‖² ≤ D_V² is an *equality* for unitary 𝒢, as it must be. Its worst value, −7·10⁻¹², occurs only on near-u₀ families of size 10⁻⁶ and is cancellation roundoff.
- **Step 4.** Row bound Σ_k‖f_i†N̂_k‖² ≤ κ_i‖Λf_i‖²: worst relative −3.5·10⁻¹⁴ (roundoff). The energy part ≤ √(E₀E₁). Rows with κ_i = 0 vanish (3·10⁻²⁹).
- **Separate use of the contraction.** The contraction property of 𝒢′ is used twice, independently: for the linear functional d(·) in Step 3 and for the (i,j)-entry functional in Step 4. Each use is legitimate on its own; the proof does not need both at once.

**Adversarial FS from the definitions** (t1, t8). These use ‖Z_A‖₁ from explicit swaps and 𝕄̂ from the S_β definition, with no normal form.

| Setting | max LHS/RHS − 1 |
|---|---|
| free, (d_B, K) = (3,1), (3,2), (3,3), (4,2) | ≤ 0 (−6.7·10⁻¹⁶ worst) |
| fixed overlaps (0.3,0.6), (0.7,0.2), (0.9,0.9), (0.5,0.5), (0.1,0.95), (0.6,0.6) | ≤ 0 |
| forced family rank K, overlaps (0.3,0.6), (0,0), (0.8,0.5), (0.95,0.95), d_B = 3, 4, 5 | ≤ 0 (−3·10⁻¹⁵ … −5·10⁻³) |
| near-u₀ seeds | ≤ −6.7·10⁻¹⁶ |

- **Tightness.** FS is tight at nondegenerate points where all four terms are of order 1. For example, ‖Z_A‖₁ = 0.643, ¼‖𝕄̂‖₁ = 0.637, DD = 0.515, √(E₀E₁) = 0.765 (t1b).
- **Constant.** Replacing ¼ by 0.3 at these points violates the inequality. The constant ¼ is sharp, as claimed.

---

## 3. Theorem 2 (strong split form) and the plane decompositions

- **Plane decompositions.** L_A = Σ_α 2|ω_α⟩⟨ω_α|⊗1 and L_AB = Σ_{α,β}|ε_αε_β⟩⟨ε_αε_β|. The decompositions of Z_A, Z_B, Z_AB, D^A², E^AB hold for arbitrary unitary plane bases to 4.5·10⁻¹⁴ (t4).
- **Blocks of 𝕄̂.** σ_{(α,β)} is exactly the (β,β) block of 𝕄̂(·^α) computed in the same B-basis (2.6·10⁻¹⁵).
- **Pinching.** Σ_j‖P_jMP′_j‖₁ ≤ ‖M‖₁, because Σ_jP′_jU_j†P_j is a contraction. Gap ≥ +0.007.
- **AB block.**
  - ζ_AB = conj(w(u₀,v))·w(u,v₀) per block, so Z_AB(J) has rank one (checked to 3·10⁻¹³).
  - μ = (τ+σ)/4 is **proved symbolically** with my own w, S and T on generic 2×2 matrices.
  - The triangle and Cauchy–Schwarz steps are elementary.
- **Every link of Theorem 2** has a nonnegative gap on 100 brute-force instances (t4.out): A-side, B-side, AB, the cancellation Σ‖μ_J‖ ≤ ¼Σ(‖σ_J‖+‖τ_J‖), the split, and the final Cauchy–Schwarz. Equality occurs only on the trivial face u¹ = u₀, v¹ = v₀ at K = 1.
- **Covered geometry.** The AB bound uses all d_A(d_A−1)/2 × d_B(d_B−1)/2 plane pairs in arbitrary bases. No Schmidt or simultaneous diagonalisation is used, and no decomposability of 2-vectors. So the d ≥ 4 claim is not restricted by the d ≤ 3 facts that limited P1X.

**Adversarial split form and AMAH₂(t)** (t5_adv.py, own code, L-BFGS, 2–4 seeds per configuration). The configurations are:
- free;
- fixed overlaps (0.3,0.6), (0.7,0.2), (0.9,0.9);
- Bell anchors φ⁺/ψ⁺, with free or fixed overlap;
- equal Bell anchors;
- qutrit GHZ-type (maximally entangled vs shifted), with free or fixed overlap;
- equal GHZ;
- product anchors with overlaps 0.6/0.8, with free or fixed overlap. This is the class agentAMAH2 §4 listed as open;
- entangled anchors with fixed overlap 0.5;
- the face u¹ = u₀ (and v¹ = v₀);
- near-u₀ seeds;
- **forced family rank K** (fixed overlaps plus orthonormal perpendicular parts), with free, Bell, product-overlap, GHZ and entangled-overlap anchors.

| Statement | d | K | worst over configs: max LHS/RHS − 1 |
|---|---|---|---|
| split form (Thm 2, t = 1) | 2 | 3 | ≤ 0 (−1.1·10⁻¹⁶) |
| split form | 3 | 2 | ≤ 0 (−6.7·10⁻¹⁶) |
| split form | 3 | 3 | ≤ 0 (−4.4·10⁻¹⁶) |
| split form | 4 | 2 | ≤ 0 (−5.6·10⁻¹⁶) |
| AMAH₂(2/3), trace form | 3 | 3 | ≤ 0 (−1.4·10⁻¹⁵) |
| AMAH₂(2/3), trace form | 4 | 2 | ≤ 0 (−8.9·10⁻¹⁶) |
| AMAH₂(1), forced rank | 3 | 2 | ≤ −6.5·10⁻⁵ |
| AMAH₂(0) = strong FP1_A + FP1_B | 3 | 3 | ≤ 0 (−1.7·10⁻¹⁵) |
| AMAH₂(2/3), diagonal (agentLIFT) form | 3 | 3 | ≤ 0 (−1.9·10⁻¹⁵) |
| AMAH₂(0.3), trace form | 3 | 2 | ≤ 0 (−7.8·10⁻¹⁶) |
| AMAH₂(0), trace form | 4 | 2 | ≤ 0 (−2.9·10⁻¹⁵) |
| forced-rank configurations alone (all statements above) | 3, 4 | 2, 3 | ≤ −3.9·10⁻⁶ |

**What the tight points are** (t6). In the unconstrained and fixed-overlap searches the maximiser collapses the family to rank one (all u^k parallel). That is a K = 1 AH₂(1) tight point, with both anchors of Schmidt rank 2 and all sectors nonzero. With the family rank forced to K, the slack stays positive (≥ 4·10⁻⁶ … 10⁻¹ relative). The family structure never produces a violation.

---

## 4. Dependencies

**agentAMAH2 Prop. 1 (affinity in t).** Correct.
- Q_t/t = α²(E^A₀+E^B₀+tE^AB₀) + β²(…) − 2αβ Σ_S t^{|S|−1} Re Tr(U_SZ_S) + 2αβD_UD_V is affine in t for fixed (family, α, β, U_S). Numerically, deviation from a linear fit is 5·10⁻¹² at scale 8·10³ (t7).
- min over α, β ≥ 0 of α²e₀ + β²E₁ − 2αβc is ≥ 0 iff c ≤ √(e₀E₁).
- With unitaries U_S in place of phases, it gives the trace-norm form verbatim.
- At t = 0 the AB term drops, and what remains is exactly ‖Z_A‖₁ + ‖Z_B‖₁ ≤ D_UD_V + √((E^A₀+E^B₀)(E^A₁+E^B₁)).

**agentMX Cor. 2.4 (AMAH₂(0)).** Correct, and in fact **redundant** given FS.
- FS gives ‖Z_A‖₁ ≤ D^A_UD^A_V + √(E^A₀E^A₁) at (2, d_B), since ¼‖𝕄̂‖₁ ≥ 0.
- Pair compression (agentAMAH2 Prop. 3.2(a), re-checked in t4) extends this to all d_A.
- Cauchy–Schwarz with D^A² + D^B² = D² then gives AMAH₂(0).
- I also checked MX's own route: (R1) and (R2) are exact, Lemma 2.3 is symbolic (above), and the proof of (*) is the m = 0 case of FS Steps 0–5.
- Adversarial AMAH₂(0) at d = 3 (K = 3) and d = 4 (K = 2): no violation (table above).

---

## 5. Does it give exactly what Theorem A needs?

agentLIFT Theorem A, with m = 2 and site dimension 3, needs AMAH₂ for arbitrary anchors (u₀′, v₀′) at t = 2/3:
- for arbitrary finite families (one member per spectator word, rescaled by √ω_x);
- with the diagonal left side Σ_kΣ_{S≠∅}|z_S(k)|;
- with the cross-pair energy Σ_{k,l}.

Corollary 3 gives the trace-norm form for all K, all anchors and all t ∈ [0,1], which implies this. **The statement matches.**

---

## 6. Gaps (all presentational or minor; none affects validity)

1. **(N4) sign factorisation.** PROOF writes 𝕄̂ = D₁(4𝒩)D₂. The factorisation of the ± pattern into row and column signs is essential for ‖𝕄̂‖₁ = 4‖𝒩‖₁. The text gives it only implicitly ("εe_{1−b} = ±e_b"). It is true: proved symbolically here for m = 1, 2, and the sign depends only on b for general m. One sentence should state it.
2. **Remark 1 (basis invariance).** It is asserted in one line. The Λ²O transformation law above should be written out. It is true and numerically confirmed.
3. **Lemma 1.3 / MX Lemma 2.3.** The authors' record was "symbolic tables" plus numerics. It is now proved by sympy here as a polynomial identity (residual 0).
4. **FS Step 4, κ_i = 0.** The Cauchy–Schwarz with weights κ_i⁻¹ should say explicitly that the sum runs over κ_i > 0. Rows with κ_i = 0 vanish identically, so this is correct.
5. **Rank-deficient anchors.** The continuity argument is valid, because every term is continuous and rank-2 anchors are dense. It should say "closed condition, continuous terms".
6. **agentLIFT Theorem A typo (not in the audited chain, but on its interface).**
   - In step 4, the scaled family's energy is Σ_{x,y} ω_xω_y e_A(u_x,v_y), not √(ω_xω_y)e_A(u_x,v_y), because e is quadratic in each argument.
   - It is harmless, since ω ≤ 1 implies ω_xω_y ≤ √(ω_xω_y) ≤ 1, and the bound by e₁ still holds.
7. **Sharpness remark (FS ¼).** This is numerical only, as labelled. It is not used anywhere.

No step relies on numerics alone. No relaxation is larger than what the proof uses: the split form, FS and the pinched block bounds are each tested directly and hold, tight but not violated. Conjugations and signs are consistent: Z antilinear in v, 𝕄̂ and μ bilinear, and the remix uses Ḡ. No normality or rank assumption is hidden. No constant is fitted numerically: ¼ comes from the symbolic identities (N4) and μ = (τ+σ)/4.
