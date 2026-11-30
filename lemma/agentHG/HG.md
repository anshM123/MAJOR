# agentHG: Theorem G around a reference (the "hybrid Theorem G")

Labels: **[proved]** (argument given here), **[numerical]** (float computation), **[conjecture]**.
s = 2/5 throughout unless stated. Inputs taken as TRUE: user_notes/*.md, in particular Theorem G, Lemma S, PAR and Q_m ∈ SEP.
Only this directory was written. Nothing was committed. No background jobs were left running.

Conventions:
- P is the range plane, with an orthonormal frame b₁, b₂. C = Σ_a |b_a⟩⟨w̄_a| and w = (w₁; w₂) ∈ ℂ² ⊗ H, where H = (ℂ³)^{⊗n}.
- q(C) = w†G_P w and ‖C‖² = ‖w‖², with G_P[(a,k),(b,l)] = Σ_{r,r'} b̄_a[r] W^{⊗n}[(r,k),(r',l)] b_b[r'].
- "q ≥ 0 for every co-range" means G_P ⪰ 0. Write m(P) := λ_min(G_P).
- `hglib.Gmat` was checked against `plib.q` to machine precision.

---

## 0. Verdict (short)

- **(a) [proved].** Theorem H (§1) is Theorem G around ANY reference ρ⁰ in the convex set 𝓡 of "frame states":
  - Statement: λ_min(G_P) ≥ λ_min(Φ(ρ⁰)) − min{d_J, d₁}.
  - Here d_J = Σ_{J≠∅} s^{|J|}‖Tr_{J^c}(ρ_P − ρ⁰)‖ is Theorem G's distance, now with a sharper block norm, and d₁ = ‖ρ_P − ρ⁰‖₁.
  - Theorem G is the case ρ⁰ = I₂ ⊗ I/3ⁿ.
- **Reference margins** (§2):
  - every reference has c_ref ≤ (13/15)ⁿ, with equality only for Theorem G's reference [proved];
  - product and product-ray references: c_ref ≤ 0.6ⁿ [proved]; product planes: c_ref ≥ (1−2s)^k(1−s)^{n−k} by a Khatri–Rao/Schur-product argument [proved], with inf μ_n = 0.2·0.6^{n−1} at k = 1;
  - qubit references: c_ref ≤ 0.8ⁿ [proved];
  - symmetric references: the proved margin from Lemma S is only 0 at s = 2/5, but numerically the margins reach 0.47 at n = 2 and 0.60 at n = 3, close to the ceiling (13/15)ⁿ.
- **(b) [numerical].** Of the 62 PROBE "middle" points, **55 are certified** (positive slack with the structural distances d_J or d₁), using product-ray or qubit references on the range or the co-range.
  - BUT the "middle" census is mostly a tolerance artefact. **53/62 lie within 1e−3 (in weight) of a proved class:** qubit-supported, or containing a product vector, on the range or the co-range.
  - **All three "exact q_{1/2} zeros with no removable pair" are qubit-supported on BOTH sides,** with site eigenvalue λ₃ ≤ 5e−14. They are in the proved qubit class. PROBE's "pair rank 9 / local rank 3" came from its 1e−8 singular-value tolerance.
  - Of the 9 points farther than 1e−3 from every class, 5 are certified, all at distance 1–2e−3. **The 3 points at distance ≥ 1e−2 (b1_n4, loc_tf_5_onex_0.3_9, one loc_v2_4) are NOT certified.** Their d_J-distance to the best reference is 0.2–0.8, against c_ref ≈ 0.08–0.2.
  - Every certification is "near a proved class". **No point that is O(1)-far from all proved classes is certified.**
- **(c) [proved].** Any set certified by one reference satisfies ‖R_i(P) − R_i(ρ⁰)‖ ≤ c_ref/s ≤ 2.5(13/15)ⁿ for every site i (2.5·0.6ⁿ for product references).
  - So the perturbative radius shrinks EXPONENTIALLY. The numerical radii (§4.2) shrink like μ_n around the product minimiser, while the true margin there does not drop at all.
  - **The method cannot cover a fixed-size neighbourhood.** It certifies exponentially thin tubes around the proved classes, plus the Theorem G region, which is useful only for n ≳ 20.
  - It is a tool for points that are numerically near a proved class, not a route to the exceptional planes.

---

## 1. The criterion

### 1.1 G is linear in a "frame state" [proved]

**Frame state.** Put ψ_P = Σ_a e_a ⊗ b_a ∈ ℂ² ⊗ H and ρ_P = |ψ_P⟩⟨ψ_P|. Then Tr_H ρ_P = I₂.

**Reference set.** Let 𝓡 := {ρ ⪰ 0 on ℂ² ⊗ H : Tr_H ρ = I₂}.
- 𝓡 is convex: it is the set of Choi matrices of channels ℂ² → H.
- Its pure elements are exactly the ρ_P.
- It also contains mixed elements, e.g. ρ_mm := I₂ ⊗ I/3ⁿ.

**The map Φ.** Define the linear map Φ(X)[(a,k),(b,l)] := Σ_{r,r'} X[(b,r'),(a,r)] W^{⊗n}[(r,k),(r',l)]. Then:
- **G_P = Φ(ρ_P).**
- Expanding W^{⊗n} = Σ_J (−s)^{|J|} |Ω_J⟩⟨Ω_J| ⊗ I_{J^c} gives

  Φ(X) = Σ_J (−s)^{|J|} (Tr_{J^c} X)^T ⊗ I_{J^c}.

  Here the partial trace is over the range sites J^c, and the full transpose acts on (frame ⊗ sites J).
- The J = ∅ term is (Tr_H X)^T ⊗ I. For ρ ∈ 𝓡 it equals I.
- For ρ = ρ_P, the 2×2 block matrix Tr_{J^c}ρ_P = [R_J^{ab}]_{ab} collects exactly Theorem G's reductions R_J^{ab} = Tr_{J^c}|b_a⟩⟨b_b|.

### 1.2 Lemma 1: two norm bounds on Φ [proved]

For every X on ℂ² ⊗ H:
- **(i)** ‖Φ(X)‖ ≤ ‖Tr_H X‖ + Σ_{J≠∅} s^{|J|} ‖Tr_{J^c} X‖_∞. This follows termwise from the expansion, since ‖Y ⊗ I‖ = ‖Y‖.
- **(ii)** ‖Φ(X)‖ ≤ ‖W^{⊗n}‖·‖X‖₁ = ‖X‖₁, valid for s ≤ 2/3.

Proof of (ii):
- Φ(|α⟩⟨β|) = (B_β† ⊗ I) W^{⊗n} (B_α ⊗ I), where B_γ := Σ_a |γ_a⟩⟨a|. Also ‖B_γ‖ ≤ ‖B_γ‖_F = ‖γ‖.
- Apply this to the SVD of X.
- The eigenvalues of W are 1 (eight times) and 1 − 3s. So ‖W^{⊗n}‖ = 1 for s ≤ 2/3.

### 1.3 Theorem H: Theorem G around a reference [proved]

Let ρ⁰ ∈ 𝓡, put c_ref := λ_min(Φ(ρ⁰)), and define for a plane P
- d_J(P, ρ⁰) := Σ_{J≠∅} s^{|J|} ‖Tr_{J^c}(ρ_P − ρ⁰)‖_∞;
- d₁(P, ρ⁰) := ‖ρ_P − ρ⁰‖₁.

Then

  **m(P) = λ_min(G_P) ≥ c_ref − min{d_J, d₁}.**

So c_ref > min{d_J, d₁} implies q(C) ≥ (c_ref − min{d_J, d₁})‖C‖² for EVERY co-range of P.

Proof:
- G_P = Φ(ρ⁰) + Φ(ρ_P − ρ⁰), and the J = ∅ term vanishes because Tr_H ρ_P = Tr_H ρ⁰ = I₂.
- Weyl's inequality gives the bound, with Lemma 1 controlling ‖Φ(ρ_P − ρ⁰)‖.

By adjoints (q(C) = q(C†)), the same holds with the co-range plane in place of the range plane.

Special cases:
- **ρ⁰ = ρ_mm.** Φ(ρ_mm) = (1 − s/3)ⁿ I and ‖Tr_{J^c}(ρ_P − ρ_mm)‖ = ‖[R_J^{ab} − δ_{ab}I/3^{|J|}]‖ ≤ 2ε_J. This recovers **Theorem G** [proved], and the 2×2 block norm is sharper than 2·max_ab. Example: a random plane at n = 4 has block-norm slack −0.43, against −0.66 with the factor 2.
- **ρ⁰ = ρ_{P₀}** for a plane P₀ in a proved class: this is the "plane reference". The frame alignment u ∈ U(2) is part of the choice: ψ₀ → (u ⊗ I)ψ₀.
- **ρ⁰ = tρ_{P₀} + (1−t)ρ_mm:** mixtures. Then Φ(ρ⁰) = tG_{P₀} + (1−t)(13/15)ⁿ I. The numerics in §3 optimise over t as well.

The "ideal" version replaces min{d_J, d₁} by the exact ‖Φ(ρ_P − ρ⁰)‖. This is NOT a structural bound, since computing it costs as much as computing m(P). It is reported only as a ceiling: no norm-based perturbative criterion around ρ⁰ can do better.

---

## 2. Reference margins c_ref (task a)

### 2.1 Universal ceiling [proved]

For every ρ⁰ ∈ 𝓡, **c_ref ≤ Tr Φ(ρ⁰)/(2·3ⁿ) = (1 − s/3)ⁿ = (13/15)ⁿ**.
- The trace: Tr Φ(X) = Σ_J (−s)^{|J|} 3^{n−|J|} Tr X = 2(3 − s)ⁿ.
- Equality holds iff Φ(ρ⁰) ∝ I, e.g. at ρ_mm.
- **Theorem G's reference is therefore the unique best-margin reference.** Every structured reference has a strictly smaller margin.

### 2.2 Product-vector planes, P₀ = span{x, y} with x = ⊗x_i and y = ⊗y_i [proved]

Let k be the number of sites where x_i and y_i are linearly independent. Then

  **(1−2s)^k (1−s)^{n−k} ≤ c(P₀) ≤ (1−s)ⁿ.**

Proof of the lower bound (Schur / Khatri–Rao):
- In the non-orthonormal frame (x, y), the compressed operator is G̃ = R₁ ⊛ … ⊛ R_n. Here ⊛ is the block-Hadamard product over the frame index and a tensor product over sites, and R_i[(a,k),(b,l)] = ⟨a_i|b_i⟩δ_{kl} − s ā_i[k] b_i[l].
- Per site, R_i ⪰ c_iΓ_i ⊗ I with Γ_i = [⟨a_i|b_i⟩]:
  - c_i = 1 − 2s if x_i and y_i are independent (orthonormalise, then R = I − s|ω⟩⟨ω| with ‖ω‖² = 2);
  - c_i = 1 − s if they are parallel.
- Block-Hadamard products of PSD matrices are PSD, being principal compressions of tensor products. Hence A ⊛ A' − cc'(Γ ⊛ Γ') ⊗ I = (A − cΓ⊗I) ⊛ A' + c(Γ⊗I) ⊛ (A' − c'Γ'⊗I) ⪰ 0.
- Therefore G̃ ⪰ Πc_i·Γ ⊗ I, i.e. G_P ⪰ Πc_i·I.

Proof of the upper bound: compress G to e₁ ⊗ H. There G₁₁ = ⊗_i(I − s|x̄_i⟩⟨x̄_i|), whose λ_min is (1−s)ⁿ.

Further facts:
- **Equality at k = 1** gives the product minimiser value **μ_n = 0.2·0.6^{n−1}**. A k = 1 plane is LU-equivalent to span{|0⟩,|1⟩} ⊗ |0^{n−1}⟩.
- x_i ⊥ y_i at every site gives c = (1−s)ⁿ − sⁿ exactly [proved: a 2×2 block, with all other eigenvalues ≥ (1−s)^{n−1}].
- The lower bound was checked on 180 random product planes, n = 2..4 (`t_schur.py`) [numerical]. It is tight at k = 1; for k ≥ 2 the ratio is ≥ 3.7.
- Class inf = μ_n, attained at k = 1 [conjecture; numerically the global rank-2 minimum]. Class sup: 0.200 (n = 2), 0.179 (n = 3) [numerical, `t_class_*.log`].

### 2.3 Product-ray class (P₀ ∋ x = ⊗x_i)

**Upper bound [proved]:** c ≤ (1−s)ⁿ, by the same compression as in §2.2.

**Exact c_ref [proved, standard Schur complement]:** with frame (x, y⊥),

  c_ref = sup{c < (1−s)ⁿ : G_yy − c − G_yx (G_xx − c)^{−1} G_xy ⪰ 0}.
- G_xx = ⊗(I − s|x̄_i⟩⟨x̄_i|) is diagonal in a product basis adapted to x.
- So (G_xx − c)^{−1} is explicit: it equals (Π_{i∈S}(1−s) − c)^{−1} on the pattern S of sites where the basis vector is x̄_i.

**Lower bound:** Wu–Zou's switched Schur complement plus complete copositivity gives only c_ref ≥ 0.

**Numerics [numerical]:** class inf μ_n (it contains the minimiser); class sup 0.304 (n = 2), 0.205 (n = 3).

### 2.4 Symmetric class (P₀ ⊆ (⊗U_i) Sym^n)

**Lower bound [proved, from Lemma S]:**
- c(P₀) ≥ λ_min of Q_n restricted to Sym^n ⊗ H, which is ≥ 0 for n ∉ {1, 3}.
- The "bonus" bound gives (1 − 5s/2)ⁿ = 0 at s = 2/5.
- So **the proved symmetric margin at s = 2/5 is 0**: Q₂ has the bosonic zero γ_{2,1} = 0, and Lemma S supplies no positive uniform margin.

**Rank-2 planes do better [numerical]:** inf over symmetric 2-planes is 0.200 (n = 2) and 0.152 (n = 3), attained at span{x^{⊗n}, y^{⊗n}} with x ⊥ y, where c = (1−s)ⁿ − sⁿ.

**Sup [numerical]:** 0.466 (n = 2), 0.599 (n = 3). This is close to the ceiling (13/15)ⁿ (0.751 and 0.651): symmetric references are the structured references with the largest margins.

**Upper bound [proved]:** c ≤ (13/15)ⁿ, and c ≤ (1−s)ⁿ if P₀ ∋ x^{⊗n}.

### 2.5 Qubit-supported class (P₀ ⊆ ⊗V_i with dim V_i = 2)

**Upper bound [proved]:** c ≤ (1 − s/2)ⁿ = 0.8ⁿ.
- Compress the co-range to ⊗V̄_i. Per site, the co-range trace of W over V̄ is 2I − sP_V.
- So the compression has trace 2(2−s)ⁿ on a space of dimension 2·2ⁿ.

**Numerics [numerical]:** inf μ_n (the minimiser is qubit-supported); sup 0.200 at n = 2, 3.

### 2.6 Table: c_ref at s = 2/5

| class | proved lower bound | numerical inf (n = 2, 3) | numerical sup (n = 2, 3) | proved upper bound |
|---|---|---|---|---|
| ρ_mm (Theorem G) | (13/15)ⁿ (exact) | — | — | (13/15)ⁿ |
| product planes | (1−2s)^k(1−s)^{n−k} | μ_n (k = 1) | 0.200, 0.179 | (1−s)ⁿ |
| product ray | 0 (Wu–Zou) | μ_n | 0.304, 0.205 | (1−s)ⁿ |
| symmetric | 0 (Lemma S; Q₃ has a negative mode, rank-2 gives 17/375) | 0.200, 0.152 | 0.466, 0.599 | (13/15)ⁿ |
| qubit | (proved ≥ 0; margin not supplied) | μ_n | 0.200, 0.200 | 0.8ⁿ |

---

## 3. Numerical test on stored minimisers and the "middle" (task b)

### 3.1 Data and method

**Test points:**
- the t1 minimisers (n = 3, 4, 5; the n = 6 minimiser has m = μ₆ = 0.01555 and was not re-optimised; §4.2 uses the exact product minimiser);
- the 62 PROBE "middle" points (n = 4: 46, n = 5: 16), selected exactly as in `agentPROBE/t3.py`. The loader is copied in `load_pts.py`.

**Per point (`t_ref.py`)**, for each class (prod2 = two product vectors, pray = product ray, sym = (⊗U_i)Sym^n, qubit = ⊗V_i):
- Maximise c_ref − d_J over class members and the mixing weight t of ρ⁰ = tρ_{P₀} + (1−t)ρ_mm.
- Use Adam, initialised at:
  - best product approximations (prod2, pray);
  - the local-unitary-optimised symmetric projection (sym);
  - the top-2 local eigenspaces (qubit).
- Do this for the range plane and, via q(C) = q(C†), for the co-range plane.
- At the optimum, d₁ and the ideal exact-norm slack are also recorded.
- Local unitaries and GL filters are covered implicitly: every class is LU-invariant (prod2, pray and qubit are even GL-invariant), so optimising over class members includes them.
- Logs: `t_ref_[abc]*.log` (range side; early runs also optimised d₁) and `t_ref_adj*.log` (co-range side). The table is in `t_final.log`.

**True margins m(P) (`t_margin.log`):**
- all positive;
- middle points: 0.05–0.35 at n = 4 and 0.026–0.21 at n = 5;
- λ_max(G) ≈ 1 for almost all, i.e. far from "typical" spectra.

**Distance to the classes (`t_struct2.log`, `t_prodov.log`, `t_classify.log`):**
- qubit leakage := max_i λ₃(site-i reduction of the plane projector / 2);
- product defect := 1 − max over product x of ‖P x‖²;
- both measured on range and co-range. "distcls" is the minimum of the four.
- `t_pairsym.log`: for the 9 far points, the numerically rank-6 pair supports are NOT local-unitary images of Sym² (residual ≈ 4–5). So no hidden removable symmetric pair exists.

### 3.2 Results [numerical]

| group | certified (best of d_J, d₁) | certified by d₁ alone |
|---|---|---|
| minimisers n = 3, 4, 5 | 3/3 (themselves product planes; c_ref = μ_n) | 3/3 |
| near-class middle (distcls ≤ 1e−3), n = 4 | 38/39 | 34/39 |
| near-class middle, n = 5 | 12/14 | 3/14 |
| far middle (distcls > 1e−3), n = 4 | 4/7 | 0/7 |
| far middle, n = 5 | 1/2 | 0/2 |

**Which references win:**
- The winning references are ALWAYS product-ray or qubit, with t ≈ 1 (pure plane references).
- Symmetric references have the largest c_ref (up to 0.6), but they are never best: their d_J to every test point is ≥ 0.8.
- Mixing in ρ_mm never helps by more than noise at n ≤ 5.

**The uncertified far points:**

| point | distcls | m(P) | best c_ref | d_J |
|---|---|---|---|---|
| b1_n4_r0.03 | 0.2 | 0.19 | 0.20 | 0.53 |
| loc_tf_5_onex_0.3_9 | 0.1 | 0.10 | 0.08 | 0.77 |
| loc_v2_4 (#1) | 2e−2 | 0.08 | 0.08 | 0.20 |
| loc_v2_4 (#2) | 2e−3 | 0.08 | 0.08 | 0.10 |

**The certified "far" points** all have distcls ≈ 1–2e−3 and d_J = 0.04–0.08.

**Ideal exact-norm slack.** It is positive at every point. This is uninformative: it only reflects m(P) > 0 and a spectrum of G inside [0, 2c_ref + …]. Evaluating it costs as much as m(P) itself.

**Answer to (b).** Middle points ARE certified, but only those that are numerically adjacent to a proved class. Most of the PROBE middle is such points. **No point at class distance ≥ 1e−2 is certified.**

### 3.3 Correction to PROBE §3 [numerical]

**The three q_{1/2}-zero points** (middle_qhalf_zeros_n5.pt) have range AND co-range site spectra (λ₁, λ₂, λ₃) ≈ (1.5, 0.5, ≤ 5e−14).
- So they are qubit-supported on both sides, which is a proved class.
- Their pair-flattening "rank 9" was counted with relative tolerance 1e−8 on singular values ~1e−7.

**More generally,** 53/62 middle points have qubit leakage or product defect < 1e−3 on some side. The genuinely exceptional set is the 9 far points, and the 3 with distcls ≥ 1e−2 are the cleanest representatives:
- DCP b1_n4_r0.03_13_0;
- TFP loc_tf_5_onex_0.3_9 (the point with m = 0.1036);
- TFP loc_v2_4_onex_0.1_3 (the point with m = 0.0836).

---

## 4. The radius shrinks exponentially (task c)

### 4.1 Proposition (thin certified sets) [proved]

Let R_i(P) := Tr_{i^c} ρ_P. This is the 6×6 frame–site-i reduction; it is the J = {i} block of Theorem G.

**Claim.** If Theorem H certifies P from ρ⁰ (via d_J or via d₁), then for every site i

  ‖R_i(P) − R_i(ρ⁰)‖_∞ ≤ c_ref / s ≤ (13/15)ⁿ / s = 2.5·(13/15)ⁿ.

Proof:
- d_J contains the term s‖Tr_{i^c}(ρ_P − ρ⁰)‖.
- d₁ ≥ ‖Tr_{i^c}(ρ_P − ρ⁰)‖₁ ≥ ‖Tr_{i^c}(ρ_P − ρ⁰)‖_∞, and s < 1.
- Then use §2.1.

For the classes, the bound c_ref/s sharpens to:
- 2.5·0.6ⁿ for product and product-ray references;
- 2.5·0.8ⁿ for qubit references.

So the set certified by ONE reference has width ≤ 5(13/15)ⁿ in each pseudo-metric ‖R_i(P) − R_i(P')‖.

**Consequence: exponential shrinkage.** Along any path P_δ on which some R_i moves at speed ≥ κ, the certified length is ≤ 2c_ref/(sκ).
- Local filters, or rotating one frame vector out of the plane, give κ = O(1).
- Hence the radius shrinks at least like (13/15)ⁿ, and like 0.6ⁿ around product references.
- In the method's own metric d_J the radius equals c_ref, so it is a "fixed fraction" of the margin. But the margin itself is exponentially small, while the d_J-distances of the actual test points stay O(1) (§3).

**Verdict.** The hybrid criterion certifies exponentially thin tubes around each proved class, plus the Theorem G (typical) region, which is nonempty only for n ≳ 20. **It cannot cover a fixed-size neighbourhood of anything.**

### 4.2 Numerics around the product minimiser [numerical] (`t_radius.py`, `t_radius.log`)

Setup:
- P₀ = span{|0⟩, |1⟩} ⊗ |0^{n−1}⟩, with c_ref = μ_n.
- Path P_δ = span{b₁, cos δ·b₂ + sin δ·e}, where e ⊥ P₀ is either random, W-type (one excitation spread over sites 2..n) or level-2 (site 2 excited to |2⟩).

Largest certified angle δ*:

| n | μ_n | d₁ | d_J (random) | d_J (W-type) | d_J (level-2) |
|---|---|---|---|---|---|
| 3 | 0.0720 | 2.5e−2 | 8.9e−2 | 5.6e−2 | 7.1e−2 |
| 4 | 0.0432 | 1.4e−2 | 4.0e−2 | 2.2e−2 | 3.2e−2 |
| 5 | 0.0259 | 8.9e−3 | 2.5e−2 | 8.9e−3 | 1.4e−2 |
| 6 | 0.0156 | 5.0e−3 | 1.4e−2 | 3.6e−3 | 6.3e−3 |

Observations:
- **d₁:** δ* = μ_n/(2√2) exactly [proved: ‖ρ_δ − ρ₀‖₁ = 2√(4 − (1 + cos δ)²)].
- **d_J:** δ* shrinks by a factor ≈ 0.4–0.6 per added site.
- Along all these paths the TRUE margin never drops: m(P_δ) ≥ μ_n on the grid. The failure is the method's, not the truth's.
- The alignment-free spectral lower bound on the ideal ‖Φ(ρ_P − ρ⁰)‖ caps the ideal radius at 0.16–0.40 for n = 3..6 (coarse grid). Even the ideal ceiling is not a fixed size relative to the margin, since it is driven by O(1) eigenvalue motion of G against an exponentially small c_ref.

---

## 5. The removal route (hybrid steps 1–2)

**Not applicable to the middle [proved, by definition].**
- Exact separable removal needs a range block in a removable sector: symmetric of size ∉ {1, 3}, PAR, or a Young column.
- A plane with robust pair-flattening rank 9 (tail beyond rank 6 bounded away from 0, §3) has no such block in any local basis.
- Theorem G must hold for all co-ranges, so co-range-side removal does not feed into it. (Co-range structure is used instead via q(C) = q(C†), see §3.)

**Where it does apply,** the residuals are rank ≤ 2 on n − |B| sites. Theorem H then still has c_ref ≤ (13/15)^{n−|B|}, so removal improves the constants but not the exponential radius.

---

## Files

| file | contents |
|---|---|
| `hglib.py` | G_P, Löwdin frames, d_J, d₁, block-norm Theorem G slack, symmetric basis |
| `plib.py` | copy of agentPROBE/plib.py |
| `load_pts.py` | copy of the PROBE t3 loader, plus the minimiser and middle selection |
| `t_margin.py` / `.log` / `.pt` | m(P) for all test points |
| `t_struct.py` / `.log` / `.pt` | qubit leakage and pair-flattening tails |
| `t_prodov.py` / `.log` / `.pt` | 1 − max_x‖P x‖² over product x (range and co-range) |
| `t_ref.py`, `t_ref_[abc]?.log`, `t_ref_adj?.log`, `t_ref_*.pt` | reference optimisation (classes prod2, pray, sym, qubit, each mixed with ρ_mm; range side and co-range side) |
| `t_struct2.py`, `t_classify.py` / `.log` / `.pt` | distances to the classes, both sides |
| `t_pairsym.py` / `.log` | test for hidden removable symmetric pairs |
| `t_final.py` / `.log` | final table |
| `t_summary.py` | interim summary (superseded by `t_final.py`) |
| `t_class.py`, `t_class_*.log` | class inf/sup of c_ref |
| `t_schur.py` | check of the Khatri–Rao bound |
| `t_radius.py`, `t_radius.log` | radius scan |
| `stray_*.log` | three empty logs from a mis-launched run, moved here from the repo root |
