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

SEE_VERDICT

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

SEE_SECTION3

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
| `t_ref.py`, `t_ref_*.log`, `t_ref_a*.log`, `t_ref_*.pt` | reference optimisation (classes prod2, pray, sym, qubit, each mixed with ρ_mm) |
| `t_summary.py` | summary table |
| `t_class.py`, `t_class_*.log` | class inf/sup of c_ref |
| `t_schur.py` | check of the Khatri–Rao bound |
| `t_radius.py`, `t_radius.log` | radius scan |
| `stray_*.log` | three empty logs from a mis-launched run, moved here from the repo root |
