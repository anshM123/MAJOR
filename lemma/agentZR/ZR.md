# Agent ZR: the zero route on real balanced projectors at odd N

Brief: attack the reformulation "EP_n ⟺ every rank-two zero of q_n is a critical point; it follows from any
classification showing the zeros have codimension two; with the real-balanced reduction it suffices to treat real
balanced rank-two projectors at odd N".

Nothing here is committed. The user's repo was read, not modified. Labels:
- **[repo]**: already in the repo or the notes, with a citation.
- **[proved]**: a complete argument is written here.
- **[exact]**: an identity checked numerically to machine precision.
- **[numerical]**: floating-point optimisation. "No zero found" means no zero was found.
- **[conjectured]**.

Notation: q_N = q_N(½, ·); Φ_N = (id − ½Tr(·)I)^{⊗N}; X₂ = operators of rank exactly two.

- **Strongly balanced:** every vector of ran Π (complex combinations included) has one-copy marginals I/3. For a
  real orthonormal basis x, y this means ρ_x = ρ_y = I/3 and ρ_xy = Tr_{other} xyᵀ = 0 at every copy. This is the
  notion in `real-balanced-reduction/` (Theorem B: "whole image balanced") and in Prop 19.
- **Weakly balanced:** only Tr_{other} Π = (2/3)I at every copy.
- 𝔅_N is the set of real strongly balanced rank-two projectors on N copies.

---

## 0. Verdict

1. **On the balanced class the zero route collapses to "there are no zeros" [proved, §3.1].** Every weakly (hence every
   strongly) balanced projector is thick at every copy, and it stays thick under any perturbation of Frobenius size
   < 1/3. So no zero in the balanced class is thin, or a limit of thin zeros. Prop 23 ("thin zeros are enough"), the
   𝓑_J classification and Prop V4 (Hessian splitting at thin zeros) all say nothing on 𝔅_N. Restricted to 𝔅_N,
   "every zero is thin" means exactly "q_N has no zero on 𝔅_N" (NZ_B_N).
2. **Correct forms of the combination [proved, §3.2–3.5].**
   - (a) NZ_B_N for infinitely many odd N implies EP_n for every n. Failures propagate upward (N → N + 2).
   - (b) EP for every n ⟺ for every odd N and every t ∈ (1/3, ½), q_N(t, ·) has no zero on 𝔅_N. This is an exact
     equivalence, with no criticality condition.
   - (c) EP for every n ⟺ for every odd N, every zero of q_N among real PSD rank-two operators with strongly balanced
     range is critical in X₂. It suffices that every such zero has equal eigenvalues.
   - (d) **Caution.** The literal combination "every zero in 𝔅_N is critical ⇒ positivity on 𝔅_N" is **not**
     established. The proof of Prop 20(b) leaves the projector class, and on 𝔅_N a sign change can happen at a
     critical zero (the x³ phenomenon).
   - (e) Real projectors without balance work as in Prop 23. If, for infinitely many odd N, every zero of q_N on real
     rank-two projectors is thin, then EP holds for every n.
3. **At N = 3, 5, 7 there is nothing to find on the balanced class.** The repo's Prop 19 (exact) gives q_3 = 3/2,
   q_5 ≥ 5/8 and q_7 ≥ 1239/5344 on strongly balanced projectors, so NZ_B_N holds for N ≤ 8 with explicit margins.
   The first N at which a balanced zero is not excluded is N = 9, which is exactly where the enumerator LP fails.
4. **Numerics [numerical, §5].**
   - Real projectors at N = 3, 5, 7: 32 random-start zeros, every one thin at some copy and X₂-critical (Φ(P)P = 0
     to 1e−8).
   - Thickness-constrained minima scale linearly with the thickness θ₀: q_min ≈ c_N θ₀, with c_3 ≈ 1.0 and c_5
     between 0.26 and 0.35. No thick zero was found.
   - Balanced minima: strong 3/2 (N = 3, exactly), 0.6316 (N = 5; the exact minimum is 5/8), 0.3927 (N = 7).
     Weak 1/2 (N = 3), 0.2874 (N = 5), 0.1701 (N = 7). Strong at N = 9, cyclically invariant search: 0.3106 (2 starts, 400 iterations per stage, not converged).
   - **No non-thin zero was found anywhere.**
5. **The single remaining inequality (§6).** Strict positivity on the balanced class:

       (RI_N)  q_N(Π) > 0 for every Π ∈ 𝔅_N, i.e.  Σ_{j odd ≥ 3} 5^{−j} B_j(Π) < 1 + Σ_{j even ≥ 2} 5^{−j} B_j(Π),

   with B_j = ½ Σ_{wt E = j} ‖ΠEΠ‖_F² (Weyl operators E).
   - RI_N for infinitely many odd N implies EP for every n.
   - RI_N for N ≤ 8 is the repo's Prop 19.
   - N = 9 is open, and no two-replica (enumerator) argument can settle it.
   - Equivalently: the same strict inequality at every t < ½ (with 5^{−j} replaced by τ^j, τ = t/(3 − t)) for all
     odd N is exactly EP for every n.

So the zero route adds no leverage on the reduced class beyond replacing "≥ 0" by "> 0". Its genuine content lives
on the full X₂ at fixed n, where thin zeros exist (NT_n, ZC_n). The real-balanced reduction cannot be used there,
because it changes n and destroys thinness. The two tools do not combine into a stronger statement.

---

## 1. What the notes already rule out or establish (do not re-derive)

**Equivalences and sufficient conditions** (`support-and-projector-notes/NOTES.md`, Section 8, l. 1010–1204):
- **Prop 20 (l. 1021).** EP_n ⟺ Z_n has codimension ≥ 2 in X₂ ⟺ every zero is critical (CΦ(C)* = 0 = Φ(C)*C).
  The "⇐" of (b) uses the rank-one line C + sD, which leaves any restricted class.
- **Cor 21 (l. 1080).** ZC_n (every zero lies in some 𝓑_J) ⇒ EP_n, by a dimension count.
- **Prop 23 (l. 1117).** NT_n (every zero is thin) ⇒ EP_n, with no assumption on fewer copies.
- **Cor 25 (l. 1240).** If every zero has σ₁ = σ₂, then EP_n. That set has codimension 3.
- **Prop 22 (l. 1088).** On the Werner line, the critical-point system for 0 < t < ½ excludes failure, and (TLM_n) is
  the local form.

**Known zeros and their classification:**
- **𝓑_J = R_I ⊗ VKV*** (l. 1049). It contains:
  - the signed GHZ zero (l. 1675);
  - the Kramers pairs P_u + P_{Θu} for odd n (spin-flip wedges, Prop 15; WORKING_NOTES l. 49–51);
  - P_Q ⊗ |a⟩⟨b| (Prop 17);
  - P₂ ⊗ (nilpotent) and the Wu–Zou C2 type (WORKING_NOTES l. 49).
- **Converse inside the qubit sector.** Every zero whose range or co-range lies in a product of local qubit planes is
  in 𝓑_J (an audit, l. 1056–1072).
- **Two copies.** Every zero is in 𝓑_J (Tomar [T2], l. 1076).
- **Census for n ≤ 6** (l. 1184): 100/100 zeros of 𝓑_J form, all with σ₁ = σ₂.
- **Opposite-sign catalogue at n = 5** (WORKING_NOTES l. 5443): two lifted classes, both thin.
- **Agent H's 𝒱_ij** (H.md l. 137): thin (isotropic factors live in real planes).
- **Agent K's zero pair (a, ia)** (K.md l. 21): thin at the isotropic copy.
- **"Non-thin" zeros** in WORKING_NOTES l. 1500 and l. 3118 are "not thin at every copy". They are still thin at one
  copy.

**Local structure at zeros (all at thin zeros):**
- Prop 15 (PSD second variation at wedges).
- Thm 16 (Morse–Bott at GHZ and generic local-qubit planes; m(L) ≤ 2σ(L)).
- Prop 17 (second variation at projector-core zeros ⟺ EP_k).
- The GHZ Hessian, Morse–Bott for every n (l. 1675).
- **agentV Prop V4** (V.md l. 153): at a thin local minimum with P₀ = Q₀, H = H(∥) + H(⊥) with H(⊥) ≥ 0.
- **V3** (l. 141): at a negative critical point every compression strictly raises r.
- `compression-notes` Remark "first zeros" (l. 134).

**Reductions:**
- Prop 4/4′ (projectors, odd N, rate 8·2^{−(N−k)}).
- Thm 14/14′/14″ (balanced).
- `real-balanced-reduction/`: Theorem R (realification, l. 26), Theorem B_sync (l. 141), the target Corollary (l. 63)
  and the t-Corollary (l. 109).
- "A vanishing error is enough" (l. 161).
- β_N → 0 by padding with g₂ (l. 174).

**Bounds on balanced projectors:**
- **Prop 19 (l. 690)** (exact): q_3 = 3/2, q_4 ≥ 11/12, q_5 ≥ 5/8, q_6 ≥ 9/16, q_7 ≥ 1239/5344, q_8 ≥ 6487/45408.
- At N = 9 the enumerator LP has the negative optimum −5515759/22425216. Extra purity does not rescue it (l. 997).
- The bound at N = 5 is attained by subspaces of [[5,1,3]]₃ (l. 711).
- The dual form q = 2(5/6)^N Σ_j (−1/5)^j B_j (l. 670).

**No margin uniform in n** (l. 1136). Thick operators come exponentially close to zero.

**Failed tools that would otherwise be natural here** (`OBSTRUCTIONS.md`):
- Two-replica and enumerator certificates fail on real balanced projectors (l. 693–706).
- Zero-free complex disks fail even on strongly balanced real projectors (l. 289–303).
- The facet obstruction (l. 260).
- Fixed-degree sums of squares fail modulo balance (l. 707).

---

## 2. The exact equivalence, stated precisely

**Ambient space.** X₂ is the set of operators of rank exactly two on (ℂ³)^{⊗n}. It is a connected real manifold of
dimension 8·3^n − 8 (one GL × GL orbit). Rank-one operators have q_n ≥ 2^{−n}‖·‖², so every nonzero zero of rank ≤ 2
lies in X₂.

**Zero set.** Z_n = {C ∈ X₂ : q_n(C) = 0}, a closed real-semialgebraic subset of X₂.

**Codimension.** Z_n is a finite union of smooth submanifolds. "Codimension ≥ 2" means each of them has dimension
≤ dim X₂ − 2. It is used only through: X₂ \ Z_n is path connected, because generic paths miss sets of codimension
≥ 2.

**Critical point.** C = AB* is critical on X₂ iff Φ_n(C)B = 0 and Φ_n(C)*A = 0, i.e. CΦ_n(C)* = 0 = Φ_n(C)*C.

**Prop 20 [repo].** EP_n ⟺ codim Z_n ≥ 2 ⟺ every point of Z_n is critical. Both are statements at one fixed n, on
all of X₂.

**What is classified [repo].**
- The zeros in 𝓑_J. The dimension of 𝓑_J is at most 4·3^i + 4·2^j + 4j − 10 < dim X₂ − 2.
- Every zero with range or co-range in a product of local qubit planes.
- All zeros at n = 2.

The census and the catalogues (§1) find nothing else for n ≤ 6.

**Prop ZR0 (criticality of real projectors; proved).** Let P be a real rank-two projector with basis X.
- Since Φ_n is real and self-adjoint, q_n(A + iB) = q_n(A) + q_n(B) for real A, B. So the imaginary directions never
  enter the first variation.
- P is critical in X₂ iff Φ_n(P)X = 0. This splits into two conditions:
  - Grassmannian criticality: (I − P)Φ_n(P)X = 0.
  - Vanishing of the 2 × 2 block XᵀΦ_n(P)X.
- At a zero of the projector problem the trace of the block is q_n(P) = 0. The traceless part of the block is the
  derivative along the PSD lines P + s·yyᵀ.

**Exact identity (operator-valued dual form) [exact, `check_dual_block.py`].** For every plane V and every N,

    P_V Φ_N(Π) P_V = (5/6)^N Σ_E (−1/5)^{wt E} (ΠEΠ)(ΠEΠ)*      (sum over the 9^N Weyl operators E).

*Proof.* ⟨z|(Tr_J Π ⊗ I_J)|z′⟩ = 3^{−|J|} Σ_{supp E ⊆ J} ⟨z|EΠE*|z′⟩ (Weyl twirl), and
Σ_{J ⊇ supp E} (−1/6)^{|J|} = (−1/6)^{wt}(5/6)^{N − wt}. ∎

The trace of the identity is the repo's dual form (l. 670).
- On strongly balanced V the weight-one terms vanish: ΠEΠ = 0.
- So at a balanced zero allowed by EP_N (critical in X₂), the 2 × 2 operator identity
  Σ_{wt E ≥ 2} (−1/5)^{wt E} (ΠEΠ)(ΠEΠ)* = −I_V must hold.
- This is four real equations, not one. Equivalently, Σ_{odd wt} 5^{−wt}(ΠEΠ)(ΠEΠ)* = I_V + Σ_{even wt ≥ 2}(…) ⪰ I_V.

---

## 3. Combining the zero criterion with the real-balanced reduction

### 3.1 Balanced projectors are uniformly thick (proved)

**Prop ZR1.** Let Π be a weakly balanced rank-two projector on N copies, and let C ∈ X₂ have range and co-range
projectors P_r, P_c with ‖P_r − Π‖_F < 1/3 and ‖P_c − Π‖_F < 1/3. Then C is thick at every copy.

*Proof.* A = P_r − Π is Hermitian of rank ≤ 4, so ‖Tr_{other} A‖_op ≤ ‖A‖₁ ≤ 2‖A‖_F < 2/3. Therefore
λ_min(Tr_{other} P_r) > 2/3 − 2/3 = 0 at every copy. The same holds for P_c. ∎

**Corollary.**
- No zero in the balanced class (weak or strong) is thin, and none is a limit of thin zeros.
- Prop 23, ZC_n, Cor 21, Props 15–17, Thm 16 and V4 (all of which assume or describe thin zeros) carry no
  information on 𝔅_N.
- On 𝔅_N, NT_N restricted to the class is NZ_B_N: q_N ≠ 0 on 𝔅_N. And ZC_N ⇒ NT_N ⇒ NZ_B_N.

### 3.2 Zero form of the reduction (proved)

**Prop ZR2.** Suppose EP_n fails for some n. Then there is N₀ such that, for every odd N ≥ N₀, there is Π_* ∈ 𝔅_N with
q_N(Π_*) = 0 that is a limit of points Π ∈ 𝔅_N with q_N(Π) < 0. In particular Π_* is a non-minimal zero.

Consequently:
- (i) NZ_B_N for infinitely many odd N ⇒ EP_n for every n.
- (ii) If NZ_B_N fails at some N, it fails at N + 2j for every j ≥ 1.

*Proof.*
1. **A path in X₂.** Let C₁ be a unit rank-two operator with q_n(C₁) = −δ < 0. Let C₀ be a unit rank-two operator
   with distinct singular values and q_n(C₀) = δ₀ > 0 (e.g. ab* + εcd*). The set {σ₁ ≠ σ₂} ⊂ X₂ has a complement of
   codimension 3 (the count in Cor 25), so it is connected. Join C₀ to C₁ by a path C(λ) in it (perturb C₁ slightly if
   σ₁ = σ₂). The singular vectors can be chosen continuous in λ (lift the phases along the interval).
2. **Dilation (Prop 4′).** It gives continuous complex rank-two projectors Π¹(λ) on n + r copies with
   |q(Π¹) − 2q_n(C)/ℓ²| ≤ 4·2^{−r}, where ℓ = 2σ₁ and 2 ≤ ℓ² ≤ 4.
3. **Realification (Theorem R, U = V).** It maps the eigenvectors w_j of Π¹ to R w_j. The result is a continuous real
   rank-two projector on +2r′ copies with relative error (1/11)^{r′} + (8/11)^{r′}.
4. **Synchronous balancing (Theorem B_sync).** V_ℓ C V_ℓᵀ maps it to a continuous path in 𝔅_N with relative error
   11[(|b|/a)^{8ℓ} + (c/a)^{8ℓ}]. The whole image of V_ℓ is strongly balanced.
5. **Sign change.** Choose r, r′, ℓ so that all errors are below min(δ, δ₀)/8 of the main term, and choose r of the
   right parity. Then q_N changes sign along the path. Take λ_* = sup{λ : q_N ≥ 0 on [0, λ]}.
6. **Upward propagation.** Every larger r, r′, ℓ works too. Padding with g₂g₂* (real, strongly balanced,
   q₂(g₂g₂*) = 11/12 > 0, q multiplicative; repo l. 266, real-balanced l. 165) keeps zeros, negativity and the class.
   This gives every odd N ≥ N₀ and statement (ii). ∎

### 3.3 Below the endpoint the zero-free form is an exact equivalence (proved)

**Prop ZR3.** EP_n holds for every n ⟺ for every odd N and every t ∈ (1/3, ½), q_N(t, ·) has no zero on 𝔅_N.

*Proof.*
- **(⇒)** EP for every k gives q_N(t, C) ≥ (1 − 2t)^N‖C‖² > 0 for t < ½ (the Bernstein expansion in the proof of
  Prop 22, l. 1098).
- **(⇐)** Let β_N(t) = min_{𝔅_N} q_N(t, Π). It is continuous in t (minimum over a compact set; 𝔅_N ≠ ∅ for N ≥ 2).
  - β_N > 0 on [0, 1/3]: for t < 1/3 the map is positive definite, and at t = 1/3 the bound
    q_N(1/3, C) ≥ 3^{−N}‖C‖² holds (l. 1163).
  - If β_N(½) < 0, there is t_* ∈ (1/3, ½) with β_N(t_*) = 0, and that minimum is attained: a zero.
  - So β_N(½) ≥ 0 for every odd N, which is the reduced target (real-balanced Corollary, l. 63). ∎

No criticality or connectivity of 𝔅_N is needed. The Prop 22 analogue (the "first zero" t_* is a KKT point of
q_N(t_*, ·) on 𝔅_N) also holds, but the KKT point is constrained by the balance equations, so it is not critical in
X₂. This is why the balanced version has no "critical-point system" form.

### 3.4 Criticality on the PSD balanced class (proved)

Let 𝒞^B_N be the set of real PSD rank-two operators with strongly balanced range: xxᵀ + s·yyᵀ, s > 0, with x, y an
orthonormal basis of a balanced plane.

**Prop ZR4.** EP for every n ⟺ for every odd N, every zero of q_N in 𝒞^B_N is critical in X₂. It is enough that every
zero in 𝒞^B_N have equal eigenvalues (EZ_B_N), for infinitely many odd N.

*Proof.*
- **(⇐)** If EP fails, take Π_V ∈ 𝔅_N with q_N < 0 (the reduced target). The function
  g(s) = q_N(xxᵀ + s·yyᵀ) = a + 2bs + cs² has g(0) = a ≥ 2^{−N}, g(1) < 0 and c > 0. So it has simple roots
  s₁ ∈ (0, 1) and s₂ > 1. These are zeros in 𝒞^B_N with g′ ≠ 0, so they are non-critical, and their eigenvalues are
  unequal.
- **(⇒)** EP_N makes every zero a global minimum. ∎

Under EP, the zeros of 𝒞^B_N with unequal eigenvalues are exactly what Conjecture TN_N (l. 1215) excludes. So
EZ_B ⇐ TN. On 𝔅_N itself (s = 1 only) the line argument is unavailable. Hence the caution in §0(d): "every zero in 𝔅_N
is critical" is not known to suffice.

### 3.5 Real projectors without balance (proved; a direct combination of repo arguments)

**Prop ZR5.** If, for infinitely many odd N, every zero of q_N on real rank-two orthogonal projectors is thin
(NT^{ℝ,proj}_N), then EP_n holds for every n.

*Proof.*
- **Dimension count.** Gr(2, ℝ^D) (D = 3^N) is connected, of dimension 2(D − 2). The thin real planes have
  codimension ≥ 2·3^{N−1} − 2 ≥ 4: choose a plane Q at a copy (2 dimensions), then a plane inside Q ⊗ ℝ^{3^{N−1}}
  (2(2·3^{N−1} − 2) dimensions).
- **Connectivity.** The thick planes therefore form a connected open dense set, as in Prop 20(a).
- **Sign.** By NT, q_N has one sign on the thick planes. It is positive, since span{|0^N⟩, v} with v thick has
  q_N > 0 (Corollary 2, l. 124). By continuity, q_N ≥ 0 on all real projectors.
- **Conclusion.** A negative rank-two C at k copies would give, by Prop 4′ and Theorem R, negative real projectors at
  every N ≥ N₀ of either parity. ∎

Logical map, with each implication taken for infinitely many odd N:

    ZC ⇒ NT ⇒ NT^{ℝ,proj} ⇒ NZ_B = RI ⇒ EP (all n);    TN ⇒ EZ_B ⇒ EP;    EP ⟺ NZ_B at every t < ½ (ZR3).

### 3.6 What is known about NZ_B [repo]

Prop 19 gives NZ_B_N with explicit margins for 3 ≤ N ≤ 8 (complex strongly balanced projectors, so real ones a
fortiori). So the smallest N at which a balanced zero could exist is N = 9. That is precisely where the enumerator
relations stop implying positivity, and where extra one- and two-copy purity does not help (l. 997). Moreover
β_N(½) → 0 (padding, l. 174), so NZ_B has no uniform margin.

---

## 4. The Hessian route (V4) on this class

- V4 needs a copy at which C₀ is thin with P₀ = Q₀. On 𝔅_N no copy is thin (ZR1), so the splitting
  H = H(∥) + H(⊥) has no analogue: the blocks outside a local support plane that make the cross terms vanish do not
  exist.
- What survives at a hypothetical balanced zero Π allowed by EP_N:
  - (i) Φ_N(Π)Π = 0 (ZR0), including the 2 × 2 operator identity of §2.
  - (ii) the m = 0 case of V2(c): every P = Q compression strictly increases q, Δ(e, e) = ½ q_{N−1}(⟨e|Π|e⟩) > 0.
  - (iii) the second variation is PSD. Averaged second variations are automatically positive (rank-one directions:
    q(ab*) > 0; one-copy squeezes: the Laplacian over Herm₃ of F(H) = Σ Q[(a′b′),(cd)](H_{a′c}H_{db′} −
    ½H_{a′b′}H_{dc}) equals Ω*QΩ − ½ Tr Q = (3/2)Tr Q ≥ 0 at a zero, by EP_{N−1}), so no averaging argument can exclude
    a balanced zero.
- Near thin zeros in X₂, V4 together with Morse–Bott nondegeneracy would give "local NT" (nearby zeros are thin). This
  is proved only at the GHZ zero and at generic local-qubit planes (Thm 16) and at projector-core zeros with a range
  margin (Prop 17). Extending it to every thin zero is still a local statement and cannot exclude a thick zero far
  away.

---

## 5. Numerics (scripts in this folder; floating point)

`zrlib.py` computes q_N and its Grassmannian gradient for planes from reshaped vectors (cheaper side of every cut). It
is checked against the definition and by finite differences (`sanity.py`: PASS).

**(a) Census of zeros on real rank-two projectors** (`zr_census.py`, logs `census_N*.log`).

| N | runs | zeros | thin at ≥ 1 copy | X₂-critical (‖(I−P)ΦX‖, ‖XᵀΦX‖ ≤ 1e−8) | structure |
|---|---|---|---|---|---|
| 3 | 16 | 16 | 16 | 16 | 13 qubit-supported at every copy, 3 of type P_Q ⊗ \|a⟩⟨a\| |
| 5 | 12 | 12 | 12 | 12 | 11 of type P_Q ⊗ \|a⟩⟨a\| (a thick on the other copies), 1 qubit-supported at every copy |
| 7 | 4 | 4 | 4 | 4 | all P_Q ⊗ \|a⟩⟨a\| |

How the classes were identified (`census_structure.py`):
- For every zero thin at exactly one copy, the operator-Schmidt spectrum across (thin copy | rest) is (1, ≤ 1.4e−6, …).
  So P = P_Q ⊗ |a⟩⟨a|, the family 𝓑_J with |J| = 1.
- Zeros that are qubit-supported at every copy lie in 𝓑_J by the audit's converse (repo l. 1056).

So all 32 zeros lie in 𝓑_J, as ZC_N predicts. This repeats the repo census on the real projector class at odd N.

**(b) Thickness-constrained minima** (`zr_thick.py`): min q_N(P) over real projectors with λ_min(ρ_s) ≥ θ₀ at every
copy.

| N | θ₀ = 0.3 | 0.1 | 0.03 | 0.01 |
|---|---|---|---|---|
| 3 | 0.2775 | 0.0975 | 0.0298 | 0.00997 |
| 5 | — | 0.0337 | 0.01063 | 0.00256 |

The minimum is linear in θ₀ (q ≈ θ₀ at N = 3, (0.26–0.35)θ₀ at N = 5), so it vanishes only at the thin boundary. No
isolated thick zero was found.

**(c) Balanced classes** (`zr_balanced.py`, penalty continuation; strong penalty 3‖Tr_sΠ‖² − 2 = Σ_{E≠I at s}‖ΠEΠ‖²,
which vanishes iff the plane is strongly balanced at s).

| N | strong (min found) | strong, exact (Prop 19) | weak (min found) |
|---|---|---|---|
| 3 | 1.5 (every start) | = 3/2 | 0.5 = q of {Σ a_i\|iii⟩ : Σa_i = 0} |
| 5 | 0.6316 (8 starts) | ≥ 5/8, attained by [[5,1,3]]₃ | 0.2874 (8 starts) |
| 7 | 0.3927 (4 starts) | ≥ 0.2318 | 0.1701 (3 starts) |
| 9 | 0.3106 (2 starts; cyclically invariant x, y; `zr_cyclic9.py`; normalised 0.155, compare the RM₃(2,2) code 0.1497 per ‖C‖², repo l. 741) | open (LP negative) | — |

Every balanced end point is far from zero. At the strongly balanced end points the block XᵀΦX is close to isotropic
(exactly (3/4)I_V at N = 3).

---

## 6. The remaining gap

**The single inequality.** (RI_N) q_N(Π) > 0 for every real rank-two projector with strongly balanced range at odd N.
In the dual form,

    Σ_{j odd ≥ 3} 5^{−j} B_j(Π) < 1 + Σ_{j even ≥ 2} 5^{−j} B_j(Π),   B_j = ½ Σ_{wt E = j} ‖ΠEΠ‖²_F.

- RI_N for infinitely many odd N ⇒ EP for every n (ZR2).
- RI_N is known for N ≤ 8 (Prop 19).
- The first open case is N = 9.
- With τ = t/(3 − t) in place of 1/5 and every t ∈ (1/3, ½), the family is equivalent to EP for every n (ZR3).

**Why it is still the whole problem.** RI is a strict, non-uniform (β_N → 0) positivity statement on a compact,
uniformly thick class. All the local tools at zeros (V4, Morse–Bott, Props 15–17) live at thin points, which this
class avoids by a fixed distance (ZR1). The enumerator relations, which are two-replica data, fail at N = 9. So a
proof of RI₉ must use the rank-two condition (Λ³ ran Π = 0, three replicas) on balanced planes. The three-replica
relaxation of `OBSTRUCTIONS.md` l. 123 was run only for N ≤ 8. Running it at N = 9 on the balanced class is the
concrete next test.

---

## Files

- `zrlib.py`: q_N with partial-trace weights, gradient, marginals, balance residuals.
- `sanity.py`: checks against the definition, finite-difference gradient, the B₁ identity.
- `check_dual_block.py`: the operator-valued dual identity of §2 (N = 2, 3; random complex planes and a balanced plane).
- `zr_census.py`: census of zeros on real projectors.
- `zr_thick.py`: thickness-constrained minimisation.
- `zr_balanced.py`: minimisation over strongly or weakly balanced real projectors.
- `zr_cyclic9.py`: the same search restricted to cyclically invariant x, y, with orbit-reduced sums (used at N = 9).
- `census_structure.py`: the operator-Schmidt test that identifies the census zeros as P_Q ⊗ |a⟩⟨a|.
- `inspect_weak3.py`, `inspect_weak5.py`: structure of the weak minimisers.
- Logs: `*.log`. Data: `*.npy` (gitignored).
