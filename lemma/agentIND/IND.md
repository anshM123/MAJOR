# Agent IND: non-relaxation induction steps on strongly balanced projectors, and frame compensation

Nothing here is committed. The user's repo and the other agents' files were read and not modified. Labels:
- **[repo]**: already in the repo or the lemma notes, with a citation.
- **[proved]**: the argument is written here.
- **[exact]**: an identity checked to rounding (≤ 1e−14) in floating point.
- **[numerical]**: optimisation in floating point. "min" means the best value found, not a certified bound.
- **[conjectured]**.

Notation:
- 𝔅_M is the set of real, strongly balanced, rank-two projectors Π = XXᵀ, X = [x₀ x₁] on M copies.
- r = q/‖·‖²_F, so r_M(Π) = q_M(Π)/2. β_M = min_{𝔅_M} r_M.
- Blocks at copy s: Π_ab = ⟨a|_sΠ|b⟩_s, T = Tr_sΠ, q′ = q_{M−1}.
- For a pair p = (a, b) of copies and a unit ω ∈ ℝ⁹: C_ω = ⟨ω|_pΠ|ω⟩_p (rank ≤ 2, PSD, on N = M − 2 copies).
- **Pair-uniform copy s**: ρ_{ss′}^{ij} := Tr_{{s,s′}ᶜ}(x_ix_jᵀ) = δ_ij I₉/9 for every s′ ≠ s.

Scripts and logs are in this folder; `.gitignore` drops `*.npy` (the minimisers). Everything ran with
OMP_NUM_THREADS=2 and used well under 1 GB.

**Section 6 answers the coordinator's retargeting (frame compensation). §6.0 summarises it.**

---

## 0. Verdict

1. **No contraction of the kind proposed lands in 𝔅_N at the M = 5 minimisers.**
   - Search: two-copy contractions, then the same followed by local GL(3) filters on every remaining copy.
   - At the real M = 5 local minima (r₅ = 0.31582), the strong-balance defect of the contracted plane is at least 0.358
     over every pair and every ω. A random plane on N = 3 copies has defect 1.29. With local filters the floor is still
     ≥ 0.168 [numerical, §3.2].
2. **At the best M = 7 minimiser such contractions exist [numerical, §3.3].** It has r₇ = 0.196330 and three
   pair-uniform copies {1, 4, 5}, exactly (defect 1e−28).
   - Every one-copy contraction there is an exact element of 𝔅₆. The value r₆(3⟨e|Π|e⟩) lies in [0.309, 0.412], so
     min_e r₆ / r₇ = 1.57.
   - On the pairs (1,4) and (4,5) there are isolated *product* vectors ω = u⊗v with 9C_ω ∈ 𝔅₅ exactly. There
     r₅ = 0.456 and 0.450, about 2.3 r₇.
   - The second M = 7 local minimum (r₇ = 0.20529) has no pair-uniform copy.
   - So the user's idea 2 works numerically at that minimiser (c ≈ 1.6 one copy down, c ≈ 2.3 two copies down), but
     the structure it needs is not generic.
3. **What is proved.**
   - **(a) Lemma U.** (k+j)-uniform planes are mapped into j-uniform planes by every k-copy contraction.
   - **(b) Lemma B.** A pair contraction is balanced iff 3 + 18N polynomial conditions hold in the 8 parameters of ω.
   - **(c) Closure lemma.** Any class that contains 𝔅 and is closed under contraction by the single two-copy vector
     h₀ = Ω/√3 contains every real rank-two projector, so positivity on it is EP for real projectors.
   - **(d) Target-class lemma.** Contractions that land outside 𝔅 cannot give a contradiction in the
     minimal-counterexample scenario.
   - **(e) The KKT system on 𝔅_M** (§2), with an exact pair identity (I1) and an exact compression identity (I2) at
     every copy and direction.
   - **(f) Theorem IND-C.** A conditional one-copy induction step: a pair-uniform copy at the minimiser, plus a
     multiplier-corrected compression inequality, gives β_M > 0 from β_{M−1} > 0. Only balanced positivity is used.
4. **Numerical surprise.** The balance constraints are nearly inactive at the minimisers.
   - The multipliers are 1e−2 (M = 5) and ≤ 3e−4 (M = 7).
   - The Grassmannian gradient is 2 % (M = 5) and 0.06 % (M = 7) of ‖Φ(Π)X‖.
   - Γ = XᵀΦX ≈ m·I₂.
   - So the balanced minimisers are nearly critical points of r on the whole real rank-two variety. They are not
     exactly critical.
5. **Frame compensation, §6.**
   - FC is the one-site recursion written in frame variables. The closed forms are D = (3/4)(S + q′(T)) and
     O = (9S − 3q′(T))/8, with S = Σ_ab q′(Π_ab).
   - So FC ⟺ ρ := q′(T)/S < 2 ⟺ the residual form K_U puts less than 2/3 of its trace on the identity direction.
   - Slack at the Werner minimisers: ρ ≈ 0.6 at M = 5, 7, against the threshold 2. The user's L has ρ = 2.71.
   - Adversarially, sup_{𝔅_M} ρ = 0.20 (M = 3, every plane), 0.41 (M = 4), 0.60 (M = 5).
   - The Werner property that L lacks is self-similarity: the residual form of a residual code is again a Werner form
     of the same type. It can be iterated only while residual codes stay balanced, that is, along pair-uniform copies.
6. **The exact remaining gap (§7).** Exactly one of the following is needed:
   - (G1) a balance-preserving descent map 𝔅_M → 𝔅_{M′} (M′ < M) with sign control, for which (1)–(2) show that
     minimisers sometimes but not always have the structure; or
   - (G2) an inequality O ≥ cD with c > 1/6, or the per-direction form, proved by a mechanism that relates level M to
     level M − 1. Every such relation found here needs the residual projectors X(xx†) to be balanced, which is
     pair-uniformity again.

---

## 1. What is already ruled out (with citations)

- **Every tensor-stable convex relaxation** fails for all N ≥ N₀ + 2 once it fails at N₀ (RIasy.md §2, RIA1/RIA2).
  - This covers the enumerator LP, shadows, the three-replica relaxation with Λ³ = 0, and fixed-degree moment or SOS
    relaxations.
  - The LP fails at N = 9 (−5515759/22425216; repo NOTES.md §7, Prop 19).
  - "Infinitely many odd N" is the same as "all N".
- **The pure-state decomposition is LP + shadow exactly** (PS.md, Prop PS1). The user's items 3–4 add nothing to it
  (PS.md §3).
- **The zero route collapses on 𝔅 to "no zeros"** (ZR.md, Prop ZR1–ZR4). Balanced planes are uniformly thick, so V4,
  Prop 23 and Morse–Bott carry no information.
- **Block collapse (Theorem D)** is vacuous for generic planes: the admissible hull is the whole block (D2.md §8).
- **Compression and contraction at a minimiser.**
  - Prop V2 and V3: at a negative critical point every compression raises r, so a compression lemma restricted to
    critical points is EP itself (V.md §2, §5).
  - QC is equivalent in strength to the induction step at a negative minimiser (WORKING_NOTES items 160–161).
  - Basis averages fail at zeros (compression-notes §1, "No basis average works at zeros").
  - SCI with constant 1 − t fails at n = 3 (contraction-notes §3).
  - At the minimiser of a failure every second-order condition holds automatically (OBSTRUCTIONS.md, map route,
    "Second-order (local) arguments").
- **Convexity and averaging.** C-independent averages stop at t = 1/d (compression-notes Prop 2). One-copy and
  canonical compression rules fail (OBSTRUCTIONS.md, "One-copy reductions").
- **Classical picture.** Linear inequalities on the Ω-count law cannot prove EP unless they contain it (STATUS.md,
  Theorem R1). The decorrelated-subset bound is asymptotic only (STRONGLY_BALANCED.md item 2).

Agent RI's three-replica runs at N = 9 were not duplicated.

---

## 2. Stationarity on 𝔅_M (exact)

**Prop K (KKT system) [proved; exact, `profile_kkt.py`].**
- The constraints are x_iᵀ(E ⊗ I)x_j = δ_ij Tr E/3 at every copy, for i, j ∈ {0, 1} and every E ∈ M₃(ℝ).
- At a constrained critical point, Φ(Π)X = XΓ + Σ_s 𝓗_s[X], with (𝓗_s[X])_i = Σ_j (H_s^{ij} ⊗ I)x_j.
- Here H_s^{ji} = (H_s^{ij})ᵀ, and H_s^{ij} is traceless. The trace parts are the orthonormality multipliers,
  absorbed into Γ.
- Γ = XᵀΦ(Π)X is symmetric with Tr Γ = q_M(Π), because XᵀĤX = Σ_s Σ_ij Tr H_s^{ij}·δ_ij/3 = 0.
- The normal space at Π is span{(E ⊗ I)x_j in column i, (Eᵀ ⊗ I)x_i in column j}: 21 functions per copy.
  `indlib.py` uses it for the projected gradient, the multipliers and a Gauss–Newton retraction.
- The Riemannian minimiser `riemannian_min` polishes the agentZR penalty minimisers to |grad_tan| ≤ 3e−7
  (`polish_M5.log`, `polish_M7.log`).

**Identity I1 (pair, any unit ω, any KKT point) [proved; exact to 1e−16].** With Q_ω = ωωᵀ ⊗ I,

    b_M(Q_ωΠ, Π) = Tr[Γ G_ω] + Σ_{s∉p} Σ_ij Tr[H_s^{ij} ρ_s^{(ω)ij}] + (pair-site terms),

where G_ω is the Gram matrix of the contracted vectors ⟨ω|x_i⟩ and ρ_s^{(ω)ij} their one-site cross marginals.
- The multipliers at the remaining copies pair exactly with the balance defect of the contracted plane.
- If the contraction is balanced, those terms vanish (H is traceless).
- Under a Haar average over ω all multiplier terms vanish, and I1 becomes the trivial E b_M(Q_ωΠ, Π) = q_M/9.

**Identity I2 (one-copy compression, any copy s, any real unit e, any KKT point) [proved; exact to 2e−15,
`kkt_compression.py`].** With Q = (I − eeᵀ)_s and m = q_M(Π)/2,

    q_M(QΠQ) = (2/3) m + ½ q_{M−1}(⟨e|Π|e⟩) − 2 h_e,    h_e = Σ_i ⟨(eeᵀ)_s x_i, (𝓗[X])_i⟩ = ⟨e|K̃_s|e⟩,  Tr K̃_s = 0,

    Δ_s(e) := q_M(Π) − q_M(QΠQ) = (4/3) m − ½ q_{M−1}(⟨e|Π|e⟩) + 2 h_e.

*Proof.*
1. Expand q(Π − D) with D = PΠ + ΠP − PΠP.
2. Use the KKT row identity Σ_y q′(Π_ey) − ½ b′(T, Π_ee) = (2/3)m + h_e. It is obtained by pairing the copy-s row e of
   the KKT system with X_e, using X_eᵀX_e = I/3 (balance at s).
3. Use the block form of Φ and the symmetry q′(Π_xe) = q′(Π_ex) of real symmetric Π. ∎

Remarks:
- Summed over a basis, Σ_a h_{e_a} = 0, and I2 becomes the trace identity of compression-notes Prop 1.
- At a pair-uniform copy, the copy-s′ parts of h_e vanish, and K̃_s = (H_s^{00} + H_s^{11})/3.
- Without constraints (H = 0), I2 is V2(c) with t = ½.

**Observation (constraints nearly inactive) [numerical, `profile_*.log`].**

| | M = 5 (r = 0.315821) | M = 7 (r = 0.196330) | M = 9 cyclic point (not a KKT point) |
|---|---|---|---|
| ‖H_s‖ | 0.004–0.013 | 1e−5 – 2.8e−4 | 0.0037 |
| ‖(I−P)ΦX‖ / ‖ΦX‖ | 1.9e−2 | 6.1e−4 | — |
| eig Γ | 0.31575, 0.31590 | 0.196322, 0.196339 | 0.1543, 0.1563 |
| B₂, B₃ | 1.32, 53.2 | 0.073, 40.8 | 3.33, 50.1 |

So Φ(Π*)X ≈ mX: the balanced minimisers are close to critical points of r on the whole rank-two variety. They are
not exactly critical; the multipliers have converged to nonzero values.

---

## 3. Contractions at the minimisers

### 3.1 Exact facts

**Lemma U [proved].** Let ran Π be (k+j)-uniform in the strong sense: ρ_T^{vw} = ⟨w,v⟩ I/3^{|T|} for |T| ≤ k + j.
Then for every set S of k copies and every unit ω on S, 3^k⟨ω|Π|ω⟩ is a rank-two projector whose range is
j-uniform.

*Proof.* The Gram matrix is ⟨ω|ρ_S^{ij}|ω⟩ = δ_ij 3^{−k}. The marginal on T′ ∌ S is ⟨ω|ρ^{ij}_{S∪T′}|ω⟩ = δ_ij 3^{−k}
I/3^{|T′|}. ∎

More precisely, one-copy contractions at s land in 𝔅 iff s is pair-uniform. That is the case used in §3.3.

**Lemma B [proved].** C_ω is a positive multiple of an element of 𝔅_N iff both hold:
- ⟨ω|ρ_p^{ij}|ω⟩ = c δ_ij (3 equations), and
- ⟨ω|ρ_{p∪s}^{ij}|ω⟩ = (c/3) δ_ij I_s for all s ∉ p (18N equations).

The unknown ω has 8 parameters. A maximally entangled ω removes the two-body (a,s), (b,s) terms but not the
three-body ones.

**Closure lemma [proved].** Let 𝒞 be a class of operators containing 𝔅 that is closed under contracting any pair of
copies with h₀ = Ω/√3. Then 𝒞 contains P/12 for every real rank-two projector P on any number of copies.

*Proof.* Use V_ℓ of Theorem B_sync (real-balanced-reduction/README.md, "Synchronous balancing"):
- V_ℓPV_ℓᵀ ∈ 𝔅.
- ⟨F₀|V_ℓ = 12^{−1/2} R₀ = 12^{−1/2} I, because O₀ = I and the labels are orthonormal.
- F₀ = h₀^{⊗15ℓ} is a product of two-copy vectors, so ⟨F₀|V_ℓPV_ℓᵀ|F₀⟩ = P/12 is reached by 15ℓ pair contractions. ∎

So an induction class closed under (even Π-independent) pair contraction has EP-strength positivity at fixed N.

**Target-class lemma [proved].** Let N₁ be the least odd N with β_N ≤ 0, and k₀ the least k with EP_k false.
- If β_{N₁} < 0, then k₀ ≤ N₁.
- The hypothesis available at N₁ − 2 is β_{N′} > 0 for N′ ≤ N₁ − 2 (RIA2: failures propagate upward). Positivity of
  general rank-two operators at N₁ − 2 is not available unless k₀ > N₁ − 2, and nothing forces that.
- So a contraction that leaves 𝔅 gives no contradiction. At best it proves "β_N ≤ 0 ⇒ EP_{N−2} fails". That does not
  iterate, because the reductions only go from EP_k to 𝔅_N with N ≥ k + O(log 1/δ).

### 3.2 M = 5 (real local minima; `ct_M5_s1.log`, `filter_M5.log`)

These are general real ω ∈ S⁸, 6 BFGS starts per quantity, over all 10 pairs, at the best minimiser r₅ = 0.3158207.

| quantity | value over pairs |
|---|---|
| min r₃(C_ω) | 0.0052 – 0.031 (ratio to r₅: 0.016 – 0.10) |
| min r₃ of the non-Hermitian ⟨ω\|Π\|ω′⟩ | 0.0052 – 0.016 |
| min balance defect of ran C_ω (general ω) | 0.358 – 0.414 |
| min balance defect (Ω family ω = vec O/√3) | 0.465 – 0.588 |
| min defect with local GL(3) filters on the 3 remaining copies (35 parameters, 3 starts) | 0.168 – 0.300 |
| random-plane defect on 3 copies (median) | 1.29 |

- The small values of r₃(C_ω) come from unbalanced contractions approaching thin zeros at 3 copies. They are
  irrelevant to the induction by the target-class lemma.
- Every element of 𝔅₃ has r = 3/4 [repo, Prop 19], so a balanced contraction would have had ratio 2.37.
- No pair of copies is uniform: D_T ≥ 0.027 over pairs and ≥ 0.41 over triples (`profile_M5_s1.log`).

### 3.3 M = 7

**Best minimiser, r₇ = 0.19633032** (`struct_M7_s0.log`, `oc_M7_s*.log`, `ct_M7_s0.log`, `bc_M7_14.log`).
- **Pair uniformity.** All pairs meeting {1, 4, 5} are uniform (D_T ≈ 1e−28). The pairs inside {0, 2, 3, 6} have
  D_T = 2.7e−3.
- **One-copy contractions.** At copy 1, every e gives 3⟨e|Π|e⟩ ∈ 𝔅₆ (defect 1e−27, Gram (1/3)I₂).
  - r₆ ranges over [0.3088, 0.4121], so min_e r₆ / r₇ = 1.573.
  - At copy 0 (not pair-uniform) the defects are 5e−3 – 1.6e−2.
- **Two-copy contractions.** On pairs (1,4) and (4,5): min defect 7.7e−17 and 1.7e−17.
  - 8 of 8 starts end on exact solutions. All are product vectors ω = u⊗v (singular values (1, 0, 0)), and they are
    isolated: the Hessian of the defect on S⁸ is positive definite (smallest eigenvalue 0.245).
  - The contracted plane has Gram (1/9)I₂ and r₅ = 0.4565, about 2.33 r₇.
  - On pair (0,1) the defect is 7.6e−5; on pair (0,2) it is 0.195 (random level 0.23).
- **The basis identity** q₇ = Σ_{a<b} q₇(P_abΠP_ab) − ½Σ_a q₆(Π_aa) holds: 0.5166 − 0.1239 = 0.3927 [exact].

**Second local minimum, r₇ = 0.20529.** No pair is uniform (D_T ≥ 1.85e−3, `struct_M7_s1.log`).

Reading: pair-uniform copies occur at the best minimiser found, but not at every local minimum, and not at the
real M = 5 minima.

---

## 4. Conditional induction step (the user's idea 1 + 2, one copy at a time)

**Theorem IND-C [proved].** Let Π* ∈ 𝔅_M be a KKT point of q_M on 𝔅_M (for example a minimiser), with
m = q_M(Π*)/2. Let s be a pair-uniform copy of Π*. Then for every unit e at s:
- C_e = 3⟨e|Π*|e⟩ ∈ 𝔅_{M−1}, and
- Δ_s(e) = (4/3) m − (1/9) r_{M−1}(C_e) + 2⟨e|K_s|e⟩, with K_s = (H_s^{00} + H_s^{11})/3 traceless.

Hence:
- **(i)** If Δ_s(e) ≥ 2⟨e|K_s|e⟩ for some e (multiplier-corrected QC at (s, e)), then r_{M−1}(C_e) ≤ 12 m. With
  β_{M−1} > 0 this forces m > 0. This is idea 2 with c = 12 and a balanced target.
- **(ii)** Averaging over e removes K_s. The basis-average inequality (AVG) Σ_a q_{M−1}(Π_aa) ≤ 4 q_M(Π), valid for
  any Π, gives m ≥ β_{M−1}/12 at such a copy.

*Proof.* This is I2 together with Lemma U (case k = 1), and q′(Π_ee) = q(C_e)/9 = 2r(C_e)/9. ∎

Comments:
- (i) uses only balanced positivity at M − 1, not EP_{M−1}. That is the point of the balanced reduction here.
- **Numbers at the M = 7 minimiser.** Δ₁(e) ≈ 0.222 – 0.226, against (1/9)r₆ ≈ 0.034 – 0.046. The QC-type
  inequality holds with a factor of about 6. The bound r₆ ≤ 12 r₇ = 2.36 holds with r₆ ≤ 0.41.
- **Caveats** (both proved, as for V3):
  - If EP_{M−1} holds for general rank-two operators, then at a negative minimiser q_M(QΠQ) ≥ 0 > q_M(Π). So QC fails
    there, and (i) can only be proved by a mechanism that does not localise at Π*.
  - AVG is the basis-average QC of compression-notes. It fails at unbalanced thin zeros, so on 𝔅 it is a genuinely
    restricted statement. Numerically it holds with a large margin (§6.2: inf q/D ≥ 0.587 ≫ 1/12 for M ≤ 5).
- **Missing hypothesis.** "Some minimiser has a pair-uniform copy" fails at the real M = 5 minima (§3.2) and at the
  second M = 7 minimum. The class of planes with such a copy is not closed under contraction: contraction consumes one
  level of uniformity (Lemma U). A uniformity-graded induction would need (M/2)-uniform planes, which do not exist
  for large M.

---

## 5. The user's conditioning idea (classical picture) [proved]

In q = 2E[(−½)^K], condition on the Ω-outcomes at two sites (a, b).
- **Outcome (1,1):** the conditional vector is vec(Tr_abΠ). Its term is q_N(Tr_abΠ)/9 for a PSD operator of rank
  ≤ 18 and trace 2. It is weakly balanced, but rank ≤ 2 only when ran Π ⊂ ℝ⁹ ⊗ W with dim W = 2 (thin across pair|rest).
- **Outcomes (1,0), (0,1), (0,0):** they give the traceless-at-the-pair parts (id − Δ_a)…, which also have rank > 2.

So no conditional term is a q_N of a rank-two object. Rank-two conditional objects arise only from measurements that
are product across row|col, that is, from contractions. These carry the sign problem in their cross terms: the pair
form M_pair = M_a ⊗ M_b is not separable across row|col, so its product decomposition has negative weights. The
negative parts are always q_N of sums of contractions (rank > 2): partial traces, or Σ_a C_a. This holds in the Ω,
randomized-measurement and pair-block pictures alike.

---

## 6. Frame compensation (coordinator's retarget; user's TWO_THIRDS_AND_FRAME.md, taken as given)

### 6.0 Summary
- FC is exactly the one-site recursion q_N = S − ½q′(T) in frame variables [proved].
- The closed forms are D = (3/4)(S + q′(T)) and O = (9S − 3q′(T))/8.
- FC ⟺ ρ := q′(T)/S < 2 ⟺ κ₀ < 2κ_⊥, where κ₀ = ⟨Ω̂|K_U|Ω̂⟩ = q_{N−1}(UU†)/3 is the identity weight of the residual
  form (UU† is the rank-six residual code projector) and κ_⊥ = Tr K_U − κ₀ is its traceless weight.
- The Werner minimisers sit at ρ ≈ 0.6, far from 2. The user's L sits at ρ = 2.71.
- Per-direction FC holds at KKT points up to a traceless multiplier term [proved]. Its strong form SFC (every
  direction) loses margin fast: adversarial min O(e)/D(e) = 1.067, 0.765, 0.393 at M = 3, 4, 5, against 1/6.
- A margin "O ≥ cD, c > 1/6" holds numerically for M ≤ 5 (c_M = 7/6, 0.913, 0.755) and shrinks with M.
- No inductive (D, O) recursion was found that survives without pair-uniformity.

### 6.1 Exact forms [proved; exact, `frame.py stats`]

1. **The residual form.** Let U : ℂ³ ⊗ ℂ² → (ℂ³)^{⊗(N−1)}, U(|a⟩ ⊗ |i⟩) = √3⟨a|x_i⟩, be the user's isometry. Then
   U(|a⟩⟨b| ⊗ I)U† = 3Π_ab.
   - Write Q_U(A) = q_{N−1}(U(A ⊗ I)U†), a Hermitian form on M₃ with 9×9 matrix K_U.
   - Its U(3)-twirl is c₁‖A‖² + c₂|Tr A|², because sl₃ is irreducible.
   - Then D = c₁ + c₂ and O = c₁.
   - The two invariants are Tr K_U = 9S and Q_U(I) = q_{N−1}(UU†) = 9q′(T). Solving:

         c₁ = (9S − 3q′(T))/8,   c₂ = q′(T) − c₁/3,   D = (3/4)(S + q′(T)),   O = (9S − 3q′(T))/8.

   - So O − D/6 = S − ½q′(T) = q_N(Π): the six-frame identity is the one-site recursion. Checked at the M = 5, 7
     minimisers to 1e−10.
   - Each of q, D, O is a one-site-modified Werner form ⟨Π, (α id + β Tr(·)I)_s ⊗ Φ_{N−1}Π⟩, with (α, β) equal to
     (1, −½), (¾, ¾) and (9/8, −3/8) respectively.
2. **Spectral form.** q_N(Π) = (1/9)Tr[K_U M], where M = I − ½|Ω⟩⟨Ω| is the one-copy Werner matrix, with eigenvalues
   1 (×8) and −½ on Ω̂. So

       q_N(Π) = (κ_⊥ − ½κ₀)/9,   κ₀ = ⟨Ω̂|K_U|Ω̂⟩ = q_{N−1}(UU†)/3 = 3q′(T),   κ_⊥ = Tr K_U − κ₀ = 9S − 3q′(T),

   and FC ⟺ ρ = q′(T)/S < 2.
   - In words: the pulled-back Werner form must put less than 2/3 of its trace on the identity direction.
   - It is the same as "click term < 2 × no-click term" in the user's separable-Q split. The no-click term is
     S − q′(T)/3; the click term is q′(T)/3, with q_N = (S − q′(T)/3) − ½(q′(T)/3).
   - User's L: O/D = (3 − ρ)/(2(1 + ρ)) = 1/26 gives ρ = 2.71.
3. **Per-direction FC at KKT points.** Let D(e) = 9q′(Π_ee) = q_{N−1}(X(eeᵀ)), and let O(e) = 3q_N(Q_eΠQ_e) be the
   orthonormal-pair average over e^⊥ (thin-copy identity at t = ½). Then I2 reads

       O(e) − D(e)/6 = q_N(Π) − 6⟨e|K̃_s|e⟩   for every real unit e,   with E_e of both sides = the user's identity.

   - Consequence: the strong form **SFC**, "D(e) < 6O(e) for every Π ∈ 𝔅_N, copy s and e", implies RI. At a minimiser,
     take e to be the top eigenvector of the traceless K̃_s.
   - At pair-uniform copies D(e) = 2r_{N−1}(C_e) with C_e ∈ 𝔅_{N−1}.
   - Checked at M = 5, 7: the spread of O(e) − D(e)/6 over e is 0.0093 (M = 5) and 4e−5 (M = 7). It is exactly
     6 × the multiplier term (`frame_stats_*.log`).

### 6.2 Slack [numerical; `frame_stats_M5.log`, `frame_stats_M7.log`, `adv_FC.log`, `adv_SFC.log`]

| Π | D | O | O/D (FC: > 1/6) | q/D | ρ = q′(T)/S (FC: < 2) | min_e O(e)/D(e) |
|---|---|---|---|---|---|---|
| M = 5 minimiser (r = 0.31582), any copy | 1.025–1.030 | 0.803 | 0.780 | 0.613 | 0.56 | 0.771 |
| M = 7 best minimiser (r = 0.19633) | 0.652–0.674 | 0.501–0.505 | 0.749–0.769 | 0.583–0.602 | ≈ 0.6 | 0.645 (copy 1) |
| M = 7 second minimiser (r = 0.20529) | 0.663–0.675 | 0.521–0.523 | 0.775–0.786 | 0.608–0.619 | ≈ 0.57 | 0.724 |
| **adversarial inf q/D over 𝔅_M** (copy 0) | | | | M=3: **1.000** (every start; all of 𝔅₃ has D = 3/2, O = 7/4); M=4: **0.746**; M=5: **0.587** | sup ρ: 0.20, 0.41, 0.60 | |
| **adversarial inf O(e₀)/D(e₀)** (SFC, e₀ = \|0⟩) | | | | | | M=3: **1.0667** (16/15); M=4: **0.765**; M=5: **0.393** (O(e₀) = 2/3, D(e₀) = 1.694) |

Readings:
- FC has large relative slack at every balanced plane found. The Werner residual forms keep the identity fraction
  near 0.2 of the trace (ρ/3), against the FC threshold 2/3. A random PSD form would give about 1/9. L sits at 0.9.
- The strongest stable inductive form, O ≥ c_M D, holds with c_M = 1/6 + inf q/D = 1.167, 0.913, 0.754
  (M = 3, 4, 5). It decreases by a factor of about 0.79 per copy, comparable to β_M/β_{M−1}.
- So a uniform c > 1/6 is plausible but not supported by these three sizes [conjectured, open].
- The per-direction form SFC (needed with a fixed e, see §6.1 item 3) loses margin much faster: 1.067, 0.765, 0.393
  against the threshold 1/6 (factors 0.72, 0.51). It may fail by M ≈ 7, so SFC is not a safe inductive target. FC is
  safe only in its averaged form. Any statement
  "q ≥ κD on 𝔅_M with κ > 0" contains RI_M, so it is only useful if proved from level M − 1.

### 6.3 What Werner-specific property is used, and why it does not close [proved, except where marked]

1. **Self-similarity.** If the pair (s, s′) is uniform, U₂ : ℂ⁹ ⊗ ℂ² → (ℂ³)^{⊗(N−2)} is an isometry. The two-level
   frame identity holds exactly, with the U(3)×U(3) twirl:

       q_N(Π) = (1/81)[κ_{⊥⊥} − ½(κ_{0⊥} + κ_{⊥0}) + ¼κ₀₀]   (eigenvalues of M ⊗ M).

   More generally, along a chain of mutually uniform copies the residual forms are again Werner forms of the same
   kind. This is the property W^{⊗n} = W ⊗ W^{⊗(n−1)} that L, which is not a product, lacks.
2. **It needs balance at every level.** The residual isometry is isometric at the next copy s′ only if every vector
   U(x ⊗ ℂ²) is balanced at s′, i.e. only if (s, s′) is uniform (Lemma U).
   - Without that, X(xx†) is an unbalanced rank-two projector and X(xy†) a transition between unbalanced planes. On
     these, no hypothesis is available in the minimal-counterexample scenario (target-class lemma).
   - The same holds for the non-Hermitian version: the frame identity holds for transitions Σ_i l_ir_i† between two
     balanced frames, with X(A) = U_l(A ⊗ I)U_r†, but closure again needs uniformity.
3. **Separable-Q (no-click) step.** It controls the no-click term, κ_⊥/9 = S − q′(T)/3, from below by ℓ times its
   weight (user's step A). FC needs the click term κ₀ = q_{N−1}(UU†)/3 bounded above by 2κ_⊥.
   - An upper bound on q of a rank-six balanced projector by the traceless frame energy is the missing Werner-specific
     inequality.
   - At minimisers it holds with κ₀/κ_⊥ ≈ 0.25 against the allowed 2.
   - No proof was found. Two-replica PSD and PPT properties alone cannot give it, because L has them.

---

## 7. The exact remaining gap

A non-relaxation induction on 𝔅 needs one of:

- **(G1) A balance-preserving descent** D : 𝔅_M → 𝔅_{M′} (M′ ≤ M − 1, any parity is fine), with r_{M′}(D(Π*)) ≤ c·r_M(Π*)
  at the minimiser, or at least sign control.
  - Linear contractions with local filters do this iff Lemma B's 18N conditions hold.
  - At the best M = 7 minimiser they do (pair-uniform copies; Theorem IND-C then reduces the step to the
    multiplier-corrected QC (i), or AVG (ii)). At the M = 5 minima they do not.
  - A proof needs either "minimisers have a pair-uniform copy" [false numerically at M = 5], or a nonlinear descent.
- **(G2) A quantitative FC proved inductively**, e.g. κ₀ ≤ ρ_*κ_⊥ (ρ_* < 2) or SFC.
  - Its only known recursion (self-similarity, §6.3) consumes uniformity, so it closes only on planes that are
    uniform to depth ~M/2. Those do not exist for large M.
  - What is needed is a bound on q_{N−1}(UU†) (the rank-six residual projector) by the traceless frame energy that uses
    the product Werner coefficients and survives unbalanced residuals.

---

## Files

- `indlib.py`: q on rank-two LRᵀ; Φ(P)X; strong-balance constraints, normals, KKT multipliers, retraction;
  Riemannian minimisers (for q and for general objectives); pair blocks and contractions.
- `sanity.py` (`sanity.log`): checks against the definition, gradients, normals, retraction (q₃ = 3/2 on 𝔅₃).
- `polish.py` (`polish_M5.log`, `polish_M7.log`): KKT polishing of agentZR's penalty minimisers.
- `profile_kkt.py` (`profile_M5_s1.log`, `profile_M7_s0.log`, `profile_M9_cyc1.log`): uniformity profile, multipliers,
  identity I1, constraint activity.
- `struct7.py` (`struct_M7_s*.log`): pair and triple marginal deviations.
- `contract_test.py` (`ct_M5_s1*.log`, `ct_M7_s0.log`): pair contractions (Ω family, general, non-Hermitian).
- `filter_test.py` (`filter_M5.log`): contractions with local GL(3) filters.
- `balanced_contraction.py` (`bc_M7_14.log`): exactly balanced product contractions at M = 7.
- `one_copy.py` (`oc_M7_s*.log`): one-copy contractions and the basis identity.
- `kkt_compression.py` (`kktc_*.log`): identity I2. In `kktc_M5_s1.log` the r column is r/2 (an earlier print);
  `kktc_M7_*.log` print r.
- `avg_test.py` (`avg_M3.log`): AVG on 𝔅₃ (4q/Σ ≈ 11.6–12.2).
- `frame.py` (`frame_stats_*.log`, `adv_FC.log`, `adv_SFC.log`): closed forms of D and O, per-direction FC,
  adversarial inf q/D and inf O(e)/D(e) over 𝔅_M.
