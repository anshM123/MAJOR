# TRANSFERS7: literature extraction for q_k(t,C) ≥ (1−2t)(1−t)^{k−1}‖C‖² (conjecture M_k)

Scope: literature extraction only. No proofs or calculations are added here. Quotes are from pdftotext output of the local files named below. Formulas marked "rendered" were checked against rendered page images. Items marked "extracted only" were not rendered and may contain extraction artifacts.

Notation: q_k(t,C) = Σ_{J⊆[k]} (−t)^{|J|} ‖Tr_J C‖²_F. Costa Rico [CR] writes q^(n)(α,C) = Σ_J α^{|J|} ‖tr_J C‖²_2, so α = −t. Wu–Zou [WZ] use the same α convention (their q_3(C) = q_3(−1/2, C)). Costa Rico–Wolf [CRW] Eq. (31) uses |α| with α = −t.

Local files (all in /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit/):
- [CR] P. Costa Rico, "New Partial Trace Inequalities and Distillability of Werner States", arXiv:2310.05726, Lett. Math. Phys. 115:47 (2025). Local: costa_rico_2310.05726.pdf (8 pp.), .txt. Rendered pages 6, 10, 11.
- [FHPV] T. C. Fraser, F. Huber, B. Pozsgay, I. Vona, "On the two-copy distillability of Werner states and a new partial trace inequality", arXiv:2607.24309. Local: 2607.24309.pdf, .txt.
- [CRW] P. Costa Rico, M. M. Wolf, "Partial trace relations beyond normal matrices", arXiv:2507.18278. Local: 2507.18278.pdf, .txt.
- [WZ] T. Wu, Q. Zou, "Sharp Plücker Geometry for Three-Copy Werner Distillation", arXiv:2608.02647 (v1, 31 Jul 2026). Local: wu_zou_2608.02647.pdf, .txt.
- [LLH] Y. Li, W. Liu, Y. Huang, "A new matrix inequality involving partial traces", arXiv:2002.09649 (v3). Local: lin_2002.09649.pdf, .txt. Found by search as the closest "Lin"-type result; the search did not locate a Lin–Kai–Ru paper.
- [Ras] A. E. Rastegin, "Relations for certain symmetric norms and anti-norms before and after partial trace", arXiv:1202.3853 (v3). Local: rastegin_1202.3853.pdf, .txt.
- [Aud] K. M. R. Audenaert, "Subadditivity of q-entropies for q > 1", J. Math. Phys. 48, 083507 (2007). Not fetched. Its statement is quoted only as cited in [CRW] Eq. (1).

---

## Part 1. [CR] Costa Rico

### 1.1 Theorem 1 (n-copy criterion, text p. 5)

Verbatim: "Theorem 1. Let H be a finite-dimensional Hilbert space that can be decomposed as H = H1 ⊗ … ⊗ Hn, with dim(Hi) = di, and define for α ∈ R the quadratic form q^(n)(α,C) = Σ_{J∈P({1,…,n})} α^{|J|} ‖tr_J C‖²_2 (17). Then, ρ_α is n-distillable if and only if there exists a matrix C ∈ L((C^d)^{⊗n}) with rank C ≤ 2 such that q^(n)(α,C) < 0, with α ∈ [−1,1]."

Consequence used by [WZ] (their (2)): ρ_α is k-copy distillable iff q_k(α,C) < 0 for some rank ≤ 2 C.

### 1.2 Conjecture 2 (general n, text p. 6, rendered)

Verbatim: "Conjecture 2. Let C ∈ L((C^d)^{⊗n}) be a matrix with rank C = r. Then, q^(n)(α,C) ≥ 0, for every α ≥ −1/r."

Context (verbatim): "Notice that proving Conjecture 2 for r = 1 and r = 2, proves Conjecture 1, due to Theorem 1." The conjecture is motivated by: "This observation on the rank together with numerics performed on the positivity of these quadratic forms, lead us to the following conjecture on the positivity of the form q^(n)."

Status: open for all n ≥ 2 in [CR]. Partial results are listed in 1.3 to 1.6.

### 1.3 Results for n = 1 (text p. 6, rendered)

- Eq. (26): q^(1)(α,C) = ‖C‖²_2 + α |tr C|². Verbatim: "which is positive for every matrix of rank r if α ≥ −1/r, by the inequality (9)". Here (9) is ‖T‖²_2 ≥ (1/r)|tr T|² for rank r = rank(T) (verbatim, text p. 3).

### 1.4 Results for n = 2 (general rank r)

- Corollary 1 (text p. 6, rendered). Verbatim: "If α ≥ −1/(2r), then q^(2)(α,C) ≥ 0, for every C ∈ L(H1 ⊗ H2) with rank r. As a consequence, ρ_α is not 2-distillable for α ≥ −1/4." Proof uses (8) and (10): ‖T‖_2 ≤ ‖T‖_1 ≤ √r ‖T‖_2 and ‖tr_i T‖_1 ≤ ‖T‖_1, then gives q^(2) ≥ (1/r + 2α)‖C‖²_1 + α²|tr C|² (rendered (28)).

- Proposition 1 (rank one, n = 2, α = −1). Verbatim: "For H = H1 ⊗ H2, the form q^(2)(−1,C) is positive for every rank 1 matrix C ∈ L(H)." Proof chain (text p. 7–8, extracted only): expand |v⟩⟨w| = Σ_{i,j} |v_{i1}⟩⟨w_{j1}| ⊗ |v_{i2}⟩⟨w_{j2}|, compute ‖|v⟩⟨w|‖²_2, ‖tr_1|v⟩⟨w|‖²_2, ‖tr_2|v⟩⟨w|‖²_2 and |tr|v⟩⟨w||² in the form (29a–d). Then with (1−F)² = 2(1−F) the sum of squares of antisymmetric parts gives (30a–e): ‖(1/4)Σ (v_{k1}∧w_{j1})⊗(v_{k2}∧w_{j2})‖² chain ends at "= ‖|v⟩⟨w|‖² − ‖tr_1|v⟩⟨w|‖² − ‖tr_2|v⟩⟨w|‖² + |tr|v⟩⟨w||² = q^(2)(−1, |v⟩⟨w|)" (30d)–(30e). Remark 2, eq. (31): q^(2)(−1,|v⟩⟨w|) = ⟨v⊗w, (1 − F_13)(1 − F_24) v⊗w⟩, where F = F_13 F_24.

- Theorem 2 (text p. 9–10, rendered (47)–(48)). Let C ∈ L(H1⊗H2), r = rank C, d = max{d1,d2}. Verbatim:
  (45) "‖tr_1 C‖²_2 − ‖tr_2 C‖²_2 ≤ min{r,d}‖C‖²_2 − (1/min{r,d}) |tr(C)|²."
  (46) "‖tr_1 C‖²_2 + ‖tr_2 C‖²_2 ≤ d‖C‖²_2 + (1/d)|tr(C)|²."
  (47) "If, in addition, C can be written as C = C_1 + C_2 with rank(C_1) = 1 and C_2 normal such that the vectors spanning the range of C_1 and C_1* are orthogonal to all eigenvectors of C_2, then ‖tr_1 C‖²_2 + ‖tr_2 C‖²_2 ≤ r‖C‖²_2 + (1/r)|tr C|²."
  Proof reduction (text p. 15–16, extracted only): "To show inequality (45), we need to show that both q^(1,0)(−1/r, C), q^(0,1)(−1/r, C) ≥ 0." Key auxiliary identity Prop 5 (75)–(76): 1_{d1} ⊗ tr_1(|v⟩⟨w|) = (1/2)[a_+(w)F_24 a*_+(v) + a_−(w)F_24 a*_−(v)]|_H, with the "fermionic" combination (77)–(78). Corollary 2 (81)–(82): ‖1 ⊗ tr_1(C) − tr_2(C) ⊗ 1‖_∞ ≤ Σ_{i≤r} σ_i = ‖C‖_1.
  Proof of (47) (text p. 17, extracted only): "The case r = 1 was proven in Proposition 1, so we can assume that…".

- Remark 5 (text p. 10, rendered). Verbatim: "For the particular case n = 2, rank(C) = 2, the condition q^(2)(α = −1/2, C) ≥ 0 in (17) can be rewritten as ‖tr_1 C‖²_2 + ‖tr_2 C‖²_2 ≤ 2‖C‖²_2 + (1/2)|tr C|², (48) so (47) is the generalization inequality for a rank r matrix. Since we cannot prove (47) for a general rank 2 matrix yet, the problem of the 2-distillabilty remains open."

  NOTE (added in this extraction): [FHPV] Theorem A (Part 2.5 below) states the rank-r inequality for all C with no normality assumption, and at r = 2 it is the inequality (48). So the n = 2, r = 2 case that [CR] left open is settled by [FHPV].

- Remark 6 (text p. 10, rendered). Inequality (45) at rank 1 and 2 implies that ρ_{1/2}⊗ρ_{−1/2} and ρ_{−1/2}⊗ρ_{1/2} are 1-distillable in L((C^d)^{⊗2}), i.e. Eqs. (49)–(50) hold. Verbatim: "Thus, a positive answer to Conjecture 3 for rank 1 and rank 2 matrices would not only provide a proof of the distillability of Werner states, but would also show the distillability properties of tensor product of Werner states."

### 1.5 Results for general n: multi-party Conjecture 3 and Proposition 2

- Conjecture 3 (text p. 8, rendered). For H = H1⊗…⊗Hn, dim H_i = d_i ≥ 2, every C with rank r and every v ∈ {0,1}^n: q_v(α,C) ≥ 0 for |α| ≤ α_opt = 1/min{r, max{d_1,…,d_n}} (37).

- Proposition 2 (text p. 9, rendered). Verbatim: "For |α| ≤ 1/max{d_1,…,d_n}, the Conjecture 3 holds." Proof: writes q_v(α,C) = tr[(1 ± αF_{A1B1}) ⊗ … ⊗ (1 ± αF_{AnBn})(C⊗C*)F̃] (38) and uses the bound through d (extracted only). This is a rank-free partial result valid for every n, with a dimension restriction.

### 1.6 Positive semidefinite cases

- Lemma 1 (n = 2, PSD, text p. 11, rendered). Verbatim: "Lemma 1. Let C ∈ L(H1 ⊗ H2) be a positive semidefinite matrix with r = rank(C). Then, ‖tr_1 C‖²_2 ≥ (1/r) ‖tr_2 C‖²_2." Proof: spectral decomposition C = Σ_{i≤r} |v_i⟩⟨v_i|; uses ‖tr_1(|v_i⟩⟨v_i|)‖_2 = ‖tr_2(|v_i⟩⟨v_i|)‖_2 (57); reduces to the polynomial inequality p_r(x) = (r−1)Σ_i x_i² − 2 Σ_{i>j} x_i x_j = Σ_{i>j}(x_i − x_j)² ≥ 0 (59). Result: (60a)–(60b).

- Proposition 4 (n = 3, PSD, text p. 12–13, extracted only). Verbatim: "The conjecture over the class of forms of (35) and (36) for β, γ = −1/r, holds for positive matrices." Forms (35) and (36) are the 3-party inversion forms with (β,γ) signs. Steps: lower bound (62) P_a^{(3),r} ≥ ((1 − r²)/r³)‖a‖² on ker(|a⟩⟨a|); key inequality (64): ‖a‖²‖x‖² − ‖tr_12(|a⟩⟨x|)‖² − ‖tr_13(|a⟩⟨x|)‖² + ‖tr_23(|a⟩⟨x|)‖² = ⟨a⊗x, (1 − F_14F_25)(1 − F_14F_36) a⊗x⟩ ≥ 0; spectral sum (65)–(67) for PSD C = Σ|v_i⟩⟨v_i|; (36) then follows from Lemma 1 via (68).

- Remark 7 (text p. 13). Verbatim: "Proposition 4 shows that the positivity of the quadratic forms associated to the state inversions might also depend on the rank and not only on the dimension."

### 1.7 Proposition 3 (rank 2, self-adjoint, 3 copies, text p. 10–11, rendered)

Verbatim statement: "Proposition 3. If C ∈ L(H1 ⊗ H2 ⊗ H3) is a self-adjoint rank 2 matrix with one positive and one negative eigenvalue, then q^(3)(−1/2, C) ≥ 0."

Full proof structure as printed (rendered (51)–(56)):

Step A. Pure-state inversion, rendered (51), r = rank 2:
  Q_a^{(3),r} = |a⟩⟨a| − (1/r)(1_{d1}⊗tr_1(|a⟩⟨a|) + 1_{d2}⊗tr_2(|a⟩⟨a|) + tr_3(|a⟩⟨a|)⊗1_{d3}) + (1/r²)(1_{d1d2}⊗tr_12(|a⟩⟨a|) + 1_{d1d3}⊗tr_13(|a⟩⟨a|) + tr_23(|a⟩⟨a|)⊗1_{d2d3}) − (1/r³)‖a‖² 1_{d1d2d3}.
  Let Q̃_a = P_a^⊥ Q_a P_a^⊥, with P_a^⊥ the projection onto ker(|a⟩⟨a|).

Step B. Bound, rendered (52): Q̃_a^{(3),r} ≤ (1/r²)(1 − 1/r).

Step C. Overlap identity, rendered (53): ⟨tr_I(|a⟩⟨a|), tr_I(|x⟩⟨x|)⟩ = ‖tr_{I^C}(|a⟩⟨x|)‖²_2 for any partition {I, I^C} of {1,…,n} (here n = 3).

Step D. Lower bound, rendered (54a–c): ⟨x, −Q̃_a x⟩ = (1/r²) q^(3)(−1, |a⟩⟨x|) − (1/r²)(1 − 1/r)‖a‖²‖x‖² + (1/r)(1 − 1/r)(‖tr_12(|a⟩⟨x|)‖² + ‖tr_13(|a⟩⟨x|)‖² + ‖tr_23(|a⟩⟨x|)‖²) ≥ −(1/r²)(1 − 1/r)‖a‖²‖x‖². The inequality uses (verbatim) "since q^(3)(−1, |a⟩⟨x|) ≥ 0 by Proposition 1."

Step E. Spectral decomposition, rendered (55): for C = |v_1⟩⟨v_1| − |v_2⟩⟨v_2| with v_1 ⊥ v_2 (unnormalized), q^(3)(−1/2, C) = Σ_{i=1}^2 [ (1 − 1/8)‖v_i‖⁴_2 − (1/2)(‖tr_1|v_i⟩⟨v_i|‖² + ‖tr_2|v_i⟩⟨v_i|‖² + ‖tr_3|v_i⟩⟨v_i|‖²) + (1/4)(‖tr_12|v_i⟩⟨v_i|‖² + ‖tr_13|v_i⟩⟨v_i|‖² + ‖tr_23|v_i⟩⟨v_i|‖²) ] − 2⟨v_1, Q̃^{(3)}_{v_2} v_1⟩.

Step F. Final, rendered (56) with r = 2 in (52):
  q^(3)(−1/2, C) = (1/4) Σ_{i=1}^2 Σ_{j=1}^3 (‖v_i‖²_2 − ‖tr_j|v_i⟩⟨v_i|‖²_2) + (1/8)(‖v_1‖²_2 − ‖v_2‖²_2)² ≥ 0.
  The text gives no separate justification for the sign of each bracket in (56) beyond the displayed chain.

Lemmas and results used by Prop 3: Prop 1 (rank one, n = 2, α = −1), identity (53), and the rank-2 bound (52). Prop 3 relies on no other lemma. Lemma 1 is not used in Prop 3.

### 1.8 Theorem 2 proof and Corollary 2 (rank r, n = 2)

- Corollary 2 (text p. 15, extracted only). Verbatim: "For any matrix C ∈ L(H1⊗H2) with rank r, ‖1_{d1} ⊗ tr_1(C) − tr_2(C) ⊗ 1_{d2}‖_∞ ≤ Σ_{i=1}^r σ_i = ‖C‖_1 (81). In particular, for v, w ∈ H, ‖1⊗tr_1(|v⟩⟨w|) − tr_2(|v⟩⟨w|)⊗1‖_∞ ≤ ‖v‖‖w‖ (82)."

- Proof of (45) reduces to (83) q^(1,0)(−1/r, C) ≥ 0 and its analogue (text p. 16, extracted only).

### 1.9 Appendix A and Lemma 2 (n even)

Not extracted. Lemma 2 (text p. 19, extracted only) concerns n even and m < n and is used for the saturation example, Appendix A. Not needed for M_k.

---

## Part 2. Search: inequalities for sums of squared partial-trace norms

### 2.1 Audenaert (as quoted in [CRW] Eq. (1); [Aud] not fetched)

Verbatim quote from [CRW] intro (extracted, text p. 2): "in [Aud07] Audenaert proved that ‖tr_A[M]‖_p + ‖tr_B[M]‖_p ≤ ‖M‖_p + ‖M‖_1 (1) for all positive matrices M and all Schatten p-norms for p ∈ [1, ∞]."

The product form ‖Tr_1 X‖_q ‖Tr_2 X‖_q was not found in any source read here. Search snippet claim "1 + ‖A‖_p ≥ ‖Tr_1 A‖_p + ‖Tr_2 A‖_p" for density matrices is the same statement with ‖M‖_1 = 1; not independently checked against [Aud].

### 2.2 [CRW] normal and rank-r inequality (their Eq. (2), citing [Ric25] = [CR])

Verbatim: "‖tr_A[M]‖²_2 + ‖tr_B[M]‖²_2 ≤ r‖M‖²_2 + (1/r)|tr[M]|² (2) holds for all normal matrices M of rank r." Then: "Whether Eq.(2) also holds beyond normal matrices is an open problem that is especially relevant for r = 2 as this case turns out to be equivalent to the 2-distillability problem for Werner states [Ric25]."

### 2.3 [CRW] exact criterion and Corollary 3 (text p. 16, extracted only)

Verbatim: "an entangled Werner state ρ_α is 2-copy undistillable iff for every rank-2 matrix M ∈ M_{d⊗d}: ‖M_A‖²_2 + ‖M_B‖²_2 ≤ |α|^{-1}‖M‖²_2 + |α| |tr[M]|² (31)." (Extraction shows "2 … |α| tr[M] … + (1/|α|)‖M‖²"; the form above is consistent with [FHPV] (3) and [CR] Theorem 1.)

Verbatim: "It was shown in [Ric25, QGWG24] that Eq.(31) holds (even without the trace term) for all α ∈ [−1/4, 0). We can now extend this region as it follows from Cor.2 (when inserting n = r = p = γ = 2) that ‖M_A‖²_2 + ‖M_B‖²_2 ≤ 3‖M‖²_2 (32). Consequently: Corollary 3. Werner states are 2-copy undistillable for all α ≥ −1/3."

Verbatim: "the constant 3 is best possible in Eq.(32). That is, any further extension of the interval of 2-copy undistillability must take the trace-term in Eq.(31) into account."

### 2.4 [CRW] general-n and rank-r norm inequalities (text p. 13–15, extracted only)

- Proposition 8 (rank r, individual partial traces, any unitarily invariant norm). Verbatim: "If M ∈ M_{dA}⊗M_{dB} has rank r and partial traces A = tr_B[M], B = tr_A[M], then for every unitarily invariant norm: ‖A‖ ≤ ν‖M‖, ‖B‖ ≤ ν‖M‖, with ν := ‖E‖ ‖1_r‖*, where 1_r is the r × r identity matrix and E := diag(1, 0, …, 0). Specifically, ν = r^{1−1/p} if ‖·‖ = ‖·‖_p." (9)

- Proposition 9 (extended Audenaert, any M, n parties, no rank). Verbatim: "If M ∈ M_{d1}⊗…⊗M_{dn} has partial traces M_i, then for all p ∈ [1,∞]: Σ_{i=1}^n ‖M_i‖_p ≤ (n − 1)‖M‖_1 + ‖M‖_p (24)."

- Corollary 2 (rank r, n parties). Verbatim: "If M has rank r and partial traces M_i, then for all p ∈ [1,∞] and γ ≥ 1: Σ_{i=1}^n ‖M_i‖^γ_p ≤ (1 + r^{γ(1−1/p)}(n−1)) ‖M‖^γ_p (25)." The proof for γ = 1 uses (24), Hölder, and the projection onto range(M) (extracted only).

- Proposition 10 (equal dimensions d_i = d, no rank). Verbatim: "Σ_{i=1}^n ‖M_i‖_p ≤ n · d^{(n−1)(1−1/p)} ‖M‖_p (26)."

- Proposition 11 (rank one, γ ≥ 2). Extracted: "If M ∈ M_{dA}⊗M_{dB} has rank one and partial traces A, B, then for any γ ≥ 2: ‖A‖^γ_2 + ‖B‖^γ_2 ≤ ‖M‖^γ_2 + tr[M]^γ (28)." The exponent placement is garbled in extraction. The rank-one case as quoted in [WZ] intro is more reliable: "for rank-one M, ‖Tr_K M‖²_2 + ‖Tr_L M‖²_2 ≤ ‖M‖²_2 + |Tr M|²."

### 2.5 [FHPV] rank-constrained partial-trace inequality (rendered at p. 3 and text p. 9–10)

Theorem A, verbatim: "Let d1, d2, r be positive integers with 1 ≤ r ≤ d1d2, and let C ∈ M_{d1d2}(C) have rank at most r. Then ‖tr_1(C)‖²_F + ‖tr_2(C)‖²_F ≤ r‖C‖²_F + (1/r)|tr(C)|². (4)" Text: "Note that no assumption on positive-semidefiniteness, hermiticity, or normality is made on C."

Corollaries (verbatim): "Corollary B. The two-ququart Werner state ϱ(4, −1/2) is not two-copy distillable." "Corollary C. For every d ≥ 2, the Werner state ϱ(d, α) is two-copy undistillable if and only if α ≥ −1/2."

[FHPV] Theorem 2.1 restates [CR, Theorem 1] in norm form (text p. 2, extracted only): "every C ∈ M_{d²}(C) with rank(C) ≤ 2 satisfies ‖tr_1 C‖²_F + ‖tr_2 C‖²_F ≤ (1/|α|)‖C‖²_F + |α| |tr(C)|²" (3), for α ∈ [−1, 0). [FHPV] also states: "Costa Rico and Wolf [11] prove that (3) holds for every rank-two C when α ≥ −1/3."

Proof uses Lemma 6.4 (rank-one partial-trace inequality, cited there as [10, Proposition 1], i.e. [CR]) and Lemma 6.6 (four-state marginal identity, [8, Eq. (13)]), with the balanced rank-r decomposition Lemma 7.1 (text p. 18, extracted only). Step 2 (56): ‖Φ(x_i y_i*)‖² ≤ δ_i² + |τ|²; Step 3 (63): cross terms ≤ δ_iδ_j + |g_ij|²; Step 4 combines these (64). [FHPV] states Lemma 6.5 is not used in the proof of Theorem A.

### 2.6 [WZ] nuclear-norm dimension-free two-party bound (text p. 3, extracted only)

Verbatim: "Theorem 1.1 (Sharp quadratic partial-trace inequality). For every X ∈ L(K⊗L), ‖Tr_K X‖²_2 + ‖Tr_L X‖²_2 ≤ ‖X‖²_1 + |Tr X|². (5) Neither coefficient on the right can be decreased while the other is held fixed."

[WZ] also quote: "Proposition 11 of [32] gives, for rank-one M, ‖Tr_K M‖²_2 + ‖Tr_L M‖²_2 ≤ ‖M‖²_2 + |Tr M|²"; and "[29] prove, for rank M ≤ r, ‖Tr_K M‖²_2 + ‖Tr_L M‖²_2 ≤ r‖M‖²_2 + r^{−1}|Tr M|²." ([29] = [FHPV].)

Observation (from the quoted inequalities, not stated in [WZ]): combining (5) with the bound ‖X‖_1 ≤ √r ‖X‖_2 for rank r (their (8)) gives a rank-r bound with |Tr X|² coefficient 1, not 1/r. The 1/r coefficient is what [FHPV] (4) adds.

### 2.7 [LLH] operator inequality for PSD block matrices (extracted only)

Verbatim: "Let A = [A_{i,j}]_{i,j=1}^m ∈ M_m(M_n) be positive semidefinite. Then (tr A) I_{mn} − (tr_2 A) ⊗ I_n ≥ ± I_m ⊗ (tr_1 A) − A."
Context: generalises Ando's result and Lin (Canad. Math. Bull. 59 (2016) 585–591). This is an operator inequality, not a Frobenius-norm sum bound.
The search query "Lin Kai Ru" did not return a paper with the form ‖Tr_1 X‖²_F + ‖Tr_2 X‖²_F ≤ …; [LLH] was the closest match, and no Lin–Kai–Ru result was found.

### 2.8 [Ras] Rastegin (extracted abstract only)

Verbatim abstract: "For any such operator, we obtain upper bounds on norms of its partial trace in terms of the corresponding dimensionality and norms of this operator. Similar inequalities, but in the opposite direction, are obtained for certain anti-norms of positive matrices." The norms form a two-parameter family including Ky Fan and Schatten norms. Proposition 2 (extracted only) "is an extension of the statement proved for the Schatten norms in [39]." Not a Frobenius-squared sum over subsystems. Not fetched beyond the abstract and table of contents.

### 2.9 Carlen–Lieb (search only, not fetched)

The search returned Carlen–Lieb, "Remainder Terms for Some Quantum Entropy Inequalities", arXiv:1402.3840, which concerns subadditivity, Pinsker and monotonicity of von Neumann relative entropy. Not a partial-trace norm inequality. Not relevant to M_k.

---

## Part 3. [WZ] Wu–Zou: proof mechanism and all-n status

### 3.1 Theorems (text pp. 2–4, extracted only)

- Theorem 1.2 (exterior square). Verbatim: "Every orthonormal tripartite pair satisfies 3p_3(u,v) − p_2(u,v) ≤ √(a(u)a(v)). (9) The constant is optimal in every set of local dimensions containing a 2×2×2 subspace." Here a(u) = Σ_{|S|=2} ‖Π_S(u⊗u)‖_2 (6), p_2(u,v) = Σ_{|S|=2}‖Π_S(u⊗v)‖_2 (7), p_3(u,v) = ‖P_1^− P_2^− P_3^−(u⊗v)‖_2 (8).

- Theorem 1.3 (PSD rank two). Verbatim: "If C ⪰ 0 and rank C ≤ 2, then S(C) ≥ 0, (10); q_3(C) ≥ (2‖C‖²_2 − |Tr C|²)/8 ≥ 0, (11) where S(C) = 3‖C‖²_2 + Σ_i ‖Tr_ī C‖²_2 − 2 Σ_i ‖Tr_i C‖²_2. (12)" The extraction prints "2 Tr C² − (Tr C)²" in (11); the proof shows the quantity is 2‖C‖²_2 − |Tr C|² = (λ−µ)² ≥ 0 for C = λP_u + µP_v.

- Equivalent normalized form (13): 3S_L(C) + Σ_i S_L(C_i) ≤ 2 Σ_i S_L(C_ī), S_L(ρ) = 1 − Tr ρ². The extraction says "Wyderka and Gühne proved (13) for all three-qubit states [50]; Theorem 1.3 allows arbitrary local dimensions under the rank-two hypothesis."

- Naming note: the normal rank-two result is Corollary 6.1 in [WZ], not a theorem.

### 3.2 Per-copy mechanism

Intro (verbatim): "The first one compresses each bipartite cut without a dimension or rank penalty. Then the second one restores the common two-plane compatibility across the three cuts, and the third statement converts that geometry into the required distillation inequality. Their composition is the three-copy mechanism."

Theorem 1.2 proof (text p. 9, extracted only): For each k ∈ {1,2,3}, with {i,j,k} = {1,2,3}, set X_k = Tr_k|u⟩⟨v| ∈ L(H_i⊗H_j). Using the transition identity ‖Tr_S|u⟩⟨v|‖²_2 = Tr(ρ^u_S ρ^v_S) (27) and u ⊥ v, the cutwise estimate is (28): y_ik + y_jk − x_k ≤ √(e_k(u) e_k(v)), where x_k = ‖X_k‖²_2, y_ik = ‖Tr_i X_k‖²_2, y_jk = ‖Tr_j X_k‖²_2. Summing over k (each y_ij counted twice) and applying Cauchy–Schwarz gives Σ_{i<j} 2y_ij − Σ_k x_k ≤ Σ_k √(e_k(u)e_k(v)) ≤ √(Σ_k e_k(u)) √(Σ_k e_k(v)). Then (19) and (16) yield 3p_3 − p_2 ≤ √(a(u)a(v)).

Remark 5.2 (verbatim): "The nuclear norm in Theorem 1.1 is not replaced by a rank bound. Instead, Lemma 5.1 keeps the second compound matrix of X_k = U_k V_k†. Only after obtaining the three cutwise geometric means in (28) is the ordinary Cauchy–Schwarz inequality applied."

So the per-copy input is Theorem 1.1 applied to each cut (through the nuclear norm), and the cross-copy input is Cauchy–Schwarz over the three cuts, which is the Plücker step.

### 3.3 PSD rank-two route (text pp. 4–5, 10)

Exact bridge (Prop 2.1, (22), extracted): for C = λP_u + µP_v with u ⊥ v, S(C) = 4[λ²a(u) + µ²a(v) + 2λµ(p_2(u,v) − 3p_3(u,v))]. Remark 2.2 (extracted only) turns this into "(1/4) S(C) ≥ (λ√a(u) − µ√a(v))²", which is the square used for (29) and Theorem 1.3.

### 3.4 Normal rank-two route (Corollary 6.1, text p. 10, extracted only)

Verbatim: "Corollary 6.1 (Normal rank-two endpoint). Every normal tripartite operator C of rank at most two obeys q_3(C) ≥ 0." Proof: write C = z_1 P_u + z_2 P_v with u ⊥ v; put A = q_3(P_u), B = q_3(P_v), Z = b_3(P_u, P_v) ∈ R. Theorem 1.3 applied to positive spectral pairs gives α²A + β²B + 2αβZ ≥ 0 (α,β ≥ 0), so Z ≥ −√(AB). Verbatim: "Costa Rico's opposite-sign theorem gives α²A + β²B − 2αβZ ≥ 0 (α, β > 0), and hence Z ≤ √(AB). Thus |Z| ≤ √(AB)". The opposite-sign statement cited is [CR, Prop 3] as quoted by [WZ]: "q_3(αP_u − βP_v) ≥ 0 (u ⊥ v, α, β > 0)."

### 3.5 Non-normal (Section 7, extracted only)

Prop 7.1 (exact crossed-Gram reduction). Verbatim: "q_3(z_1A_1 + z_2A_2) ≥ 0 for all z_1, z_2 ∈ C if and only if G(u_1,u_2;v_1,v_2) = [[q_3(A_1), b_3(A_1,A_2)],[b_3(A_1,A_2), q_3(A_2)]] ⪰ 0 (31)", with A_r = |u_r⟩⟨v_r|. Equivalent scalar form (32): |b_3(A_1,A_2)|² ≤ q_3(A_1) q_3(A_2).

### 3.6 All-n status

[WZ] treat three copies only. Apart from definitions (k-copy distillability, q_k(α,C) in (2), and the general [k] notation), no statement for general k or n is made for PSD C or any C. Theorem 1.1 is stated for two factors K⊗L. Verbatim WZ on dimension: "Theorem 1.3 allows arbitrary local dimensions under the rank-two hypothesis."

---

## Part 4. Summary of gaps and status

- Open in [CR]: Conjecture 2 (all n, rank r). Open in [CR] for n = 2, r = 2 in the form (47)/(48); this is now settled by [FHPV] Theorem A (rank ≤ r, no normality or PSD). So the n = 2, r = 2 inequality (48) at α = −1/2 is established in [FHPV] (their Theorem A and Corollary B). This is a literature status, not a check of the M_k conjecture itself.
- Open in [CRW]: Eq. (2) beyond normal matrices for r ≥ 2 (their open problem). [FHPV] Theorem A is exactly the rank-r inequality of this type with the 1/r coefficient, for all C.
- Three copies: [CR] Prop 3 covers self-adjoint rank 2 with one positive and one negative eigenvalue. [WZ] Thm 1.3 covers PSD rank 2 (any local dimension). [WZ] Cor 6.1 covers normal rank 2 (via [CR] Prop 3 + polarization). Non-normal rank 2 remains open except when [WZ] Section 7 criteria apply.
- For general k or n: [CR] Prop 2 (rank-free, requires |α| ≤ 1/max d_i). [CRW] Corollary 2 and Proposition 9 (no rank restriction, constants depending on n, p, r). No sharp all-k result for PSD or general C was found in these sources.

Sources read: [CR] full text except Appendix A; [FHPV] Sections 2, 3, 6 (statements), 8 (proof of Theorem A, Steps 1–4); [CRW] Sections 1, 2, 3 (statements), 4 (Props 8–11, Cor 2–3, Eqs. (1)–(2), (9), (24)–(32)); [WZ] Sections 1, 2, 5, 6, 7 (statements); [LLH] Theorem 2.2; [Ras] abstract and table of contents only.
