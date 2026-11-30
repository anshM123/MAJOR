# Agent PS: the pure-state decomposition relaxation of RI_N at N = 9

Brief: write Π = aaᵀ + bbᵀ, impose the pure-state LP (MacWilliams for K = 1, shadow, A₁ = 0) on every ψ in ran Π,
together with Π's own LP + shadow and the Gram / Cauchy–Schwarz structure of the cross terms. Then test whether this
excludes the fake N = 9 enumerator of RIasy §4.

Nothing here is committed. The user's repo and the other agents' files were read and not modified. Labels:
**[proved]** means the argument is written here; **[exact]** means python-flint rational arithmetic; **[numerical]**
means floating point (Clarabel or HiGHS).

Conventions are those of `lpasy.py` (NOTES.md §7): A_j = ¼Σ_{wt E=j}|Tr ΠE|², B_j = ½Σ_{wt E=j}‖ΠEΠ‖²_F, and
q_N = (4/3^N)Σ_j(−½)^{N−j}A_j. K = Krawtchouk matrix of (x+8y, x−y), Ks = that of (4x+2y, x−y).

---

## 0. Verdict

1. **The pure-state decomposition adds nothing to LP + shadow, at any N [proved, §2].**
   - Every LP + shadow point (A, B) lifts exactly to a feasible point of the full relaxation: the "Werner lift"
     C_j = diag(A_j, c_j, c_j, c_j), with c_j = (B_j − A_j)/3.
   - The full relaxation has everything in the brief and more:
     - the 4×4 Gram tensor per weight class, PSD (this is every Cauchy–Schwarz between ⟨a|E|a⟩, ⟨b|E|b⟩ and
       ⟨a|E|b⟩);
     - MacWilliams at the operator level, on ran Π ⊗ ran Π;
     - the shadow at the operator level, PSD as a 4×4 operator;
     - the pure-state LP of every ψ = xa + yb, real or complex.
   - Under the lift, every pure state in the range has the same enumerator, A^ψ = (2A + B)/3. This satisfies the
     whole pure-state LP.
2. **N = 9: the value is still −5515759/22425216 = −0.245962. The fake point is NOT excluded.**
   - The fake point lifts exactly (`ps_lift.py`) [exact]. So do the N = 11 and 13 vertices.
   - The SDP without any symmetry reduction, with sampled pure-state constraints added (`ps_sdp.py`), reproduces the
     LP value [numerical]:

     | N | 3 | 5 | 7 | 8 | 9 | 11 |
     |---|---|---|---|---|---|---|
     | value | 3/2 | 0.625 | 0.231849 | 0.142860 | −0.245962 | −0.63954 |

     Validation: N = 3 gives 3/2 and N = 5 gives 5/8 (attained by [[5,1,3]]₃); N = 7 gives the LP value 1239/5344.
   - So there is no certificate to extract. Because the relaxation equals the LP at every N, its values at N ≥ 10 are
     the LP values of RIasy §3, all negative.
3. **The user's logical-information constraint (STRONGLY_BALANCED.md item 3) can be written in these variables, and
   it does not bite [proved + exact, §3].**
   - In the support-resolved Gram tensor, G_T = 2·3^{−|T|} Σ_{S⊆T} C_S restricted to the Bloch block. Its trace is
     Tr G_T = 2·3^{−|T|} Σ_{S⊆T}(B_S − A_S), which reproduces b_ij − a_ij = (9/2)Tr G_ij.
   - Averaging over sites and over the frame gives the strongest symmetric consequence:
     g(t₁) + g(t₂) + g(t₃) ≤ 3 for t₁ + t₂ + t₃ ≤ N, with g(t) = 2·3^{−t} Σ_k C(t,k)/C(N,k)·(B_k − A_k).
   - At the fake point, g(3) = 0.2023, so the 3 + 3 + 3 cover gives 0.607 ≤ 3.
   - Over the whole LP + shadow polytope, the largest partition sum (excluding t₁ = N, where g(N) = 3 is an identity)
     is 2284969/1222844 = 1.869 at N = 9, at (3, 3, 3), and ≤ 1.87 for every N = 5…13. So the constraint is implied
     by LP + shadow there, and the optimum is unchanged for N = 3…13 [exact vertices].
   - Item 4 (cross-weight, K_S = V†∏O_iV) is **not** representable as a constraint on enumerator data: for fixed O_i
     it is linear in Π. Its useful forms use O_i adapted to Π, which is degree ≥ 3 (§3.2).
4. **The structural reason, and the next step (§4).** All the data are two-replica data on ran Π ⊗ ran Π. The problem
   is covariant under the U(2) choice of basis (a, b), so twirling is free. After the twirl the only information left
   is:
   - (A, B);
   - the triplet sector u = (2A + B)/3 (= the CP¹-average of the pure-state enumerators);
   - the singlet sector w = 2A − B.

   Both sectors are linear functions of A, by MacWilliams. A pure-state argument can therefore bite only through a
   pure-state constraint stronger than the pure-state LP: one that shows u_fake is not an average of genuine 1-uniform
   pure enumerators at N = 9. That needs at least three replicas. The natural object is the compressed three-replica
   tensor (X^{⊗3})† · X^{⊗3} on (ℂ²)^{⊗3}. In it, the rank-two condition Λ³(ran Π) = 0 is automatic, because Λ³ℂ² = 0.
   This overlaps agent RI's programme, which I did not duplicate.

---

## 1. Variables and exact relations (step 1 of the brief)

Let X = [a b] (3^N × 2, real) and M_E = X†EX (2×2). Write M_E = Σ_μ w_μ(E)σ_μ with μ = 0, x, y, z and
w_μ = Tr(M_Eσ_μ)/2. For ψ = Xx with Bloch vector r of xx†, ⟨ψ|E|ψ⟩ = w(E)·(1, r). Per weight class:

    C_j = Σ_{wt E=j} Re[w(E)w(E)†]     (real symmetric 4×4, the Gram tensor),
    T_j = Σ_{wt E=j} M_E ⊗ M_E† = Σ_{μν} C_j[μν] σ_μ⊗σ_ν.

**[proved; checked numerically by brute force, N = 2, 3, 4, `check_identities.py`]**
- A_j = C_j[00], B_j = Tr C_j. The pure-state enumerator of ψ is A^ψ_j = (1, r)ᵀC_j(1, r).
- In the basis (α, β, σ) = (⟨a|E|a⟩, ⟨b|E|b⟩, ⟨a|E|b⟩ + ⟨b|E|a⟩), the (0, x, z) block is the brief's 3×3 Gram matrix,
  up to the linear change w₀ = (α+β)/2, w_z = (α−β)/2, w_x = σ/2. The y entry is Σ|⟨a|E|b⟩ − ⟨b|E|a⟩|²/4, which is
  seen only by complex ψ.
- Realness of a, b and closure of each weight class under E → Ē and E → E† make C_j real, with C_j[y, 0/x/z] = 0.
- C_0 = e₀e₀ᵀ, and C_1 = 0 by strong balance.
- **Gram PSD:** C_j ⪰ 0. This is equivalent to the Choi matrix of ρ ↦ ΣM_EρM_E† being PSD, and it contains every
  Cauchy–Schwarz inequality between the cross sums.
- **Operator MacWilliams:** T_m F = 3^{−N} Σ_j K_mj T_j, with F the swap on ℂ²⊗ℂ². Proof: Q(x,y) = Σ_E x^{N−wt}y^{wt}
  E⊗E† = ⊗_ν((x−y)I + 3yF_ν) gives Q(x,y)F = 3^{−N}Q(x+8y, x−y). Then compress with X⊗X, using
  [F, Π⊗Π] = 0.
  - The trace gives Π's MacWilliams.
  - Since (ψψ*)σ(ψψ*) = Tr(σψψ*)ψψ*, it also gives the pure-state MacWilliams (A^ψ = B^ψ = 3^{−N}KA^ψ) for every ψ.
- **Operator shadow:** Σ_j Ks_mj T_j ⪰ 0. Proof: Tr[W·⊗(xP₊ + yP₋)] ≥ 0 for any PSD W on two replicas, and
  ⊗(xP₊ + yP₋) = 6^{−N} Σ_j(4x+2y)^{N−j}(x−y)^j Q_j. Take W = (X⊗X)Z(X⊗X)† for any PSD 4×4 Z.
  - This contains Π's shadow (Z = I) and every pure-state shadow (Z = ρ⊗ρ), and it is strictly more as a matrix
    condition.

## 2. The relaxation equals LP + shadow

**Proposition PS1 [proved].** Let R_N^{PS} be the set of (C_j) satisfying all the constraints of §1, plus the pure-state
LP of every ψ in the range. Its image under (A_j, B_j) = (C_j[00], Tr C_j) is exactly the LP + shadow polytope of
Prop 19 / `lpasy.py`.

*Proof.*
- ⊆: Take traces. Tr T_m = 4A_m and Tr(T_mF) = 2B_m give MacWilliams; the trace of the shadow operator gives Π's shadow;
  B_j − A_j is the trace of the PSD Bloch block, so B_j ≥ A_j.
- ⊇: Use the Werner lift C_j = diag(A_j, c_j, c_j, c_j), c_j = (B_j − A_j)/3 ≥ 0.
  - T_j = (A_j − c_j)I + 2c_jF is Bell-diagonal, with eigenvalue (2A_j + B_j)/3 on the triplet and 2A_j − B_j on the
    singlet.
  - Using 3^{−N}KA = B/2 and K² = 9^N·I (so 3^{−N}KB = 2A), the triplet vector u = (2A+B)/3 is self-dual and the
    singlet vector w = 2A − B is anti-self-dual. That is operator MacWilliams.
  - Substituting into the polynomials, B(4x+2y, x−y) = 2A(4x−2y, x+y), so Ks·B = 2(−1)^m Ks·A. Hence
    Ks·u = (2/3)(1 + (−1)^m)S_m ≥ 0 and Ks·w = 2(1 − (−1)^m)S_m ≥ 0. That is operator shadow.
  - Every ψ has A^ψ = A + c|r|² = u, with u₀ = 1, u₁ = 0, Σu = 3^N and u ≥ 0. Since u is self-dual with nonnegative
    shadow, the pure-state LP holds for all ψ.
∎

The odd pure-state shadows vanish, which is the qutrit analogue of Rains' K = 1 rule. This is automatic.

**Checks.**
- `ps_lift.py`, log `ps_lift.log` [exact]: every condition holds at the exact LP vertices N = 9, 11, 13. At N = 9 the
  common pure-state enumerator is A^ψ = (1, 0, 74376/5309, 9724416/58399, 25667658/58399, 15462288/58399, 280140/5309,
  185837112/58399, 513762192/58399, 395055776/58399).
- `ps_sdp.py`, log `ps_sdp.log` [numerical]: the full SDP with no symmetry reduction (3×3 PSD block plus y per
  weight, 4×4 operator MacWilliams, 8×8 real-embedded shadow PSD), plus the explicit pure-state LP at 39 sampled
  ψ = cos θ·a + e^{iφ} sin θ·b. The values are in §0.2: they equal the LP to 8 digits at N = 3…9, and to 1e−6 at
  N = 11, where Clarabel reports optimal_inaccurate.

So the brief's step 4 does not arise. The value at N = 9 is negative, and by RIA1 (tensor stability; here it simply
equals the LP) it is negative for every N ≥ 9.

## 3. The user's constraints (STRONGLY_BALANCED.md)

### 3.1 Item 3 (logical-information compatibility)

**Representation [proved].** Tr_{T^c}Y = 3^{−|T|}Σ_{supp E⊆T}Tr(E†Y)E_T and Tr(E†Vσ_αV†) = 2·conj w_α(E). These give

    G_T[αβ] = 2·3^{−|T|} Σ_{supp E⊆T} Re(w_α w̄_β) = 2·3^{−|T|} Σ_{S⊆T} C_S[αβ],   α, β ∈ {x, y, z}.

This is the Bloch block of the support-resolved Gram tensor. With balance, the two-site case is b_ij − a_ij =
(9/2)Tr G_ij, as the user states.

**Symmetric form [proved].**
- Average the orthonormal frame (u₁, u₂, u₃) over SO(3) Haar: E[u_iᵀGu_i] = Tr G/3.
- Then average over site permutations. This gives g(t₁) + g(t₂) + g(t₃) ≤ 3 for t₁ + t₂ + t₃ ≤ N.
- Conversely, all the constraints are covariant under the U(2) basis change, which acts on G_T by SO(3) conjugation,
  and the objective is invariant. So the relaxation optimum is attained at isotropic G_T = (g/3)I. There the condition
  is exactly this linear one, so nothing is lost by the twirl.
- g(N) = 3 and g(N−1) = 1 are identities [proved: Σ_k kB_k = 16N·3^{N−2} and Σ_k kA_k = 4N·3^{N−2} on balanced data].

**Effect [exact].**
- `ps_logical.py`, log `ps_logical.log`: with all partitions added to LP + shadow, the optimum is unchanged for
  N = 3…13. It is the same exact vertex, and the logical rows are never active.
- At the fake N = 9 point: g(t) = (0, 0, 0, 0.2023, 0.2697, 0.2767, 0.2588, 0.4631, 1, 3).
- `ps_logical_max.py`, log `ps_logical_max.log`: the maximum of g(t₁)+g(t₂)+g(t₃) (t₁ < N) over the whole LP + shadow
  polytope is
  - 11/9 (N = 5), 1.4825 (6), 1.4566 (7), 1.7504 (8);
  - **2284969/1222844 = 1.8686 (N = 9, at 3+3+3)**;
  - 1.7655 (10), 1.7695 (11), 1.8131 (12), 1.7677 (13).

  So item 3 is implied by LP + shadow at every N ≤ 13. The fake point's Werner lift satisfies it for every family of
  disjoint regions and every frame. The binding direction (λ₁(G_S) + λ₂(G_T) ≤ 1 with anisotropic G) only helps on
  data that the objective cannot see.

### 3.2 Item 4 (cross-weight constraint)

**Not representable [proved, as a statement about degrees].**
- For fixed contractions O_i, K_S = V†(∏O_i)V is linear in V⊗V̄, i.e. degree 1 in Π. It is not a function of
  weight-class sums.
- Its degree-2 consequences, such as det K ⪰ 0, i.e. Tr[(X⊗X)|a∧b⟩⟨a∧b|] ≥ 0, are positivity statements of a PSD
  two-replica operator against Π⊗Π. Once O_i is twirled over local unitaries (free for the same reason as above), these
  lie in the triplet and singlet shadow cones, which LP + shadow already contains (§2).
- I did not check the real O(3) twirl separately. The repo's `two_replica_balanced.py` (real two-replica = Prop 19)
  covers that case numerically.
- The content of item 4 that is not already in the LP comes from O_i chosen from Π itself, for example from its
  marginals R_T. That is degree ≥ 3 in Π, i.e. three replicas.

## 4. Where a pure-state argument could still bite (next step)

- By §2–3, every constraint that is two-replica in (a, b) and covariant under the basis choice reduces to constraints
  on (A, B) through the two sectors u = (2A+B)/3 and w = 2A − B. All pure-state LP data of the range are just u.
- Pure-state LP-type information is exhausted. A pure-state proof needs a constraint on 1-uniform pure states of 9
  qutrits that the pure-state LP does not imply, and that u_fake violates. Examples:
  - a K = 1 three-replica / Rains degree-3 generalised shadow;
  - a Munné–Nemec–Huber-type moment SDP ported to qutrits.
- Concretely, the next object is the compressed three-replica tensor T^{(3)} = (X^{⊗3})†(Σ E₁⊗E₂⊗E₃ ⋯)X^{⊗3} on
  (ℂ²)^{⊗3}, S_N- and SU(2)-twirled.
  - The rank-two condition is built in, since Λ³ℂ² = 0.
  - Pure-state three-replica constraints are its restrictions to ρ^{⊗3}.
  - This should be coordinated with agent RI, whose three-replica relaxations at N = 9 impose Λ³ = 0 explicitly.
- If that is negative at N = 9, it is dead for every N ≥ 11 by RIA1.

## Files

- `ps_core.py`: Gram tensor, operator map and brute-force C_j.
- `check_identities.py`: numerical check of every §1 relation at N = 2, 3, 4.
- `ps_sdp.py` (log `ps_sdp.log`): the full SDP.
- `ps_lift.py` (log `ps_lift.log`): the exact Werner-lift certificate at N = 9, 11, 13.
- `ps_logical.py` (log `ps_logical.log`): the LP plus the user's item 3.
- `ps_logical_max.py` (log `ps_logical_max.log`): item 3 is implied by LP + shadow at N = 5…13.
- The scripts import `../agentRIasy/lpasy.py`, which was not modified.
