# agentSHD: proofs for the u = v shadow (rank-2 C)

Labels: **PROVED** (full proof here, every step checked in `chk.py` → `chk.out`, tag [..]), **NUMERICAL**, **CONJECTURE**, **REFUTED** (exact counterexample).
Run: `cd lemma/agentSHD && python3 -I chk.py > chk.out` (about 10 s).

## 0. Conventions

- Sites 1..n, each C^d. F_R swaps the two copies on R; P^s = (1+F)/2, P^a = (1−F)/2 per site; Π_T = ⊗_{j∈T}P^a_j ⊗_{j∉T}P^s_j.
- For operators X, Y: p_T(X, Y) := Tr[Π_T(X⊗Y)], p_T(X) := p_T(X, X). For PSD X, Y every p_T(X, Y) ≥ 0. p_T(X, Y) = p_T(Y, X) (Π_T commutes with the total swap).
- t = 2/3, λ = 1 + 2t = 7/3. Three coefficient vectors on k = |T|:
  - c1(k) = (−1)^k(λ^k − 1) + 2t·[k odd]   (T1)
  - c2(k) = (−1)^k(λ^k − 1) + 2t^k·[k odd]  (T2, TWB Prop F)
  - c3(k) = (−1)^k(λ^k − 1) − 2t·[k odd]   (T3, Hermitian indefinite C)
- Φ_c(X, Y) := Σ_T c(|T|) p_T(X, Y) (symmetric bilinear), Φ_c(X) := Φ_c(X, X).
- For a unit vector x write s(x)_T := p_T(xx†) (self law), and for x, y: q(x, y)_T := p_T(xx†, yy†) = ⟨xy|Π_T|xy⟩ (cross law).

## 1. Pattern form, and T2 ⇒ T1 (PROVED)

**Proposition 1.1.** Let C ⪰ 0 have rank ≤ 2 with eigenvalues α, β, and let q_n(C) = Σ_J (−2/5)^{|J|}‖Tr_J C‖². Then

  (5/3)^n [ q_n(C) − (3/5)^n(α² + β² − (4/3)αβ) ] = Φ_{c1}(C).   [ID1]

So SV_n for PSD C (target T1) is exactly Φ_{c1}(C) ≥ 0.

*Proof.* ‖Tr_J C‖² = Tr[F_{J^c}(C⊗C)], and per site s·1 + F = (1+s)P^s + (s−1)P^a. With s = −2/5 this gives q_n = (3/5)^n Σ_T (−λ)^{|T|} p_T. Also Σ_T(−1)^{|T|}Π_T = F_{[n]}, so Σ_T(−1)^{|T|}p_T = Tr C² = α² + β². And Σ_{T odd}Π_T = (1 − F_{[n]})/2, so Σ_{T odd}p_T = ((Tr C)² − Tr C²)/2 = αβ. Finally (4/3) = 2t. ∎

For Hermitian C of rank 2 with eigenvalues α > 0 > −β, Σ_{odd}p_T = −αβ, and the same computation shows that **SV_n ⟺ Φ_{c3}(C) ≥ 0** (target T3).

**Corollary 1.2 (T2 ⇒ T1).** c1(k) − c2(k) = 2(t − t^k)[k odd] ≥ 0, and p_T(C) ≥ 0 for C ⪰ 0. So Φ_{c1}(C) ≥ Φ_{c2}(C). [ID3]

**Facts used throughout.** c(0) = 0 for all three; c1(1) = c2(1) = 0; c(2j) = λ^{2j} − 1 ≥ 0 for all three. [ID4]

## 2. The three-law reduction (PROVED)

**Lemma 2.1.** For any two vectors u0, u1 and real α, β, the operator C = αu0u0† + βu1u1† satisfies

  p_T(C) = α² s(u0)_T + β² s(u1)_T + 2αβ q(u0, u1)_T.   [ID2]

Self laws vanish on odd T. The cross law has odd mass Σ_{T odd} q_T = (1 − |⟨u0|u1⟩|²)/2.

*Proof.* Expand C⊗C. Then ⟨u1u0|Π_T|u1u0⟩ = ⟨u0u1|F Π_T F|u0u1⟩ = q_T. Also F|xx⟩ = |xx⟩ and FΠ_T = (−1)^{|T|}Π_T, so s_T = 0 for odd T. Finally Σ_{odd}Π_T = (1 − F)/2. ∎

**Corollary 2.2.** Let c be any of c1, c2, c3. Put S := Φ_c(u0u0†) = Σ_T c s(u0)_T ≥ 0 and S′ := Φ_c(u1u1†) ≥ 0; both are ≥ 0 because self laws live on even T, where c ≥ 0. Put Q := Φ_c(u0u0†, u1u1†) = Σ_T c(|T|) q_T. Then Φ_c(αP0 + βP1) = α²S + β²S′ + 2αβQ, and:
- **T1 / T2 ⟺ Q ≥ −√(S S′)** for every orthonormal pair (u0, u1) (with c1, c2 respectively);
- **T3 ⟺ Q ≤ √(S S′)** for every orthonormal pair (with c3, C = αP0 − βP1). [ID5]

## 3. Thinning lemma for a product vector (PROVED, all n, d)

**Lemma 3.1.** Let π = ⊗_j π_j be a unit product vector, and fix a product orthonormal basis {|x⟩} with |0⟩_j = π_j. Let E(x) = {j : x_j ≠ 0}. Then for every vector w:

  q(π, w)_T = Σ_x |w_x|² 2^{−|E(x)|} [T ⊆ E(x)],

and therefore

  Φ_c(ππ†, ww†) = Σ_x |w_x|² g_c(|E(x)|),  where g_c(m) := 2^{−m} Σ_k C(m,k) c(k).   [THIN4]

*Proof.* Per site, (⟨0|⊗1)P^s(|0⟩⊗1) = ½(1 + |0⟩⟨0|) and (⟨0|⊗1)P^a(|0⟩⊗1) = ½(1 − |0⟩⟨0|), since (⟨0|⊗1)F(|0⟩⊗1) = |0⟩⟨0|. Both are diagonal, so ⟨πw|Π_T|πw⟩ = Σ_x|w_x|² Π_{j∈T}½[x_j≠0] Π_{j∉T}(½[x_j≠0] + [x_j=0]). This equals 2^{−|E|} if T ⊆ E(x), and 0 otherwise. Summing c(|T|) over T ⊆ E gives g_c. ∎

**Closed forms** [THIN1]. For m ≥ 1:
- g_{c2}(m) = (−t)^m + ((1+t)^m − (1−t)^m)/2^m;
- g_{c1}(m) = t + (−t)^m;
- g_{c3}(m) = (−t)^m − t.

All three vanish at m = 0, and g_{c1}(1) = g_{c2}(1) = 0.

**Signs (t ∈ [0, 1]).** [THIN2, THIN3]
- g_{c2} ≥ 0, because 2^m g_{c2}(m) ≥ (1+t)^m − (1−t)^m − (2t)^m ≥ 0 (superadditivity of x^m with a = 1−t, b = 2t).
- g_{c1} ≥ 0.
- g_{c3} ≤ 0.

## 4. Theorem P: the range contains a product vector (PROVED, all n, all d, t ∈ [0, 1])

**Theorem P.** Let C be Hermitian of rank ≤ 2, and suppose range(C) contains a product vector π.
- If C ⪰ 0, then T2 and T1 hold: Φ_{c2}(C) ≥ 0 and Φ_{c1}(C) ≥ 0. More precisely, writing C = γππ† + ww†, we have Φ_c(C) ≥ Φ_c(ww†) ≥ 0.
- If C is indefinite, T3 holds: Φ_{c3}(C) ≥ 0, i.e. SV_n holds for that Hermitian C.

*Proof (PSD).* Normalise ‖π‖ = 1 and put γ = 1/⟨π|C⁺|π⟩. Then C − γππ† is PSD of rank rank(C) − 1 (standard rank-drop; [P2]). Write C = γππ† + ww†. Then

  Φ_c(C) = γ²Φ_c(ππ†) + 2γΦ_c(ππ†, ww†) + Φ_c(ww†).

- First term: s(π) = δ_∅ for a product π, and c(0) = 0, so it vanishes.
- Second term: ≥ 0 by Lemma 3.1, since g ≥ 0 for c1 and c2.
- Third term: ≥ 0 by Corollary 2.2. ∎ [P1, P2, P3]

*Proof (indefinite).* The inertia of C is (1, 1). Put κ = ⟨π|C⁺|π⟩.
- **κ ≠ 0.** C − ππ†/κ has rank 1, because it annihilates C⁺π ≠ 0. Inertia is additive when ranks add, so C = ±(γππ† − ww†) with γ > 0. Then Φ_{c3}(C) = Φ_{c3}(ww†) − 2γΦ_{c3}(ππ†, ww†) ≥ 0, because g_{c3} ≤ 0.
- **κ = 0.** Replace C by C + εu0u0†, where u0 is the positive eigenvector. Then κ_ε ≠ 0, since π has a nonzero u0-component (otherwise κ = −1/β). Both sides of SV_n are continuous in ε, so the result follows as ε → 0. ∎ [P1]

**Corollary P′ (any rank).** Φ_{c} ≥ 0 (c = c1, c2) on every separable PSD operator, and on every operator of the form σ + ww† with σ separable. *Proof:* expand bilinearly. Each cross term between a product vector and any vector is ≥ 0 by Lemma 3.1, and each pure term is ≥ 0. ∎ [P4]

**Scope.**
- The class contains GHZ (both eigenvectors are products), the W-core (|0ⁿ⟩, W_n), GHZ± at α = β, and every frame whose span contains *some* product vector. That includes frames in which both u0 and u1 are entangled across every cut, e.g. u0, u1 ∝ |0ⁿ⟩ ± W_n.
- **All extremal frames found numerically (GHZ± and GHZ_m⊗product, §8) lie in this class.**
- It does not cover generic subspaces: for n ≥ 3 a generic 2-plane contains no product vector, because n(d−1) + 1 < dⁿ − 1.

## 5. Theorem Sp: common spectator (PROVED)

**Theorem Sp.** Let C = C_c ⊗ φφ†, where C_c has rank ≤ 2 on a core of sites and φ is a unit vector on the remaining m sites (arbitrarily entangled). Let M ~ s(φ), aggregated by size; M is even. Then:

  Φ_{c2}(C) = E[λ^M] Φ_{c2}(C_c) + (E[λ^M] − 1) ‖C_c‖² − 2E[λ^M − t^M] O_t,  with O_t = Σ_{T odd} t^{|T|} p_T(C_c).   [SP1]

Consequences:
- If C_c ⪰ 0, then O_t ≤ tσ1σ2 and ‖C_c‖² ≥ 2σ1σ2. Hence Φ_{c2}(C) ≥ E[λ^M]Φ_{c2}(C_c) + 2σ1σ2·E[h(M)], with h(m) = (1−t)λ^m − 1 + t^{m+1}. We have h(0) = 0 and h(m) ≥ 0 for even m ≥ 2 whenever (1−t)λ² ≥ 1, i.e. t ≤ √3/2 [SP2].
- The same algebra gives:
  - Φ_{c1}(C) = E[λ^M]Φ_{c1}(C_c) + (E[λ^M] − 1)(‖C_c‖² − 2tσ1σ2) for C_c ⪰ 0, with t ∈ [0, 1];
  - Φ_{c3}(C) = E[λ^M]Φ_{c3}(C_c) + (E[λ^M] − 1)(σ1² + σ2² − 2tσ1σ2) for indefinite C_c. [SP4]
- **So T1, T2 and T3 for C follow from the same statement for the core.**

*Proof.* Π_T = Π_{T_c} ⊗ Π_{T_R}, so p_T(C) = p_{T_c}(C_c) s(φ)_{T_R}. For even m, c(k+m) − λ^m c(k) equals:
- for c2: (−1)^k(λ^m − 1) + 2t^k(t^m − λ^m)[k odd];
- for c1: (−1)^k(λ^m − 1) + 2t(1 − λ^m)[k odd];
- for c3: (−1)^k(λ^m − 1) + 2t(λ^m − 1)[k odd].

Then sum, using Σ(−1)^k p = ‖C_c‖², Σ_odd p = e₂(C_c) and t^k ≤ t. ∎

**Base cores.**
- One site: Φ_{c1} = Φ_{c2} = 0, and Φ_{c3} = −4t·e₂ ≥ 0.
- Two sites: Φ_{c1,c2} = c(2)p_{12} ≥ 0 for any d. Φ_{c3} ≥ 0 is SV₂ for Hermitian C (proved, NOTES "SV₂ PROVED in general").
- Three qubit sites: T2 holds by the star inequality Σp_jk ≥ 3p_123 (agentT23 Cor 4′) [SP3].
- Any core whose range contains a product vector: Theorem P.
- Iterates of all of the above.

*Remark.* For c2 this is the u = v shadow of TWB Theorem A + SLT Corollary 2. The direct proof is three lines and also covers T1 (all t ≤ 1) and T3.

## 6. Qubit reformulation and the induction (PROVED reductions)

**Proposition 6.1 (d = 2).**

  Σ_T(−λ)^{|T|}p_T(ρ) = K_n(ρ) := Σ_{P Pauli} ((1−t)/2)^{#I(P)}((1+t)/2)^{#σ(P)} (Tr Pρ)² ≥ 0.   [Q1]

So for qubits **T1 ⟺ K_n(ρ) ≥ (1+t)Tr ρ² − t** for every rank-2 state ρ. The right side is exactly K_1(diag(α, β)). Equivalently: among states with spectrum (α, β, 0, …), K_n is minimised by the one-site state diag(α, β)⊗|0…0⟩, where equality holds.

**CONJECTURE Q (qubits, every rank).** K_n(ρ) ≥ (1+t)Tr ρ² − t for every n-qubit state.
- NUMERICAL: n ≤ 5 at full rank (`conjQ.py`); min ≈ 0, attained on the trivial family.
- It is FALSE for qutrit sites at rank 3 (§7, REF1).

**Proposition 6.2 (one-site split identity, d = 2).** Write ρ = [[A, K], [K†, B]] with respect to any basis of qubit j, and let 𝒟^{⊗(n−1)} with 𝒟(X) = (1+t)X − tTr(X)1 act on the other sites. Then

  Φ_{c1}(ρ) = Φ_{c1}(A) + Φ_{c1}(B) + 2·step,
  step = (1+t)[⟨K, 𝒟K⟩ − ‖K‖²] − t[⟨A, 𝒟B⟩ − TrA·TrB].   [IND1]

The fixed-site step can be negative (§7, REF4).

**Theorem 6.3 (measurement monotonicity ⇒ T1; PROVED reduction, any d).** For rank ≤ 2 PSD C on n sites of dimension d, average over the site j and over a unitary 2-design basis {|a⟩} of site j (Haar, or a complete MUB set). Then

  Φ_{c1}(C) − E_j E_basis Σ_a Φ_{c1}(⟨a|C|a⟩_j) = Σ_T c1(|T|) · ((d−1)n + 2|T|)/((d+1)n) · p_T(C).   [IND2, IND3, MON1]

Every branch ⟨a|C|a⟩_j is PSD of rank ≤ 2 on n−1 sites. Hence

  **T1_{n−1} ∧ MON_{n,d} ⇒ T1_n**, where **MON_{n,d}: Σ_T c1(|T|)((d−1)n + 2|T|) p_T(C) ≥ 0 for all rank-≤2 PSD C.**

*Proof.* Σ_a (|a⟩⟨a|)^{⊗2} averaged over a 2-design equals 2P^s/(d+1). Also Φ_{c1}(⟨a|C|a⟩_j) = Tr[(W_{n−1} ⊗ |aa⟩⟨aa|_j)(C⊗C)] with W_{n−1} = Σ_{T∌j} c1(|T|)Π_T. Averaging over j gives the weight 1 − 2(n−|T|)/((d+1)n). ∎

Consequences:
- At d = 2, n = 3: MON_{3,2} = (280/9)(P₂ − 3P₃), which is exactly the star inequality (PROVED, agentT23 Cor 4′) [MON3].
- **So T1 for all n would follow from MON_{n,d} for n ≥ 4** (n ≥ 3 for d ≥ 3), with T1_2 trivial.
- MON_{n,d} is NUMERICAL: d = 2 at n ≤ 7, d = 3 at n = 3, 4 [MON4; `mond.py`].
- MON fails for the c2 coefficients (§7, REF8). This route serves T1 (= SV_n for PSD C) only.

## 7. Refutations (exact)

- **REF1, rank 2 is necessary for the pattern forms.** C = (1/3)1₃ ⊗ |Φ₃⟩⟨Φ₃| (n = 3, d = 3, rank 3) gives Φ_{c2} = −20/81 and Φ_{c1} = −40/243.
  - Mechanism: for C = ρ₀⊗σ with σ a two-site pure state, Φ ≥ 0 needs the antisymmetric weight of ρ₀ to be ≤ c(2)/(c(2) − c(3)) = 2/7. Rank 2 gives ≤ 1/4; rank 3 allows 1/3.
- **REF2, the "down" neighbour monogamy |T|p_T ≤ Σ_{j∈T}p_{T∖j} (odd T) is FALSE for |T| = 5.**
  - The [[5,1,3]] code projector has P_k = (9/32, 15/64, 15/32, 0, 0, 1/64), so the slack is −5/64. T2 itself has value +1.02 there.
  - It holds for |T| = 3 (n ≤ 5 numerically; star at n = 3).
- **REF3, the "up" neighbour inequality is FALSE.** GHZ₃⊗|0⟩ has p_{123} = 1/16 > p_{1234} = 0.
  - Any neighbour-transport proof must survive product spectators. With down + up, transport would close for n ≤ 29 (`transport.py`), but up is false.
- **REF4, the fixed-site induction step is FALSE.** ρ = Φ⁺⊗1/2, split at site 3, gives step = −5/27 in every basis. The best site gives +0.093. Averaging over sites is required (Theorem 6.3).
- **REF5, the product lemma does not extend to entangled π.** λ_min(Ω_π) < 0 for W₄, GHZ⁺₄ and Bell⊗00, where Ω_π is the operator with Φ(ππ†, ww†) = ⟨w|Ω_π|w⟩.
- **REF6, LP relaxations are insufficient.** At n = 3, minimising T1 over qubit weight enumerators gives −0.370, with constraints A, B, shadow ≥ 0, odd mass ≤ ¼ and the purity ratio. The split enumerators of the L-purification give the same. The true minimum is 0. A proof must use operator structure (anticommutation), as the star proof does.
- **REF7.** MON₃ is not LP-implied either (−2.963).
- **REF8, MON for c2 is FALSE.** GHZ₃⊗|0⟩ (n = 4) gives Σ c2(k)(4+2k)P_k = −5/18, while the c1 version is +5/27 [MON2].
- **Certificates.** Termwise LU-invariant Cauchy–Schwarz certificates are infeasible (`cert1.py`). A certificate must vanish on product states, and an LU-invariant PSD superoperator that vanishes on product pure states is 0.

## 8. Extremal structure (NUMERICAL), and the remaining gap

Adversarial L-BFGS search over orthonormal frames, with 2–3 restarts per (start, seed); starts were random, GHZ±, Dicke and W-core. It covered d = 2, n = 3..7 and d = 3, n = 3, 4, for T1 and T2 (`adv.py`, `adv.out`).
- The maximum of −Q/√(SS′) equals **max_{m≤n} r_GHZ(m) to 6 digits** in every case [ADV]. Here r_GHZ is the closed-form GHZ±_m value.
- r_GHZ(m) < 1 for all m, because S + Q = g_c(m) > 0.

**CONJECTURE (GHZ extremality):** sup over all frames of −Q/√(SS′) = sup_m r_GHZ(m) < 1. It implies T2, hence T1.

T3 (Hermitian, ratio Q/√(SS′)) has max ≈ 0.456 at n ≤ 5, far from 1. General non-normal M with u = v: no violation found (`genM.py`).

**Single remaining gap.**
- For T1 (= SV_n for PSD C): **MON_{n,d} for n ≥ 4**. That is, "Φ_{c1} does not increase on average under a projective measurement of a uniformly random site in a Haar-random basis", restricted to rank-2 PSD C. By Theorem 6.3 this implies T1 for every n.
- For T2 there is no reduction: T2 remains open exactly on 2-planes that contain no product vector and are not of spectator form (case (E)).
