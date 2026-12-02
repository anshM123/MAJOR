# agentMON: proofs, reductions and refutations around MON

Labels: **PROVED** (full proof here; every identity/inequality is checked in `chk.py` → `chk.out` or in the script named,
tag [..]), **NUMERICAL**, **CONJECTURE**, **REFUTED** (exact counterexample or certified LP point).
Run: `cd lemma/agentMON && python3 -I chk.py > chk.out` (≈ 5 s); `python3 -I thinmon.py > thinmon.out`;
`python3 -I lpref.py > lpref.out` (≈ 4 min); `python3 -I ghzratio.py > ghzratio.out`.

## 0. Conventions (as agentSHD)

Sites 1..n, each C^d; C ⪰ 0 of rank ≤ 2; p_T = Tr[Π_T(C⊗C)], Π_T = ⊗_{j∈T}P^a_j ⊗_{j∉T}P^s_j, P_k = Σ_{|T|=k}p_T.
t = 2/3, λ = 1 + 2t = 7/3, c1(k) = (−1)^k(λ^k − 1) + 2t[k odd]; c1 = (0, 0, 40/9, −280/27, …).
Φ1(C) = Σ_T c1(|T|)p_T (T1_n: Φ1 ≥ 0), B(X, Y) = Σ_T c1(|T|)Tr[Π_T(X⊗Y)] the bilinear form (any operators X, Y).
MON_{n,d}: Σ_T w(|T|)p_T ≥ 0 with w(k) = c1(k)((d−1)n + 2k). agentSHD Thm 6.3 (PROVED): T1_{n−1} ∧ MON_{n,d} ⇒ T1_n.
Purification: C = Tr_L ΨΨ†, Ψ ∈ (C^d)^{⊗n} ⊗ C²_L (L a qubit ⟺ rank ≤ 2).

## 1. Theorem P_MON: MON holds on every plane containing a product vector (PROVED, all n, all d ≥ 2)

**Theorem P_MON.** If range(C) contains a product vector π, then MON_{n,d}(C) ≥ 0.

*Proof.* Exactly as agentSHD Theorem P, with the MON weights w. Write C = γππ† + ww† (rank drop, γ = 1/⟨π|C⁺|π⟩). Then
MON(C) = γ²MON(ππ†) + 2γ MON(ππ†, ww†) + MON(ww†).
- MON(ππ†) = 0: a product vector has s(π) = δ_∅ and w(0) = 0.
- MON(ww†) ≥ 0: a pure state has only even patterns and w(2j) = c1(2j)(…) ≥ 0.
- Thinning (agentSHD Lemma 3.1, valid for every weight function): MON(ππ†, ww†) = Σ_x |w_x|² g_w(|E(x)|) with
  g_w(m) = 2^{−m}Σ_k C(m,k)w(k).  [PMON: identity error 6e−13]
- Closed form [THINMON]: g_w(1) = 0 and for 2 ≤ m ≤ n
  g_w(m) = (d−1)n(t + (−t)^m) + m(t − λ(−t)^{m−1}).
  (From Σ_k C(m,k)c1(k) = (−2t)^m + t2^m and Σ_k kC(m,k)c1(k) = −mλ(−2t)^{m−1} + tm2^{m−1}.)
- Positivity: m even ⇒ both terms > 0. m odd ≥ 3: since (d−1)n ≥ m and t − t^m ≥ 0,
  g_w(m) ≥ m[(t − t^m) + (t − λt^{m−1})] = m[2t − 3t^{m−1}] = m[4/3 − 3(2/3)^{m−1}] ≥ 0 (= 0 only at m = 3, d = 2, n = 3: the
  GHZ₃ equality of the star). [THINMON2] ∎

**Consequences.** All frames found extremal by every adversarial search (GHZ±_m ⊗ product, for T1 *and* for MON, §6) lie in
this class, where both T1 and MON are now proved for all n. The MON-ratio on GHZ±_n frames tends to 1 (ghzratio.out), so any
proof of MON must be asymptotically sharp on GHZ planes; the thinning argument is.

## 2. One-site block identity (PROVED, any d, any n) [BLK]

For any site j and any orthonormal basis {|a⟩} of site j, with C_ac = ⟨a|C|c⟩_j (operators on the other n − 1 sites) and
p_{j|rest} = Tr[(P^a_j ⊗ P^a_{rest})(C⊗C)] = ¼[(TrC)² − Trρ_j² − Tr(Tr_jC)² + TrC²] (P^a_rest = antisymmetrizer of the merged rest):

  Φ1_n(C) = Σ_a Φ1_{n−1}(C_aa) − t Σ_{a≠c} B(C_aa, C_cc) + (1+t) Σ_{a≠c} B(C_ac, C_ca) + 4t(1+t) p_{j|rest}(C).

*Proof.* W_n = P^s_j⊗W⁰ + P^a_j⊗W¹ with W⁰ ↔ c1(k), W¹ ↔ c1(k+1) on the rest. ⟨ac|P^{s/a}|bd⟩ = ½(δ_abδ_cd ± δ_adδ_bc) gives
Φ1_n = ½Σ_{a,c}(B⁰ + B¹)(C_aa, C_cc) + ½Σ_{a,c}(B⁰ − B¹)(C_ac, C_ca). Now c1(k) + c1(k+1) = 2t(1 − (−λ)^k) and
c1(k) − c1(k+1) = 2(1+t)(−1)^k(λ^k − 1), so ½(B⁰+B¹)(X,Y) = t[TrXTrY − K(X,Y)] and ½(B⁰−B¹)(X,Y) = (1+t)[K(X,Y) − Tr(XY)],
K(X,Y) = Σ_T(−λ)^{|T|}Tr[Π_T(X⊗Y)]. Substitute K = B + (1+t)Tr(XY) − tTrXTrY and collect; the scalar remainder is
t(1+t)Σ_{a≠c}[‖C_ac‖² − |TrC_ac|² − Tr(C_aaC_cc) + TrC_aaTrC_cc] = 4t(1+t)p_{j|rest}. ∎ (error 2e−12)

The bipartite term is ≥ 0; the obstruction to a fixed-site induction is −tΣB(C_aa, C_cc), the cross form between branches.

## 3. Qubit sites: SL(2) covariance and the weakest one-site step (PROVED)

**Lemma SL2.** If d_j = 2 and g ∈ GL(2) acts on site j, then p_T(gCg†) = |det g|² p_T(C) for every T ∋ j. [SL2]
*Proof.* Λ²(C²) is one-dimensional, so P^a(g⊗g) = det(g)P^a, and (g⊗g) commutes with the copy swap. ∎

**Proposition GM (the weakest fixed-site step is T1 itself).** Fix a qubit site j and a basis; let α = Φ1_{n−1}(C_00),
β = Φ1_{n−1}(C_11) (the two measurement branches) and γ = Φ1_n(C) − α − β. Along g = diag(y^{1/4}, y^{−1/4}),
Φ1(gCg†) = (αy² + γy + β)/y, with γ independent of y [GM, error 4e−12]. Hence (given T1_{n−1}, i.e. α, β ≥ 0):
T1_n on the orbit of C ⟺ γ ≥ −2√(αβ) ⟺ **Φ1_n(C) ≥ (√α − √β)²**. As a statement over all C, this "GM-step" is equivalent to
T1_n; it is strictly weaker than the fixed-site step Φ1_n ≥ α + β (refuted, agentSHD REF4) and than MON. So no one-site,
fixed-basis measurement step can be weaker than T1_n itself; MON is a strict strengthening (averaging over sites/bases).

## 4. The case n = 3, all d (PROVED reductions + a PROVED weak star)

**STAR_d** (CONJECTURE for d ≥ 3; PROVED for d = 2, agentT23 Cor 4′ / agentCGSL): P_2 ≥ 3P_3 for rank-≤2 PSD C on (C^d)^{⊗3}.

**Proposition S1 [STARALG].** T1_3 = (40/9)(P_2 − (7/3)P_3) and MON_{3,d} = (40/9)[(3d+1)P_2 − (7/3)(3d+3)P_3].
Hence STAR_d ⇒ T1_3 and STAR_d ⇒ MON_{3,d} (MON_{3,d} ≥ (80/9)(d−2)P_3 ≥ 0), for every d. ∎

**Proposition S2 (purified form) [PUR].** With TrC = 1 and the qubit purification,
P_2 − 3P_3 = ¼Σ_{k=1}^{3}[Trρ_k² + Trρ_L² − 2Trρ_{kL}²]. (From P_2 − 3P_3 = ¼[Σf_k − 2Σf_ij + 3f_123], f_R = Tr(Tr_{R^c}C)², and
purity Tr ρ_ij² = Tr ρ_kL², Tr ρ_123² = Tr ρ_L².) Equivalently, in L-blocks (Ψ = |0⟩u + |1⟩w):
STAR_d ⟺ Σ_k [‖U_k − W_k‖² + 4‖Y_k‖²] ≤ 3Tr ρ_L², U_k = Tr_{\k}uu†, W_k = Tr_{\k}ww†, Y_k = Tr_{\k}uw†.

**Lemma C (Haar compression; PROVED, all n, d) [COMP1, COMP2].** Let Q_1, …, Q_n be independent Haar-random rank-2 projectors on
C^d and Q = ⊗Q_j. Then QCQ is PSD of rank ≤ 2 on ⊗range(Q_j) ≅ (C²)^{⊗n}, and
  E p_T(QCQ) = κ_a^{|T|} κ_s^{n−|T|} p_T(C),  κ_a = 2/(d(d−1)), κ_s = 6/(d(d+1)).
*Proof.* E[Q_j⊗Q_j] commutes with U⊗U, so it is a1 + bF; Tr gives ad² + bd = 4, Tr(·F) gives ad + bd² = TrQ² = 2, so
a ± b = κ_s, κ_a. Q_j⊗Q_j commutes with F, hence (Q⊗Q)Π_T(Q⊗Q) = Π_T(Q⊗Q) and p_T(QCQ) = Tr[Π_T(Q⊗Q)(C⊗C)];
average site by site and use F_jΠ_T = ∓Π_T. Patterns are intrinsic (P^{s/a} of a subspace are the restrictions). ∎

**Corollary C1 (transfer, all n).** Every pattern inequality Σ_T w_T p_T ≥ 0 valid for all rank-≤2 PSD C on qubit sites
implies Σ_T w_T ρ_d^{|T|} p_T ≥ 0 on (C^d)^{⊗n}, ρ_d = κ_a/κ_s = (d+1)/(3(d−1)) (ρ_3 = 2/3).

**Corollary C2 (weak qudit star; PROVED).** P_2 ≥ ((d+1)/(d−1)) P_3 for every rank-≤2 PSD C on (C^d)^{⊗3}
(from the qubit star via C1). For d = 3: P_2 ≥ 2P_3. T1_3 at d = 3 needs P_2 ≥ (7/3)P_3; STAR_3 claims 3. [COMP3]
So **T1_3 for qutrits is reduced to closing the factor 7/6** between the proved ratio 2 and the needed 7/3.

## 5. Refutations (exact)

- **REF1 (PSD essential).** X = |000⟩⟨000| − |011⟩⟨011| (rank 2, indefinite): P_2 − 3P_3 = −1/2 and Φ1 = −20/9. The star and T1 forms
  are not PSD on the Hermitian 2×2 "plane" space (numerically min eigenvalue −1/2 for d = 2, 3, `advherm.py`). [REF1]
- **REF2 (rank 2 essential).** C = 1₃/3 ⊗ Φ₃ (rank 3, d = 3): P_2 − 3P_3 = −1/9, MON_{3,3} = −3.95, T1_3 = −0.165. [REF2]
- **REF3 (no PPT-type certificate for the operator form).** The operator form of STAR (§6, CONJECTURE M) is block-positivity of
  G = P^s_L N − 3P^a_L(N−1), N = Σ_k P^a_k, on two copies of (sites)⊗L. G has eigenvalues {−6, −3, 0, 1, 2, 3}. By the U⊗U / U⊗Ū
  twirl, any decomposition G = A + B^Γ (A, B ⪰ 0) can be taken with A in span{P^s, P^a}^{⊗} and B in span{Q, 1−Q}^{⊗}
  (Q = maximally entangled projector across copies); every nonzero such B has Γ(B) > 0 on the pattern (T = ∅, L sym), where
  G = 0, so B = 0 and G = A ⪰ 0, contradiction. [REF3]
- **REF4 (anticommutation-LP route dies at n = 4).** In the purified qubit picture, the LP over Pauli weight types with
  (i) purity of every bipartition of the pure (n+1)-qubit Ψ, (ii) positivity of every pattern of every marginal, (iii) shadow
  positivity, (iv) Σ_{P∈𝒜}⟨P⟩² ≤ 1 for **every** anticommuting family 𝒜, proves T1_3 and MON_3 (value 0; certificate = the star
  family {σ_a^L ⊗ σ_b^k}) [LP3] but has value **≤ −35/162 for T1_4 and ≤ −175/81 for MON_4** [LP4]: the point
  A*(k,e) = {(0,0):1, (0,1):1/2, (1,0):10/3, (1,1):4, (2,0):5, (2,1):6, (3,0):8/3, (3,1):6, (4,0):0, (4,1):7/2} (spread uniformly
  over each type) satisfies (i)–(iii), and the exact maximum-weight anticommuting clique at A* has weight 1 (networkx, all 1023
  Paulis), so it satisfies (iv) for all families. Since T1/MON are LU- and permutation-invariant the symmetrisation loses nothing.
  The same LP for STAR with sites of dimension 4 (= 2 qubits) stays at ≈ −0.49 after constraint generation, and the U(4)-twirled
  version at −0.38 (NUMERICAL, `lpstar.py`, `lpcoarse.py`): Pauli uncertainty relations do not see qudit sites.

## 6. What is numerically true (and conjectured)

- MON_{n,2}: adversarial min ≥ −1e−8 for n ≤ 9; MON_{n,3}: n ≤ 5 (`advmon.py` → adv_big.out). Scale-free ratio search
  (`advratio.py` → ratio.out): max over frames of −Q/√(SS′) for MON equals max_m r_GHZ^{MON}(m) — 0.9722 (n=4), 0.9446 (6),
  0.9744 (7) at d = 2; 0.9333 (3), 0.9074 (4) at d = 3 — always attained on GHZ±_m⊗product (class P, now proved). r_GHZ^{MON} → 1 as
  n → ∞ (0.99996 at n = 20) but on the GHZ±_n frame S + Q ∝ Σ_k C(n,k)w(k) = n[t d 2^n − (−2t)^{n−1}(2t(d−1) + 2λ)], which is 0 at
  (n,d) = (3,2) (the star equality) and > 0 otherwise (and covered by Theorem P_MON anyway).
- **CONJECTURE STAR_d** (P_2 ≥ 3P_3, rank 2, all d): adversarial min ≈ +1e−9 at d = 2, 3, 4; ratio search max = 1.000000 (GHZ) at
  d = 3; holds on all qutrit families (fams3.out); fails at rank 3 (REF2).
- **CONJECTURE M (operator star).** For every state φ (any rank) on H_1⊗H_2⊗H_3⊗C²_L: Σ_{k=1}^{3}(2φ_{kL} − φ_k − φ_L) ⪯ 0
  (identities padded). It is linear in φ, implies STAR_d for all d, holds numerically for d = 2, 3 (max λ_max ≈ −2e−9, `advM.py`),
  its diagonal Σ_k D_k ≤ 0 holds for mixed global states too (`advD.py`), and it fails for a qutrit L (+0.444). By REF3 it has no
  decomposable proof; for qubit sites it follows from the anticommuting-clique bound (agentCGSL star.py).

## 7. The single remaining gap

**MON_{n,d} on 2-planes containing no product vector**, i.e. Σ_T c1(|T|)((d−1)n + 2|T|)Tr[Π_T(C⊗C)] ≥ 0 for rank-2 PSD C whose
range contains no product vector, for n ≥ 4 (d = 2) and n ≥ 3 (d ≥ 3; at n = 3 it is implied by STAR_d, of which the factor
(d+1)/(d−1) is proved). With agentSHD Thm 6.3, Theorem P (T1) and Theorem P_MON this gives T1_n for all n.
