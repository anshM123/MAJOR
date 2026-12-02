# agentMON2: the operator star for every local dimension, and the generalised star GS_n

Labels: **PROVED** (full proof here; every identity/inequality checked in `chk.py` → `chk.out`, tag [..]),
**NUMERICAL**, **CONJECTURE**, **REFUTED** (exact counterexample or certified LP point, `lp.out`).
Run: `cd lemma/agentMON2 && python3 -I chk.py > chk.out` (≈ 1 min); `python3 -I lpsummary.py > lp.out` (≈ 2 min);
numerics: `gsnum.py` (→ gs_fam.out, gs_adv.out), `opcheck.py` (→ opcheck_gs.out), `advconv.py` (→ conv_*.out).

## 0. Conventions (agentSHD / agentMON)

Sites 1..n of dimensions d_1..d_n (usually all = d); L = logical qubit. C ⪰ 0 of rank ≤ 2, C = Tr_L ΨΨ†, Ψ pure on sites ⊗ L,
Tr C = 1. Π_T = ⊗_{j∈T}P^a_j ⊗_{j∉T}P^s_j, p_T = Tr[Π_T(C⊗C)], P_k = Σ_{|T|=k}p_T. f(X) = Tr ρ_X² for X ⊆ sites ∪ {L};
purity of Ψ: f(X) = f(X^c). t = 2/3, λ = 7/3, c1(k) = (−1)^k(λ^k − 1) + 2t[k odd]; T1_n: Φ1 = Σ_k c1(k)P_k ≥ 0;
MON_{n,d}: Σ_k c1(k)((d−1)n + 2k)P_k ≥ 0; STAR: P_2 ≥ 3P_3 (n = 3). For a state φ on sites ⊗ L and b ∈ {x,y,z}:
X^b_S(φ) := Tr_{L, S^c}[φ σ_b^L] (operator on S), r_b := Tr[φσ_b^L]; padded operators carry ⊗1 on the other factors.

## 1. Theorem OS: the operator star holds for all local dimensions (PROVED)

**Theorem OS.** Let H_1, …, H_m (m ≥ 3) be of arbitrary finite dimensions and φ any state (any rank) on H_1⊗…⊗H_m⊗C²_L. Then

  M(φ) := Σ_{k=1}^{m} (2φ_{kL} − φ_k − φ_L) ⪯ 0.

For m = 3 this is agentMON's Conjecture M (previously proved only for qubit sites).

*Proof.* (i) **Bloch form** [OS1]. With φ_{kL} = ½(φ_k⊗1 + Σ_b X^b_k⊗σ_b) and φ_L = ½(1 + Σ_b r_bσ_b),
  M(φ) = Σ_b σ_b^L ⊗ (Σ_k X^b_k − (m/2) r_b) − m/2.
So M ⪯ 0 ⟺ Ω := Σ_b σ_b ⊗ Σ_k O^b_k ⪯ m/2, where O^b_k := X^b_k − (r_b/2)·1_k.

(ii) **Latin rectangle** [OS2]. For j = 0..m−1 let Ω_j := Σ_b σ_b ⊗ O^b_{κ_j(b)} with κ_j(b) = (b + j) mod m (axes b = 0,1,2).
Each pair (b, k) occurs in exactly one Ω_j, so Ω = Σ_j Ω_j; within Ω_j the three operators O^b_{κ_j(b)} act on three
**different** sites (m ≥ 3), hence commute.

(iii) **Clifford square.** For commuting O_b and anticommuting σ_b: Ω_j² = 1_L ⊗ Σ_b O_b² (cross terms {σ_b, σ_c}O_bO_c = 0).
The O_b² ⪰ 0 act on different tensor factors, so ‖Ω_j‖² = ‖Σ_b O_b²‖ = Σ_b ‖O_b‖² [OS2].

(iv) **Reflection families** [OS3]. ‖O_b‖ = max_{unit x} |⟨x|O_b|x⟩| and, with the reflection R_x = 2|x⟩⟨x| − 1 on site κ(b),
  ⟨x|O_b|x⟩ = Tr[φ_{κ(b)L}(|x⟩⟨x| − ½)⊗σ_b] = ½ Tr[φ (σ_b^L ⊗ R_x)].
Choose x_b attaining ‖O_b‖ (with sign ε_b) for each b. The three operators A_b = σ_b^L ⊗ R_{x_b} are Hermitian unitaries that
pairwise **anticommute** (σ's anticommute, the R's sit on different sites). For anticommuting Hermitian unitaries
(Σ_b c_bA_b)² = |c|², so Σ_b ⟨A_b⟩_φ² ≤ 1 (take c ∝ (⟨A_b⟩)). Therefore Σ_b ‖O_b‖² = ¼ Σ_b ⟨A_b⟩² ≤ ¼, i.e. ‖Ω_j‖ ≤ ½.
(Equivalently: measuring the three sites in the product bases containing x_b, the conditional Bloch vectors r^{(i)} of L
satisfy Σ_b(Σ_i p_i|r_b^{(i)}|)² ≤ (Σ_i p_i|r^{(i)}|)² ≤ 1 — a triangle inequality.)

(v) Ω = Σ_{j<m} Ω_j ⪯ Σ_j ‖Ω_j‖ ≤ m/2. ∎  [OS4: λ_max(M) < 0 on random states, dims (3,3,3), (4,2,3), (2,3,2,3);
OS5: λ_max(M) = 0 exactly at GHZ_3 ⊗ L and at Bell(site, L) ⊗ product — the bound is sharp.]

Remarks. m ≥ 3 is needed (m = 2: φ = Φ⁺_{1L}⊗|0⟩ gives λ_max = ½); L must be a qubit (agentMON: +0.444 for a qutrit L).
Nothing about the sites is used except that they are distinct tensor factors: **a site may be any block of original sites**,
and sites may be discarded (traced out) beforehand. agentMON REF3 (no decomposable certificate) is consistent: the
certificate here is the non-linear step ⟨Ω_j⟩ ≤ ‖Ω_j‖ with a state-adapted family.

**Corollary OS1 (STAR_d for every d; T1_3 and MON_{3,d} for every d).** For rank-≤2 PSD C on H_1⊗H_2⊗H_3 (any dims):
P_2 ≥ 3P_3. Hence T1_3 = (40/9)[(P_2 − 3P_3) + (2/3)P_3] ≥ 0 and MON_{3,d} = (40/9)[(3d+1)(P_2 − 3P_3) + (2d−4)P_3] ≥ 0.
*Proof.* agentMON S2 [OS6]: P_2 − 3P_3 = ¼Σ_k[f(k) + f(L) − 2f(kL)] = −¼Tr[Ψ M(ΨΨ†)] ≥ 0; algebra [OS7]. ∎
This closes the factor 7/6 left by agentMON (proved P_2 ≥ 2P_3 at d = 3; needed 7/3; now 3, sharp at GHZ).

**Corollary OS2 (block stars).** For any rank-2 C on n sites, any 3 (or m ≥ 3) pairwise disjoint non-empty blocks B_k of
sites (the remaining sites traced out): Σ_k [f(B_k) + f([n]) − 2f([n]∖B_k)] ≥ 0 (purity form of Theorem OS with
φ = Tr_{rest}ΨΨ†). For d = 2 the centre may be any qubit factor (a site, with L inside a block).

## 2. Operator-level (block-positivity) formulation: what it can and cannot give (PROVED / NUMERICAL)

**Lemma BP (PROVED).** Every linear inequality Σ_R η_R f(R) ≥ 0 on rank-2 C has operator relaxations
"M_g(φ) := Σ_{X⊆[n]∪L} g_X φ_X ⊗ 1 ⪰ 0 for all states φ" (equivalently Σ_X g_X Tr(φ_Xχ_X) ≥ 0 ∀φ, χ), with
g_X + g_{X^c} = η (gauge freedom F_X ≡ F_{X^c} on Ψ⊗Ψ). By U⊗U-twirling (sites and L) and S_n-averaging, a valid
two-copy certificate can be taken in span{F_X} with g depending only on (|X∩[n]|, [L∈X]); so the search is an LP over
n+1 gauge parameters with a bilinear oracle (`cutlp.py`, `cutgs.py`).

**Remark (penalty; NUMERICAL).** Gauge directions that are themselves block-positive exist, e.g. g ∝ C(n,2)(1 − φ)
(identity minus the state) and the direction s = (−1, …, −1, +1) (`cutlp.py`: MON_{3,2}, MON_{3,3}, MON_{4,2} become
block-positive at large gauge). Since off-diagonal variations of a symmetric bilinear form are second order, a large penalty
makes block positivity essentially *equivalent* to the scalar inequality. So "some operator inequality implies MON" is
cheap; the content is a gauge with a proof. The Conjecture-M gauge is the only one we could prove (Theorem OS).

**Natural gauges for GS_n (§3) — REFUTED / NUMERICAL.**
- G = Σ_{i<j}P^a_iP^a_j ⊗ F_L (all-with-L form) is not block-positive: φ = Φ⁺_{1L}|0…0⟩, χ = Φ⁺_{1L}|1 0…0⟩ give
  B(φ, χ) = −1/8 for every n ≥ 2 [GS10].
- The mixed-state scalar versions of GS_4 in the gauges {f(kl), f(iL)/f(jkl), f(L)/f(1234)} all fail (min −1/4 … −3 at rank
  2; `mixgs.py`), and already f(12L) − f(1L) − f(2L) + f(L) = −1/4 at φ = Φ⁺_{1L}⊗½ [GS8]: unlike STAR, GS needs the
  purity of the global state.
- NUMERICAL: the qubit gauge M_n(φ) = (C(n,2)/2)(φ_L + φ_{[n]}) + 2Σ_{|R|=n−2}φ_R − Σ_{|Q|=2}φ_{QL} − (n−1)Σ_{|R|=n−1}φ_R
  (found by the cutting-plane LP) is block-positive for d = 2, n = 3, 4, 5 (min ≥ −3e−16; `opcheck_gs.out`) but not for
  d = 3, n = 3 (−2/3). No proof.

## 3. The generalised star GS_n

**Definition.** GS_n(C) := Σ_k (−1)^k C(k,2) P_k = Tr[C(N̂,2)(−1)^{N̂}(C⊗C)], N̂ = Σ_j P^a_j.

**Proposition G1 (equivalent forms; PROVED [GS1, GS6]).** For pure Ψ on n sites ⊗ L (C = Tr_LΨΨ†):
 (a) GS_n = Σ_{i<j} h_{ij}, h_S := Tr[(P^a_S ⊗ F_{S^c})(C⊗C)] = Σ_{T⊇S}(−1)^{|T∖S|}p_T;
 (b) GS_n = ¼ Σ_{i<j}[f(ijL) − f(iL) − f(jL) + f(L)] = Σ_{i<j} Tr[(P^a_iP^a_j ⊗ F_L)ρ_{ijL}^{⊗2}];
 (c) **(purity convexity)** GS_n = (C(n,2)/4)(b_2 − 2b_1 + b_0), b_j := mean_{|Q|=j} Tr ρ_{Q∪L}² = mean_{|R|=n−j} Tr C_R²:
     GS_n says the averaged purity sequence of C is convex at its top end;
 (d) (qubit sites) GS_n = ¼Σ_{i<j}[Tr(ρ_{ij}ρ̃_{ij}) − Tr(ρ_{ijL}ρ̃_{ijL})] (Wootters spin flip ρ̃ = σ_y^{⊗}ρ̄σ_y^{⊗}):
     adding the logical qubit can only lower the summed pair spin-flip overlaps;
 (e) GS_3 = P_2 − 3P_3 = STAR. Hence **GS_3 is PROVED for every d** (Corollary OS1).
*Proof.* (a): Σ_{T⊇S}(−1)^{|T∖S|}Π_T = P^a_S⊗F_{S^c}, and Σ_{|S|=2}Σ_{T⊇S} = Σ_T C(|T|,2). (b): purity,
F_{S^c}F_all ≡ 1 on Ψ⊗Ψ, P^a_iP^a_j = ¼(1−F_i)(1−F_j). (c): average (b). (d): F_L = 1 − 2P^a_L and, for qubits,
Tr[P^a_S ρ_S^{⊗2}] = 2^{−|S|}Tr(ρ_Sρ̃_S). ∎

**Proposition G2 (expansion of T1 in second-difference type terms; PROVED [GS2]).** With H_m := Σ_k(−1)^{k−m}C(k,m)P_k
(so H_2 = GS_n): **Φ1 = Σ_{m≥2} 2^m (t + (−t)^m) H_m**, i.e. c1(k) = Σ_{m=2}^{k}2^m(t+(−t)^m)(−1)^{k−m}C(k,m).
(Binomial inversion of Σ_kC(m,k)c1(k) = (−2t)^m + t2^m − (1+t)[m=0].) Equivalently, with the Bernstein polynomial
B(x) = Σ_j C(n,j)b_jx^j(1−x)^{n−j}: T1_n ⟺ B(−t) ≥ (1+t)B(0) − tB(1) (B lies above its [0,1]-chord at x = −t), and
GS_n ⟺ B″(0) ≥ 0. (−t/(1+t) = −2/5 is the Werner parameter.)

**Theorem G3 (GS_4 ⇒ T1_4 and MON_{4,d}; PROVED, exact [GS3]).**
  T1_4 = (40/9)GS_4 + (80/27)P_3 + (160/81)P_4,
  MON_{4,d} = (40/9)(x+4)GS_4 + (80(x−3)/27)P_3 + ((160x + 9920)/81)P_4,  x = 4(d−1) ≥ 4.
So **GS_4 (for rank-2 C on four sites of any dimension) implies T1_4 directly** (no measurement step needed) and MON_{4,d}.
(With Corollary OS1, agentSHD Thm 6.3 is then not needed for n ≤ 4.)

**Proposition G4 (GS on class P and on GHZ planes; PROVED [GS4, GS5]).** The thinning weights of GS are
g_GS(m) = 2^{−m}Σ_kC(m,k)(−1)^kC(k,2) = ¼[m = 2]; so for a product π: GS(γππ† + ww†) = (γ/2)Σ_{|E(x)|=2}|w_x|² + GS(ww†)
≥ 0 (self laws live on even T, where the weights C(k,2) ≥ 0). Hence GS_n holds whenever range(C) contains a product vector.
On GHZ_m ⊗ product planes with C diagonal in the product basis (any weights), GS = 2αβ2^{−m}Σ_k(−1)^kC(k,2)C(m,k) = 0 for
every m ≠ 2: **GS is exactly tight on all GHZ_m planes (m ≥ 3) and on one-site frames** (T1 is only asymptotically tight).

**CONJECTURE GS (all n, all d).** GS_n(C) ≥ 0 for every rank-≤2 PSD C on n sites.
NUMERICAL: adversarial min of GS/Σ_{k≥1}P_k (L-BFGS, random + near-GHZ starts): d = 2: 3e−11 (n=3), 2e−9 (4), 1e−8 (5),
1.6e−7 (6), 7e−6 (7, 6 starts); d = 3: 3e−9 (3), 3e−8 (4), 7e−5 (5, 6 starts) (`gs_adv.out`); all structured families
(GHZ±_m⊗0, all Dicke pairs, W-core, [[5,1,3]], random; n ≤ 7) ≥ −3e−16 (`gs_fam.out`). Earlier quick runs: n = 4 d = 2, 3;
n = 5, 6 d = 2 (`advgs.py`, `advlin.py`). For qubits also the whole purity sequence is convex (Δ²a_m ≥ 0 for all m;
n = 4, 5, 6, `conv_*.out`; even rank 3 at n = 4).

**REFUTED (exact).**
- rank 3: C = 1₃/3 ⊗ Φ₃ (n = 3, d = 3): GS_3 = −1/9 [GS7]. Rank 2 (qubit L) is essential.
- purity essential: f(12L) − f(1L) − f(2L) + f(L) = −1/4 for the mixed φ = Φ⁺_{1L}⊗½ [GS8].
- full convexity of the purity sequence at d = 3: C = Φ₃⊗Φ₃ (rank 1, n = 4): a = (1, 1/3, 11/27, 1/3, 1),
  a_3 − 2a_2 + a_1 = −4/27 (while the top difference GS_4 = 20/27 > 0) [GS11].
- higher analogues: H_4 ≥ 0 fails at the [[5,1,3]] code plane (P = (9/32, 15/64, 15/32, 0, 0, 1/64)): H_4 = −5/64;
  and T1_5 − (40/9)GS_5 = −85/243 there [GS9] — **GS_5 alone does not imply T1_5** termwise.

**Why GS_4 is a genuinely new 4-site statement (PROVED by LP certificates).**
- [LP4] The rational point P* = (9/16, 7/48, 3/16, 5/48, 0) satisfies every pattern positivity, every mixedness bound and
  every block star (Corollary OS2: all block partitions, every qubit centre, after measuring any sites) at n = 4, d = 2,
  but T1_4(P*) = −20/81, MON_4(P*) = −335/81, GS_4(P*) = −1/8 (`lp.out`). So no combination of (now proved) star
  inequalities yields GS_4, T1_4 or MON_4.
- agentMON REF4: Pauli uncertainty relations (all anticommuting families) + purity + shadow + pattern positivity give
  T1_4 ≥ −35/162 < 0; since T1_4 − (40/9)GS_4 is a non-negative combination of P_k, GS_4 is not derivable there either.

**Why GS is not enough for n ≥ 5 (PROVED by LP certificate).** [LP5] P* = (1/3, 5/24, 5/12, 0, 0, 1/24) satisfies, at
n = 5, d = 2: all P_k ≥ 0, all mixedness bounds, GS_m ≥ 0 for every block partition into m ≥ 3 blocks of the sites left
after measuring any subset, with **any qubit factor as purifier**, and T1_m ≥ 0 (m < 5) on all such branches/partitions
(the induction hypothesis) — yet T1_5(P*) = −680/729, MON_5(P*) = −6100/243. SLOCC damping (p_T → Π_{j∈T}ρ_jp_T,
ρ_j ∈ [0,1], a valid operation) does not help (`plp5.py`). The obstruction is the top odd pattern: true states satisfy
P_2 + 3(P_3 + P_4) ≥ 30P_5 (NUMERICAL; equality at the [[5,1,3]] code plane, which has P_3 = P_4 = 0), while GS-type
rows only give P_2 + 6P_4 ≥ 3P_3 + 10P_5; adding that single row still leaves T1_5 ≥ −0.284 in the LP (`pdual5b.py`).

## 4. Status

- **PROVED here:** Theorem OS (operator star, any site dimensions, any m ≥ 3, mixed states); STAR_d, T1_3, MON_{3,d} for
  every d (and every 3-block coarse-graining); Propositions G1, G2, G4; Theorem G3 (GS_4 ⇒ T1_4, MON_{4,d}).
- **Hence the PSD rank-2 case (T1_n = SV_n for PSD C) is now proved for n ≤ 3 and every d**, and for n = 4 it is reduced
  to the single inequality GS_4 (true numerically for d = 2, 3, exactly tight on all GHZ planes, proved on class P).
- **Single remaining gap:** MON_{n,d} (equivalently T1_n given T1_{n−1}) for n ≥ 4 on 2-planes without a product vector.
  At n = 4 it suffices to prove GS_4: Σ_{i<j}[f(ijL) − f(iL) − f(jL) + f(L)] ≥ 0 for pure Ψ on four sites ⊗ a qubit.
  For n ≥ 5 the GS/STAR families are provably insufficient; a new top-pattern ([[5,1,3]]-type) monogamy is required.
