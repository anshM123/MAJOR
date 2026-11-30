# Agent RIasy: the balanced inequality RI_N at large N

Brief: prove (RI_N), Σ_{j odd ≥ 3} 5^{−j}B_j < 1 + Σ_{j even ≥ 2} 5^{−j}B_j on real strongly balanced rank-two
projectors, for infinitely many odd N (or β_N ≥ −ε_N with ε_N → 0), by large-N enumerator and LP methods.

Nothing here is committed. The user's repo was read and not modified. Labels:
- **[repo]**: already in the repo or in the lemma notes, with a citation.
- **[proved]**: a complete argument is written here.
- **[exact]**: rational arithmetic (python-flint). An LP vertex is proposed by HiGHS, then recomputed from its active
  set; primal and dual feasibility are checked exactly.
- **[numerical]**: floating point.
- **[conjectured]**.

Notation follows `support-and-projector-notes/NOTES.md` §7:
- A_j = ¼ Σ_{wt E = j} |Tr ΠE|² and B_j = ½ Σ_{wt E = j} Tr(ΠEΠE*), so A_0 = B_0 = 1.
- q_N(t, Π) = (4/3^N) Σ_j (1 − 3t)^{N−j} A_j. At t = ½ this is 2(5/6)^N F_N, with F_N = Σ_j (−1/5)^j B_j.
- 𝔅_N is the set of real, strongly balanced, rank-two projectors.
- β_N(t) = min_{𝔅_N} q_N(t, ·)/‖Π‖_F², and β_N = β_N(½).

---

## 0. Verdict

1. **Large N gives no leverage to any relaxation of the standard kind [proved, §2].**
   - The enumerator LP is closed under tensoring with a true balanced pure state, and so are the shadow and
     generalised-shadow families, the three-replica relaxation with Λ³ = 0, and fixed-degree moment or SOS
     relaxations. We call this tensor stability.
   - A tensor-stable relaxation that fails (value ≤ 0) at one N₀ fails at every N ≥ N₀ + 2, of either parity. A
     negative value −δ stays at most −(5/8)δ.
   - So "infinitely many odd N" is the same as "every N ≥ 3". "β_N ≥ −ε_N with ε_N → 0" is the same as "β_M ≥ 0 for
     every M". This holds for β_N itself and for every tensor-stable lower bound of it.
   - The vanishing-error Corollary cannot be fed by a relaxation that fails anywhere.
2. **The LP value does not shrink with N [exact for N ≤ 53, proved for all N ≥ 11].**
   - Values (per ‖Π‖_F² = 2), with shadow: −0.246 (N = 9), −0.640 (11), −0.770 (13), −0.808 (15), −0.772 (21),
     −0.729 (31), −0.705 (41), −0.696 (53).
   - Without shadow they are lower: −0.958 (N = 11), −0.840 (N = 41).
   - Proved: LP_N ≤ (5/8)·LP_9 = −0.1537 for every N ≥ 11, and LP_N ≤ (5/8)·LP_15 = −0.505 for every N ≥ 17.
   - In the dual normalisation, F_N^{LP} = q/(2(5/6)^N) grows like −c(6/5)^N (F_53 = −5475).
   - So no N-uniform dual certificate exists, none on an arithmetic progression, and none for N ≥ N₀.
3. **Below the endpoint the LP is useless from N = 14 on [exact].**
   - The LP threshold t*_N = sup{t : LP_N(t) ≥ 0} is ½ for N ≤ 8. Then:

     | N | 9 | 10 | 11 | 12 | 13 |
     |---|---|---|---|---|---|
     | t*_N | 0.4429 | 0.4224 | 0.3726 | 0.3498 | 0.3361 |

   - t*_N = 1/3 exactly for every N ≥ 14. The PPT point is the limit.
   - Adding the valid audit bound A_N ≥ ½ (`NOTES.md` l. 1163) moves t*_N − 1/3 only to O(3^{−N}).
4. **The extremal enumerators are fake, but they cannot usefully be shown to be fake [exact, §4].**
   - From N ≈ 14 on, the optimal LP points put 70–80 % of the Bell (Weyl) mass of vec Π at exactly one identity site
     (A_{N−1} ≈ 0.35–0.4·3^N) and none at zero identity sites (A_N = 0).
   - A_N = 0 violates the valid bound q_N(1/3, Π) ≥ 2·3^{−N}, i.e. A_N ≥ ½. So these points are not realisable.
   - Restoring A_N = ½ changes q_N by O(3^{−N}), so the exclusion is worthless at t = ½. With A_N ≥ ½ added, the LP optimum at t = ½ is unchanged to 8 digits at
     N = 9, 13, 21, 31, 41.
   - The audit family Σ_j C(j,s)A_j ≥ C(N,s)3^{N−s}/2, for every s, changes nothing at t = ½ (§4).
   - True codes have q_N(t, Π) ≈ (4/3^N)[A_N − ½A_{N−1}] at the top. Any constraint that removes the fake points has
     to bound A_{N−1} by A_N at scale 3^N, which is the NPT question itself.
5. **The exact remaining gap (§5).**
   - The target is β_N ≥ 0 (or RI_N, strict) for every odd N; by item 1 this is the same as for infinitely many N.
   - Any proof by a tensor-stable relaxation must be sign-exact at every N. Its margin must lie in (0, β_N], with
     β_N ≤ (3/4)(19/48)^{⌊(N−3)/4⌋} ≈ C·0.793^N (padding by the real AME(4,3) state; proved).
   - Two-replica data are dead for every N ≥ 9 at t = ½, and for every N ≥ 14 at every t > 1/3.
   - If the RI agent's three-replica relaxation is positive at N = 9, it must still be run at 11, 13, …. Failures
     propagate upward only, never downward.

---

## 1. What is already known / ruled out (do not re-derive)

- **Prop 19** [repo, `support-and-projector-notes/NOTES.md` l. 690].
  - The LP (A ≥ 0, B ≥ A, MacWilliams, shadow, A_1 = B_1 = 0) gives q_3 = 3/2, q_4 ≥ 11/12, q_5 ≥ 5/8,
    q_6 ≥ 9/16, q_7 ≥ 1239/5344 and q_8 ≥ 6487/45408.
  - It fails at N = 9 (−5515759/22425216).
  - q_5 = 5/8 is attained on [[5,1,3]]₃ (l. 711).
  - Dual form q = 2(5/6)^N Σ(−1/5)^j B_j (l. 670).
- **t-uniformity** [repo, `OBSTRUCTIONS.md` l. 116; `lp_obstructions/logs/scan_threshold.log`].
  - The least t with a positive LP optimum grows like n/4.3.
  - The same log has the t = 1 LP values for n = 9 … 33, which agree with ours.
  - The flag encodings give no such uniformity.
- **Two-replica relaxations** [repo, `OBSTRUCTIONS.md` l. 693–706].
  - The degree-4 relaxation with real structure (`two_replica_balanced.py`) equals Prop 19 at t = ½.
  - At t = 2/5 it is nonnegative for N ≤ 9 and negative at N = 11.
- **Purity** [repo, `NOTES.md` l. 997]. More purity (2-uniform) does not rescue the LP: a negative value already at
  N = 10.
- **Three-replica relaxation** (`sdp3.py`, Λ³ = 0) [repo, `OBSTRUCTIONS.md` l. 123]. It reproduces the LP for n ≤ 8
  (0.252 vs 0.232 at n = 7). N = 9 is being run by agent RI (RI.md did not exist when this was written; its folder
  has rep3/walled models up to N = 9).
- **Fixed-degree certificates** [repo, audit, `OBSTRUCTIONS.md` l. 707–720].
  - These are certificates modulo balance on the map route.
  - They fail for every odd N ≥ 63 (degree 4, exact).
  - The general claim "every fixed degree fails from some N₀ on" is the audit's and was not re-derived in the repo.
- **ZR** [`lemma/agentZR/ZR.md`].
  - RI_N for infinitely many odd N implies EP for every n.
  - Failures propagate upward (ZR2(ii)).
  - On 𝔅_N there are no thin zeros, so the zero route adds nothing.
- **The vanishing-error Corollary** [repo, `real-balanced-reduction/README.md` l. 161].
  - Statement: EP at t holds iff β_N(t) ≥ −ε_N along an unbounded set of odd N with ε_N → 0.
  - It is stated exactly for real projectors with balanced range in the strong sense ("whole image balanced",
    Theorem B_sync). So it applies to 𝔅_N as defined in RI_N.
  - Its padding vector g_r is real and strongly balanced, so padding stays in 𝔅.
- **CR** [`lemma/agentCR/CR.md` l. 416]. The balanced-class obstruction at n = 9 is "middle-level purities that no
  fixed family of linear relations controls".

---

## 2. Tensor stability (proved)

**Setting.** A relaxation is a family R = (R_N), where R_N is a convex set of data vectors d and the objective
q_N(t, ·) is linear. Assume:
- (i) d(Π) ∈ R_N for every Π ∈ 𝔅_N (validity);
- (ii) the constraints and the objective are invariant under permutations of the copies;
- (iii) **tensor stability:** for every d ∈ R_N and every real, strongly balanced unit vector ψ on r ≥ 2 copies,
  d ⊗ d(ψψ*) ∈ R_{N+r}, and q_{N+r}(t, d ⊗ d(ψψ*)) = q_N(t, d)·q_r(t, ψψ*).

**Which relaxations satisfy (iii) [proved].**
- **The enumerator LP of Prop 19.**
  - Enumerators multiply: A^{Π⊗Q} = A^Π A^Q as polynomials, and the same holds for B and for the shadow polynomial.
  - The rank factor 2·1 = 2 is kept.
  - For pure Q, B^Q = A^Q, so 2B^{Π⊗Q} − A^{Π⊗Q} = (2B^Π − A^Π)A^Q ≥ 0 coefficientwise. Termwise B ≥ A follows in the
    same way.
  - Σ A = 3^{N+r}/2.
  - A_1 = B_1 = 0 because ψ is balanced.
  - Checked exactly in `tensor_check.py` (log `tensor_check.log`), with the N₀ = 9, 10, 11 optimal vertices and
    ψ = g_r, r = 2, …, 6.
- **Rains generalised shadows of every degree k** (quant-ph/9704042 Thm 3).
  - The constraints are Tr[Π^{⊗k} ⊗_ν e_ν] ≥ 0 for local idempotents e_ν. They factor over the copies.
  - The values on ψ are true values of a PSD operator.
- **The three-replica relaxation with Λ³(ran Π) = 0.**
  - The global antisymmetriser condition is Σ_σ sgn σ · Tr[Π^{⊗3} σ^{⊗N}] = 0.
  - On products it becomes Σ_σ sgn σ · I_σ(Π) · Tr[(ψψ*)^{⊗3} σ^{⊗r}] = Σ_σ sgn σ · I_σ(Π), since every trace of a
    pure state's replicas equals 1. So the condition is inherited.
  - The block-PSD constraints are tensor products of PSD blocks.
  - Copy symmetrisation averages a feasible point over S_{N+r}, which stays feasible by convexity and (ii).
- **Fixed-degree moment or SOS (pseudo-expectation) relaxations.**
  - Define L′(p) = L(p(· ⊗ ψ)). Then L′(p²) = L(p(·⊗ψ)²) ≥ 0.
  - The balance constraints at the new copies hold because ψ is balanced.
  - The same holds for moment matrices of the Munné–Nemec–Huber type: the product of a PSD matrix with a true
    state's PSD matrix is PSD (Kronecker).

**Proposition RIA1 [proved].** Let R be tensor stable, and put r_N(t) = min_{R_N} q_N(t, ·)/2. For every t ∈ [0, ½] and
every r ≥ 2:

    r_{N+r}(t) ≤ q_r(t, g_r g_r*) · r_N(t),   q_r(t, g_r g_r*) = (2/3)(1 + (−t)^r) + (1 − t)^r/3 > 0.

Here g_r = (|0^r⟩ + |1^r⟩ + |2^r⟩)/√3 (real and strongly balanced for r ≥ 2). At t = ½ the factor is 11/12, 5/8,
35/48, 21/32, 131/192, 85/128 for r = 2, …, 7, tends to 2/3, and its minimum over r ≥ 2 is 5/8 at r = 3 (exact,
`tensor_check.log`).

*Proof.* Pad the minimiser d by g_r and use (iii). The GHZ enumerator is A_w = C(r,w)(2^w + 2(−1)^w)/3 for w < r, and
A_r = that + 2·3^{r−1}. ∎

**Corollary RIA2 [proved].** For R tensor stable, or for R = the true class (r_N = β_N):
- (a) If r_{N₀}(t) ≤ −δ < 0, then r_N(t) ≤ −q_{N−N₀}(t, g)·δ for every N ≥ N₀ + 2. At t = ½ this is ≤ −(5/8)δ. If r_{N₀} ≤ 0, then r_N ≤ 0 for every
  N ≥ N₀ + 2.
- (b) Suppose r_N ≥ −ε_N along an unbounded set of N, with ε_N → 0. Then r_M ≥ 0 for every M ≥ 3. Likewise, strict
  positivity at infinitely many N implies strict positivity at every M.
- (c) Every valid R has r_N ≤ β_N. Padding with the real AME(4,3) vector ψ = Σ_{a,b} |a, b, a+b, a+2b⟩/3 (2-uniform,
  q_4 = 19/48, checked in `audit_family.log`) and with g_2 gives
  β_{N+4} ≤ (19/48) β_N and β_{N+2} ≤ (11/12) β_N. With β_3 = 3/4 and β_5 = 5/16 this is
  β_N ≤ (3/4)(19/48)^{⌊(N−3)/4⌋} for every odd N, roughly C·0.793^N.
- (d) The LP threshold t*_N is nonincreasing along N → N + r for r ≥ 2.

So the brief's two relaxations of the target do not weaken it for any argument of this type:
- "infinitely many odd N" ⟺ "all N";
- "β_N ≥ −ε_N, ε_N → 0" ⟺ "β_N ≥ 0 for all N".

A relaxation proof of RI must be exact in sign at every N, with a margin that tends to 0 at least like 0.793^N. Since
the LP fails at N = 9, it fails at every N ≥ 11 (with r_N ≤ −0.0769), and at N = 10 (exact). So no Krawtchouk
certificate exists for any N ≥ 9: not uniform in N, not on a progression, not for N ≥ N₀.

---

## 3. LP values vs N (exact vertices; `lpasy.py`, logs `lp_t1.log`, `lp_noshadow.log`)

The LP is the one of Prop 19 (the qudit LP of arXiv:1708.06298 Thm 4 with K = 2, plus Rains' shadow in the form
"coefficients of A(4x + 2y, x − y) ≥ 0", which is Tr[(Π⊗Π)(2P_−)_T(2P_+)_{T^c}] ≥ 0). Every value below is an exactly
verified optimal vertex (primal and dual feasible in ℚ). q is given for ‖Π‖_F² = 2, F = Σ(−1/5)^j B_j, and q_LP < 0
means RI_N is not implied.

| N | q_LP (with shadow) | F_LP | q_LP (no shadow) |
|---|---|---|---|
| 7 | +1239/5344 = +0.2318 | +0.415 | +77/864 = +0.0891 |
| 8 | +6487/45408 = +0.1429 | +0.307 | −17401/77760 = −0.2238 |
| 9 | −5515759/22425216 = −0.2460 | −0.635 | −63769/147840 = −0.4313 |
| 10 | −0.3350 | −1.037 | −0.7163 |
| 11 | −517138239035/808613908992 = −0.6395 | −2.376 | −0.9581 |
| 13 | −0.7695 | −4.117 | −0.9323 |
| 15 | −0.8075 | −6.221 | −0.9130 |
| 17 | −0.7889 | −8.751 | −0.8991 |
| 21 | −0.7716 | −17.75 | −0.8792 |
| 25 | −0.7535 | −35.94 | −0.8660 |
| 31 | −0.7290 | −103.8 | −0.8531 |
| 41 | −0.7054 | −622.1 | −0.8402 |
| 53 | −0.6963 | −5475 | — |

- The shadow matters only at N = 8 (it rescues N = 8) and changes the size of the violation.
- The violation per ‖Π‖_F² stays ≈ 0.35. It creeps up slowly, from −0.81 at N = 15 to −0.70 at N = 53, but by RIA1 it
  is ≤ −0.505 for every N ≥ 17.
- In the dual normalisation F_LP ~ −c(6/5)^N. The fake points beat the floor 1 by exponentially large odd-weight
  sums, spread over weights 3 to ≈ N/2 (at N = 41 the largest F-terms are near j = 11–13, of size 5·10⁴, alternating).
- Additions that change nothing at t = ½ (`audit_family.py`, log): the audit family
  Σ_j C(j,s)A_j ≥ C(N,s)3^{N−s}/2 for every s (from ‖(Q^{⊗S} ⊗ id)Π‖² ≥ 3^{−|S|}‖Π‖², valid for rank two).
- Two more valid families add nothing:
  - The Schmidt-ratio bounds p_{S^c} ≤ 2p_S follow from B ≥ A on cumulative sums [proved: c, c′ ≤ √(p₁p₂) in the
    two-vector decomposition].
  - The rank (dimension) bounds ‖Tr_{S^c}Π‖² ≥ 4/min(3^s, 2·3^{N−s}) leave the optimum unchanged at N = 9, 13, 21, 31,
    41 [exact, `audit_family.log`].

**Below the endpoint** (`lp_t.py`, `tstar_exact.py`; logs `lp_t.log`, `lp_t_AN.log`, `tstar_exact.log`):

| N | ≤ 8 | 9 | 10 | 11 | 12 | 13 | ≥ 14 |
|---|---|---|---|---|---|---|---|
| min A_N (LP) | > 0 | 2300.4 | 5734 | 8705 | 11076 | 5352 | **0** |
| t*_N (LP) | ½ | 0.44285 | 0.42235 | 0.37260 | 0.34983 | 0.33612 | **1/3** |
| t*_N − 1/3, with A_N ≥ ½ added | | | | | 1.6e−2 | 2.8e−3 | 8.7e−8 (N = 14), 2.8e−8, 9.5e−9, … → O(3^{−N}) |

[exact] For each N = 14, …, 25 there is an exactly feasible enumerator with A_N = 0 and A_{N−1} ≥ 0.76·3^N/2. Then
q_N(t) = (4/3^N) Σ_{k≥1} x^k A_{N−k}, with x = 1 − 3t, is negative for all small x < 0, so t*_N = 1/3. By RIA2(d) this
holds for every N ≥ 14.

So the two-replica LP certifies no NPT point of the Werner line for all copies, consistent with the repo's t = 2/5
failure at N = 11 (t*_11 = 0.3726 < 0.4).

---

## 4. The extremal enumerators (exact data in `lp_extremal.txt`, produced by `extremal.py`)

**N = 9** (value −5515759/22425216):
- A = (1, 0, 74376/5309, 5258730/58399, 25667658/58399, 0, 0, 0, 817181091/116798, 134340290/58399).
- B = (1, 0, 74376/5309, 18655788/58399, 25667658/58399, 46386864/58399, 840420/5309, 557511336/58399, 724105485/58399,
  916486748/58399).
- Active constraints: A_5 = A_6 = A_7 = 0, B_2 = A_2, B_4 = A_4, S_8 = 0.
- Exact dual multipliers are in the file.
- F-contributions: 1 + 0.56 (B_2) − 2.56 (B_3) + 0.70 (B_4) − 0.25 (B_5) − 0.12 (B_7) + …: the weight-three term
  alone beats the floor.

**N = 11, 13** (exact, in the file). The same pattern:
- a window A_{N−4} = A_{N−3} = A_{N−2} = 0;
- "pure-like" low even weights: B_j = A_j for j = 2, 4, 6 (and 9, 12 at N = 13), i.e. every such weight-j error acts
  as a scalar on the code, as in a degenerate stabilizer code;
- shadow zeros S_{N−1}, S_{N−3}.

**Large N** (N = 21, 41).
- A_N = 0 and A_{N−k} = 0 on a sparse set of k ≥ 3. P_A(|J| = 1) = A_{N−1}/(3^N/2) ≈ 0.78 (N = 21) and 0.71 (N = 41),
  where J(E) is the set of identity sites of E.
- The rest of the mass sits at |J| ≈ N/4 to N/2, because E|J| = N/9 is forced by balance (Σ jA_j = 4N·3^{N−2}).
- So the identity-count law is bimodal: Var|J| = 35.1 against the binomial 8N/81 = 4.05 at N = 41.
- [proved] Var|J| = 8N/81 + (2/81)B_2 for strongly balanced Π (from ‖Tr_{ik}Π‖² = (2 + b_{ik})/9). This was checked on
  the N = 41 vertex: 4.05 + 31.08 = 35.13. So the fake points carry B_2 ≈ 0.75N², large pairwise correlations, while staying inside the crude true bounds
  B_j ≤ ½ C(N,j)(4·3^j − 2).
- The negativity is −(2/3^N)A_{N−1} + O(3^{−N}): q is decided by the top two weights.

**Realisable or fake?**
- For N ≥ 14 the optimal (and the t*-witnessing) points have A_N = 0. This contradicts the audit bound
  q_N(1/3, Π) = 4A_N/3^N ≥ 2·3^{−N} (`NOTES.md` l. 1163), and also the conjectured sharp bound TN_N
  (A_N ≥ 2^N/4). So they are fake [proved].
- The perturbation A_N → ½ (rescale and mix with any true balanced point) restores every constraint at a cost
  O(3^{−N}) in q. So the fake points are fake only at an exponentially small scale. The LP with A_N ≥ ½ has the same
  t = ½ optimum to 8 digits at N = 9, 13, 21, 31, 41 [exact vertices, `audit_family.log`].
- At N = 9 … 13 the optimal points have A_N in the thousands. Nothing cheap excludes them. Whether they are realisable
  is the open question at N = 9, which agent RI is testing with three-replica constraints.
- B_3 and B_5 at the N = 9 optimum (319.5, 794.3) are an order of magnitude below the true termwise ceilings
  (4452 and 61 110). Termwise caps on odd B_j cannot work.

**Why no cheap constraint can remove them.** On true planes the top of the A-profile decides the sign:
q_N ≈ (4/3^N)[A_N − ½A_{N−1} + ¼A_{N−2} − …]. A valid constraint that excludes the fake points uniformly in N must
bound A_{N−1}/A_N at scale 3^N. That is a lower bound for ‖Q^{⊗N}Π‖² in terms of the one-identity-site sector, which is
an NPT statement of the same strength as RI.

---

## 5. The exact remaining gap

- **Target.** (RI_N), or just β_N ≥ 0, on 𝔅_N for every odd N. By RIA2 this is equivalent to its form "for infinitely
  many odd N", and to the vanishing-error form. RI_N is known for N ≤ 8 (Prop 19).
- **What any relaxation proof needs.** A relaxation R must satisfy r_N ≥ 0 at every N, and r_N ≤ β_N ≤ C·0.793^N.
- **What is dead.** Every two-replica or enumerator relaxation is dead for N ≥ 9: the LP, plus shadow, plus the audit
  family, plus 2-uniformity at N ≥ 10, plus the real O(3) two-replica refinement (repo).
- **Below the endpoint.** The same LP is dead for N ≥ 14 at every t > 1/3, and its threshold is
  t*_N − 1/3 = O(3^{−N}) even with A_N ≥ ½.
- **For agent RI.** A positive three-replica value at N = 9 settles RI_9 only. A failure of the same relaxation at any
  N₀ settles nothing and kills it for every N ≥ N₀ + 2.
  - If the audit's fixed-degree theorem carries over from the map route to q_N on 𝔅_N [conjectured], every
    fixed-replica relaxation fails from some N₀ on.
  - Then a proof needs either a replica number that grows with N, or a non-relaxation argument that does not pass
    through a convex set closed under padding (for example an induction N → N + 2 that uses the rank-two structure of
    the actual minimiser).

## Files

- `lpasy.py`: the LP (HiGHS on rescaled variables, then exact vertex recovery and primal and dual verification in ℚ);
  `python lpasy.py N0 N1 [--noshadow] [--noBA] [--unif t]`.
- `tensor_check.py`, log `tensor_check.log`: exact tensor stability of the optimal vertices (N₀ = 9, 10, 11; r = 2..6);
  q_r(g_r).
- `lp_t.py`, logs `lp_t.log` and `lp_t_AN.log`: min A_N and the threshold t*_N (without and with A_N ≥ ½).
- `tstar_exact.py`, log `tstar_exact.log`: exact A_N = 0 points with A_{N−1} > 0, N = 14..25.
- `audit_family.py`, log `audit_family.log`: the audit family (no effect) and the real AME(4,3) state (q_4 = 19/48,
  balanced).
- `extremal.py`, output `lp_extremal.txt`: exact extremal A, B, active sets and dual multipliers at N = 9, 11, 13.
- `lp_t1.log` (N = 3..53, with shadow) and `lp_noshadow.log` (N = 3..41). HiGHS fails beyond N = 53. The repo's exact
  simplex log covers N ≤ 33 and agrees.
