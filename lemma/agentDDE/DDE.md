# agentDDE: bounded-click EP, the click-slice product conjecture, and the endgame at s = 2/5

Labels: **[proved]** (argument given here, from the inputs listed, which are taken as true), **[numerical]**
(float optimisation; "min" means best value found over several random starts with penalty continuation),
**[conjecture]**. Nothing was committed. Only `lemma/agentDDE/` was written. (One stray log I created by mistake in
`/home/user/MAJOR/` was deleted again.)

Inputs taken as true: H4.md, every file in user_notes/ (including NOCLICK_DESCENT.md and TRACE_NORM_TRIMMING.md),
DIM.md and TRANSFERS45. **Single-click EP (SC-EP)** is assumed: if Tr_J C = 0 for all |J| ≥ 2, then P(K=1) ≤ 2/3. Every
place where it is used is marked **(uses SC-EP)**.

Notation:
- σ = 3s − 1, r_s(C) = q_s(C)/‖C‖² = E[(−σ)^K], t_J = ‖Tr_J C‖²/‖C‖², P(J ⊆ clicks) = 3^{−|J|} t_J, P_k = P(K = k).
- **M-slice**: rank-≤2 C with Tr_J C = 0 for all |J| = M+1. This is equivalent to K ≤ M almost surely.
- **BC_M(s)**: r_s ≥ 0 on the M-slice, for every n.
- m_M(s) := (1−2s)(1−s)^{M−1} for s ≤ ½, and 1 − 2s for s ≥ ½. This is the best product with ≤ M clicking sites: one rank-2
  site with p = 2/3, M−1 rank-one sites xx† with p = 1/3, and |0⟩⟨1| spectators.

## 0. Verdict

1. **The coordinator's question (i) has a clean answer** [numerical].
   - On the 2-slice at s = 2/5, the minimum of r is **0.1200 = 3/25 at n = 3, 4, 5, 6, 7**. This is exactly the n = 2 product
     value, and it does not decay with n.
   - The diffuse law (1/15, 3/5, 1/3), with score −1/25, is therefore not realisable at n ≤ 7. It misses on three
     separate counts: its no-click mass is 1/15 < 2/9, it has P₁ + P₂/2 = 23/30 > 2/3, and its score is −0.04 < 0.12.
   - On the 3-slice the minimum is 0.0720 = (1/5)(3/5)² (n = 4, 5). The second formal law (1/10, 3/5, 1/5, 1/10) has
     score −8/625 < 0 and no-click mass 1/10 < 4/27, so it is excluded as well.
2. **Sharp conjecture CS_M (click-slice product bound)**: min_{M-slice} r_s = m_M(s), uniformly in n, for s ∈ [1/3, 2/3).
   - It matches all 60+ runs: M = 1, 2, 3; rank 2 up to n = 7; rank 1 up to n = 7; s ∈ {1/3, 0.4, 0.45, 0.5, 0.55}.
   - It is **s-uniform and passes the meta-obstruction**. At s = 0.55 it gives −0.1, which is exactly the H4 §4.1 value.
     The sign comes only from 1 − 2s.
   - For M = 2 it **splits exactly** into two s-free statements on the click law (§2.2) [proved equivalence]:
     - (NC_2) P₀ ≥ 2/9;
     - (BC_2) P₁ + P₂/2 ≤ 2/3.
   - **CS_M is the natural M-click generalisation of SC-EP.** CS_1 is SC-EP exactly.
3. **Proved:**
   - structural reductions (§1);
   - CS_1 for rank one, the dyad slice lemma (§3.1);
   - SC-EP for rank-2 C whose SVD dyads each lie on the 1-slice (§3.2);
   - the h-defect class contains EP_h, so h = o(n) positivity is the full problem unless diffuseness is used (§5);
   - the conditional endgame (§6). Truncated-Bonferroni positivity TB_M for one even M gives ℓ_{2/5} ≥ −δ_M, using (BD);
     TB_M for all even M gives the full endpoint.
4. **Not proved:** BC_2 itself, and the M → M−1 reduction.
   - The obstruction is explicit: the click branch T_j = Tr_j C has rank up to 6. Rank ≥ 3 operators can click with
     probability 1, so SC-EP cannot be applied to T_j (§4).
   - Scalar (law-level) constraints are provably insufficient even for rank one (§3.3).

## 1. Structural facts about slices [proved]

- **(1.1) Slice equivalence.** P(J ⊆ clicks) = 3^{−|J|} t_J. So K ≤ M a.s. ⟺ t_J = 0 for all |J| = M+1 ⟺ Tr_J C = 0 for
  all |J| ≥ M+1.
- **(1.2) Closure.** For i ∉ J, Tr_J(⟨a|_i C |b⟩_i) = ⟨a|Tr_J C|b⟩_i. So every one-site contraction preserves the
  M-slice and rank ≤ 2. This covers no-click POVM residuals, thin-site residuals (H4 §1.3), zero-density removal and the
  MUB recursion (DIM 1.2).
  - Hence stripping (H4 §1.3) and the (BD)/trimming reductions (user notes) all act inside a slice.
  - Exception: the Helstrom sector projection (TRACE_NORM §5) maps into the 2h-slice, not into a fixed one.
- **(1.3) Thinning.** BC_M(½) ⇒ BC_M(s) for every s ∈ [1/3, ½].
  - Proof: W_s = λW_½ + (1−λ)Q with λ = 2σ. Q is separable, and by (1.2) its residuals stay on the M-slice. Expand
    ⊗W_s over sites.
  - More generally, ℓ^{(M)}_{s′} ≥ min(0, ℓ^{(M)}_s) for s′ ≤ s.
- **(1.4) Exact M = 2 form.**

      q_s = ‖C‖² − sΣ_i‖T_i‖² + s²Σ_{i<j}‖T_ij‖²,   r_s = 1 − (1+σ)P₁ − (1−σ²)P₂.

  BC_2(½) ⟺ P₁ + P₂/2 ≤ 2/3 ⟺ 2S₁ − S₂ ≤ 4/3, where S_k = E C(K,k).
- **(1.5) Upper bound.** min_{M-slice} r_s ≤ m_M(s), via the product in the notation, for every n ≥ M.
- **(1.6) Click-branch recursion on the slice.** For any site j,

      r(C) = Σ_y w_y r(C_y) + (1−3s)·‖T_j‖²/(3‖C‖²)·r(T_j).

  - The C_y are rank-2 residuals on the M-slice (n−1 sites), with Σw_y = 1 − p_j.
  - T_j lies on the (M−1)-slice but has **rank ≤ 6**. This is the step that blocks the induction (§4).

## 2. Numerics: the slice minima [numerical]

Scripts:
- `ddelib.py`: E[g(K)] = Σ_J a_{|J|} t_J, with a_k = Δ^k g(0)/3^k.
- `bcm.py`, `bcm2.py`: penalty continuation μ = 1 … 10⁴ on K > M.
- `slicefast.py`: reduced-matrix formula t_J = Σ_ab Tr(M^u_ba M^v_ab), feasible to n = 7.
- `dyadslice.py`: rank one, to n = 9.
- `defect.py`: the exact h-defect class.

Slice violations at the reported minima are ≤ 2e−14. Runs at n = 8, 9 (rank one) and n = 6, 7 for M = 3 were stopped unfinished because of machine load.

### 2.1 Minima of r_s on the M-slice

| M | rank | s | n tested | min found | m_M(s) | law at min |
|---|---|---|---|---|---|---|
| 1 | 2 | 0.5 | 3, 4 | 0.0000 | 0 | (1/3, 2/3) |
| 2 | 2 | 0.5 | 3, 4, 5 | 0.0000 | 0 | K ≤ 1 face, or on edge to (2/9,5/9,2/9) |
| 2 | 2 | 0.45 | 4 | 0.0550 | 0.055 | (2/9, 5/9, 2/9) |
| 2 | 2 | 0.4 | 3, 4, 5, 6, 7 | **0.1200** | 0.12 | (2/9, 5/9, 2/9) |
| 2 | 2 | 1/3 | 5, 6 | 0.2222 (= min P₀) | 2/9 | (2/9, 5/9, 2/9) |
| 2 | 2 | 0.55 | 3, 4 | −0.1000 | −0.1 | (1/3, 2/3), K ≤ 1 |
| 3 | 2 | 0.4 | 4, 5 | 0.0720 | 0.072 | (4/27, 12/27, 9/27, 2/27) |
| 3 | 2 | 1/3 | 5 | 0.1481 (= min P₀) | 4/27 | same |
| 3 | 2 | 0.5 | 5 | 0.0000 | 0 | various |
| 2 | 1 | 0.4 | 4, 5, 6, 7 | 0.3600 | (1−s)² | Bin(2, 1/3) |
| 2 | 2 | 0.4/0.5 | h = 1 defect class, n = 4, 5 | 0.1200 / 0.0000 | — | (2/9, 5/9, 2/9) |

- **Every minimiser has the click LAW of the product**, but the site densities are spread out. Examples:
  - rank 2, n = 6: p = (0.012, 0.162, 0.122, 0.325, 0.212, 0.168);
  - rank 1, n = 7: p_i ≈ 0.03–0.25.
- So diffuse realisations of the localised extremal law exist, and diffuseness does not cost positivity. This bears on
  DDE: the extremal configurations of the slice problem are not localised, yet they are positive.

### 2.2 The click-law region on the 2-slice (`region.py`, n = 2, 3, 4)

- In the EP-relevant cone of directions (maximise P₁ + βP₂, β ∈ [0, 1]), the support function is identical for
  n = 2, 3, 4. Its only vertices are A = (P₁, P₂) = (2/3, 0) and B = (5/9, 2/9). The segment AB lies on P₁ + P₂/2 = 2/3,
  which is the s = ½ line.
- In P₂-heavy directions the region **grows with n**:
  - n = 3 adds (1/3, 1/3);
  - n = 4 adds (1/6, 1/3).
  - So the naive "region at n equals region at n = M" is false. Only the EP-relevant face looks n-independent.
- **CS_2 ⟺ NC_2 ∧ BC_2** [proved]. Put x = P₂ − 2/9 and y = P₁ − 5/9. Then

      r_s − m_2(s) = −(1+σ)[(1−σ)x + y].

  This is linear in σ after removing (1+σ) > 0. So it holds on σ ∈ [0, ½] iff it holds at the endpoints:
  - σ = 0: P₀ ≥ 2/9;
  - σ = ½: P₁ + P₂/2 ≤ 2/3.
  - Both statements are s-free. For M = 1 the two collapse to SC-EP.
- **(NC_M) [conjecture]** (no-click floor): P₀ ≥ (1/3)(2/3)^{M−1} on the M-slice. It is checked for M = 2 at n ≤ 6 and
  M = 3 at n = 5. By itself it already excludes both formal laws (1/15 < 2/9 and 1/10 < 4/27).

### 2.3 Truncated Bonferroni TB_M: E[(−σ)^K 1_{K≤M}] ≥ 0 for ALL rank-2 C, M even (`tb.py`)

| M | s | n | min found |
|---|---|---|---|
| 2 | 0.5 | 3, 4, 5 | 0.0000 |
| 2 | 0.4 | 4 | 0.0444 (the product minimiser) |
| 2 | 0.4 | 5 | 0.0277 (the product minimiser) |

- Products satisfy TB_M by the Bonferroni inequalities. A grid over Bern(q) ∗ Bin(m, p) with m ≤ 59 gave minimum ≥ 0.
- At s = 0.55 the K ≤ 1 minimisers give TB_M = −0.1. So TB fails in the s-model, as it must.

## 3. Rank one, and dyad-wise slices

- **(3.1) Dyad slice lemma** [proved]. For C = uv†, ⟨ξ, ⊗_{i∈S}(I − 3P_i) ξ⟩ = ⟨u⊗v|⊗_{i∈S}(I − F_i)|u⊗v⟩ ≥ 0, so
  E[(−2)^{K_S}] ≥ 0 for every site set S.
  - Hence if K_S ≤ 1, then P(K_S = 1) ≤ 1/3.
  - On the 1-slice: Σ_i Tr(ρ_i^u ρ_i^v) ≤ 1, and r_s = 1 − 3sP₁ ≥ 1 − s for every s ≤ 1. This is CS_1 for rank one.
  - Tight: u = |0^n⟩ with v the one-zero W-state over {1}^n.
- **(3.2) Dyad-wise SC-EP** [proved]. Let C = Σ_a σ_a u_a v_a† be the SVD with each u_a v_a† on the 1-slice. Then

      Σ_i‖Tr_iC‖² ≤ Σ_i(Σ_a σ_a‖Tr_i(u_av_a†)‖)² ≤ 2Σ_a σ_a² Σ_i‖Tr_i(u_av_a†)‖² ≤ 2‖C‖².

  So SC-EP is open only where Tr_ij(u₁v₁†) and Tr_ij(u₂v₂†) cancel. That cancellation is the genuine rank-2 phenomenon.
- **(3.3) Scalar constraints are insufficient, even for rank one** [proved + numerical, `dyadlp.py`].
  - For dyads, the per-site Sym/Antisym projectors on u⊗v commute. The antisymmetric pattern A has a genuine law w on
    {0,1}^n, with E(−1)^{|A∩J|} = t_J ≥ 0. The M-slice is exactly "w has Fourier degree ≤ M".
  - The exact LP over such w (symmetrised, which is WLOG) gives, at s = 0.4, M = 2: 0.36 for n ≤ 5, then
    0.314, 0.287, 0.280, 0.280, 0.247 for n = 6 … 10. It stays below (1−s)² = 0.36 and keeps decreasing.
  - The true dyad slice minimum is 0.3600 at n = 6, 7 (`dyadslice.py`).
  - So CS_2 cannot follow from law-level (Fourier/LP) constraints, even in rank one. The tensor structure of u⊗v must be
    used. This matches the user's remark that the formal laws can only be killed with the rank-2 factorisation.

## 4. Why the M → M−1 reduction does not close [proved obstruction]

- In (1.6), the only branch that lowers M is T_j, which has rank up to 6. A rank-3 operator can have P(K=1) = 1:
  take C = I₃ at one site.
- So no rank-r single-click bound P₁ ≤ r/3 helps once r ≥ 3. A reduction must use that T_j = Σ_x⟨x|C|x⟩_j comes from
  a rank-2 C. That is a crossed (two-replica) statement of the type in OBSTRUCTIONS item 2.
- Rank-preserving contractions Σ_{xy}N_{xy}⟨x|C|y⟩_j keep rank 2 only when rank N = 1, and then they do not lower M.
  The pair traces ⟨a|T_ik|b⟩_j cannot all vanish, because T_ik is only traceless at j.
- Coarse-graining onto EP_{≤3} blocks (Σ_A c_A W^{⊗A} ⊗ I) cannot supply the singleton coefficients. This is
  OBSTRUCTIONS "coarse-graining", restated on the slice.

## 5. Few-defect (Helstrom sector) class [proved, with one heuristic]

- **(5.1) The h-defect class contains EP_h.** Take any rank-2 X on h sites and pad with |0⟩⟨1| on the other n − h
  sites. The range has ≤ h defects from ⊗|0⟩, the co-range has ≤ h defects from ⊗R, and q is unchanged.
  - So "positivity for h = o(n) defects", uniformly, is equivalent to the full endpoint.
  - A proof must use the **small per-site defect amplitude** e_i (Σe_i ≤ √(3nL_δ)), not only the defect count.
- **(5.2) Clicks need defects.** A click at j needs a range defect or a co-range defect at j, so K ≤ |D_u| + |D_v|.
  - For h = 1 (`defect.py`, exact class), set P_i = |0⟩ and R = span{1,2}. Write
    C = |0^n⟩⟨β| + Σ_{i,r}|r_i⟩⟨β_ir|, with β, β_ir ∈ B = R^{⊗n} ⊕ ⊕_j |0⟩_j ⊗ R^{⊗j^c}, and put β̃^j := ⟨0|_jβ. Then:
    - ‖Tr_jC‖² = ‖β̃^j + Σ_r⟨r|_jβ_jr‖² + Σ_{i≠j,r}‖β̃^j_ir‖²;
    - Tr_jk C = |0^{n−2}⟩⟨Σ_r(⟨r_j0_k|β_jr + ⟨0_jr_k|β_kr)|, whose range has rank one;
    - Tr_J C = 0 for |J| ≥ 3.
    - Numerically the minimum over the class equals the 2-slice minimum: 0.12 at s = 0.4 and 0 at s = ½, for n = 4, 5.
- **(5.3) Defects versus clicks** [heuristic].
  - The click mass at a site is quadratic in the defect amplitude (Tr ρ_iτ_i), while the defect count is linear (e_i).
  - So a (BD)-reduced witness with E K = O(1/δ) can have Θ(√n) diffuse defects.
  - The sector projection therefore lands on the 2h-slice with h ~ n^{3/4}, far above the O(1/δ) clicks actually present.
  - The missing tool is a **click-level**, rank-preserving truncation, rather than a defect-level one.

## 6. Conditional endgame [proved, given the stated conjectures]

- **(6.1) Truncation identity** (any rank-2 C, M even): r = TB_M + Σ_{k>M}(−σ)^kP_k ≥ TB_M − σ^{M+1}P(K > M).
- **(6.2) TB_M ⇒ quantitative bound, using (BD).**
  - Take a witness of margin δ. By (BD) it can be chosen with E K ≤ (1+δ)/(6δ), so P(K > M) ≤ (1+δ)/(6δ(M+1)).
  - TB_M then forces 6δ²(M+1) ≤ σ^{M+1}(1+δ).
  - At s = 2/5: TB_2 gives ℓ ≥ −0.028, and TB_4 gives ℓ ≥ −0.0033.
  - **TB_M for all even M gives ℓ_{2/5} = 0**, which is NPT bound entanglement at d = 3.
  - Without (BD) the bound is still ℓ ≥ −σ^{M+1}.
- **(6.3) Relations between the conjectures.**
  - BC_{M+1} ⇒ TB_M on the (M+1)-slice.
  - TB_M ⇐ BC_M plus an exact **click truncation**: rank-2 residuals C_y on the M-slice with
    Σ_y w_y E_{C_y}[(−σ)^K] ≤ E_C[(−σ)^K 1_{K≤M}].
  - In this language the user's no-click descent is the case M = 0 (Q is separable).
  - **(CT) [conjecture]: a click truncation with error ≤ c·σ^{M+1}·P(K > M) exists.** With CS_M it closes the endgame.
- **(6.4) Meta-obstruction audit.** Every proved step in §1 and §3 is s-free or valid for all s, and none claims r ≥ 0 at
  s > ½.
  - CS_M, NC_M, and BC_2 in law form (P₁ + P₂/2 ≤ 2/3) are s-free statements that are **true** in the s-model too.
    At s = 0.55, CS gives exactly −0.1.
  - The s ≤ ½ input enters only in two places: the thinning (1.3) from s = ½, and TB/CT, which fail at s = 0.55
    (TB = −0.1 on the K ≤ 1 minimisers). This is consistent with H4 §4.1.
- **(6.5) Relation to DDE.**
  - CS_M says that on a slice the score depends on the click law, not on where the clicks sit (§2.1: diffuse minimisers
    are positive).
  - So under CS_M + CT, DDE holds trivially: no negative witness exists at all.
  - Without CT, DDE remains as open as in H4 §3.

## 7. Files (all in this directory)
- `ddelib.py`: library.
- `bcm.py`, `bcm2.py`, `slicefast.py`: slice minimisation. Logs: `bc_a.log`, `bc_b.log`, `bc_c.log`, `fast_*.log`.
- `region.py`: support function. Logs: `reg*.log`.
- `tb.py`: truncated Bonferroni. Log: `tb.log`.
- `dyadslice.py`, `dyadlp.py`: rank one. Logs: `dyad*.log`.
- `defect.py`: h-defect class. Log: `defect.log`.
- `t_check.py`: consistency check against agentH4/h4lib.
