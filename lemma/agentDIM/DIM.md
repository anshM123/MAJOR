# DIM: the flag-dimension control problem at s = 2/5 (agentDIM, 30 Nov 2026)

Nothing is committed. Other directories were only read. The user's notes (EXTRACTION, FLAG_SEPARABILITY,
COLLAPSE_AND_HYBRID, STRONGLY_BALANCED, TWO_THIRDS) and agentRI/HYBRID.md are taken as true. Labels:
**[proved]** (argument given here), **[numerical]**, **[conjecture]**.

Notation:
- W = I − sΩΩ† is the per-site kernel on the doubled site (Ω = Σ_j|jj̄⟩), and q_N(C) = ⟨vec C, W^{⊗N} vec C⟩.
- EP_m means q_m ≥ 0 on every rank-≤2 operator on m sites. ℓ_n is the least ratio q_n/‖C‖² at size n.
- For a flag set F and residual R: A, B are the supports of the F-marginals of ran C and ran C† (the
  "effective flag spaces"; dim A = flag|residual Schmidt dimension of the 2-dim range).
- K_AB = (P_A ⊗ P̄_B) W^{⊗F} (P_A ⊗ P̄_B) is the **effective flag kernel**.

---

## 0. Verdict

1. **The right variable is not Schmidt rank.** It is whether K_AB is separable on the branch's effective
   flag spaces [proved, §2].
   - Exact lossless removal of the flag blocks holds whenever, block by block, the branch's range and
     co-range marginals have dimensions (1, any), or (2, ≤3) given EP at the block size.
   - Neither orthogonality, nor separation, nor a fraction budget is needed.
   - With the repo's one-sided-separability conjecture (OSS), (2, any) also works.
2. **The CMI / residual-agreement route cannot work as posed** [proved, §3].
   - I(R:Y|L) equals the average flag|residual entanglement entropy of the label branches (an identity).
   - There are negative-witness families where the plateau holds but I(R:Y|L) ≥ Θ(|F|).
   - In the same families the collapse is exact, and the high-Schmidt-rank part carries the full Werner norm.
   - So residual agreement is neither implied by the plateau nor necessary. "High Schmidt rank ⟹ vanishing
     Werner norm" is false.
   - The plateau run on R-blocks gives the vacuous bound |R|·log 25/k.
3. **For a single dyad, flag dimension is irrelevant** [proved, §3.4]. The click law depends only on the
   marginal overlaps Tr(ρ_J^u ρ_J^v). So for rank-one branches FDC is equivalent to the click dichotomy H4/H5
   of HYBRID.
4. **Numerics, n ≤ 5** [numerical, §4].
   - Minimisers of general rank-2 C are trivial products, with ℓ_n = (1−2s)(1−s)^{n−1}.
   - Balanced minimisers (ratio 0.792, 0.566, 0.438 at n = 3, 4, 5) give branches of *maximal* internal
     dimension (flag-marginal entropy 1.57–1.58 bits of log₂3 = 1.585).
   - Yet every branch kernel is PSD, with margin 0.47–0.56.
   - Random block-orthogonal 2-site kernels with dims (3,3), (2,4), (3,6), (4,4) were PSD in 48/48 cases and
     inner-SDP separable in 6/6.
   - The one non-PSD case found is structured: U = |0⟩⊗ℂ³, V = |1⟩⊗ℂ³, with λ_min = −1/5.

---

## 1. Identities at s = 2/5 [proved]

- **(1.1) Click form.** Per doubled site, W = Q + (1−3s)P_Ω with P_Ω = ΩΩ†/3. So
  q_N(C)/‖C‖² = E[(−1/5)^K], where K counts Ω-clicks of vec C/‖C‖, and Pr(J ⊆ clicks) = 3^{−|J|}‖Tr_J C‖²/‖C‖².
- **(1.2) One-site recursion.** The 24 elements Λ_{b,k≠l} = ⅓|e_bk⟩⟨e_bk| ⊗ |ē_bl⟩⟨ē_bl| over the 4 qutrit MUBs sum
  to Q. The MUBs are a 2-design, so Σ_{b,k}|e_bk ē_bk⟩⟨·| = I + 3P_Ω. Hence

      q_N(C) = ⅓ Σ_{b, k≠l} q_{N−1}(⟨e_bk|_i C |e_bl⟩_i) − (1/15) q_{N−1}(Tr_i C).

  Every residual has rank ≤ 2.
- **(1.3) Zero-click removal.** If Tr_i C = 0, then P_Ω,i vec C = 0, so W_i acts as I on vec C and
  q_N(C) = Σ_{k,l} q_{N−1}(⟨k|C|l⟩_i). This is lossless. It needs no orthogonal supports (e.g. C = (|0⟩⟨0| − |1⟩⟨1|) ⊗ X)
  and so slightly generalises H2.
- **(1.4) Cheap removal at s = 2/5.** For any set A, ratio(C) ≥ Σ_{no click on A} Pr(y)·ratio(C_y) − E[K_A]/5,
  since (−1/5)^K ≥ −1/5. The constant 1/5 improves HYBRID H3's 1.

## 2. Effective flag kernel and the budget theorem

**Lemma K [proved].**
- (a) **Reduction.** For any rank-≤2 C and any F, q_N(C) = ⟨vec C, (K_AB ⊗ W^{⊗R}) vec C⟩, because
  vec C ∈ (A ⊗ B̄) ⊗ (R ⊗ R̄).
- (b) **Separable kernel ⟹ lossless.** Suppose K_AB = Σ_k w_k |e_k⟩⟨e_k| ⊗ |f̄_k⟩⟨f̄_k| (w_k ≥ 0). Then
  q_N(C) = Σ_k w_k q_R(⟨e_k|C|f_k⟩), with every residual of rank ≤ 2. Also Σ_k w_k‖⟨e_k|C|f_k⟩‖² ≤ ‖C‖², since
  K_AB ⪯ ‖W^{⊗F}‖ = 1. Hence q_N(C) ≥ min(0, ℓ_{|R|})‖C‖², a lossless descent.
- (c) **Always PPT.** K_AB^Γ = (P_A⊗P_B)(I − sF)^{⊗F}(P_A⊗P_B) ⪰ (1−s)^{|F|} > 0. Partial transpose commutes with
  one-sided compressions.
- (d) **PSD under EP.** On Y = vec X with X ∈ L(B, A), ⟨Y, K_AB Y⟩ = q_{|F|}(X). So K_AB ⪰ 0 whenever every such X
  has rank ≤ 2 (e.g. dim A ≤ 2) and EP_{|F|} holds.

**Theorem B (flag-dimension budget) [proved].**
- Setting: F = ⊔_j S_j (blocks), and for each block j, A_j and B_j are the S_j-marginal supports of ran C and
  ran C†. Then ran C ⊂ ⊗_j A_j ⊗ H_R, and similarly for the co-range, so the kernel factorises as ⊗_j K_{A_jB_j}.
- Suppose each block satisfies one of the following, with the orientation free per block:
  - (i) dim A_j = 1 (rank-one flag on one side, any co-range). Then K is PSD on 1 ⊗ B̄, hence separable.
    This is unconditional.
  - (ii) dim A_j ≤ 2 and dim B_j ≤ 3. Here K is PSD by (d) given EP_{|S_j|}, PPT by (c), and 2⊗3 PPT is
    separable (Horodecki).
    - Unconditional for |S_j| ≤ 3: the two-copy theorem and Tomar's three-copy theorem (cited in the repo) give
      EP at s = ½.
    - EP at s = ½ implies EP at s < ½: W_s = 2sW_½ + (1−2s)I, and the I-factors contract into product residuals.
  - (iii) dim A_j ≤ 2 and the block satisfies OSS (`compression-notes` §11; checked numerically at s = ½ for
    n = 2, 3; separability at s = ½ implies it at s = 2/5 by the same convex split).
  - (iv) Tr_{S_j}-zero-click: see (1.3).
- Then q_N(C) ≥ min(0, ℓ_{N−|F|})‖C‖², a lossless removal of all of F, not only of d(N) ~ (log N)^{1/64}
  sites. With ET, this applies to every off-diagonal branch P_αCP_β separately.
- **Robust form.** Let ε_j^ran = Tr[(I − P_{A_j}) Tr_{S_j^c} P_{ran C}], with A_j the top-2 eigenspace, and define
  ε_j^co the same way with the top-3 eigenspace. Put C₀ = (⊗P_{A_j})C(⊗P_{B_j}) and
  e = √(Σ_j ε_j^ran) + √(Σ_j ε_j^co). Using I − ∏P_j ⪯ Σ(I − P_j) and ‖W‖ ≤ 1, we get ‖C − C₀‖ ≤ e‖C‖, so

      ratio(C) ≥ min(0, ℓ_{N−|F|}) − 2e − e².

  The error is additive, so it needs Σ_j ε_j → 0.
- **Relation to known results.**
  - (ii) with |S_j| = 1 is the thin-copy lemma (`tangent-class` Lemma 2).
  - Prop 6 of `compression-notes` gives PPT, not removal.
  - The repo lists block removal as open ("2 × 9 PPT need not be separable"). The co-range restriction
    dim B_j ≤ 3 closes that case. Novelty of this small observation should be checked.
  - Compared with FLAG_SEPARABILITY §5, there is no fraction budget, because after ET the diagonal blocks are
    gone.
- **Sharpness.** Take U = |0⟩⊗ℂ³ and V = |1⟩⊗ℂ³ (block-orthogonal, dims 3,3). Then
  q_2(|0⟩⟨1| ⊗ I) = 3(1−3s) = −3/5, so K_UV ⋡ 0. Dims (3,3) can fail even with orthogonality, so (2,3) is the
  general unconditional budget.

## 3. The coordinator's CMI question

**3.1 Identity [proved].**
- Setting: measure the flag sites of a range vector u with a rank-one product POVM (e.g. 4-MUB), outcome Y, and
  let L = f(Y) be the label. Each ψ_y is pure, so S(R|Y) = 0 and I(R:Y|L) = Σ_ℓ p_ℓ S(Σ_{y∈ℓ} p(y|ℓ)ψ_y).
- For projective labels P_ℓ = Σ_{y∈ℓ}|e_y⟩⟨e_y|, this is the average F|R entanglement entropy of the branch
  vectors P_ℓu.
- So "I small" is exactly "branches have low flag Schmidt rank". It is the same hypothesis as Theorem B with
  small ε_j.
- Fawzi–Renner then adds nothing beyond this. It is dimension-free, but its input is the quantity itself.

**3.2 The plateau cannot supply it [proved].**
- Pad any rank-2 C with D = ⊗_{i≤p}|φ⁺⟩⟨22|, where φ⁺ = (|00⟩+|11⟩)/√2 sits on site pairs (a_i, b_i).
  - D is rank one, Tr_{a_i} and Tr_{b_i} kill each factor, so q(D) = 1 and q(C⊗D) = q(C). Rank stays 2.
  - In the plateau, only p of the ~N²/2 site pairs are correlated, so the averaged pairwise CMI changes by O(p/N²).
- A random flag set F of size f breaks t = Θ(f·p/N) pairs. Then I(R:Y|L) ≥ t − h, with h = o(b) label bits.
  With p = Θ(N) this is Θ(f) → ∞.
- Running the plateau with R as one block: the telescoping bound is H(Y_R)/k ≤ |R|·log 25/k, which is vacuous
  for k = o(N). The per-flag-site quantity I(Y_f : Y_R | Y_S) is genuinely Θ(1) here, so this is not lost
  bookkeeping.

**3.3 Residual agreement is unnecessary [proved].**
- In 3.2 every D-site has zero clicks (orthogonal supports span{0,1} ⊥ {2}). So by (1.3) and H2 the collapse is
  exact, while the branch has flag Schmidt rank 2^t and Werner norm 1.
- Hence "high-Schmidt parts have vanishing Werner norm" is false. The obstruction must be stated through K_AB.

**3.4 Dyad click formula [proved].**
- For unit u, v: ‖Tr_J(uv†)‖² = Tr(ρ_J^u ρ_J^v), with ρ_J the J-marginals. So
  q(uv†) = Σ_J (−s)^{|J|} Tr(ρ_J^u ρ_J^v), and the click law depends only on marginal overlaps.
- A site is click-free ⟺ ρ_i^u ⊥ ρ_i^v.
- So for rank-one branches the dichotomy is the click dichotomy, not a dimension one:
  - few flag clicks: removal costs E[K_F]/5 by (1.4);
  - many decorrelated clicks: vanishing norm by bound (C);
  - many correlated clicks: the open H4/H5 case.

**3.5 Reformulated target (FDC′) [conjecture].**
- Every off-diagonal ET branch of a negative witness should split, up to Werner-norm o(1), into parts.
- Each part should, on a set of blocks covering a constant fraction of F, satisfy budget (i)/(ii)/(iii) or have
  E[K_block] = o(1).
- The weak "weak sense that matters for q" agreement is exactly separability of K_AB on the branch. It is
  strictly weaker than residual agreement, by 3.3.

## 4. Numerics (s = 2/5; `dimlib.py`, `balopt.py`, `diag.py`, `kertest.py`) [numerical]

| item | n = 3 | n = 4 | n = 5 |
|---|---|---|---|
| min ratio, general rank-2 C (4/3/2 seeds) | 0.0720 | 0.0432 | 0.02592 |
| (1−2s)(1−s)^{n−1} | 0.0720 | 0.0432 | 0.02592 |
| min q/2, strongly balanced Π (penalty, defect ≤ 1e−8; 3/3/4 seeds) | 0.7920 | 0.5658 | 0.4377 |

- **General minimisers.** They are P_2 ⊗ (xx†)^{⊗(n−1)}: local ranks (2, 1, 1, 1, 1), thin, reducible by
  Theorem B(i). So unconstrained near-minimisers carry no flag information at these sizes.
- **Balanced minimisers.**
  - All single-site marginals are I/3. Single-site K_eff λ_min = −1/5, the full kernel, so they are thick.
  - 2-site range marginals are flat (≈ 0.21–0.28 × 9).
- **Crude extraction** on a 2-site block. There are 3 orthogonal rank-3 labels, optimised over O(9) to minimise the
  diagonal weight.
  - The diagonal weight is 1/3, and the ET defect is 0.29 (n = 3) and 0.17 (n = 4): ET is not accurate at
    this size.
  - Branch stats, n = 4, both blocks:

    | branch ratio | Werner norm / ‖·‖ | flag-marginal entropy (bits) | dims (dA, dB) | λ_min K_AB |
    |---|---|---|---|---|
    | 0.57–0.62 | 0.80–0.83 | 1.571–1.582 (max 1.585) | (3, 3) | 0.47–0.55 |

  - n = 3 is similar (entropy 1.42–1.55, λ_min 0.52–0.56).
  - n = 5, block (0,1): ET defect 0.11; branch ratios 0.47–0.49; Werner norm 0.75–0.76; entropy 1.578–1.581;
    dims (3,3); λ_min 0.47–0.54.
  - The ET defect falls with n (0.29 → 0.17 → 0.11), consistent with ET's o(1).
  - Maximal internal dimension coexists with PSD kernels, and there is no visible Schmidt-entropy / Werner-norm
    trade-off.
- **Random block-orthogonal kernels** (`kertest.py`, Haar O(9) splits, 12 per row):

  | dims | λ_min(K) min / median | inner-SDP separability margin |
  |---|---|---|
  | (3,3) | 0.389 / 0.532 | 0.008–0.010 (3/3) |
  | (2,4) | 0.486 / 0.536 | 0.007–0.008 (3/3) |
  | (3,6) | 0.217 / 0.359 | — |
  | (4,4) | 0.361 / 0.400 | — |

  - Every case was PSD (48/48).
  - The structured case U = |0⟩⊗ℂ³, V = |1⟩⊗ℂ³ gives −0.2. It has a shared full local factor: site 2 is really
    a residual site.
- **[conjecture] (generic separability).** For block-orthogonal U ⊥ V, K_UV fails to be separable only through
  directions X ∈ L(V,U) that contain a full local identity factor. Such a site can be reassigned to R.
  Untested beyond m = 2.

## 5. Files
- `dimlib.py` (q, gradients, click law)
- `run_min.py` and `min_n*_s*.npy` (general minimisers)
- `balopt.py` and `bal_n*_s*.npy` (balanced)
- `diag.py` with `diag_bal4.log`, `diag_bal5.log` (marginals, K_eff, extraction)
- `kertest.py` (random kernels, inner SDP)
- `t0.py`, `tgrad.py` (checks)
