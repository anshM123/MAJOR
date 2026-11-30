# agentTFP: (TF′) for D = R − T with no traces over ≥ 3 sites

Labels: **[proved]** (argument given here; the user's notes ABSORPTION.md (12)–(19) are taken as TRUE), **[exact]** (closed-form / rational check), **[numerical]**, **[conjecture]**.
Only this directory was written. Nothing committed. TK scripts/data were copied here, not edited.

**Setting (TF class).** R = zb†, T = av† (scales absorbed), C = R + T, D = R − T,
Tr_ij(R+T) = 0 for all pairs, Tr_J R = Tr_J T = 0 for |J| ≥ 3. NR := ‖R‖² + ‖T‖² (= S in an SVD frame),
t = Σ_{i<j} ‖Tr_ij R‖², H_K = ‖P_K D‖² (click sectors), H₂ = 4t/9, S_B = Σ_J (−1)^{|J|}(‖Tr_J R‖² + ‖Tr_J T‖²) = NR − r_R − r_T + 2t (r_X = Σ_i‖Tr_i X‖²).

## 0. Verdict

- (TF′) is **not proved**. It is **[numerical] true** at n = 2,3,4,5,6 (no violation found; every local maximum found has value 0, attained with S_B = 0, H₁ = H₂).
- The main question "H₁ ≥ H₂ − (2/3)S_B" cannot be reached by the suggested tools:
  1. **The 2×2/4×4 block-Gram (rank-one positivity ⊗(I+ε_iF_i) on z⊗b, a⊗v, z⊗v, a⊗b, all sign averages, plus click-sector positivity and the slice) is provably insufficient already at n = 3** (exact rational pseudomoment, §3). So no sum-of-squares certificate built from these operators exists, at any n ≥ 3.
  2. **Approximate-support compensation cannot close** near the equality manifold: it loses O(√off-support mass) while all available slack (S_B, Σm_i) is quadratic (§4, numbers on TK's near-§1 thick points: bound −1.5e−2 vs. needed ≥ −4.5e−5).
- New exact structure: a vertex recursion (§1), and a whole **equality manifold** (the one-excitation family, any n) on which every vertex is individually tight, every edge is thin (τ = 2), SC fails, and the even-sector hypergraph is K_n (§2).

## 1. Exact reformulations [proved]

(R1) For any decomposition (orthogonal or not):
  **H₁ − H₂ + (2/3)S_B = (2NR − S₁(C))/3**, so (TF′) ⟺ **Σ_i‖Tr_i(R+T)‖² ≤ 2‖R‖² + 2‖T‖²** = ‖C‖² + ‖D‖².
  Proof: H₁ = Δ/3 − 2H₂ (Δ = Σ_i‖Tr_iD‖²), S₁ + Δ = 2(r_R + r_T) (parallelogram per site), and the S_B formula above.
  In an orthogonal frame this is q_{n,1/2}(C) = S_B + (3/2)(H₁ − H₂), and also ⟺ **H₁(C) ≤ 2H₀(C)** (C has only sectors 0,1 on the slice).

(R2) **Vertex recursion.** q_{n,1/2}(C) = S_B + ½ Σ_i m_i with
  **m_i := q_{n−1,1/2}(Tr_i D) = ‖Tr_iD‖² − 2Σ_j t_ij = 3H_i − (3/2)Σ_j H_ij = ‖Z_i‖² − ½‖Y_i‖²**,
  where Y_i = Σ_j (I_j/3)⊗Tr_ijD is the one-click part of Tr_iD and Z_i its zero-click part.
  m_i is exactly TK's / Addendum 17's ∫₀¹ q_{n−1,x}(T_i)dx (q_x(T_i) is affine in x here), i.e. the per-vertex "K₁ = I − J/2" sector sum;
  the bad L = 1, 3-letter sectors are the −(3/2)H_ij terms.
  Also m_i = 2q(Tr_iR) + 2q(Tr_iT) − ‖Tr_iC‖² (q = q_{n−1,1/2}; parallelogram, Tr_j Tr_i C = 0).
  So (TF′) ⟺ **Σ_i q_{n−1,1/2}(Tr_i(R−T)) ≥ −2S_B**: the s = ½ Werner sign of C reduces to the s = ½ sign of the rank-≤6, (n−1)-site slice operators Tr_iD.
  If some Tr_iD has rank ≤ 2, m_i ≥ 0 is the rank-2 single-click endpoint on n−1 sites (at n − 1 = 1 it is |Tr X|² ≤ 2‖X‖², true).

(R3) **s = 2/5.** On the slice q_s(C) = S − sS₁ is affine in s, so q_{n,2/5} = S/5 + (4/5)q_{n,1/2}
  = S/5 + (4/5)S_B + (6/5)(H₁ − H₂). Target at s = 2/5: **H₁ ≥ H₂ − (2/3)S_B − S/6**. Every equality point of (TF′) has q_{2/5} = S/5.

## 2. The equality manifold [proved, exact]

One-excitation family (Addendum 13/14 base), any n ≥ 2, any real orthonormal u, w ∈ ℝⁿ:
z = Σu_ie_i, b = Σw_ih_i, a = Σw_ie_i, v = −Σu_ih_i (§1 point = u = (1,1,0,0)/√2, w = (0,0,1,1)/√2).
- TF class: |e_i⟩⟨h_l| (i ≠ l) is diagonal exactly at sites {i,l}; Tr_jk R = (u_jw_k+u_kw_j)|0⟩⟨1| = −Tr_jk T; no triple traces.
- With c_ij = u_iw_j + w_iu_j: **Tr_iD = |0⟩⟨Σ_j c_ij h_j| + |Σ_j c_ij e_j⟩⟨1|** (rank 2), ‖Tr_iD‖² = 2Σ_j c_ij², Tr_j Tr_iD = 2c_ij|0⟩⟨1|.
  Hence **m_i = 0 for every i**, S₁ = 2NR, S_B = 0, H₁ = H₂ = (4/9)(1 − 2Σu_i²w_i²).
- Every local overlap τ_{i→j} = 2 (supports span{0,1} on both sides): the whole manifold is **thin**, covered by the user's compensation inequality with equality.
- **SC (Addendum 18) fails on it**: at §1, Y_i has rank 4, η_i = 1, SC-budget margin = −(4/3)t = −S/3 [exact]; random members η_i ≈ 0.99–1, margin −0.47 … −0.62 NR [numerical].
- **Even-sector hypergraph = K_n** for generic u,w (crossed dyads zv†, ab† have all pair sectors), so χ_f = n ≥ 4 > 5/2: hypergraph removal (Addendum 19) cannot reach the equality cases. All numerical near-maximisers found also have χ_f = n (n = 4: |E| = 6, χ_f = 4).
- Any proof must therefore be tight on each vertex separately on this manifold, and must be exact to second order around it (q has a zero minimum there).

## 3. The Gram/PPT relaxation fails at n = 3 [proved, exact]

`sdp.py` (verified against true data by `gamcheck.py`, error 1e−13): sector Grams Γ_K ⪰ 0 of the four dyads x_ky_l†, their swap-sign Grams
[Σ_K Π_{i∈K}(1+3σ_i) Γ_K]^Γ ⪰ 0 for all σ ∈ {±}ⁿ (= the 4×4 Gram of x_k⊗y_l under ⊗(I+σ_iF_i)), orthogonal frame, slice, TF class.
This is exactly "rank-one positivity on z⊗b, a⊗v and crossed z⊗v, a⊗b, with all sign averages".
**Pseudomoment, n = 3** (P = projector on φ = (e₁₁+e₂₂)/√2, Q = I₄ − P):
Γ_∅ = (1/7)P + (17/21)Q, Γ_i = (2/7)P, Γ_ij = (4/63)Q, Γ_123 = 0.
- Sum = I₄; slice (Qφ = 0); click-PSD; swap-sign: with m minus signs, PT(aP+bQ) has eigenvalues b ± (a−b)/2, and (a,b) = (25/7, 27/7), (13/7, 17/21), (1/7, 1/21), (−11/7, 11/7) for m = 0..3: all ⪰ 0 (m = 2, 3 tight).
- Value: S_B = 0, H₁(D) = 0, H₂(D) = 8/21, i.e. (S₁ − 2NR)/NR = **+4/7**.
So no certificate from these operators (any combination of the block-Gram matrices) exists at n = 3. This is the 3-site version of Addendum 19's 21-site obstruction.
At n = 2 the plain relaxation also fails (value 4/9 at NR = 2) but becomes 0 [numerical, grid] once the valid rank-one condition Γ_{[n]} = cc† (c_kl = Tr(x_ky_l†)/3^{n/2}) is added (`sdp_rank.py`); at n = 3 adding it does not help (Γ_123 = 0 already).
**[conjecture]** The missing ingredient is pure-state marginal structure (Schmidt isospectrality of the marginals of Σ_k|k⟩x_k across aux⊗J | J^c), i.e. a DPS-type extension, not any further linear inequality in the Γ_K.

## 4. Approximate-support compensation [proved bound; numerical failure]

For D = Tr_iD (no traces over ≥ 2 sites) and any W_j, V_j ≻ 0: ‖W^{−1/2} D V^{−1/2}‖² ≥ Σ_j ‖Tr_jD‖² / Tr(W_jV_j) [proved: ⊗(I − ω̂_jω̂_j†) ⪰ 0 with ω_j = vec(W_j^{1/2}V_j^{1/2}); all |J| ≥ 2 terms are Tr_JD = 0]. This is the jump-free version of Addendum 16 item 2 (W = P_j + δ(1−P_j) recovers τ = Tr(PQ) as δ→0). It gives m_i ≥ Σ_j L_ij(1/Tr(W_jV_j) − ½) − (‖W^{−1/2}DV^{−1/2}‖² − ‖D‖²).
`smooth.py`, optimised over support cut (1e−12…1e−1) and δ (1e−8…1), on TK's thick near-§1 points (S ≈ 2):

| point | exact Σm_i | 2S_B | best smooth bound on Σm_i | exact-support bound |
|---|---|---|---|---|
| near1b δ=0.02 | +7.6e−5 | 4.5e−5 | −1.5e−2 | −0.98 |
| near1b δ=0.05 | +7.7e−5 | 4.4e−5 | −1.5e−2 | −1.03 |
| near1b δ=0.1 | +8.1e−5 | 4.7e−5 | −1.6e−2 | −1.07 |

The smoothing removes the jump (−1 → −0.015) but misses the needed −2S_B ≈ −4.5e−5 by a factor ≈ 300. Reason: the bound trades δ·L (τ-deficit) against μ_off/δ, so it loses ≈ 2√(L μ_off) = O(ε), while Σm_i and S_B are O(ε²) around the equality manifold (§2). **Any single-site support/weight compensation loses at first order there.**

## 5. Numerics (`tfp.py`, `local.py`, `analyse.py`) [numerical]

Penalty LBFGS (λ up to 1e8–1e9) in the exact class; residuals reported (pen = relative pair+triple trace mass).

| test | n | result |
|---|---|---|
| max (S₁−2NR)/NR, TF′ | 2 | 6 random starts: all 0 (to 1e−12), pen 1e−25; S_B = 0, H₁ = H₂ |
| " | 3 | random: −1.7e−7, −7.9e−7 (pen 1e−16), S_B = 0, H₁ = H₂ |
| " | 4 | from one-excitation start: −9.6e−9 (pen 2e−14); random starts: ≤ −2.9e−3 |
| " | 5, 6 | see §5a |
| H₁ ≥ H₂ **without** S_B | 3, 4 | **false**: H₁/NR = 0.0003–0.003 with H₂/NR = 0.22, but S_B/NR ≈ 1 (TF′ margin −1.3 NR) |
| per-vertex m_i ≥ 0 | 3, 4 | **false**: m₀ = −NR/3 (n=4, S_B = 0.994 NR); n=2 example: m_i = −S_B/2 exactly |
| per-vertex m₀ ≥ −2S_B | 4 | 4 starts: max 0 (holds) |
| per-vertex m₀ ≥ −S_B/2 | 3 | 4 random starts: max of −m₀ − S_B/2 is −0.017 NR (holds; weak evidence) |
| (TC) no ≥4 traces, h₃ allowed | 4, 5 | n=4: max −3.7e−6; n=5 (from perturbed equality family): −2.1e−2, −2.8e−2 (not converged); every optimum has h₃ = 0, and a penalty forcing h₃ ≥ 0.005 NR is not paid: h₃ only hurts the maximiser |
| SC-budget | 4 | fails at every near-maximiser: −0.03 … −0.67 NR; holds only far from equality |
| even hypergraph χ_f at near-maximisers | 4 | K₄, χ_f = 4 |
| Addendum 18 n=2 example | 2 | q_{2,1/2} = 99/5000 ✓, S_B = 99/2500, TC margin = 33/2500 > 0, per-vertex m_i = −S_B/2 each, SC-budget margin −0.627 NR (fails), η = 1 |

### 5a. n = 5, 6
Starts: random member of the equality family + noise 0.03, then maximise (S₁−2NR)/NR (λ to 1e8):
- n = 5: −5.0e−3, −3.1e−3 (pen 1e−9), S_B/NR ≈ 5e−4, H₁ ≥ H₂, all m_i ≥ 0, η_i ≈ 1, SC-budget margin −0.42/−0.52 NR, even hypergraph K₅ (χ_f = 5).
- n = 6: −2.6e−2 (pen 1e−8, not fully converged, 1 start), all m_i ≥ 0, SC-budget −0.30 NR, K₆ (χ_f = 6).
Random starts at n = 5 collapse to degenerate (s₂/s₁ → 0 or t → 0) feasible points with margins ≈ −1.3 NR; they are not informative.
No violation of (TF′), (TC) or its s = 2/5 form was found at any n.

## 6. What a proof must do (from §2–§4)
- be tight vertex by vertex on the one-excitation manifold (m_i = 0, S_B = 0, τ = 2, D_i rank 2);
- be second-order exact around it (no first-order loss), which rules out support/weight compensation per site;
- use more than block-Gram/PPT data even at n = 3 (§3), e.g. the rank ≤ 3 of Tr_iR and Tr_iT jointly with Schmidt/marginal identities;
- per-vertex allocation of S_B cannot be uniform: the embedded n=2 example has m_i = −S_B/2 at two vertices, so m_i ≥ −κS_B needs κ ≥ ½, which sums to the needed −2S_B only for n ≤ 4.

## Files
`tfp.py` (torch class search; modes tf, h, q25, v0, v2, vk, tch3; TFCLASS=tc for the TC class), `local.py` (structured starts), `analyse.py` (sectors, S_B, m_i, η_i/SC, hypergraph χ_f), `sdp.py`, `sdp_n2.py`, `sdp_n3.py`, `sdp_rank.py`, `gamcheck.py` (PPT relaxation), `smooth.py` (§4), `ex_check.py`, `ex2.py`; logs `*.log`, points `*.pt`, `pm_n3.npy`.
