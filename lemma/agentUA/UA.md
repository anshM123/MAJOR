# agentUA: the universal-anchor property at s = 2/5 is false

Labels: **[proved]** (argument here; cited inputs taken as true), **[numerical]** (floating point; validation stated),
**[conjecture]**. Only `lemma/agentUA/` was written. Nothing was committed. No jobs are left running.

## 0. Verdict

1. **UA_{2/5} is false.**
   - The balanced Dicke vector D(9,4) (qubit letters, embedded in qutrits) has λ_max(T_v) = **1.0854 > 1** at s = 2/5.
     So L_v is not PPT [numerical; two independent codes agree to 1e−14, eigen-residual 1e−14 in the full 4⁹-dim space].
   - D(12,6) is not an anchor [**proved**: an exact rational certificate gives ⟨x|M^Γ|x⟩/⟨x|R|x⟩ = 1.08732386 > 1, §3.7].
     By the repo's "badness passes to tensor products" (T_{u⊗g} = T_u ⊗ T_g with 1 ∈ spec T_g),
     D(12,6) ⊗ |0⟩^{⊗(n−12)} is a non-anchor for every n ≥ 12 [proved].
   - The smallest counterexample found is n = 9 [numerical].
     - For n ≤ 8 the adversarial searches (symmetric complex vectors up to n = 8; general vectors at qubit n = 6, 7
       and qutrit n = 4; STRAT's b = 2, 3) found nothing above 0.906.
2. **s*(n) for the balanced Dicke family falls below 2/5 at n = 9 and keeps falling** (table §1).
   - Upper bounds: s*(40) ≤ 0.257, roughly ∝ n^{−0.36} over 12 ≤ n ≤ 40.
   - **Limit 0 [conjecture]**: at small s, |λ_min(T_{D(n,n/2)})| ≥ 0.26 s² n [numerical, n ≤ 80], so the two-sided
     bound fails once n ≳ 4/s².
   - The W family is the exception. It stays an anchor at 2/5 with a stable margin: s_up* ≈ 0.486 at every n, and
     s_two* decreasing to about 0.445 [numerical].
3. **Tensor products of good vectors do not stay good at 2/5.**
   - D(9,3) is an anchor (top 0.952), but λ_min = −1.063.
   - So D(9,3)⊗D(9,3) (n = 18) and D(8,3)⊗D(9,3) (n = 17; a = 0.981·1.063 > 1) are non-anchors (repo Prop. 10)
     [numerical].
   - This is moot, since single vectors already fail at n = 9.
4. **UA_plane (every rank-2 plane contains an anchor) is false too [numerical].**
   - span{D(12,4), D(12,8)} contains no anchor: Ritz lower bound ≥ 1.0425 on a 180-point grid of the projective line.
     A relative phase is removable by the local torus, so this grid covers the whole line.
   - From n = 16 on, every Dicke plane tested is anchor-free, with margins ≥ 0.75.
   - At n = 24, 20 of 20 Haar-random symmetric vectors are non-anchors.
   - Anchor-free Dicke planes also exist at s = 0.35 (n = 24) and s = 0.3 (n = 30).
5. **The endpoint itself is not threatened.**
   - On the anchor-free plane span{D(12,4), D(12,8)}: q_{12,2/5}(C) ≥ 0.0165‖C‖_F² for every co-range (all qutrit
     letters) [numerical, §3.6].
   - On span{D(9,4), D(9,5)}: q ≥ 0.036‖C‖².
   - **So anchors are sufficient but not necessary.** At s = 2/5 the anchor method alone cannot give all n. Exactly as at
     s = ½, the obstruction moves: from the W-plane at n = 3 to balanced Dicke planes at n ≈ 9–12.
6. **No proof is possible.** Every candidate in the brief would prove a false statement:
   - Schmidt or block tensorisation of the local inequality;
   - a uniform spectral bound from s/(1 − s) = 2/3.
   The relevant spectral radius grows like ≈ 1.27^n at s = 2/5 (§3.3).

## 1. Table of s*(n)

Definitions:
- s_up*(n): the smallest s at which λ_max(T_v), on the complement of the forced eigenvalue-1 space R^{1/2}(v ⊗ co), reaches 1.
  Above it v is not an anchor.
- s_two*(n): the smallest s at which λ_min(T_v) = −1. Above it the two-sided, tensor-stable bound fails.
- "—" means no crossing for s < ½.

Rows n ≤ 10:
- These are exact in the S_n-symmetric, letter-{0,1} invariant subspace (§2.1–2.2) [numerical].
- For a vector on letters {0,1} this subspace gives an **upper bound** on the qutrit threshold. Equality was checked in
  the full qutrit space for n ≤ 5 at s = 2/5, and for W₃ at s = 0.44 and 0.47. At n ≤ 8 the full qubit space was checked
  by Lanczos.

Row n = 10 is interpolated from two exact evaluations per family that bracket each crossing (`n10_pts.log`).

Rows n ≥ 12 are **upper bounds** from Rayleigh–Ritz on End(V_{n/2}) (§2.3).

GHZ₃ = Σ_{a=0,1,2} |a^n⟩ (full qutrit space); GHZ₂ = |0^n⟩ + |1^n⟩.

| n | W_n = D(n,1) up / two | D(n,2) up / two | D(n,⌊n/2⌋) up / two | GHZ₂ up / two | GHZ₃ up / two |
|---|---|---|---|---|---|
| 2 | — / 0.4715 | — | (= W) | (= W) | |
| 3 | 0.4885 / 0.4618 | (= W) | (= W) | — / 0.4515 | — / — |
| 4 | 0.4855 / 0.4559 | 0.4619 / 0.4631 | (= D2) | — / 0.4449 | — / — |
| 5 | 0.4851 / 0.4523 | 0.4518 / 0.4477 | (= D2) | 0.4736 / 0.4430 | > 0.49 / > 0.49 |
| 6 | 0.4853 / 0.4499 | 0.4433 / 0.4328 | 0.4340 / 0.4350 | 0.4597 / 0.4405 | |
| 7 | 0.4858 / 0.4482 | 0.4375 / 0.4228 | 0.4200 / 0.4155 | 0.4508 / 0.4375 | |
| 8 | 0.4862 / 0.4468 | 0.4332 / 0.4156 | 0.4070 / 0.4054 | 0.4415 / 0.4347 | |
| 9 | 0.4865 / 0.4457 | 0.4299 / 0.4103 | **0.3946 / 0.3899** | 0.4352 / 0.4325 | |
| 10 | ≈ 0.4868 / ≈ 0.4449 | ≈ 0.427 / ≈ 0.408 | **≈ 0.384 / ≈ 0.382** | ≈ 0.431 / ≈ 0.429 | |
| 12 | — / ≤ 0.455 | ≤ 0.436 / ≤ 0.415 | ≤ 0.395 / ≤ 0.386 | ≤ 0.445 / ≤ 0.445 | |
| 16 | — / ≤ 0.450 | ≤ 0.428 / ≤ 0.404 | ≤ 0.361 / ≤ 0.350 | ≤ 0.422 / ≤ 0.422 | |
| 20 | — / ≤ 0.446 | ≤ 0.423 / ≤ 0.397 | ≤ 0.334 / ≤ 0.323 | ≤ 0.403 / ≤ 0.403 | |
| 24 | — / ≤ 0.444 | ≤ 0.420 / ≤ 0.393 | ≤ 0.313 / ≤ 0.302 | ≤ 0.387 / ≤ 0.386 | |
| 30 | | ≤ 0.416 / ≤ 0.389 | ≤ 0.288 / ≤ 0.277 | ≤ 0.367 / ≤ 0.367 | |
| 40 | | | ≤ 0.257 / ≤ 0.247 | | |
| ∞ | ≈ 0.486 / ≈ 0.44 [num.] | ? (two-sided < 0.39) | **0 [conj.]** | < 0.37 | ? |

Notes:
- D(n,3) has the same pattern: s_up* ≤ 0.394 (n = 16) and ≤ 0.376 (n = 30). So every fixed k ≥ 3 eventually fails at 2/5
  [numerical]. D(n,2) keeps s_up* > 0.4 up to n = 30, but its two-sided bound fails at 2/5 from n ≈ 20 (λ_min ≤ −1.036).
- KEY QUESTION. For the W family, s*(n) stays above 2/5 (≈ 0.486 one-sided, ≈ 0.445 two-sided, both essentially flat in n).
  For balanced Dicke it decreases through 2/5 between n = 8 and n = 9, and appears to go to 0.
  For GHZ₂ it crosses 2/5 near n ≈ 20 (Ritz top 2.22 at n = 24). For D(n,3) it crosses near n ≈ 15.

Spectra at s = 2/5 (deflated top / λ_min):

| v \ n | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|
| D(n,⌊n/2⌋) | 0.498 / −0.611 | 0.538 / −0.706 | 0.646 / −0.776 | 0.754 / −0.887 | 0.905 / −0.959 | **1.085 / −1.086** | **1.263 / −1.159** |
| W_n | 0.446 / −0.625 | 0.454 / −0.628 | 0.458 / −0.628 | 0.477 / −0.628 | 0.493 / −0.627 | 0.505 / −0.626 | |

## 2. Reductions

### 2.0 Conventions (checked against STRAT §5.1 and `sd2.py`)
- W = I − s|Ω⟩⟨Ω| on ran_i ⊗ co_i, with Ω = Σ_a |aa⟩ unnormalised. R = W^Γ = I − sF.
- G = D_v = ⟨v|W^{⊗n}|v⟩ and M_v = W^{⊗n}(vv† ⊗ G^{−1})W^{⊗n}. Γ = transpose of every co factor.
- T_v = R^{−1/2}M_v^Γ R^{−1/2}. v is an anchor iff λ_max(T_v) ≤ 1 (one-sided: L_v = W^{⊗n} − M_v is PPT).
- `core.py` reproduces `sd2.py` to 6 digits (n ≤ 3; `val_core.py`).
- (R − M^Γ) kills v ⊗ co, so T_v always has the eigenvalue 1 with multiplicity 3^n (the "forced" eigenspace). Every "top"
  in this file is the largest eigenvalue on its T-invariant complement.

In matrix language (X[r,c] ↔ vec X):
- W^{⊗n} ↔ Φ = (id − s Tr(·)I)^{⊗n} and R ↔ (id − sT)^{⊗n}, with T the transpose of one site.
- G = Λ^{⊗n}(v̄vᵀ), where Λ(Z) = Tr(Z)I − sZ.

### 2.1 Letter sector [proved]
Let v be supported on strings over two letters {0,1}. Then the span of ran ⊗ co strings over {0,1} is invariant under M_v^Γ
and R, and the restriction is the same problem with local dimension 2, i.e. W = I − s|Ω₂⟩⟨Ω₂|, R = I − sF₂.

*Proof.* Per site, ⟨rc|W|ja⟩ = δ_rj δ_ca − s δ_rc δ_ja.
- With r, c, j ∈ {0,1}, a nonzero entry forces a ∈ {c, j} ⊂ {0,1}. So K[(r,c),a] = ⟨rc|W^{⊗n}|v a⟩ vanishes unless
  a ∈ {0,1}^n.
- G[a,b] = Σ v̄_i v_r ⟨ia|W|rb⟩ forces a_t = 2 ⇔ b_t = 2 per site. So G is block diagonal over the set of co-positions
  carrying 2, and its {0,1}^n block is the qubit G.
- Hence M^Γ[(r,c′),(r′,c)] = Σ K[(r,c),a] G⁻¹[a,b] K̄[(r′,c′),b] restricted to qubit strings is the qubit M^Γ.
- If the output (r,c′) carries a 2 while the input (r′,c) does not:
  - a 2 in r kills K[(r,c),·];
  - a 2 in c′ forces b_t = 2, hence a_t = 2, which kills K[(r,c),a].
  So the sector is invariant. R preserves letters. ∎

Consequence: λ_max^{qutrit}(T_v) ≥ λ_max^{qubit}(T_v). A qubit-sector non-anchor is a qutrit non-anchor.

### 2.2 Exact S_n-symmetric reduction [proved identity; numerical use]
Let v be S_n-symmetric. M^Γ and R commute with simultaneous permutation of the doubled sites, so they preserve the
symmetric doubled vectors. These are exactly the X in the commutant 𝒜 = End((ℂ²)^{⊗n})^{S_n} = ⊕_j End(V_j) ⊗ 1_{S_j}
(dimension C(n+3,3) instead of 4^n).

**Identity.** For any vectors u, w (real Schur basis), with Ξ(Z) = Zᵀ − sZ:

    uᵀ (M_v^Γ X) w = Tr( X · A_u G⁻¹ B_wᵀ ),   A_u = Λ^{⊗n}(u vᵀ),  B_w = Ξ^{⊗n}(w v̄ᵀ),  G = Λ^{⊗n}(v̄ vᵀ).

*Proof.* (M^Γ X)[i,l] = Σ_{j,m,p,q} K[(i,m),p] G⁻¹_{pq} K̄[(j,l),q] X[j,m]. Contracting with u_i w_l gives the claim with
A_u[m,p] = Σ_i u_i K[(i,m),p] and B_w[j,q] = Σ_l w_l K̄[(j,l),q]. Per site, Σ_{i,r} u_i v_r ⟨im|W|rp⟩ = Λ(u vᵀ)[m,p] and
Σ_{l,r} w_l v̄_r ⟨jl|W|rq⟩ = Ξ(w v̄ᵀ)[j,q]. ∎

Since M^Γ X ∈ 𝒜, it is determined by the rows uᵀ(·)w with u = |j a β₀⟩, w = |j b β₀⟩ for one fixed multiplicity label β₀.
So the reduced pencil costs about (n/2)² products of 2^n × 2^n matrices (`schur_q.py`).

Validation:
- n ≤ 6: identical to full-space spectra.
- n = 7, 8: identical to full-space qubit Lanczos (`qcheck78.log`).
- Complex v: checked at n = 3–5.
- D(9,4): the lifted eigenvector is an exact eigenvector of the full-space operator (residual 1e−14; `verify_lift.py`).
- At n = 3, 4 the extremal eigenvectors of the full qutrit T_v for W, D2 and GHZ lie in the S_n-trivial isotypic component
  (`anal34.py`). For W and D2 they also lie in the letter-{0,1} sector.

### 2.3 Rayleigh–Ritz on End(V_{n/2}) = span{|D_a⟩⟨D_b|} [proved formulas; numerical use]
For u, w, v symmetric, A_u, B_w and G lie in 𝒜, so only their Sym-blocks enter. These are closed-form binomial sums
(`ss_block.py`, `ss_fast.py`, `exact_cert.py`). For |J| = k, m = n − k and unnormalised d_a = Σ_{|x|=a} |x⟩:

    ⟨d_p|(|d_a⟩⟨d_b|)^{T_J}|d_q⟩      = Σ_{α,β} C(k,α)C(m,a−α)C(k,β)C(m,b−β),   p = a−α+β, q = b−β+α,
    ⟨d_p|Tr_J(|d_a⟩⟨d_b|) ⊗ 1_J|d_q⟩ = Σ_{c,e} C(k,c)C(k,e)C(m,a−c)C(m,b−c),   p = a−c+e, q = b−c+e,

with Λ^{⊗n} = Σ_k C(n,k)(−s)^{n−k}TI_k, Ξ^{⊗n} = Σ_k C(n,k)(−s)^{n−k}PT_k and R = Σ_k C(n,k)(−s)^k PT_k.

Ritz values on this (n+1)²-dim subspace bound λ_max(T_v) from below and λ_min from above. **Any Ritz value > 1 certifies
a non-anchor.**

Checks:
- It agrees with the j = n/2 block of §2.2 to 1e−15.
- Float64 agrees with 40-digit mpmath at (n, s) = (12, 0.4), (20, 0.4) and (30, 0.3).
- The alternating sums lose ≈ n·log₁₀((1+s)/(1−s)) digits, so runs were kept at ≤ 11 lost digits.
  - The (n, s) = (30, 0.4) entries lose ≈ 11 digits. They are at the guard and were not separately checked (the GHZ₂
    n = 30 and W n = 30 bounds evaluated nearer ½ are less reliable; the W one is omitted).
  - n = 40 at s ≥ 0.31 is out of range.

The bound is weak at small n: at n = 9 the Ritz value is 0.672 against the exact 1.085, because the true eigenvector
carries ≈ 24% weight in j = n/2 − 1 and n/2 − 2.

### 2.4 q on a plane, all co-ranges [proved reduction; numerical values]
For a range frame (x₁, x₂) on letters {0,1}, min_C q/‖C‖² is λ_min of [Λ^{⊗n}(x̄_a x_bᵀ)]_{ab}. Co-sites carrying
letter 2 contribute Λ(T)[2,2] = Tr T, so a set Z of them gives the block Λ^{⊗(n−|Z|)}(Tr_Z(x̄_a x_bᵀ)) (`qmin_plane.py`).

## 3. Results

### 3.1 Thresholds
§1. Drivers: `thresholds.py` (exact, n ≤ 9), `n10_pts.py` (n = 10), `ss_thresholds.py` (Ritz bounds), `ghz3.py` (qutrit GHZ).

### 3.2 Where the bad vectors are
Adversarial maximisation of top(defl) at s = 2/5 over complex symmetric qubit vectors (`adv_sym.py`) converges to the
balanced Dicke vector at every n = 5, …, 8, up to O(10^{−3}) admixtures: 0.5375, 0.6466, 0.7544, 0.9051.

Qutrit Dicke vectors are milder:
- D(3;1,1,1): 0.240;
- D(4;2,1,1): 0.314;
- D(5;2,2,1): 0.335;
- D(5;3,1,1): 0.356;

against 0.498–0.538 for the qubit-balanced ones (`qutrit_dicke.log`).

### 3.3 Large n (Ritz lower bounds for D(n,n/2), `ss_rate.log`, `ss_large.log`)

| s | n = 16 | 20 | 24 | 28 | 32 |
|---|---|---|---|---|---|
| 0.4 | 2.01 | 4.56 | 10.8 | 28.2 | 74.6 |
| 0.35 | 0.83 | 1.35 | 2.10 | 3.65 | 6.83 |
| 0.3 | 0.37 | 0.51 | 0.77 | 1.10 | 1.53 |

- So λ_max grows like ≈ 1.27^n at s = 2/5.
- At small s, λ_min(D(n,n/2)) decreases linearly to n = 80: slope ≈ 0.26 s², 0.28 s², 0.32 s² at s = 0.05, 0.1, 0.15.
- Once |λ_min| ≈ 1, the top eigenvalue jumps and then tracks |λ_min|:
  - s = 0.2: top 0.40 → 0.61 between n = 50 and 60;
  - s = 0.25: 0.43 → 0.84 between n = 30 and 40;
  - s = 0.3: 1.30 / −1.29 at n = 30.

  This is an internal version of the Prop. 10 mechanism: D(n,k) = Σ_j c_j D(n₁,j) ⊗ D(n₂,k−j), and two negative block
  eigenvalues multiply to a positive one.
- **[conjecture]** s_two*(D(n,n/2)) ~ 2/√n and s_up* → 0. So no fixed s > 0 has universal anchors for all n.

### 3.4 Lanczos at block sizes 5–6
s = 2/5; deflated top / λ_min.

| b | vector | spectrum |
|---|---|---|
| 5 (qutrit, full space) | W₅ | 0.454 / −0.628 |
| | D(5,2) | 0.538 / −0.706 |
| | GHZ₃ | 0.307 / −0.351 |
| | D(5;2,2,1), D(5;3,1,1) | 0.335 / −0.516 and 0.356 / −0.473 |
| | Haar-random ×2 | 0.193 / −0.333 and 0.188 / −0.333 |
| 6 (qubit sector, exact) | W₆ | 0.458 / −0.628 |
| | D(6,2) | 0.571 / −0.776 |
| | D(6,3) | 0.646 / −0.776 |
| | GHZ₂ | 0.510 / −0.627 |

Adversarial hill-climbs over general complex vectors (`adv_full.py`):
- qubit n = 6: from D(6,3) 0.6465 (no gain over symmetric); from random 0.481;
- qubit n = 7: from D(7,3), 50 steps, 0.7544 (no gain);
- qutrit n = 4: from random 0.390 (< D(4,2) = 0.498).

Qutrit b = 6 with general vectors was not run: the K tensor needs ≈ 6 GB on the shared machine. Every b = 6 vector
supported on two letters is covered exactly by §2.1–2.2.

### 3.5 Tensor products
The λ_min values at s = 2/5:

| vector | λ_min |
|---|---|
| W_n (all n tested) | ≈ −0.63 |
| D(8,3) | −0.981 |
| D(8,4) | −0.959 |
| D(9,3) | −1.063 (anchor, top 0.952) |
| D(9,4) | −1.086 |

By repo Prop. 10:
- W_n ⊗ W_m and all products of W-type blocks stay anchors [numerical inputs];
- D(9,3)^{⊗2} (n = 18) and D(8,3) ⊗ D(9,3) (n = 17) are products of anchors that are not anchors.

So "badness passes to tensor products" is live at 2/5 too. It only matters from n = 17, after single vectors have
already failed at 9.

### 3.6 Planes (UA_plane)
Exact (§2.2) at n = 9:
- span{D₄, D₅}: min over the line of top(defl) = 0.774 at θ = π/4 (`plane_n9.log`).
- span{D₄, (D₃+D₅)/√2}: 0.530.
- span{D₄, (D₃−D₅)/√2}: 0.530.
- So at n = 9 these planes all contain anchors.

Ritz bounds (`ss_plane*.log`; certified non-anchor = Ritz > 1):

| n | plane | min over θ-grid |
|---|---|---|
| 12 | span{D₄, D₈} | 1.0425 (180 points) — **anchor-free** |
| 12 | span{D₆, D₇} | 0.88 (inconclusive) |
| 16 | span{D₈, D₉}, span{D₇, D₉}, span{D₆, D₁₀} | 1.75, 1.99, 2.07 |
| 20 | (same three) | 4.14, 4.92, 4.51 |
| 24 | (same three) | ≥ 10.7 |

Haar-random symmetric v (certified non-anchors): 0/20 at n = 12, 8/20 at n = 16, 19/20 at n = 20, 20/20 at n = 24.

q is still positive on these anchor-free planes (§2.4, `qmin_plane.py`):
- n = 9, span{D₄, D₅}: min q/‖C‖² = 0.0362;
- n = 12, span{D₄, D₈}: min q/‖C‖² = 0.0165 (2^{1−n} = 4.9e−4).

### 3.7 Exact certificate for D(12,6) [proved]
`exact_cert.py`:
- Fraction arithmetic in the unnormalised Dicke basis, with s = 2/5 exact.
- The pencil restricted to the charge sector p + q = 16 of span{|d_p⟩⟨d_q|}.
- A rational x (rounded Ritz vector).

Output: ⟨x|M^Γ|x⟩ = 2.8586986923e−2 > ⟨x|R|x⟩ = 2.6291142846e−2, exactly. Ingredients:
- G⁻¹ is computed exactly (G is diagonal in the Dicke basis);
- the identity of §2.2;
- the sector Lemma 2.1.

Hence L_{D(12,6)} is not PPT at s = 2/5, and UA_{2/5} fails for every n ≥ 12.

## 4. Proof attempt, and why it cannot succeed

- **Tensorising the local inequality.**
  - The user's product proof uses M_{⊗v_i} = ⊗M_{v_i}.
  - For entangled v, M_v = W(vv† ⊗ G⁻¹)W with G⁻¹ = (Λ^{⊗n}(v̄vᵀ))⁻¹, which has no product or Schmidt structure. A Schmidt
    expansion of v gives G as a sum of products, but its inverse mixes them.
  - Induction on blocks (repo Prop. 10) only handles tensor products. The counterexample shows no extension to entangled
    blocks exists at s = 2/5.
- **Uniform spectral bound.**
  - The heuristic "s/(1 − s) = 2/3 < 1 contracts" fails: ‖T_v‖ grows exponentially in n for D(n,n/2).
  - Even the linear-in-n growth of |λ_min| at small s (§3.3) rules out any n-independent two-sided bound at fixed s > 0
    [numerical].
- **What survives** [numerical]:
  - W-type (single-excitation) vectors: two-sided anchors at 2/5 with stable margins.
  - Products of small blocks (b ≤ 3, where |λ_min| ≤ 0.63).
  - GHZ₃ to n = 5 (anchor up to s ≥ 0.49).
- **What it means for the program.**
  - A rank-2 C whose range is near a balanced Dicke plane must be handled by something other than a single universal
    anchor. The candidates are a relative (sector-restricted) anchor as in `relative-anchors/`, a direct sector analysis,
    or the symmetric reduction of §2.2 applied to q itself.
  - The positive q values in §3.6 suggest this is feasible for symmetric ranges. q on symmetric planes can be computed
    exactly in the commutant for every n by the same binomial sums.
  - Since UA_plane fails for every s ≥ 0.3 tested at large n, the anchor route cannot be the all-n mechanism at any fixed
    s near 2/5.

## 5. Files (all in `lemma/agentUA/`)
- **Core code.**
  - `core.py`: full-space T_v; matrix-free Lanczos; local dimension d ∈ {2, 3}.
  - `schur_q.py`: exact S_n reduction (real and complex symmetric v).
  - `ss_block.py`, `ss_fast.py`: End(V_{n/2}) Ritz, closed form.
  - `exact_cert.py`: rational certificate.
- **Validation.** `val_core.py`, `verify_lift.py` (+ `evec_D9_4_s0.4.npy`), `ss_mpcheck.py`.
- **Thresholds.** `thresholds.py`, `ss_thresholds.py`, `ghz3.py`.
- **Adversarial searches.** `adv_sym.py`, `adv_full.py`.
- **Planes.** `plane_scan.py`, `plane_gen.py`, `ss_plane.py`, `qmin_plane.py`.
- **Large n.** `ss_scan.py`, `ss_rate.py`, `ss_large.py`.
- **Other.** `anal34.py`, `qcheck*.py`, `qutrit_dicke.py`, `rand5.py`, `t45.py`.
- **Logs.** `*.log` alongside each driver.
- `strat_copy/`: unmodified copies of STRAT's `sd*.py`, `dom*.py`.
