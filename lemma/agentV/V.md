# Agent V: the compression lemma, sharp tests and the critical-point identity

Everything is in this folder. Nothing was committed. Labels: **proved** (complete argument written here),
**numerical** (floating-point optimisation, "holds" means no violation found), **conjectured**.
Notation: t = ½ unless stated; W_k = (I − tΦ)^{⊗k}; q_k(C) = ⟨vec C|W_k|vec C⟩; r = q_k/‖C‖²;
q′ = q_{k−1}(t,·) with sesquilinear form q′(X,Y) = ⟨X, W_{k−1}Y⟩ (antilinear in X);
q′_m(X,Y) = q′(X,Y) − m⟨X,Y⟩. At copy i, C_xy := (⟨x|⊗I) C (|y⟩⊗I) for x, y ∈ ℂ³, T := Tr_i C.
For unit e, f: E = ee*, F = ff*, P = I − E, Q = I − F (rank-2 projectors at copy i).

## 0. Verdict (short)

| form of the lemma | status |
|---|---|
| **adapted** P, Q (top-2 eigenprojectors of the copy-i reduced range / co-range projectors), any copy | **FAILS** (numerical, robust; explicit k = 2 counterexample in `cex_adapted_k2.txt`; also k = 3; mechanism proved to second order, §3) |
| adapted, at the copy with the largest ν₃ (or any other copy rule) | **FAILS** (in the counterexamples the adapted compression raises r at *every* copy simultaneously) |
| optimised rank-2 P ≠ Q, one copy | holds in every test (k = 2, 3, 4), including all 12 of ideaW's adapted counterexamples; the margin shrinks to **0.992** at k = 4 under max-min search (§1) |
| optimised P = Q, one copy | holds in every test at k = 2, 3 (max-min: 0.82 at k = 2, 0.917 at k = 3) |
| optimised one-sided (P_i ⊗ I)C (enough for Lemma 6.1, since τ_i ≤ rank P = 2) | left-only FAILS on two of ideaW's k = 2 full-support points; left-or-right holds there; left-only max-min margin 0.995 at k = 3 |

What is proved (§2–§4): an exact identity for q(PCQ) − m‖PCQ‖² at every critical point of r (any t), with the
P = Q and Haar-averaged specialisations; a second-order proof of the (optimised, fixed-support) lemma near every
thin local minimum with equal supports P₀ = Q₀ (this includes all numerically found zeros at k = 2, 3, 4); the
second-order mechanism by which the adapted choice fails. The exact gap is in §5: the lemma is only needed at a
hypothetical negative minimiser, where it is *false by Lemma 6.1*; so the lemma carries the induction only if it
is proved by a mechanism that does not localise at the minimiser, and the two natural uniform mechanisms (Haar
average; adapted choice) are shown to fail.

## 1. Numerics (scripts `t1`–`t7`, logs `*.log`)

Library `vlib.py`: q via W_k applied copy by copy (checked against the 2^k-term sum, `sanity.py`), adapted and
optimised compressions (12 real parameters per copy, P = I − n_P n_P*/|n_P|², analytic gradient, checked in
`gradcheck.py`). `t3_minmax.py` is a max-min adversary: maximise R(C) = min_{i,P,Q} r(P_iCQ_i)/r(C) over rank-2 C
(outer L-BFGS with Danskin gradient, inner BFGS with warm starts; every reported value re-verified with 8 random
inner restarts). The lemma holds iff R ≤ 1; R_ad is the same with the adapted choice.

**Adapted choice (fails).**
- `t2_adv.py` (maximise R_ad):
  - k = 2, free C: R_ad up to 1.88 (but there the 2nd/3rd local eigenvalues are nearly degenerate).
  - k = 2, near zeros (C = (U₀+εU₁)(V₀+εV₁)*, ε = 1e−3): R_ad = 1.018–1.092 in all 6 runs.
  - k = 3, near zeros: R_ad = 1.146, 1.252.
- **Clean counterexample** (`cex_adapted_k2.txt`, `export_cex.py`, `verify_near.py`): k = 2, r(C) = 1.633e−6.
  - Local spectra: (1.386, 0.614, 1e−7) at copy 0 and (1.400, 0.600, 1e−7) at copy 1, so the gaps are clean.
  - r(adapted)/r = 1.0605 at **both** copies; the optimised compression gives 0.49.
  - The ratio is constant, 1.0605 ± 1e−5, for ε from 6e−5 to 4e−3, so this is a genuine second-order effect
    (explained in §3), not round-off.
- k = 4, random C (`t5_k4.log`): R_ad per copy is often > 1 (e.g. [1.00, 1.03, 1.007, 1.03]); min over copies
  ≈ 0.95–1.00.

**Optimised compression (survives).**

| test | k = 2 | k = 3 | k = 4 |
|---|---|---|---|
| random C, best/r (`t1`, `t5`) | 0.25–0.70 | 0.46–0.66 | 0.83–0.87 |
| rank-2 perturbations of zeros, ε = 1e−2, 1e−3 (`t1`, `t5`) | ≤ 0.79 | ≤ 0.67 | ≤ 0.69 |
| full-support constrained minimisers min r s.t. ν₃ ≥ ε at all copies, ε down to 1e−3 / 3e−3 (`t4_fat.py`) | r ≈ 0.87ε, best/r ≈ 0.12 | r ≈ 0.25ε, best/r ≤ 7e−3 | r ≈ 0.125ε, best/r ≈ 7e−3 |
| max-min, free random starts (`t3`) | max R = 0.833 | 0.846 | 0.884 |
| max-min, near zeros (normalised direction) | 0.87 | 0.78 | – |
| max-min from full-support starts | – | **0.918** | **0.992** (see end of §1) |
| P = Q only, max-min | 0.833 | 0.917 | – |
| one-sided (P_i ⊗ I)C, max-min | 0.962 | **0.995** | – |

- The constrained minimum values r ≈ 0.87ε, 0.25ε, 0.125ε reproduce K's numbers and Tomar's Conjecture 7.1
  scaling (≥ 2^{−k}ε).
- All zeros found (k = 2: 18, k = 3: 5, k = 4: 4) have a thin copy, and every thin copy of local rank 2 has
  τ = Tr(P₀Q₀) = 2.000000, i.e. **P₀ = Q₀** (`tau_zeros.py`). At k = 4 one zero is thin at copy 3 only
  (ν₃ = 1e−3, 4e−2, 4e−2 at the other copies).

**Final k = 4 max-min numbers** (`t3_free_k4.log`, `t3_fatstart_k4.log`, `t3_push_k4.log`, `t3_fatstart2_k4.log`):
- Free random starts: R = 0.884, 0.874.
- From full-support constrained minimisers: R = 0.992, 0.960, 0.941.
- The 0.992 point is a local maximum of the max-min: a 300-iteration push left it at 0.99199. At that point
  r = 0.064 and ν₃ = (0.071, 0.11, 0.0028, 0.0027) at the four copies.
- So the optimised lemma survives at k = 4, but with less than 1% margin.

**ideaW's saved adapted counterexamples** (coordinator's request; `t8_ideaW.py`, `t8_ideaW.log`, `t8b.log`):
- All 12 files reproduce ideaW's D = min_i r(adapted_i) − r exactly (adapted fails on all of them).
- The **optimised P ≠ Q compression holds on all 12**, with ratios best/r between 0.12 and 0.74.
- The optimised P = Q compression also holds on all 12.
- The one-sided, left-only compression fails on the two δ = 0.1 full-support cases (+0.0042, +0.0031). The
  right-only compression holds there (−0.026, −0.018).
- So the pointwise optimised lemma is **not** refuted by ideaW's data. Only the adapted, and the left-only
  one-sided, variants are.

## 2. The critical-point identity (proved, any t, any k ≥ 2, d = 3; the argument works for every d)

**Block form (proved; standard).** For orthonormal bases (x) of the rows and (y) of the columns at copy i,
q_k(C) = Σ_{x,y} q′(C_xy) − t q′(Tr_i C), and ‖C‖² = Σ‖C_xy‖². (Per copy, I − tΦ acts on the copy-i
row ⊗ column factor; ⟨Ω| contracts it to Tr_i.)

**Proposition V2 (proved).** Let C = UV* have rank 2 and be a critical point of r on the rank-2 variety, with value
m. Put B = mat((W_k − m) vec C). Then BV = 0 and U*B = 0 (first-order conditions along XV* and UY*), hence
CB* = 0 and B*C = 0. Fix a copy i and define the 3 × 3 matrix

    Z_xy := t q′(T, C_xy)      (T = Tr_i C).

(a) Z is Hermitian. It equals the row Gram matrix and the column Gram matrix of the slices:

    Z_xy = Σ_b q′_m(C_yb, C_xb) = Σ_a q′_m(C_ax, C_ay),

and Tr Z = t q′(Tr_i C) = Σ_{a,b} q′_m(C_ab) =: 𝓔. In particular Σ_b q′_m(C_eb) = Z_ee and Σ_a q′_m(C_af) = Z_ff.

(b) For unit e, f:

    Δ(e,f) := q(PCQ) − m‖PCQ‖² = Tr[Z(I − E − F)] + q′_m(C_ef) − t q′(Tr_i(PCQ)).

(c) (P = Q) Δ(e,e) = (1 − t) q′(C_ee) − m‖C_ee‖².

(d) (Haar average, e and f independent and uniform) E Δ = (13/144)[(3 − t) 𝓔 − t m ‖C‖²].

*Proof.*
- (a) In a common orthonormal basis at copy i, the blocks of B are
  B_xy = W_{k−1}(C_xy) − m C_xy − t⟨x|y⟩ W_{k−1}(T).
  - The (x,z) block of CB* = 0 is Σ_b C_xb B_zb* = 0. Its trace is Σ_b ⟨B_zb, C_xb⟩ = 0, that is,
    Σ_b q′_m(C_zb, C_xb) − t⟨W_{k−1}T, C_xz⟩ = 0, which is the row formula.
  - The trace of the (y,z) block of B*C = 0 gives the column formula in the same way.
  - Hermiticity follows from the row formula, since q′_m is Hermitian.
  - Contracting the row formula with c̄_x c_y gives
    Σ c̄_x Z_xy c_y = Σ_b q′_m(⟨w|C|b⟩), where ⟨w| = Σ c̄_x⟨x|.
    So Z_ee is the q′_m-energy of row e and Z_ff that of column f. The trace statement follows.
- (b) Apply the block form to PCQ, using row basis (e, ran P) and column basis (f, ran Q). The in-blocks are the
  blocks of C with row in ran P and column in ran Q:
  - Σ_in q′_m(C_ab) = Σ_all − (row e) − (column f) + (corner), which is Tr Z − Z_ee − Z_ff + q′_m(C_ef);
  - ‖PCQ‖² = Σ_in ‖C_ab‖².
- (c) Here Tr_i(PCP) = T − C_ee and t q′(T − C_ee) = Tr Z − 2Z_ee + t q′(C_ee). Substitute into (b).
- (d) Use the second-moment formulas E[ē_a e_c e_{a′} ē_{c′}] = (δ_ac δ_{a′c′} + δ_{aa′} δ_{cc′})/12 and
  E[f̄_c f_b] = δ_cb/3. Writing A := Σ_ab q′(C_ab) = 𝓔 + m‖C‖²:
  - E q′(C_ee) = (𝓔/t + A)/12;
  - E q′(⟨f|e⟩C_ef) = (𝓔/t + 5A)/144;
  - E q′(C_ee, ⟨f|e⟩C_ef) = (𝓔/t + A)/36;
  - E q′(C_ee, C_ff) = 𝓔/(9t).

  Collecting terms gives E q′(Tr_i(C − PCQ)) = (41𝓔/t + 13A)/144 and
  E Δ = 𝓔/3 + 𝓔/3 + 𝓔/9 − 2𝓔/9 − (41𝓔 + 13tA)/144. ∎

Numerical check (`check_identity.py`, `check2.py`, critical points at t = 0.45 with m = 0.1):
- (b) and (c) agree to 1e−8;
- Z is Hermitian and equals both Gram matrices to 3e−10;
- the Haar mean of Δ over 2·10⁴ samples is 0.09152 ± 0.00015 against 0.09144 predicted, and 0.10770 ± 0.00018
  against 0.10762.

**Corollary V3 (proved).** Assume EP_{k−1} and let C be a critical point with m < 0 (which is what a minimal
counterexample to EP_k would give: a global minimiser of r with negative value, rank exactly 2 since rank-1
operators are thin). Then:
- (i) Z ⪰ 0 and q_{k−1}(t, Tr_i C) = 𝓔/t ≥ |m|‖C‖²/t > 0 at every copy;
- (ii) every P = Q compression *strictly increases* r, unless C_ee = 0, by (c);
- (iii) the Haar average of Δ is strictly positive, by (d);
- (iv) every compression strictly increases r: Δ ≥ −m‖PCQ‖² > 0, by Lemma 6.1 applied to PCQ.

Item (iv) is the point of §5.

## 3. Near thin local minima: the optimised lemma holds to second order, and the adapted one fails (proved)

**Proposition V4 (proved).** Let C₀ = FA* (rank 2) be a critical point of r with value m₀ that is a local minimum
on the rank-2 variety. Suppose C₀ is thin at copy i with equal local supports P₀ = Q₀ (rank 2; e₂ the dropped
direction). For any rank-2 curve C(ε) = (F + εF₁)(A + εA₁)*, split F₁ = F₁^∥ + F₁^⊥ (F₁^⊥ = (e₂e₂* ⊗ I)F₁) and
likewise A₁. Put

    H(F₁, A₁) = q_{m₀}(F₁A* + FA₁*) + 2 Re⟨B, F₁A₁*⟩,      B = (W_k − m₀)C₀.

Then:
- (i) q_{m₀}(C(ε)) = ε² H(F₁, A₁) + O(ε³);
- (ii) H(F₁, A₁) = H(F₁^∥, A₁^∥) + H(F₁^⊥, A₁^⊥) exactly, with H(⊥) ≥ 0;
- (iii) the fixed compression C′(ε) = P₀C(ε)P₀ = (F + εF₁^∥)(A + εA₁^∥)* has q_{m₀}(C′(ε)) = ε² H(∥) + O(ε³).

Hence r(C′(ε)) − r(C(ε)) = −ε² H(⊥)/‖C₀‖² + O(ε³) ≤ O(ε³). The lemma holds to second order at every point near
C₀, with a strict margin in every direction where H(⊥) > 0.

*Proof.*
- (i) The first-order term 2ε Re⟨B, F₁A* + FA₁*⟩ vanishes because BA = 0 and F*B = 0.
- Block structure of B. In the common basis (e₀, e₁, e₂), the blocks of C₀ vanish unless a, b ≤ 1, and
  B_ab = W_{k−1}(C₀_ab) − m₀C₀_ab − tδ_ab W_{k−1}(T₀). So B has only (a,b ≤ 1) blocks and a (2,2) block.
- Write X^∥ = F₁^∥A* + FA₁^∥* and X^⊥ = F₁^⊥A* + FA₁^⊥*. X^∥ lives in the (a,b ≤ 1) blocks; X^⊥ lives in the
  (2, b ≤ 1) and (a ≤ 1, 2) blocks and has no diagonal block. Its (2,2) block is ⟨e₂|F₁^⊥A*|e₂⟩ = 0, because
  ⟨e₂|A = 0.
- The cross term of q_{m₀} between X^∥ and X^⊥ therefore vanishes: the ‖·‖² and W-diagonal parts pair equal
  blocks only, and the trace part pairs diagonal blocks only.
- In ⟨B, F₁A₁*⟩ the mixed products land in off-diagonal blocks, where B = 0.
- This gives (ii). H(⊥) ≥ 0 is the second-order condition along (F₁^⊥, A₁^⊥) at a local minimum.
- (iii) holds because P₀F = F and P₀A = A; and ‖C(ε)‖², ‖C′(ε)‖² = ‖C₀‖² + O(ε). ∎

At t = ½ this applies to every zero (if EP_k holds near it) with a rank-2 thin copy where P₀ = Q₀. Numerically
this is every zero found (§1).

**Proposition V5 (proved; why the adapted choice fails).** In the setting of V4, the adapted projectors satisfy
P(ε) = P₀ + εP₁ + O(ε²), where P₁ = |e₂⟩⟨p| + |p⟩⟨e₂| is the first-order rotation of the top-2 eigenspace of
Tr_{¬i}Π_{ran C(ε)}; likewise Q(ε) on the co-range side. The adapted compression is
(F + ε(F₁^∥ + P₁F) + O(ε²))(A + ε(A₁^∥ + Q₁A) + O(ε²))*. The O(ε²) terms do not contribute at order ε², because
BA = 0 and F*B = 0. The rotation terms are of ⊥ type, so

    lim_{ε→0} r(adapted)/r(C) = [H(∥) + H(P₁F, Q₁A)] / [H(∥) + H(F₁^⊥, A₁^⊥)].

The rotation (P₁F, Q₁A) is determined linearly by the leakage (F₁^⊥, A₁^⊥), roughly as its projection onto the
span of the in-support row blocks of F (resp. A). Nothing forces H(rotation) ≤ H(leakage), and the numerics show
the ratio reaching 1.06 at k = 2 (clean gaps, `cex_adapted_k2.txt`) and 1.25 at k = 3. The optimised (or simply
the fixed, unrotated) support avoids the rotation term, which is why it survives.

## 4. What the identity says about the possible forms of the lemma (proved)

- At a critical point (value m), the **P = Q** lemma at copy i is exactly a **slice inequality**: by V2(c) it
  holds iff there is a unit e with (1 − t) q_{k−1}(C_ee) ≤ m ‖C_ee‖², i.e.
  r_{k−1}(⟨e|_iC|e⟩_i) ≤ r_k(C)/(1 − t) (or C_ee = 0).
- At a critical point the **one-sided** compression (P_i ⊗ I)C satisfies
  q − m‖·‖² = Z_ee − t q′(C_ee) = (1 − t)q′(C_ee) − m‖C_ee‖² + Σ_{b⊥e} q′_m(C_eb).
  This is never ≤ 0 at a negative critical point under EP_{k−1}.
- The **two-sided P ≠ Q** form needs, by V2(b),

      t q_{k−1}(Tr_i(PCQ)) ≥ Tr[Z(I − E − F)] + q′_m(C_ef).

  The partial trace Tr_i(PCQ) = Tr_i(C·QP) has rank up to 4, which is outside the reach of EP_{k−1}.
  - e ⊥ f does not help: with g ⊥ e, f the condition becomes
    t q′(C_gg) ≥ Z_gg + q′_m(C_ef) ≥ q′_m(C_gg) + q′_m(C_ef),
    which fails at negative critical points.
  - So a working choice must be **non-orthogonal and unequal** (0 < |⟨e|f⟩| < 1).

## 5. The exact remaining gap

**On the variational form (coordinator's item 2; proved, from V2 and Lemma 6.1).** The pointwise optimised lemma
was not refuted, but I checked what the variational form can give.
- "A global minimiser with r ≤ 0 can be taken thin" says nothing new at t = ½. At a negative critical point
  every compression strictly increases r: Δ ≥ −m‖PCQ‖² > 0, by Lemma 6.1.
- At a critical zero at t* < ½ (Tomar's Theorem 6.3 setting), Lemmas 6.1 and 6.2 give
  q(PCQ) ≥ (1 − 2t*)^k ‖PCQ‖² > 0, so again every compression strictly increases r.
- So stationarity plus compression can never show that a critical zero or a negative minimiser is thin.
  Thinness of minimisers must come from elsewhere: for example from a second-order or global argument in the
  full-support region, or from Conjecture 7.1 itself.


1. **The lemma is false at the only point where the induction uses it.** The induction applies the lemma at a
   global minimiser C* with r(C*) = m < 0 (rank 2, full support at every copy). There, V3(iv) shows that every
   compression strictly increases r. So "lemma at level k" ⇒ EP_k only through a contradiction, and any proof of
   the lemma restricted to critical points is literally a proof that negative critical points do not exist,
   i.e. of EP_k (given EP_{k−1}; this is Tomar's Theorem 6.3 in variational form). The lemma has independent value
   only if it is proved for *all* C by a mechanism that does not look at the minimiser.

2. **The two natural uniform mechanisms fail.**
   - The Haar average over (e, f) has E Δ = (13/144)[(3 − t)𝓔 − t m ‖C‖²] > 0 at every critical point with
     m ≤ 0 (proved; this is the critical-point version of the t′ = ⅓ obstruction).
   - The adapted choice fails, numerically, with the second-order mechanism of V5 proved.

   Any proof must use a C-dependent (P, Q) with P ≠ Q, 0 < |⟨e|f⟩| < 1, and must certify
   t q_{k−1}(Tr_i(PCQ)) ≥ Tr[Z(I − E − F)] + q′_m(C_ef) through information about q_{k−1} on the rank-≤4
   operator Tr_i(PCQ).

3. **What is settled.**
   - Near every thin local minimum with P₀ = Q₀, the lemma holds to second order with the fixed support (V4).
     So the lemma's content is entirely in the full-support region, the same region as Tomar's Theorem 6.3 and
     Conjecture 7.1.
   - In that region the max-min margin shrinks with k: 0.83 (k = 2), 0.92 (k = 3), **0.992 (k = 4)**.
   - The one-sided variant is at 0.995 already at k = 3.

   This shrinking is the main numerical warning sign. It should be pushed at k = 4 and k = 5 before any proof
   effort is invested. The compression lemma is not a weaker or more tractable statement than EP_k: it is
   stronger, its natural constructive versions fail, and its margin appears to close as k grows.

## Files

- `vlib.py`: q, r, compressions, adapted projectors, rank-2 minimiser.
- `sanity.py`, `gradcheck.py`: consistency checks.
- `t1_zeros.py`: zeros and random perturbations.
- `t2_adv.py`: adapted adversary.
- `t3_minmax.py`: max-min adversary; modes free / near / start-from-file; `PQEQ=1` for P = Q, `PQEQ=one` for
  one-sided.
- `t4_fat.py`: full-support constrained minimisers, SLSQP with analytic ν₃ Jacobian.
- `t5_k4.py`: k = 4 random tests and zeros.
- `t6_crit.py`: critical points and the P = Q slice test.
- `t7_onesided.py`: one-sided compressions.
- `check_identity.py`, `check2.py`: Proposition V2 (a)–(d) and the V4 splitting.
- `tau_zeros.py`: τ at the thin copies of zeros.
- `verify_adapted.py`, `verify_near.py`, `export_cex.py`: the counterexample, saved as `cex_adapted_k2.txt`.
- Logs: `*.log`. Data: `*.npy` (gitignored).
