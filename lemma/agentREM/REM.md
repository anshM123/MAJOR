# agentREM: one-site multiplicative removal at s = 2/5

Labels: **[proved]** (argument given here), **[numerical]** (floating-point optimisation; "worst" means the worst value found, not a certified bound), **[conjecture]**.
Inputs taken as TRUE: all user_notes. Only this directory was written. Nothing was committed. No background jobs are left running.
Notation: R_k = q_k/‖·‖², μ_k = (1−2s)(1−s)^{k−1}, s = 2/5. C_{x,y}^{(i)} = ⟨x|_i C|y⟩_i, and m(C) = min_{i,x,y} R_{n−1}(C^{(i)}_{x,y}).

## 0. Verdict

| variant | n = 2 | n = 3 | n = 4 | status |
|---|---|---|---|---|
| V3 = SCI (worst contraction) | **0.8988** | **0.9437** | **0.9656** | FALSE at every n tested |
| V1 (best separable Z ⪯ W, best site) | **0.8897** (SDP) | ≤ V3 | ≤ V3 | FALSE (V1 ⇒ V3) |
| V2a Z = (1−s)·I ("EGS") | 5/9 | 19/27 | 65/81 | FALSE; worst = 1 − (2/3)^n |
| V2b Z = c·Q_no-click, c optimised per C | 0.8168 | 0.8977 | 0.9293 | FALSE |
| V4a SCI_κ, worst κ | 0.83 | 0.91 | 0.945 | consistent with κ = 0.8 [numerical] |
| V4b defect SCI (repo) | holds | ≥ 1.67 | ≥ 2.06 at tested points | holds, untight |
| V4c GSCI (logical-site contractions) | = the conjecture | worst 1.0107 (near M₃) | 1.71 at the V3 counterexample | holds in all tests |

Entries are ratios LHS/RHS; a ratio below 1 is a violation. Every counterexample satisfies the sharp conjecture itself, with R_n/μ_n ≈ 2.2–2.5. What fails is the removal step, not positivity.

1. **V1 and V2 both imply V3** [proved, §1]. So any multiplicative one-site removal whose pieces are contractions dies with SCI.
2. **SCI already fails at n = 2 at s = 2/5** [numerical, verified independently with the repo's `werner.py` and scipy]. The repo recorded a failure only at n = 3.
   - The worst points found at n = 2, 3, 4 are (locally) **qubit-supported**. That is a class where positivity is proved, so the failure is not caused by hard planes.
3. **Fixed decompositions (V2) fail more badly.** They fail on qubit-supported "GHZ-like" points with equal singular values. The worst EGS value is exactly 1 − (2/3)^n.
4. **Tightness.** Every variant is tight on M_n (at a spectator site). On the tilted-spectator curve every variant has slack exactly (2/3)sin²θ·μ_n, which is the full slack of q. So the local order is right. The failures are global: they sit at R_n/μ_n ≈ 2.2–2.5.
5. **Two viable V4 forms**, both implying the sharp conjecture by induction:
   - SCI_κ: R_n − μ_n ≥ κ(1−s)(m(C) − μ_{n−1}), with κ ≈ 0.8.
   - GSCI: contraction of site i *jointly with the logical qubit* (§4). GSCI is the more natural one: it is tight on M_n, and it passes every SCI counterexample with a margin of 1.4–2.3.

## 1. Reductions [proved]

**Normalisation.**
- As literally written, V1 has "q_n ≥ (1−s)Σw q_{n−1}(C_α) with Σw‖C_α‖² ≤ ‖C‖²". That does not feed the induction.
- The induction needs Σ_α w_α‖C_α‖² ≥ ‖C‖² (equivalently: factor 1 and Σ z_α‖C_α‖² ≥ (1−s)‖C‖²). That is the form tested here.

**Picture.** The constraint "Z ⪯ W" is meaningful only in the crossed-pairing picture, with W = I − sF on row_i ⊗ col_i (PSD, eigenvalues 1 ∓ s).
- There, a product |a⟩|b⟩ ↔ the contraction ⟨a|·|b⟩, and a separable W would give exact removal.
- In the realigned picture K = W^Γ = I − s|Ω⟩⟨Ω| has eigenvalue 1 − 3s < 0, so no PSD Z ⪯ K exists.

**Lemma R1 (V1 ⇒ V3).** Suppose z_α ≥ 0, q_n(C) ≥ Σ z_α q_{n−1}(C_α) and Σ z_α‖C_α‖² ≥ (1−s)‖C‖², with C_α = C^{(i)}_{a_α,b_α}. Then R_n(C) ≥ (1−s)·min_α R_{n−1}(C_α) ≥ (1−s)·m_i(C).
- *Proof:* Σ z q(C_α) ≥ min_α R(C_α)·Σ z‖C_α‖². ∎
- So V1 (with or without Z ⪯ W) and every V2 imply SCI at the same site.
- "V3 for some site" is the same as R_n ≥ (1−s)·min_i m_i, which is exactly the repo's SCI.
- Conversely, without the order constraint, a single-term Z turns SCI into V1. So V1 without Z ⪯ W is equivalent to SCI. With Z ⪯ W, V1 is at least as strong as SCI.

**Lemma R2 (exact forms of V2).**
- S_i := Σ_ab q_{n−1}(X_ab) = q_n + s·q_{n−1}(Tr_i C), and this sum is basis-independent.
- V2a, with Z = (1−s)·I: q_n ≥ (1−s)S_i ⟺ q_{n−1}(Tr_i C) ≤ S_i. This is the dead "EGS" of WORKING_NOTES.
- V2b uses the separable no-click Q = I − |Ω̂⟩⟨Ω̂| (realigned; its partial transpose is I − F/3).
  - q_n = N_i − ((3s−1)/3)·q_{n−1}(Tr_i C), with N_i = S_i − q(Tr_i C)/3 = Σ_Q q(C_α) and Σ_Q‖C_α‖² = ‖C‖² − ‖Tr_i C‖²/3.
  - The largest admissible multiple is c* = 3(1−s)/2 = 0.9 (c*·Q_W ⪯ W, saturated on Sym).
  - At M_n, spectator site, both V1 conditions hold with equality for Z = c*Q. So V1 and V2b are tight on M_n.

## 2. SCI = V3 [numerical]

**Method.**
- `sci_polish.py`: Adam on C = YZ†, with a pool of contraction vectors re-polished by alternating exact generalised eigenproblems at every step (smoothed max–min).
- Final values are recomputed with ≥ 40–60 random starts per site.
- Seeds: M_n + noise, the tilted spectator, spin-flip Λ points, MID's s = ½ zeros, the repo SCI counterexample, IND's M = 5 minimiser contracted to n = 4, and random points.

| n | ratio R_n/((1−s)m) | R_n/μ_n | m/μ_{n−1} | file |
|---|---|---|---|---|
| 2 | **0.89883** | 2.229 | 2.480 (both sites) | `P_sci_n2_best.npy` (exactly qubit-supported; checked by `verify_n2.py`, scipy/BFGS, 600 starts) |
| 3 | **0.94373** | 2.348 | 2.48 | `P_sci_n3_zc1_s21_qubitproj.npy` (the 0.9463 point projected onto its local qubits) |
| 4 | **0.96558** | 2.450 | 2.54 | `P_sci_n4_best_qubitproj.npy` (from M₄ + 0.3 noise, then qubit projection) |

- The repo counterexample `sci_counterexample_n3.npy` has ratio 0.99777 at s = 0.4, and polishes to 0.9540.
- Padding with a product site gives ratio max(1, ·), because contracting the padded site reproduces C. So violations do not propagate by padding. They had to be found separately at each n.
- Near M_n and along the tilt, SCI held in every run (ratio → 1⁺).

## 3. V1 and V2 [numerical]

- **V1** (`v1_sdp.py`): an LP/SDP over a dictionary of up to 1500 product pairs plus the contraction minimisers, with constraints Z ⪯ W and Σz‖C_α‖² ≥ (1−s)‖C‖².
  - The dictionary only makes the computed ratio smaller than the true one, so a ratio ≥ 1 is a rigorous "holds". A ratio < 1 is reported only if it is stable as the dictionary grows; this one was (300 → 1500).
  - n = 2: 0.8897 at `P_sci_n2_best.npy` and 0.9503 at `worst_nc_n2_s2.npy`. At n ≥ 3 it fails by Lemma R1.
  - Tight (ratio 1) at M₂.
- **V2a (EGS)**:
  - Worst values 5/9, 19/27, 65/81 = 1 − (2/3)^n at n = 2, 3, 4.
  - Every run converged to the same kind of point: qubit-supported, singular values equal, R_n/μ_n = (3^n − 2^n)/3^{n−1}.
  - The violation is largest at small n. The worst value rises toward 1 as n grows, but stays below 1 at every n tested.
- **V2b (no-click, best scale)**: 0.8168, 0.8977, 0.9293. The worst points are qubit-supported with all sites equivalent.

## 4. V4: weaker statements that still imply the sharp conjecture

**(V4a) SCI_κ.** R_n − μ_n ≥ κ(1−s)(m(C) − μ_{n−1}).
- Any fixed κ ∈ (0, 1] implies the conjecture by induction [proved], and κ = 1 is SCI.
- Worst κ: 0.8305 (n = 2), 0.9102 (n = 3), 0.9450 (n = 4) at the SCI points.
- A dedicated κ-search at n = 3 found nothing below 0.945, and nothing near M_n below 1.01.
- **[conjecture]** κ = 0.8 works for every n. Weakness: it is a statement about q_n itself (κ → 0 is the conjecture), so it has no removal mechanism.

**(V4b) Defect SCI** (contraction-notes §3), with D_k = q_k − (1−s)^{k−1}(‖X‖² − s‖X‖₁²).
- It implies the stronger bound q_n ≥ (1−s)^{n−1}(‖C‖² − s‖C‖₁²) ≥ μ_n‖C‖².
- At s = 0.4 it held everywhere tested. The worst value found is 1.667 (n = 3, EGS point); D_n > 0 at every point.
- Contractions often hit D = 0 (the family ρ ⊗ product), so the statement is mostly the sign condition D_n ≥ 0. The adversarial search was weak.

**(V4c) GSCI: logical-site contraction.** Write C = Σ_k y_k z_k†, and let A, B : ℂ²_L ⊗ ℂ³_i → ℂ². The pieces are C' = Σ_m (AY)_m (BZ)_m†.
- They have rank ≤ 2 for every A, B, and they contain every ordinary contraction (A = I₂ ⊗ ⟨x|).
- C' depends only on K = AᵀB̄, an arbitrary rank-≤2 12 × 12 matrix.
- GSCI: R_n(C) ≥ (1−s)·min_{i,A,B} R_{n−1}(C').
  - It implies the conjecture by induction [proved].
  - It is weaker than SCI [proved].
  - It is tight on M_n [numerical; spectator site, min = μ_{n−1}].
  - Its slack on the tilt is (2/3)sin²θ·μ_n [numerical, n = 3].
- At n = 2 the six vectors ⟨a|_i y_k span ℂ³, so GSCI₂ is exactly the conjecture at n = 2 (vacuous as a mechanism).
- Numbers:
  - n = 3: adversarial worst 1.0107, attained near M₃ (`adv2.py` is weak; it mostly stalls at its seeds).
  - At the SCI counterexamples the ratio is 1.41 (n = 3) and 1.71 (n = 4). The min there is ≈ (5/3)μ_{n−1}, the R value of the spin-flip Λ₂ family.
- An exact mechanism would be a cone identity F_L ⊗ W_i ∈ cone{(A⊗B)†F_L(A⊗B)} + (terms ≥ 0 after ⊗W′). **[conjecture/open]**: not tested here.

## 5. Against the known dead statements

- **Contraction-notes SCI.** V3 is that statement. It was recorded as false at n = 3 for t ≥ 0.4; it is now also false at n = 2 and n = 4.
- **EGS, dead in WORKING_NOTES.** V2a is that statement: false at n = 2.
- **IND G1/G2** concern balanced descent and FC. Nothing here uses balance.
- **Repo compression lemma (QC).** The variants here are contractions, not compressions. QC is not re-tested.
- **New this session:**
  - V1 with the Z ⪯ W structure, and the no-click V2b, both fail at n = 2;
  - the closed form 1 − (2/3)^n for EGS;
  - the counterexamples are qubit-supported;
  - GSCI and SCI_κ survive.

## Files

| file | contents |
|---|---|
| `remlib.py` | q, forms, product minimisation, V2 functionals |
| `extra.py` | GSCI, D-SCI |
| `adv.py`, `adv2.py`, `adv_seeds.py`, `sci_polish.py` | searches |
| `v1_sdp.py` | V1 LP/SDP |
| `eval_worst.py` | every variant at stored points |
| `verify_n2.py` | independent check |
| `tilt_eval.py` | the tilted-spectator curve |
| `qubitproj.py` | projection onto the local qubits |
| `*.log` | the runs |
| `P_*.npy`, `worst_*.npy` | the points (each < 1 MB) |
