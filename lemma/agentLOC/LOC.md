# agentLOC: second-order analysis of SC around its equality set

Labels: **[proved]** (argument given here, or an exact identity verified to 1e−14), **[numerical]**, **[conjecture]**.
Inputs taken as TRUE: user_notes ABSORPTION (12)–(19), SLICE_*, MATCHING; agentS22 §2, §4; agentTFP.
Only this directory was written. Nothing was committed. Scripts copied from agentTFP (`analyse.py`, `sectors.py`, `tfp.py`) are unmodified copies.

**Setting.**
- V = {C on (ℂ³)^{⊗n} : rank C ≤ 2, Tr_J C = 0 for |J| ≥ 2}.
- f(C) = 2‖C‖² − S₁(C) = ⟨C, 𝔉C⟩, with 𝔉 = 2 − Σ_i Tr_i†Tr_i. SC says f ≥ 0 on V.
- E = {f = 0} ∩ V.
- G = 2-dim local "qubit" subspace {0,1}; level 2 is the leakage level.

## 0. Verdict

1. **One-excitation family (n = 3, 4, 5) and the general spin-flip type (n = 3, 4): second-order nondegenerate (Morse–Bott) minimum of f on V.**
   - The Hessian is PSD on the whole Zariski tangent space ker A.
   - Its kernel is the symmetry orbit plus the qubit-sector directions with antisymmetric δM. These are tangent to E.
   - No leakage direction is flat, except unitary rotations of the qubit subspaces.
   - Status: [numerical] for the eigenvalues; [proved] for the structure (§2).
2. **The product-vector point P₂⊗|0…0⟩⟨1…1| (and padded points with ≥ 2 spectator sites) is DEGENERATE.**
   - Two branches of E meet there: the spin-flip branch and the "spectator leakage" branch.
   - A sum of zero modes, one from each branch, is realizable in V to second order. Along it f = ½t⁴ exactly (a V-curve), while the distance to E is ∝ t.
   - So **f ≥ c·dist(C,E)² is false near these points**, and the transverse order there is 4 [numerical, n = 3].
3. **Controlling quantity [proved structure].** At every qubit-supported equality point,
   f₂ = 2‖Sym(δC_q σ_y^{⊗nT})‖² + f(Ẋ_L Y₀†) + f(X₀Ẏ_L†) − 2Σ_k Re⟨Tr_k C₀, ⟨2|_k ẊẎ† |2⟩_k⟩.
   Reading the terms: antisymmetry defect + SC applied to the leak operators (self-similar) + a site-wise ran/coran tilt-matching term (§2–§3).
4. **Logical (MATCHING) form.**
   - Exact identity [proved]: f/(3S) = (2/3)λ₊ + Σ_k c_k b_k, with c_k = (1−(−2)^k)/3.
   - λ₊ = 0 at every equality point tested.
   - At the rigid configuration P₂⊗|0…⟩⟨1…|, to second order **b₂ ≤ b₁** with the sharp constant 1, without using λ₊ [numerical].
   - Globally b₂ ≤ b₁ is false. The numerical sup of (b₂ − b₁)/λ₊ is **1/6** at n = 2, 3 and on matching-type n = 4 points.
   - So the target b₂ ≤ b₁ + (2/3)λ₊ appears to hold with room to spare: **b₂ ≤ b₁ + λ₊/6** [conjecture].
   - Equivalent form: **f ≥ (3/2)‖C‖²λ₊** [conjecture, n = 2, 3; sharp].

## 1. Method (`loclib.py`)

- **Parametrisation.** C = XY†, X, Y ∈ ℂ^{D×2}, in an SVD frame, with gauge Y₀†Ẏ = 0. The real parameter dimension is 8D − 8 = the dimension of the rank-2 tangent space.
- **Constraint.** A = 𝓛∘DΦ, where 𝓛 = all pair traces. Higher traces follow from the pair traces.
- **Second-order expansion along a curve in V.**
  f(C(t)) = t²[⟨Ċ,𝔉Ċ⟩ + Re⟨W, ẊẎ†⟩] + O(t³), with W = 2𝔉C₀ − 𝓛†Λ and A^TΛ = ∇f.
- **Realizability.** A direction is realizable to second order iff 𝓛(ẊẎ†) ∈ im A. This is tested by the obstruction quadrics.
- **Symmetries removed.**
  - ⊗U_i conjugation by local unitaries (U_i independent per site; 9n generators);
  - scaling and phase.
- **Metric.** Eigenvalues are measured against ‖Ċ‖², with ‖C₀‖² = 2.
- **Scripts.**
  - `run3.py`: one-excitation family.
  - `run4.py`: sf = random qubit spin-flip slice point found by Gauss–Newton; pv = P₂⊗|0…⟩⟨1…|; pad2 = (|10⟩⟨10|−|01⟩⟨01|)⊗|0⟩⟨1|^{⊗(n−2)}; spec = P₂⊗|φ⟩⟨22|.
  - `sfdim.py`, `qreal.py`: tangent cones of E.
  - `flow.py`, `flow2.py`: tests of whether a direction is tangent to E.
  - `matching.py`, `match2.py`: logical quantities.
  - `c1search.py`, `c2search.py`: global searches.

## 2. Structure at qubit-supported equality points [proved]

Let C₀ be qubit-supported, on the slice, with f(C₀) = 0, so that C₀ = Aσ_y^{⊗n} with A antisymmetric (S22 §2).

**(G) Gradient.**
- Claim: 𝔉C₀ = −Σ_i Tr_iC₀ ⊗ |2⟩⟨2|_i.
- Proof: on qubits, f = ‖C‖² + ⟨M,Mᵀ⟩ − Σ_{|J|≥2}(−1)^{|J|}‖Tr_JC‖². The first two terms equal 2‖Sym M‖², which is stationary at antisymmetric M. The last terms are stationary on the slice. So the qubit part of 𝔉 kills C₀, and only the |2⟩⟨2| part of I₃ survives.
- Checked numerically to 1e−14.
- Consequences:
  - ∇f vanishes on the whole rank-2 tangent space;
  - Λ = 0 can be taken;
  - W = 2𝔉C₀ couples only a ran-leak at site k with a coran-leak at the same site k.

**(H) Hessian.**
- Split Ċ = Ċ_q + Ċ_x + Ċ_y into the qubit block, rows containing a 2, and columns containing a 2. Under U(1)^n (level-2 phases, which fix C₀), Ċ_x splits into charge sectors S ⊆ [n].
- Then
  **f₂ = 2‖Sym(Ċ_qσ_y^{⊗nT})‖² + Σ_S [f(Ċ_x^S) + f(Ċ_y^S)] − 2Σ_k Re⟨Tr_kC₀, ξ_kη_k†⟩**,
  where Ẋ^{k} = |2⟩_k⊗ξ_k and Ẏ^{k} = |2⟩_k⊗η_k are the single-site leaks.
- Each Ċ_x^S = Ẋ^S Y₀† is itself in V: it has rank ≤ 2, and the linearised slice condition decouples by charge.
- So for |S| ≥ 2 the Hessian is **SC applied to a leak operator**. The problem is self-similar at second order.
- Only the sectors |S| = 1 carry the coupling term.
- Unitary rotations Ẋ = iGX₀, Ẏ = iGY₀ with G = |2⟩⟨a|_k give 0.
- The one-sided filter (I+tG)C₀ stays in V but is not flat: f = t²·f(GC₀) > 0. For example, at the n = 3 one-excitation point f = 0.1097t².
- Consequence:
  - qubit sector: PSD, with kernel = antisymmetric δM = Zariski tangent of E_q;
  - leakage sectors: PSD iff SC holds for the leak operators, plus the |S| = 1 Schwarz-type bound f(Ċ_x^k) + f(Ċ_y^k) ≥ 2|⟨Tr_kC₀, ξ_kη_k†⟩|.

## 3. Hessian numerics [numerical]

| point | n | dim ker A | #zero | sym rank | non-sym zero (sector) | gap |
|---|---|---|---|---|---|---|
| one-exc. (4 seeds) | 3 | 166 | 36 | 22 | 14 (all qubit) | 1.000 |
| one-exc. | 4 | 316 | 54 | 29 | 25 (all qubit) | 0.164 (seed 0), 0.255 (seed 5) |
| one-exc. | 5 | 610 | 58 | 36 | 22 (all qubit) | 0.148 |
| spin-flip random | 3 | 164 | 36 | 23 | 13 (qubit) | 0.787 |
| spin-flip random (2 seeds) | 4 | 234 | 50 | 30 | 20 (qubit) | 0.460, 0.578 |
| pv P₂⊗\|00⟩⟨11\| | 3 | 178 | 40 | 18 | 22 (18 qubit + 4 leak) | 1.000 |
| pv | 4 | 448 | 76 | 24 | 52 (incl. leak) | 1.000 |
| pad2 | 3 | 172 | 36 | 20 | 16 (qubit) | 1.000 |
| pad2 | 4 | 418 | 62 | 26 | 36 (incl. leak) | 1.000 |
| spectator P₂⊗\|φ⟩⟨22\| | 3 | 176 | 20 | 17 | 3 | 0.500 |

- The minimum eigenvalue is ≥ −3e−15 in every case, so f is a second-order local minimum at every point.
- The softest one-excitation modes (n = 4, 5) are two-site leaks (sector S = {k,l}, ran and coran degenerate). Their value is f(Ẋ^{kl}Y₀†), i.e. SC on the leak operator, and it depends on the pair.
- The n = 5 spin-flip attempt (`run4_sf5.log`) is **invalid** and is not used: Gauss–Newton did not reach the slice (residual 5.3).

## 4. Zero modes: symmetries vs genuine directions

**(a) Symmetries.**
- 8n − dim(stabiliser) local-unitary directions, plus scaling and phase.
- At a qubit point these include, for each site, 4 real "rotate G toward |2⟩" directions. Each mixes the x{k} and y{k} sectors.

**(b) Qubit-sector zero modes (one-excitation, spin-flip).**
- These are exactly ker A ∩ {Sym δM = 0}, i.e. the Zariski tangent of E_q = V ∩ {antisymmetric M}.
- **n = 3:** E_q is smooth of real dimension 24, with Zariski dimension = generic dimension (`sfdim.py`). So every zero mode is a genuine equality direction, and the minimum is Morse–Bott. The flow test confirms it: descending f from C₀ + tv moves ∝ t² and reaches f = 0 exactly (`flow.py onex 3`, d/t ≈ 1e−3 ∝ t).
- **n = 4 (one-excitation):** E_q is singular. Zariski dimension 38, generic dimension 34, with a continuum of different limiting tangent spaces spanning the 38.
  - Inside the Zariski space the second-order obstruction quadrics of V and of E **coincide identically** (|q_V| = |q_E| for random directions; `qreal.py 4`).
  - Their common zero cone has local dimension 34 and lies in both.
  - So (H-kernel) ∩ (tangent cone of V) = tangent cone of E: nondegenerate in the cone sense.
- **pad2, n = 3:** all 16 non-symmetry zero modes pass the flow test (Morse–Bott).

**(c) Product-vector junction (pv, and pad2 with ≥ 2 spectator sites).**
- Zero modes split by charge into:
  - 18 qubit modes (E_q is smooth here, dimension 24; `qreal.py 3 pv`);
  - 2 + 2 leak modes of charge (0,±1,±1). These are "spectator leakage", e.g. x: |00⟩ → |00⟩ + ε|22⟩ while y = |11⟩, which stays exactly in E (flow: d = 0).
- Each pure-sector mode is genuine. But for v = v_q + v_leak:
  - the second-order obstruction vanishes (|q_V| ≈ 2e−16);
  - along the V-curve **f(C_t) = 0.500·t⁴** for t = 0.04, 0.02, 0.01;
  - the descent stalls with distance moved ≈ 0.16–0.39·t (`flow.py pv 3`, `flow2.py pv 3`).
- So E has two branches crossing at pv and f ~ dist₁²·dist₂² transversally. **pv is not a nondegenerate minimum.** Any sum-of-squares certificate must contain degree-4 (product) terms there, of the form (spectator leakage) × (spin-flip deformation).
- The (−1,−1)×(+1,+1) leak combinations are obstructed (q_V ≈ 1.5).
- **pad2, n = 4 (`flow2.py pad2 4`): inconclusive.**
  - The pure-sector zero modes are genuine (the leak (0,0,±1,±1) modes stay exactly in E).
  - The qubit⊕leak combination tested is **not** second-order realizable here: the slice projection moves ∝ t (0.45t). Its f/t⁴ ≈ 0.20 therefore does not show degeneracy.
  - The qubit–qubit cross-obstruction is 0.78 at this point.

## 5. Which quadratic quantity controls f (task 3)

At qubit-supported equality points, by §2:

1. **Antisymmetry defect** 2‖Sym(C_qσ_y^{⊗nT})‖². This is exact (not only second order) on qubit-supported slice operators.
2. **SC on the leak operators** Ẋ^S Y₀† (|S| ≥ 2).
   - In marginal language: 2Tr(ρ^ξ_E ρ^{Y₀}_E) − Σ_{i∉S} Tr(ρ^ξ_{iE} ρ^{Y₀}_{iE}).
   - These are overlaps of **single-site ⊗ logical-qubit (aux) marginals** of the leak vectors with those of the singular vectors.
   - This is the pure-state marginal data a proof needs: one physical site jointly with the 2-dim logical register, i.e. the "DPS-type" relation is at the level ρ_{iE}, not ρ_i.
3. **Tilt matching** at single sites.
   - The form vanishes iff the ran-leak and coran-leak at site k come from one common vector a: ξ_k = ⟨a|_kX₀, η_k = ⟨a|_kY₀.
   - In support language it is controlled by 2 − Tr(P^X_kP^Y_k) (the misalignment of the top-2 local supports, TFP's τ) and by the third eigenvalues λ₃(ρ^X_k), λ₃(ρ^Y_k) (thickness).
   - The one-sided filter shows that this term is genuinely quadratic, not a symmetry.

The gaps in §3 give the constants: for example f ≥ 0.148·dist² near the n = 5 one-excitation point (‖C‖² = 2).

## 6. Logical form and the MATCHING request

**Definitions** (MATCHING.md, reconstructed):
- a_T = ‖P_TC‖²/S;
- b_T = [2Σ_{ab}s_a²‖P_T(x_ay_b†)‖² − ‖P_TC‖²]/(3S);
- λ₊ = ½Σ_T(−2)^{|T|}(a_T + b_T), the symmetric eigenvalue of Test A.

**Identity [proved, checked to 1e−16]:** on the slice,
f/(3S) = 2/3 − p = (2/3)λ₊ + b₁ − b₂ + 3b₃ − 5b₄ + 11b₅ − ….
So the user's target b₂ ≤ b₁ + (2/3)λ₊ (matching, no higher odd sectors) is *exactly* SC.

**Values at equality points:**
- pv: b = (1,0,0,0), λ₊ = 0.
- pad2: b₁ = b₂ = 2/27, λ₊ = 0.
- one-excitation and spin-flip: b₁ = b₂ (+ higher-sector balance), λ₊ = 0.
- spectator point: λ₊ = 0.

**Second order at the rigid point pv** (b₁ = b₂ = λ₊ = 0; n = 3, `match2.py`, finite differences, accuracy 1e−5):
- the Hessian forms satisfy **Q_{b₂} ≤ Q_{b₁}**, with sharp constant 1 (max eigenvalue of Q_{b₂} − Q_{b₁} is +5e−6);
- Q_{b₂} = 0 on ker Q_{b₁};
- Q_{b₃} ≡ 0;
- (2/3)Q_λ + Q_{b₁} − Q_{b₂} reproduces the f-Hessian to 1e−5.
- So the quantitative M₀ holds at second order with constant 1 (**b₂ ≤ b₁ + o(dist²)**), and λ₊ is not even needed there.

**Globally:**
- b₂ ≤ b₁ is FALSE (`c1search.py`). Example at n = 2: b₂ − b₁ = 1/18 with λ₊ = 1/3 and f/S = 1/2; it is padded to n = 3.
- Maximising (−Σc_kb_k)/λ₊ (`c2search.py`) gives:
  - **1/6** at n = 2 (6/6 starts) and n = 3 (all starts). It is attained on a family with f/S from about 0 up to 1/2. The maximisers are an n = 2 thick operator ⊗ a spectator site.
  - At n = 4: 1/6 for b₃ = b₄ = 0, but **0.1876** for a point with b₃, b₄ ≠ 0 (outside the matching / no-odd hypothesis).
- **[conjecture M½]** Matching, no higher odd sectors: b₂ ≤ b₁ + λ₊/6. This would leave slack λ₊/2 in the target.

## 7. Candidate inequalities (task 4)

- **(I1) [conjecture; numerical at n = 2, 3, sharp]** f(C) ≥ (3/2)·‖C‖²·λ₊(C), i.e. S₁ ≤ 2‖C‖²(1 − (3/4)λ₊).
  - It is tight on all equality points (λ₊ = 0 there).
  - Its constant is approached by near-equality points (ratio 0.1654 at f/S = 0.02).
  - For general n the constant must be reduced: κ₄ ≥ 0.1876 gives at most f ≥ 1.44Sλ₊.
- **(I2) [numerical]** Locally near one-excitation and spin-flip points: f ≥ γ·dist(C,E)²/‖C‖², with γ = gap (§3).
  - This needs the standard argument: H ≥ γ on ker A ⊖ T E, and A·Δ = O(Δ²) on V.
  - **It fails near product-vector junctions**, where only f ≳ dist(C,E₁)²·dist(C,E₂)² can hold (§4c).
- **What a proof must contain:**
  1. the antisymmetry defect on the qubit part;
  2. SC itself for the leak operators (induction on the leak sector, using single-site ⊗ logical-qubit marginal overlaps);
  3. a site-wise tilt-matching (Schwarz) term;
  4. a quartic cross term at the junction of the spin-flip and spectator (product-vector) branches.

## Files
- `loclib.py`, `points.py`
- `run3.py` / `run3_n5.log`, `run4.py`, `soft.py`
- `sfdim.py`, `qreal.py`
- `flow.py`, `flowlib.py`, `flow2.py`, `pvmode.py`
- `matching.py`, `match2.py` (`match_pv_3.npy`)
- `c1search.py`, `c2search.py` (logs `c1_*.log`, `c2_*.log`, points `c2pt_*.pt`)
