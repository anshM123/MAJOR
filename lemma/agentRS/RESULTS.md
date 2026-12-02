# Agent RS: results

Labels:
- **PROVED**: in PROOF.md, every step checked numerically or symbolically.
- **NUMERICAL**: adversarial search plus families.
- **CONJECTURE**.

## Verdict

- **Target 1 (RS) is PROVED** for every 4-qubit ψ = (u₀|0⟩ + u₁|1⟩)/√2 with orthonormal u₀, u₁, and every choice of basis per site. The proof also gives a stronger, basis-free inequality, QI.
- **Target 2 (Σ_jΔ_j ≥ −S, i.e. FO♯ for general frames) is NOT proved.**
  - Its u = v case follows from RS together with FOS's diagonal fact (D1), which is NUMERICAL.
  - Two natural ways to make the proof bilinear are refuted below.

## 1. PROVED (PROOF.md)

### Key reformulations

These are exact identities, valid whenever ρ_L = I/2. Here H := ψᵀσ_y^{⊗4}ψ, the 4-qubit n-tangle amplitude (|H| = |u₀ᵀσ_y^{⊗3}u₁|).

- **Star is a trivial identity.** Σ_j τ_j = 3 − ‖T_ABC‖², where T_ABC is the 3-body correlation tensor of the code state Π/2.
  - So star ⟺ ‖T_ABC‖² ≥ 0.
  - And RS ⟺ Σ_j κ_j ≤ ‖T_ABC‖², with κ_j = max_q ¼(C₊ − C₋)².
- **Σ_j m_j = 1 + 2|H|²**, by Pauli-weight purity plus spin-flip. FOS's X = D^{ABC} is therefore |H|/2.
- **Per site, for any basis q:** τ_j + ¼(C₊ − C₋)² = m_j + 1 − F(θρ_j^₊, ρ_j^₋).
  - Here θ is the qubit spin flip (θρ = I − ρ), and F is the Uhlmann fidelity of the site-j marginals of the two basis vectors.
  - Hence **RS ⟺ Σ_j F(θρ_j^{+q_j}, ρ_j^{−q_j}) ≥ 1 + 2|H|²**.

### The proof in four lines

1. **Data processing** under the measurement of L in the q-basis gives F(θρ_j^₊, ρ_j^₋) ≥ F(ρ_jL, ρ̃_jL). Here ρ̃_jL is the two-qubit Wootters spin flip, and the bound no longer depends on the basis.
2. **Wootters form.** F(ρ_jL, ρ̃_jL) = (Σλ_i)² = ‖τ̂_j‖₁², where τ̂_j = Ψ_jᵀ(σ_y⊗σ_y)Ψ_j and Ψ_j is ψ as a (jL)×(kl) matrix.
3. **Split the trace norm.** ‖τ̂‖₁² = ‖τ̂‖_F² + 2e₂(sv).
   - Σ_j ‖τ̂_j‖_F² = Σ_j Tr ρρ̃ = 1 + ½|H|².
   - e₂(sv(τ̂_j)) ≥ |e₂(τ̂_jΣ)|, by the second compound.
4. **New 4-qubit invariant identity.** For every ψ ∈ (ℂ²)^{⊗4}, Σ_{j∈{A,B,C}} e₂(Y_j) = ¾H², with Y_j = τ̂_jΣ.
   - Proved exactly in sympy, and by hand via the 2-d Schouten identity plus copy permutations.
   - Hence Σ_j ‖τ̂_j‖₁² ≥ 1 + ½|H|² + (3/2)|H|². ∎

### Results

- **Theorem QI (stronger than RS, basis-free).** Σ_{j∈{A,B,C}} F(ρ_jL, ρ̃_jL) ≥ 1 + 2|ψᵀσ_y^{⊗4}ψ|². Equivalently:

  **(RS\*)** Σ_j [τ_j − |a_j|² + 1 − F(ρ_jL, ρ̃_jL)] ≤ 3.

  Equality holds for GHZ, onesite, F2 and W/flip.
- **Corollary RS.** Σ_j [τ_j + ¼(C^j₀ − C^j₁)²] ≤ 3, for any basis at each site.
- **Corollary: FO♯ at u = v holds given (D1).** FOS proved that (D1) + RS ⇒ FO♯(U,U), and RS is now proved.
  - Only the "≥" half of the closed form below is needed: g_j(U,U) ≥ 2F(ρ_jL, ρ̃_jL) − 4Tr(ρ_jLρ̃_jL). It follows from D1 plus Step 4.

## 2. NUMERICAL

| statement | evidence | file |
|---|---|---|
| RS, adversarial (L-BFGS over ψ and the three bases) | max = 3.000000000 (12 + 30 + 24 starts, no violation). Tight cases include a nontrivial family with κ > 0: u_x = \|x⟩_B ⊗ χ_x. There RS reduces to monotonicity of fidelity plus a von Neumann trace bound on correlation matrices. | `adv_rs.py`, `adv_rs2.py` → `adv_rs.out`, `tight_1_w1.npy` |
| QI, adversarial | min 0 (−2·10⁻¹⁵), 20 + 20 starts; many tight points, where S_j has rank 2 or \|H\| = 1 | `adv_qi.py` → `adv_qi.out` |
| **Attainment:** min_q F(θρ_j^{+q}, ρ_j^{−q}) = F(ρ_jL, ρ̃_jL) | error 3·10⁻¹³ on 180 sectors. So RS ⟺ QI exactly; only ⇐ is proved. | `chk_minq.py` → `chk_minq.out` |
| **Closed form at u = v:** g_j(U,U) = 2F(ρ_jL, ρ̃_jL) − 4Tr(ρ_jLρ̃_jL) = 2(Σλ)² − 4Σλ² | exact to 10⁻¹⁵ on 18 sectors. In CG3's formula g = r₂ + r₃ + r₄ − r₁: r₁ = 2Σλ² and r₂ + r₃ + r₄ = 4e₂(λ). This makes FO♯(U,U) ⟺ QI. | `gform.py`, `rlam.py` |
| Identity checks for every proof step | all ≤ 10⁻¹⁵, except sqrtm steps at 10⁻⁸ | `chk_proof.out`, `chk_schouten.out`, `sym_id.out` |

## 3. Target 2 (general frames): status and refuted routes

FO♯(U,V) with u ≠ v is **open**. What was tried:

| route | result |
|---|---|
| **TS** (T-only sufficient condition): bound f_j(q) below by single-site Uhlmann unitaries, i.e. Σ_j\|T_jw_j\|² ≤ Σ_j max_{k≠j} ½(\|T_kw_j\|² + \|(T_kw_j)·(T_kw_j)\|) | FALSE (reaches 1.33 > 0; `adv_ts.py`). Concurrence information is essential. |
| **GB** (per site): g_j(U,V) ≥ 2F(ρ_jL, σ̃_jL) − 4Tr(ρ_jLσ̃_jL), the naive bilinear closed form | FALSE (−0.46 on random pairs; `gb_test.py`). The u = v closed form does not extend. |
| **GEOM** (per site): g_j(U,V) ≥ 2√(F^U_jF^V_j) − 4√(t^U_jt^V_j) | NUMERICAL (CONJECTURE): min +0.017 on 300 random pairs (`geom_test.py`); adversarial min −9·10⁻¹⁵, tight, 6 starts at j = A (`adv_geom.py geom` → `adv_geom.out`). At u = v it is the closed form. But FO♯ with this bound (**FOG**) is FALSE: −0.498 (`adv_geom.py fog` → `adv_fog.out`). Per-site geometric means of single-frame quantities lose too much. |

**Structural obstruction.** The u = v identity Σ_j e₂(Y_j) = ¾H² uses all S₄ relabellings of four identical copies. For copies (ψ_U, ψ_V, ψ_U, ψ_V), only the α ↔ β swap survives. The Schouten relations then mix the invariants I_{UVUV} and I_{UUVV}. A bilinear version would need a joint inequality between H_UV², H_UH_V and the cross sectors. This is the natural next target.

**Suggested next step.** Look for a per-site bound of the form g_j(U,V) ≥ 2|e-type cross term| − 4Re Tr(…). Its summed version should reduce to an inequality between I_{UVUV}(αααα) = H_UV², I_{UUVV}(αααα) = H_UH_V and Σ_j I_{UVUV}(pairs), exploiting the Schouten expansion with copy pattern UVUV.

## Files

Run with `python3 -I <script>` from `lemma/agentRS/`.

- **Library.** `rslib.py`: numpy/torch helpers — R-matrices, RS terms, g_j copied from agentFOS, Wootters λ's.
- **Proof checks.**
  - `chk_proof.py` → `chk_proof.out`: all steps.
  - `sym_id.py` → `sym_id.out`: exact identity.
  - `chk_schouten.py` → `chk_schouten.out`: hand derivation.
  - `chk_minq.py` → `chk_minq.out`.
- **Searches.**
  - `adv_rs.py` and `adv_rs2.py` (→ `adv_rs.out`): RS.
  - `adv_qi.py` (→ `adv_qi.out`): QI.
  - `qi.py`: random QI check.
  - `adv_ts.py`: TS, refuted.
  - `e2id.py`: discovery of the ¾H² identity.
  - `gform.py`, `gform2.py`, `rlam.py`: closed form of g.
  - `gb_test.py`, `geom_test.py`, `adv_geom.py` (→ `adv_fog.out`, `adv_geom.out`): Target 2 routes.
- **Inspection.** `insp.py`, `insp2.py`, `insp_qi.py`.
