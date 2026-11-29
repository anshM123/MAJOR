# Agent B: stronger induction hypotheses for the real endpoint P_n^± (qutrits, all n)

All scripts are in this folder. All numerics are floating point (alternating least-eigenvector descent or BFGS,
random restarts). They are used only for guidance. Nothing here is a proof unless it is marked **Proved**.

## 0. What the target is (identities, checked numerically: `check_form.py`)

For real u, v ∈ (ℝ³)^{⊗n}, write W = (I − F/2)^{⊗n} on two replicas. Then

    ⟨v|P_n^±(uuᵀ)|v⟩ = ⟨u⊗v|W|u⊗v⟩ ± ⟨u⊗u|W|v⊗v⟩ = ½ q_n(uvᵀ ± vuᵀ).

So the target is EP_n on two real classes:
- real symmetric indefinite rank-two C (sign +);
- real skew rank-two C (sign −).

By Proposition S of `whole-problem-routes/`, the sign-− class alone (real skew, odd N) is equivalent to the whole
endpoint. So this target is as hard as the whole problem.

The cross term needs no swap. ⟨u⊗u|W|v⊗v⟩ = ⟨u⊗v|W^Γ 𝔽|u⊗v⟩, where Γ is the partial transpose of replica 2 and 𝔽
is the global replica swap. Per site, G ↦ G^Γ F permutes I → F → D → I (D = |Ω⟩⟨Ω|), and it is multiplicative. So:

    target ⇔ ⟨u⊗v| W^{⊗n} ± τ(W)^{⊗n} |u⊗v⟩ ≥ 0,   τ(W) = F − D/2.

**Known, not new.** The Cauchy–Schwarz form ⟨uv|W|uv⟩ ≥ √(⟨uu|W|uu⟩⟨vv|W|vv⟩) fails, with least values −1/4 at n = 2
and −1/8 at n = 3 (`revcs.py`; already in OBSTRUCTIONS, "Cauchy–Schwarz in the swap geometry").

## 1. Real k-positivity is not available

`kpos.py` computes min λ_min (id_3 ⊗ P_n^±)(uuᵀ):

| n | sign + | sign − |
|---|---|---|
| 1 | 0 | −1 |
| 2 | −0.407 | −0.5 |
| 3 | −0.5 | −0.917 |

So P_n^± is not real 3-positive. (P_1^− is not even 2-positive.) The isolated step
(id ⊗ P_n^{−s}) ⪯ P_1^+ ⊗ P_n^s + R ⊗ P_n^{−s} therefore cannot be proved termwise.
- P_1^+ has real Kraus operators of rank two (Choi = (3/2)P_sym0 + ½P_anti). So P_1^+ ⊗ F is positive whenever F
  is real 2-positive.
- But neither P_n^+ nor P_n^− is real 2-positive or 3-positive.

This is the "Δ ⊗ id" barrier in concrete form.

## 2. Per-site Werner parameters: the target is a corner, with no slack

Family: G_t = ⊗_s (I − t_s F_s) in the crossed form, with both terms using the same G. In map form, site s carries
(Φ_t, Ψ_t) = (Tr·I − t·id, id − t·T). The form is multi-affine in t.

**Exact witness (Bell pair on real planes, every n), proved by direct computation.**
- At two sites i, j put u = (e₀₀ + e₁₁)/√2 and
  - v = (e₀₀ − e₁₁)/√2 for sign +, or
  - v = (e₀₁ − e₁₀)/√2 for sign −.
- Put u_s = v_s = e₀ at every other site.
- Then value = (1 − t_i − t_j) ∏_{s≠i,j} (1 − t_s).

So t_i + t_j ≤ 1 is necessary for every pair. The target t ≡ ½ lies on all these facets at once.

**Numerics (`werner_params*.py`, `pr_check.py`).** For n = 2, 3 the region is exactly {t_i + t_j ≤ 1}, both signs.
- n = 2: the threshold is t₂max = 1 − t₁ to five digits.
- n = 3: the facet points (.7,.3,.3), (.9,.1,.1), (.62,.38,.2) and (.75,.25,.1) all give min 0.

**The pairwise rule fails at n = 4.** On real planes (`plane2.py`, `pauli_witness.py`) the minimum at
t = (a, 1−a, 1−a, 1−a) is exactly

    min = (1/8)(r₁ + r₂r₃r₄),   r_s = 1 − 2t_s,

fitted at four points (−0.012375, −0.024, −0.042, −0.036 for a = .55, .6, .7, .9). The same value occurs for both
signs. Further points (0.51, .3, .3, .3), (0.51, .1, .1, .1), (0.6, 0, 0, 0) and (0.6, .2, .2, .2) are positive, as the
rule predicts.

**Conjectured plane rule (numerical).** On real planes, positivity holds iff ∏_{s∈A} r_s + ∏_{s∈B} r_s ≥ 0 for all
disjoint A, B with |A| and |B| odd.
- At n = 2, 3 this reduces to the pairwise rule.
- n = 6 test running (`plane6.py`); see §5.

**Consequence (rigorous from the n = 2 witnesses; the corner statement needs the (1,3) witness).**
- At t ≡ ½ every r_s = 0. The (1,1) facets give δt_i + δt_j ≤ 0 to first order.
- The (1,3) witnesses give δt_i ≤ 0 to first order for every i.
- So for n ≥ 4 the target is a corner of the per-site region: no first-order move raises any t_s above ½.
- With many bulk sites at a fixed t ∈ (0, ½), ∏_B r_B → 0. One copy with t > ½ then fails for large n, even when
  every other copy is PPT (t ≤ 1/3).
- So "one strongly NPT copy plus a PPT bulk" is not an every-n invariant either.

**Verdict on route items 1–3 for per-site product families.** Any invariant region built from per-site parameters
has the target at its most degenerate point. Every pair is tight on Bell planes, and for n ≥ 4 every single
coordinate is tight. There is no slack to absorb the peeled-site defect. The only directions that stay positive are
t_s ↓ (weaker statements), and t_s = 0 ("ancilla"), next item.

## 3. Ancilla (t = 0) sites and the box [0, ½]^n

**Proved.** By multi-affinity, the target (either sign) holds on all of [0, ½]^n iff it holds at the 2^n vertices
t ∈ {0, ½}^n. A vertex with zeros on a set Z is the statement

    (D_m ⊗ Φ^{⊗k} ± id_m ⊗ Ψ^{⊗k})(uuᵀ) ⪰ 0,   u ∈ ℝ^m ⊗ (ℝ³)^{⊗k},   m = 3^{|Z|}.

**Proved.** That statement equals ½ Σ_{a,b} q_k(C_ab), with blocks C_ab = u_a v_bᵀ ± v_a u_bᵀ. These are general real
rank-two operators, and C_ba = ±C_abᵀ.
- Reason: a t = 0 site is never traced, so q splits over its matrix units.
- Hence the box statement follows from EP_k for general real rank-two operators. That is real 2-positivity of Φ^{⊗k},
  which is the full endpoint.
- So ancilla sites do not give a weaker hypothesis to induct on.
- Numerically the ancilla statements hold (`kpos.py`: min 0 at n = 1, 2, 3).

**Proved (the t = 1 vertex with an ancilla is Gårding's inequality).** Take one site at t = 1 (W = 2P_A) and an
ancilla of any dimension. Write U = [u₁ u₂ u₃], V = [v₁ v₂ v₃] (ancilla × site), G_U = UᵀU, G_V = VᵀV and M = UᵀV
(all 3 × 3). The form equals

    2[ e₂(G_U, G_V) ± e₂(M) ],

where e₂(A, B) = ½(TrA TrB − Tr AB) is the polarised second elementary symmetric function, and
e₂(M) = ⟨Λ²U, Λ²V⟩.
- Gårding's inequality for the hyperbolic polynomial e₂ gives e₂(G_U, G_V) ≥ √(e₂(G_U) e₂(G_V)).
- Cauchy–Schwarz gives √(e₂(G_U) e₂(G_V)) = ‖Λ²U‖‖Λ²V‖ ≥ |⟨Λ²U, Λ²V⟩|.

This proves the n = 1 rule t ≤ 1 with an arbitrary ancilla.

**Where the hyperbolic route breaks.** The analogous one-copy t = ½ statement is a Lorentzian form:
- p(X) = (TrX)² − ½TrX² has one positive eigenvalue on Sym₃;
- so reverse Cauchy–Schwarz plus CS proves it again.

But Φ^{⊗n} has many positive eigenvalues for n ≥ 2. The needed reverse CS on rank-one PSD inputs is exactly the
failed inequality of §0 (−1/4 at n = 2). So the hyperbolic structure is a one-copy phenomenon.

## 4. The isolated induction step in sector form

In the G = Choi^Γ picture, at the peeled site in sectors (Ω, sym₀, anti):

    G_{n+1}^s = P_Ω ⊗ (G^s − (3/2)G^{−s}) + P_sym0 ⊗ (¼G^s + ¾G^{−s}) + P_anti ⊗ (¾G^s + ¼G^{−s}).

Evaluated on w = u ⊗ v, the peeled-site components are vectors of V ⊗ V:
- the singlet component is ω = 3^{−1/2} Σ_i u_i ⊗ v_i, of Schmidt rank up to 3 in the replica cut;
- the anti components have rank 2.

The induction hypothesis controls G^± only on rank-one (product) vectors. The defect −(3/2)⟨ω|G^{−s}|ω⟩ sits on a
rank-3 vector, and by §1 G^{±} is not positive on rank-3 vectors. So any hypothesis that closes must control G_n^± on
Schmidt-rank-3 vectors of the specific form Σ_i u_i ⊗ v_i. That is exactly the ancilla statement of §3 with m = 3,
plus the crossed singlet terms. This is a restatement of the obstruction, not a way past it.

## 5. Covariant ancilla pairs (h, k): does R^(n) stabilise?

R^(n) = {(h, k) covariant maps on one ancilla qutrit : h ⊗ Φ^{⊗n} + k ⊗ Ψ^{⊗n} positive on real rank one}.
- Started from (Φ, Ψ), the point is on the boundary for every n ≥ 1 (radial step 0 in 7 of 8 random directions,
  `region_hk.py`). That is consistent with §2.
- Radial steps from the interior point (D, 0) for n = 0..3: `region_hk2.py` (results below, if finished).

(results appended below)
