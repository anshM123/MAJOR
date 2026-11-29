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

## 2. Per-site Werner parameters: the target sits on every pairwise facet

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

**The pairwise rule fails at n = 4.** At t = (a, 1−a, 1−a, 1−a) there is a negative value on real planes (qutrit
search and plane search agree).
- Values −0.012375, −0.024, −0.042, −0.036 for a = .55, .6, .7, .9.
- The minimiser at (.7, .3, .3, .3) (`witness_poly.py`) has value, as a multi-affine polynomial in r_s = 1 − 2t_s,

      ½ r₁ + ⅛ (r₂ + r₃ + r₄) + ⅛ r₂r₃r₄.

  This reproduces all four values, and also the plane minimum 0.003125 at (.7, .25, .25, .25).
- It gives the first-order constraint 4δt₁ + δt₂ + δt₃ + δt₄ ≤ 0 at t ≡ ½. That is strictly stronger than the
  pairwise cone, but it does not make t ≡ ½ a corner.
- (.55, .4, .4, .4) and (.6, .3, .3, .3) are positive on planes (0.018, 0.049).
- Points with an exact zero site, e.g. (.7, .3, .3, 0) and (.6, .4, 0, 0), give min 0.

The full per-site region for n ≥ 4 was not identified. A guessed rule ∏_A r + ∏_B r ≥ 0 (A, B odd) is FALSE: it
predicts a failure at (.51, .3, .3, .3, .3, .3), and the n = 6 search gives +0.046 (`plane6.py`).

**Proposition G (Bell–GHZ plane witness, every n; proved).** Take a site i and a set B ∌ i of odd size m.
- On span{e₀, e₁} at each site of {i} ∪ B, put G± = (|0^m⟩ ± |1^m⟩)/√2 on B and
  - u = (|0⟩G₊ + |1⟩G₋)/√2;
  - v = (|0⟩G₊ − |1⟩G₋)/√2 for sign +, or v = (|1⟩G₊ − |0⟩G₋)/√2 for sign −.
- Put e₀ ⊗ e₀ at every other site, contributing the factor ∏(1 − t_s).

Then the target value is

    ½ [ (1 − 2t_i) + ∏_{j∈B} (1 − t_j) − ∏_{j∈B} t_j ] · ∏_{s∉B∪{i}} (1 − t_s).

*Proof (sign +).* C = uvᵀ + vuᵀ = ½[I ⊗ (aaᵀ − bbᵀ) + Z ⊗ (aaᵀ + bbᵀ)], where a = G₊ and b = G₋.
- aaᵀ − bbᵀ = |0^m⟩⟨1^m| + h.c. has only full-support Pauli strings, with Σ coefficient² = 2^{m+1}.
- aaᵀ + bbᵀ = 2^{1−m} Σ_{|S| even} Z_S.
- On qubits, (1 − tE) multiplies I by r = 1 − 2t and fixes the Paulis. So
  q = 2^{−(m+1)}[2^{m+1} r_i + 4 Σ_{k odd} e_k(r_B)].
- Using (1 ± r)/2 = (1 − t, t), q/2 is the displayed formula.
- q_n is unchanged by embedding planes into ℂ³.

Checked numerically, both signs, m = 1, 3, 5 (`ghz_witness.py`). ∎

**Corollary G.**
- (a) At t ≡ ½ the value is 0 for every (i, B). These are zeros of the target at every n.
- (b) Necessary for positivity: 2t_i ≤ 1 + ∏_B(1 − t_j) − ∏_B t_j for every i and odd B.
- (c) Fix a bulk parameter s ∈ (0, 1) on m odd copies and one copy at t_i = ½ + ε. Positivity fails once
  (1 − s)^m − s^m < 2ε.
  - This holds even when the bulk is PPT (s ≤ 1/3).
  - It matches the n = 6 search: (.6, .3^5) is −0.0172 = ½[−0.2 + 0.7^5 − 0.3^5], while (.55, .3^5) is +0.033.
  - So no per-copy-parameter family valid for all n can put any copy above ½, unless the other copies are exactly
    t = 0.
- The n = 4 polynomial above is the case m = 3.

**Verdict on route items 1–3 for per-site product families.**
- The target t ≡ ½ lies on every pairwise facet t_i + t_j = 1, each tight on an explicit Bell-plane zero.
- Zeros persist along every such facet.
- So no per-site-parameter region contains the target in its interior, and there is no uniform slack to absorb the
  peeled-site defect.
- The directions that stay positive move one t_s up only by moving others down at least as much (pairwise), and
  more for n ≥ 4. These are mixed statements, not stronger ones.
- By Corollary G, to first order at t ≡ ½ the constraint is 2^{m−1} δt_i + Σ_{j∈B} δt_j ≤ 0 for every odd |B| = m.
  So as n grows, raising one copy by δ needs the others lowered by a total of order 2^{n}δ. Asymptotically the
  target is a corner of the per-copy region.
- This answers the coordinator's QT_m question. The analogue of "∏(2a_s − ½) ≥ ½" here has no slack at t ≡ ½: every
  constraint of Corollary G is an equality there.
  - On real planes, QT_m at a = ¾ has slack (each factor is 1 > ½).
  - Our target has none, because it sits at the analogue of the facet, not inside.
- The only coordinatewise-monotone extension is t_s ↓ 0, the ancilla of §3, and that is no weaker than the full
  real endpoint.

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

**Where the hyperbolic route breaks.** The analogous one-copy t = ½ statement with an ancilla involves
p(X) = (TrX)² − ½TrX², which is Lorentzian on Sym₃ (one positive eigenvalue). That suggests a reverse-CS proof. It
was not checked; the statement itself follows from EP_1 by the block argument.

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
- Radial steps from the interior point (D, 0), 6 random unit directions, cap 8, resolution about 0.01
  (`region_hk2.py`, log `region_hk2.log`):

  | direction | n = 0 | n = 1 | n = 2 |
  |---|---|---|---|
  | 0 | 8 | 8 | 2.27 |
  | 1 | 8 | 0.86 | 0.43 |
  | 2 | 5.32 | 2.12 | 0.63 |
  | 3 | 2.41 | 1.01 | 1.01 |
  | 4 | 8 | 2.39 | 1.17 |
  | 5 | 8 | 1.24 | 0.66 |

- R^(n) keeps shrinking, by up to a factor 2 to 4 from n = 1 to n = 2 in five of six directions. There is no sign of
  stabilisation at small n, so no finite-n description of an invariant (h, k)-cone is suggested.
  (n = 3 was too slow in this run.)

## 6. Relation to the one-site recursion and to QC

Write W_{½} = ½(W₀ + W₁) at the peeled site, with W₀ = I and W₁ = 2P_A. Then:
- target_{n+1} = ½(ancilla part, t = 0) + ½(t = 1 part);
- this is exactly the known one-site recursion q_{n+1}(C) = Σ_ij q_n(X_ij) − ½ q_n(Σ_i X_ii);
- the ancilla part is Σ_ij q_n(X_ij) ≥ 0 under EP_n for general real rank two;
- the t = 1 part carries −q_n(Tr₁C), with Tr₁C of rank up to 6.

So this route, in every form tried, reduces to the step QC is designed for. It needs the trace term −½q_n(Tr₁C) to be
dominated by the block terms, and no per-copy family supplies slack for that (§2, Corollary G).

Nothing here proves or replaces QC.
