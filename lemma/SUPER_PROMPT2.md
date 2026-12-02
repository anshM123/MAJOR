You are attacking an open problem in quantum information: NPT bound entanglement of qutrit Werner states. Work as long as you need. Deliver either (A) a complete rigorous proof for all n, or (B) an exact counterexample. If neither, give (C) the strongest new rigorous theorem you can prove, plus a precise statement of the single remaining gap.

PROBLEM
On (C^3)^{⊗n}, for C of rank ≤ 2:
  q_{n,s}(C) = Σ_{J⊆[n]} (−s)^{|J|} ‖Tr_J C‖²_F = ⟨vec C, W^{⊗n} vec C⟩,  W = I − s|Ω⟩⟨Ω| on (row_j ⊗ col_j),  Ω = Σ_a|aa⟩.

TARGET: at s = 2/5, show q_n(C) ≥ μ_n‖C‖²_F with μ_n = (1/3)(3/5)^n, for all n. Even q_n ≥ 0 for all n suffices: it gives NPT bound entanglement in d = 3.
- Equality holds exactly on c·P ⊗ (rank-one product), where P is a rank-2 projector on one site.
- Rank 2 is essential: at rank 3 the inequality is false.
- Known base cases: n = 1; n = 2 (two-copy endpoint q_{2,1/2} ≥ 0 for rank 2, arXiv 2607.24479 / 2607.23416); n = 3 (anonymous computer-assisted proof, Zenodo 10.5281/zenodo.23134454).
- Tomar (hexagonmath 2611.00464) claims four- and five-copy undistillability for α ≥ −79/160 and α ≥ −9/20 in every d. Our s = 2/5 is α = −0.4, so this would cover n ≤ 5.

THE CORE REFORMULATION (proved; verify numerically first)
Write C = UV† with U = [u₀ u₁] and V = [v₀ v₁] (columns in (C^3)^{⊗n}). Then
  q(UV†) = Σ_{c,c'∈{0,1}} ⟨u_c⊗v_{c'} | 𝒲 | u_{c'}⊗v_c⟩,  𝒲 = ⊗_j (I − s·Swap_j) on (C^3⊗C^3)^{⊗n}.
- Sitewise, I − s·Swap = (3/5)Π_sym + (7/5)Π_antisym, so 𝒲 ⪰ (3/5)^n = 3μ_n.
- Equivalently: with 𝒦 = 𝒲/μ_n − 1 ⪰ 2 and Φ_a = (u₀⊗v₁ − u₁⊗v₀)/√2,
    (q − μ_n‖C‖²)/μ_n = [three logical-symmetric terms ⟨Φ_s, 𝒦Φ_s⟩ ≥ 0] − ⟨Φ_a, 𝒦Φ_a⟩.
- THE ENTIRE SIGN PROBLEM IS THE SINGLE ANTISYMMETRIC VECTOR Φ_a.
- Rank 2 enters only because all four vectors are built from the same u₀, u₁, v₀, v₁.
- Equivalent block-positivity form: Z = [(I − sF)^{⊗n} − μ_n] ⊗ F_L must be nonnegative on product vectors X⊗Y, where X = Σ_k u_k⊗|k⟩ and Y = Σ_k v_k⊗|k⟩.

PROVED FOR ALL n (use freely)
- Symmetric, block-symmetric and Young ranges; product, dimer and GHZ-trimer anchors; qubit-supported planes.
- All one-excitation (H₁) ranges, at the sharp margin. Method: a shifted two-site core, plus phase-POVM absorption of all other sites, plus a shared-logical-qubit projector bound.
- Separated K-product spans: λ_max(𝓡 + 𝓔/3) ≤ 2/3, with 𝓡_jl = Π_i f(c_{i,jl}), 𝓔_jl = Π_i c_{i,jl}, f(c) = (√(c⁴+7c²+1) + 1 − c²)/3.
- Marked sites: if the two range vectors have orthogonal local supports at j sites, q ≥ ((3/5)^n − (2/5)^j)‖C‖².
- Doubly-full sites: if at most 3 sites have both range and co-range locally 3-dimensional, then q ≥ μ_n/9 > 0. At the other sites the 2×3 compression of W is PPT, hence separable, and measuring it keeps rank ≤ 2.
- Haar-typical planes for n ≳ 20 (Theorem G).
- Uniform normal Hessian at the equality cone: R/μ_n = 1 + (4/3)d² + O(d³) or better, uniformly in n. The normal-slice distance formula is exact for d ≤ 1/2.
- Lemma F: C = X ⊗ |p⟩⟨q| (X rank ≤ 2 on one site; p, q arbitrary entangled) satisfies R ≥ μ_n(1 + (11/3105)d²) for all n. Proof: R/μ = ρ₁·⟨p⊗q|⊗_j(Π_S + (7/3)Π_A)|p⊗q⟩ plus the Harrow–Montanaro product test. All numerical worst cases lie in this family.
- n = 3 sharp margin from the three-copy s = 1/2 endpoint, via the exact identity
    (3/2)(q_{3,2/5} − μ₃‖C‖²)/(27/125) = (2/27)(2‖C‖² − |TrC|²) + (140/27)q_{3,1/2} + (10/27)Σ_j q^{(j|rest)}_{1/2}.
- One-site averaging identity: q_n(C) = 8·E_U[q_{n−1}(⟨Ux|_iC|Uy⟩_i)] − (1/15)q_{n−1}(Tr_iC) for x ⊥ y.

DEAD (proved false or circular; do not retry)
- Single-site descent of ANY kind that carries finitely many parameters:
  - sharp descent;
  - generalized-contraction descent (GSCI dies at |a³⟩⟨a³| + |b³⟩⟨b³|, |⟨a,b⟩| = 1/2);
  - certificate descent (exact n = 3 counterexample ua† + vb†, with u = 25|000⟩+|200⟩+|020⟩+5|012⟩, v = 25|111⟩+5|201⟩+5|021⟩+|112⟩, a = 5|000⟩+|011⟩, b = 5|111⟩+|001⟩);
  - stability-carrying descent (GHZ₃⁺ = |000⟩⟨000| + |111⟩⟨111|; GHZ₂^± have the same distance but different R);
  - (distance, trace-size) descent. It dies on the product chain |0ⁿ⟩⟨0ⁿ|: every contraction is the same operator one level down, so any loss compounds by 10/9 per level.
- Fixed convex relaxations (Gram, DPS, PPT, SOS, fixed cone identities): pseudomoments defeat them. The argument must be non-convex and use rank 2.
- Perturbation around the equality set by cubic/quadratic control: the cubic term grows like e^{0.008n} relative to the quadratic, even where stability holds.
- Product-test domination of sector weights: for GHZ_n, the sym and antisym sector masses are each about (5/3)^n while the margin is O(1). Any constant-loss comparison fails.
- s-independent couplings of swap-test counts; linear inequalities on sector weights built from lower-n data.
- The pinned Schur invariant, including its rank-2 restriction: exact counterexamples at n = 21, 30, 31.
- Naive phase-POVM absorption beyond one excitation: negative residual, and no choice of vacuum fixes it.
- "Far from product ⇒ slack": product-free families converge to equality.

EVIDENCE
- No counterexample anywhere: tensor-power families to n = 512, Dicke to n = 20, H₂ to n = 16, three-component spans, distance-constrained searches to n = 8.
- Every minimiser slides into the equality set.
- Near-equality extremisers are (P/√2) ⊗ |p⟩⟨q|, with p a Dicke superposition and q its odd-sign flip.

YOUR TASK
Find a non-convex mechanism by which the three symmetric terms pay for ⟨Φ_a, 𝒦Φ_a⟩, using that all four vectors come from the same u₀, u₁, v₀, v₁, for every n. Directions worth trying (choose your own if better):
- (i) A 2×2 logical Gram/Schur structure. The 4×4 matrix of 𝒦-inner products among u_c⊗v_{c'} must have some PSD/determinant property that forces the inequality. The equality family must saturate it.
- (ii) Extend Lemma F's product-test proof from X ⊗ |p⟩⟨q| to general rank 2 by decomposing C around its best factorised approximation. All extremisers are factorised, so the entangled remainder should be controllable in the two-copy coordinates, avoiding perturbative expansion in the spectators.
- (iii) Generalise the H₁ proof (two-site core plus phase-POVM absorption) to arbitrary planes, using the 𝒲 = ⊗(I − s·Swap) form instead of excitation expansions.

Before investing in a proof, stress-test every new inequality at n = 2, 3, 4 on:
- GHZ₃^±;
- the GSCI pair;
- C_k = xx† + yy† with x = k|000⟩ − |110⟩, y = k|100⟩ − |002⟩ − |211⟩;
- the ua† + vb† killer;
- the Dicke sign-flip family;
- the tilted spectator P ⊗ |a⟩⟨b_θ|;
- random planes.
Every previous certificate looked fine on random samples and died on one of these.

RULES
- Label every claim PROVED / NUMERICAL / CONJECTURE.
- Never minimise over a relaxation larger than what the proof uses.
- Give exact statements, constants and counterexamples.
- End with: what is now proved for all n, the single remaining gap, and the most promising next step.
