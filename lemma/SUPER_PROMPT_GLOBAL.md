GOAL: prove NPT bound entanglement in d = 3 by proving one inequality (AH_n) for ALL n. The two-copy case is now an audited theorem. You must find the GLOBAL argument for general n.

PROBLEM AND REDUCTION (all PROVED)
- For rank ≤ 2 C on (C^3)^{⊗n}: q_n(C) = Σ_{J⊆[n]} (−2/5)^{|J|} ‖Tr_J C‖_F². q_n > 0 for all n ⟺ the qutrit Werner state at α = −2/5 (NPT) is undistillable ⟹ NPT bound entanglement.
- Notation:
  - Two copies of (C^3)^{⊗n}; F_j swaps site j between the copies; t = 2/3.
  - L_S = Π_{j∈S}(I − F_j) ⪰ 0, and Ẽ_n = Σ_{S≠∅} t^{|S|} L_S.
  - For arbitrary (unnormalised, non-orthogonal) u0, u1, v0, v1:
    - e_a = ⟨u_a v_a|Ẽ|u_a v_a⟩;
    - z_S = t^{|S|}⟨u0 v1|L_S|u1 v0⟩;
    - D_U = ‖u0∧u1‖, D_V = ‖v0∧v1‖.
- (AH_n)  Σ_{S≠∅} |z_S| ≤ t·D_U·D_V + sqrt(e0·e1).
- PROVED chain: AH_n ⇒ H_n (the same with |Σ_S z_S|) ⟺ SV_n ⇒ q_n(C) ≥ (1/3)(3/5)^n‖C‖² > 0.
  - SV_n: q_n(C) ≥ (3/5)^n(σ1² + σ2² − (4/3)σ1σ2).
  - The middle equivalence uses the second compound: for C = αu0v0† + βu1v1†, σ1σ2 = |αβ|D_UD_V.

WHAT IS PROVED (use freely)
1. AH_2 at d = 3 for every t ∈ [0,1] — AUDITED. Proof structure (n = 2, sites A and B):
   (a) Reformulation. AH_2(t) ⟺ for rank-one A = αu0v0†, B = βu1v1† and arbitrary unit phases λ_S, with C_S = A + λ_S B:
         t·ℓ_A(C_A) + t·ℓ_B(C_B) + t²·ℓ_AB(C_AB) ≥ −2t·σ1σ2,
       where ℓ_S(C) = Σ_{K⊆S}(−1)^{|K|}‖Tr_K C‖².
       Dividing by t makes it AFFINE in t, so only t = 0 and t = 1 need proving.
   (b) t = 0: Theorem P1 (one-site Ptolemy with an ancilla, all dimensions):
         |⟨u0v1|L_A|u1v0⟩| ≤ D^A_U D^A_V + sqrt(⟨u0v0|L_A|u0v0⟩⟨u1v1|L_A|u1v1⟩).
       Equivalently ‖Tr_A C‖² ≤ ‖C‖² + 2D^A_U D^A_V for rank 2.
       Proof: logical register, compression to d = 2, von Neumann, then an Uhlmann/Wootters roof for mixed states.
   (c) t = 1 at d = 2: P1×. Site A's P1 slack pays for site B's wedge pairing:
         ℓ_A(C) ≥ −½‖T_U‖‖T_V‖ + ½|⟨S_U,S_V⟩_det|,
       with T, S the A- and B-antisymmetric parts of u0∧u1, and ⟨S,S′⟩_det = TrS·TrS′ − Tr(SS′).
       Proof: GL(2)_A × U(2)_B × U(2)_B × GL(2)_L covariance gives a GHZ normal form; Ky Fan/Takagi norm; Cauchy–Schwarz.
       The AB term satisfies ℓ_AB = ⟨N, Nᵀ⟩ with N = βW†, β = XᵀJY, and det β = ¼(⟨T,T⟩ + ⟨S,S⟩) (proved symbolically).
       Sum to GSL′: Σ_S ℓ_S(C_S) ≥ −2(D^A_X D^A_Y + D^B_X D^B_Y), for any three operators whose second compound agrees up to phase. Then AH_2(1).
   (d) t = 1 at d = 3:
       - Schmidt-decompose the antisymmetric AB tensor Ξ ∈ Λ²A⊗Λ²B into planes (at d = 3 every 2-vector is a plane);
       - TWO-POINT LEMMA: for complex symmetric 3×3 G and a plane ω, there are V_± with V₊V₊† + V₋V₋† = I, Λ²V₊ + Λ²V₋ = ω, and ‖V₊ᵀGV₊‖ + ‖V₋ᵀGV₋‖ ≤ ‖G‖;
       - single-plane P1× at (2,3);
       - assembly into GSL′ at d = 3.
   Files: /home/user/MAJOR/lemma/agentP1X/PROOF.md, agentAH2/PROOF.md, agentAUDIT/AUDIT.md (paths in the user's repo).
2. SV_2 for every rank-2 C (via L1: ‖Tr1C‖² + ‖Tr2C‖² ≤ ‖C‖² + ½(‖C‖_*² + |TrC|²)).
3. FP1 / (MX) for all dimensions and all family sizes (family versions of P1, via pinching plus rank-2 trace-norm ≤ √2·Frobenius). AMAH_2 is proved at qubit sites.
4. Inductive step n−1 → n, peeling one site c, PROVED when the anchors (u0, v0) at c have:
   - orthogonal supports;
   - a common line;
   - product structure with overlap γ ≤ 1/√3.
   It uses energy lemmas, mixed-marginal extreme points and a hybrid energy lemma.

THE OBSTACLE (why you must go GLOBAL)
- Generic anchors are entangled across every site, with overlapping supports ("case (E)").
- PROVED: case (E) forces rank-2 cross-paired tensors that no single-site-reduced hypothesis on n−1 sites contains. Nine natural peeling chains are refuted exactly.
- EVERY local decomposition is refuted, each with an exact counterexample in which AH still holds:
  - per swap orbit, per rank-one feature, per determinant pair, per hypercube block {x_j, y_j};
  - "block-local + global Cauchy–Schwarz gap Γ";
  - absolute-block transfer;
  - two-site Ptolemy patterns.
  The only correct block form (one phase per WHOLE sector, shared across blocks) is exactly AH, i.e. circular.
- Also dead:
  - PSD matrix lifts;
  - abstract induction from scalar inequalities plus positivity plus swap symmetry (the physical fact that Ẽ annihilates p⊗p for sitewise products p must be used);
  - any fixed convex relaxation;
  - linear sector-weight inequalities;
  - descent with finitely many parameters.
- The proofs that WORKED were global, at n = 2: affinity in t, normal forms, and Ptolemy/pinching inequalities that share budget across all patterns at once.

YOUR TASK
Generalise the AH_2 proof to all n. Concretely:
1. Reformulate AH_n as in 1(a): Σ_{S≠∅} t^{|S|} ℓ_S(A + λ_S B) ≥ −2t·σ1σ2. Determine its structure in t (degree n). Is it log-concave, convex, or reducible to t ∈ {0, 1} by some multilinear or interpolation argument? Note that AH_2(t) fails for t > 1, so t = 1 is the natural endpoint.
2. Find the n-site analogue of GSL′. For example:
     Σ_S t^{|S|} ℓ_S(C_S) ≥ −2t·Σ_{sites i} D^i_X D^i_Y,
   or with a weighting by S. Test it numerically FIRST:
   - at n = 3, d = 2 and 3;
   - adversarially;
   - on GHZ±, Bell frames, C_k = xx†+yy† (x = k|000⟩−|110⟩, y = k|100⟩−|002⟩−|211⟩), product spectators, and the face u1 = u0.
   Check that the D-budgets sum correctly: at n = 2, (D^A)² + (D^B)² relates to the full wedge.
3. Identify the local lemmas needed: an n-site P1× ("site i's slack pays for the wedge pairings of the other sites"), and an inclusion–exclusion over S that assembles them. The structure ℓ_S = Σ_{K⊆S}(−1)^{|K|}‖Tr_K C‖² suggests Möbius inversion over the subset lattice.
4. Prove what survives. If the n-site GSL′ fails, find the exact counterexample and the sharpest true replacement.

RULES
- Test every candidate inequality adversarially at n = 3 (and n = 4 at d = 2) before investing in a proof. Every earlier lemma that looked fine on random samples died on a targeted family.
- Label every claim PROVED / NUMERICAL / CONJECTURE. Give exact counterexamples.
- End with: what is proved for all n, and the single remaining gap.
