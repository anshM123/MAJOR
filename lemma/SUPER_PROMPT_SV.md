GOAL: prove NPT bound entanglement in d = 3 by closing ONE inductive step. Everything else in the chain below is proved.

PROBLEM
For C of rank ≤ 2 on (C^3)^{⊗n}: q_n(C) = Σ_{J⊆[n]} (−2/5)^{|J|} ‖Tr_J C‖_F².
Showing q_n(C) > 0 for all n proves the qutrit Werner state at α = −2/5 (which is NPT) is undistillable: NPT bound entanglement.

NOTATION
- Two copies of (C^3)^{⊗n}; F_j swaps the j-th sites of the copies; t = 2/3.
- Ẽ_n = ⊗_j (I + t(I − F_j)) − I = Σ_{S≠∅} t^{|S|} L_S, where L_S = Π_{j∈S}(I − F_j) ⪰ 0.
- For arbitrary (unnormalised, non-orthogonal) vectors u0, u1, v0, v1 in (C^3)^{⊗n}:
    e_a = ⟨u_a⊗v_a| Ẽ_n |u_a⊗v_a⟩ ≥ 0,
    z_S = t^{|S|} ⟨u0⊗v1| L_S |u1⊗v0⟩,   z = Σ_{S≠∅} z_S,
    D_U = ‖u0∧u1‖ = sqrt(‖u0‖²‖u1‖² − |⟨u0,u1⟩|²),   D_V likewise.

THE CHAIN (all PROVED except the boxed step)
- (H_n) |z| ≤ t·D_U·D_V + sqrt(e0·e1)   for all vectors.
- PROVED: H_n ⟺ SV_n, where SV_n: q_n(C) ≥ (3/5)^n(σ1² + σ2² − (4/3)σ1σ2) for all rank-2 C.
  Proof: for C = αu0v0† + βu1v1†, the second compound gives σ1σ2 = |αβ|D_UD_V, and
  q_n(C)/(3/5)^n − ‖C‖² = |α|²e0 + |β|²e1 + 2Re(ᾱβz); optimise the phase and magnitudes of α, β.
- PROVED: SV_n ⇒ q_n(C) ≥ (1/3)(3/5)^n‖C‖² > 0 (since 2σ1σ2 ≤ σ1² + σ2²). That is the sharp Werner bound, hence NPT bound entanglement.
- PROVED base case (SV_2, every rank-2 C on two qutrits, every 0 ≤ s ≤ 1/2):
    q_{2,s}(C) ≥ (1−s)²(σ1²+σ2²) − 2s(1−s)σ1σ2.
  Proof:
  - (L1): ‖Tr1C‖² + ‖Tr2C‖² ≤ ‖C‖² + ½(‖C‖_*² + |TrC|²) for rank ≤ 2. Use a balanced factorisation C = XY†, X†X = Y†Y; rotate so ⟨y_i,x_i⟩ = TrC/2; then a polarisation identity and S(xy†) ≤ ‖x‖²‖y‖² + |⟨x,y⟩|².
  - Then T = |TrC|² ≤ ‖C‖_*².
  - Consequence: H_2 holds.
- Also proved at n = 1.

╔═══════════════════════════════════════════════════════════════╗
║ THE MISSING STEP: prove H_n for all n (or the stronger AH_n). ║
╚═══════════════════════════════════════════════════════════════╝
(AH_n)  Σ_{S≠∅} |z_S| ≤ t·D_U·D_V + sqrt(e0·e1).
AH_n ⇒ H_n trivially, and AH_n ⇒ TC at every cut.

PROVED FACTS ABOUT AH/H (use freely)
- AH is PROVED at n = 1 only; H is proved at n = 2 (from SV_2); AH_2 is NUMERICAL. Numerically AH and H hold, tight, at n = 2, 3: adversarial non-orthogonal searches give min slack ~1e−9. Tested on GHZ±, GSCI, C_k, a hard n = 5 projector, random frames, and n ≤ 50 for structured two-product spans.
- Tensorisation: if all four vectors factor across blocks (u_a = ⊗_j u_{a,j}, etc.), with arbitrary entanglement inside blocks, then AH on each block ⇒ AH on the whole. Proof: with a_j = x_j y_j, d_j = sqrt(1−x_j²)sqrt(1−y_j²), b_j = sqrt(e_{0,j}e_{1,j}), use a_j + t·d_j ≤ 1, expand the products, and apply subset Cauchy–Schwarz twice.
- Zero-excess boundary: if e0 = 0, then u0, v0 ∝ a common sitewise product vector p, and exactly z_S = ᾱγ(−t)^{|S|}⟨v_{1,S}, u_{1,S}⟩, where u_{1,S}, v_{1,S} are the excitation-pattern components relative to p. This proves AH for every n with u1, v1 arbitrarily entangled.
- Spectator rule: appending common blocks p, q (entangled inside) gives Δ_AB ≥ hΔ_A + (h−1)/3, where h = ⟨pq|I+Ẽ|pq⟩.
- Exact one-site cut expansion. Write u_a = Σ_i |i⟩u_{a,i}, v_b = Σ_j |j⟩v_{b,j}, H_B = I + Ẽ_B, and D^{ij}_{ab} = u_{a,i}⊗v_{b,j} − u_{a,j}⊗v_{b,i}. Then
    e_a = B_a + (2/3)d_a,   z = z_B + (2/3)w_B,
  where B_a = Σ_{ij}⟨u_{a,i}v_{a,j}|Ẽ_B|u_{a,i}v_{a,j}⟩, d_a = Σ_{i<j}‖D^{ij}_{aa}‖²_{H_B}, z_B = Σ_{ij}⟨u_{0,i}v_{1,j}|Ẽ_B|u_{1,i}v_{0,j}⟩, and w_B = Σ_{i<j}⟨D^{ij}_{01}|H_B|D^{ij}_{10}⟩.
  - H_{n−1} applied slice-by-slice gives |z_B| ≤ t·A_U·A_V + sqrt(B0B1), with A_U = Σ_i‖u_{0,i}∧u_{1,i}‖ ≤ 1 for normalised frames.
  - The exact remaining inequality (equivalent to TC for normalised orthogonal frames) is
      t|w_B| ≤ t(1 − A_U·A_V) + L_B + sqrt((B0 + t·d0)(B1 + t·d1)) − sqrt(B0·B1),
    with L_B = t·A_U·A_V + sqrt(B0B1) − |z_B| ≥ 0.

KNOWN TRAPS (each refuted exactly; do not use)
- A PSD matrix lift [[A, Z−D],[Z†−D†, B]] ⪰ 0 with ‖D‖ ≤ 2/3 is FALSE. The needed ‖D‖ grows like (5/3)^n, because of entangled auxiliary test vectors.
- An abstract induction using only "scalar CE + positive excess + swap symmetry" is FALSE. An artificial remainder H_B = I + M·R^Γ violates it, while the physical H_B does not.
  - The physical excess has an extra property you MUST use: Ẽ annihilates p⊗p for every sitewise product p, so e = 0 forces sitewise-product structure.
- Bounding w_B with its own separate budget (|w_B| ≤ 1 − A_UA_V + sqrt(d0d1)) is FALSE (P⊗|0⟩⟨1|). The diagonal budget e_a is shared between z_B and w_B.
- Fixed-weight frame/swap inequalities, descent with finitely many parameters, block-certificate sums, and perturbation from equality: all dead for the original problem. Do not route through them.

SUGGESTED ATTACKS (choose; others welcome)
1. Generalise the zero-excess boundary proof. There every sector decouples exactly by excitation pattern relative to the product vector. For e0 > 0, expand relative to the best product approximation of u0⊗v0 and control the error with e0.
2. Since AH has no cancellation across sectors, group the sectors by S ∌ i versus S ∋ i at one site, bound each group slice-by-slice with AH_{n−1}, and recombine with ONE Cauchy–Schwarz that spends e_a = B_a + (2/3)d_a only once.
3. Generalise the SV_2 proof directly: a balanced factorisation plus a polarisation identity for all the partial-trace masses at once, with the nuclear norm absorbing the top term.

RULES
- Test every intermediate inequality numerically at n = 2, 3, 4 (random non-orthogonal frames, GHZ±, GSCI, C_k = xx†+yy† with x = k|000⟩−|110⟩, y = k|100⟩−|002⟩−|211⟩, and near-equality P⊗|a⟩⟨b_θ|) BEFORE investing in a proof. Every previous lemma that looked fine on random samples died on a targeted family.
- Label everything PROVED / NUMERICAL / CONJECTURE.
- If you find a counterexample to AH, check whether H still holds there. H is the one actually needed.
- End with: what is proved for all n, and the single remaining gap.
