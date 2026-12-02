# SV / CE conjecture (found independently by two chats, 2 Dec)

## Statement
- **(SV)** q_n(C) ≥ (3/5)^{n−1}(‖C‖_F² − (2/5)‖C‖_*²) = ρ(σ₀² + σ₁² − (4/3)σ₀σ₁), with ρ = (3/5)ⁿ.
- **Equivalent (CE):** |z| ≤ (2/3)ρ + √((a − ρ)(b − ρ)), for the SVD dyads A = u₀v₀†, B = u₁v₁†, with a = q(A), b = q(B) and z the cross term.
- **Normalised form:** with Ẽ = ⊗(I + (4/3)P_A) − I ⪰ 0,
  |⟨u₀v₁|Ẽ|u₁v₀⟩| ≤ 2/3 + √(⟨u₀v₀|Ẽ|u₀v₀⟩⟨u₁v₁|Ẽ|u₁v₁⟩).
- **SV ⇒ the sharp target**, because 2σ₀σ₁ ≤ σ₀² + σ₁². At σ₀ = σ₁ it is exactly the target; at rank 1 it is the proved bound q ≥ ρ‖C‖².
- **At n = 1, SV is exactly** |Tr C| ≤ ‖C‖_*, tight for every C ⪰ 0.
- **SV_2 is NOT implied by the two-copy theorem** (FHPV gives 0.2N − 0.04|TrC|², which is weaker unless σ₀ = σ₁). So SV_2 would itself be a new two-copy theorem.

## Proved by the chats
- One-site CE0 (von Neumann singular-value argument).
- Product dyads, for all n.
- One dyad at minimal energy (a = ρ), for all n.
- Block-product range theorem (BP).
- Tree graph-code ranges with arbitrary co-range, sharp at s = 2/5 and positive at s = 1/2 (separate result).

## Checks here
- **PT counterexamples** (agentPT n = 4; n = 5 projector; n = 7 symmetric family): SV slack 0.74 / 1.02 / ≥ 1.86.
- **Weighted GHZ, n = 3, 5, 7:** all positive.
- **Adversarial, unconstrained:** n = 1, 2 (qutrit) and n = 3 (qutrit), n = 4, 5 (qubit) give min slack 0. All collapse to rank-one products, where SV is an identity, so these runs are uninformative.
- **Rerunning** with σ₁/σ₀ ≥ 0.3 (advsv2.py).

## Why the descent no-go does not directly kill SV
- SV is exact on every rank-one operator (q ≥ ρ‖C‖² is a theorem). So there is no shortfall at the product chain, which is what killed finite-parameter descent.
- The remaining obstruction to descent is still the trace term q_{n−1}(Tr_i C), which has rank up to 6.

## CE-tensorisation round (chat, 2 Dec)
- **NUMERICAL:** CE survives 140 optimisation starts at n = 2, 3, 4 and all the families. For GHZ the slack is exactly 2/3 − (2/3)ⁿ.
- **PROVED FALSE: the ordinary PSD matrix lift (MCE).** At n = 2 the off-diagonal correction must have norm ≥ 14/9 > 2/3. For general n it needs norm ≥ (2/3)ⁿ + (2/3)(5/3)^{n−1}, growing exponentially.
- **PROVED: exact cut expansion (CUT).** e_a = B_a + (2/3)d_a and z = z_B + (2/3)w_B, with slice differences D^{ij}_{ab} = u_{a,i}⊗v_{b,j} − u_{a,j}⊗v_{b,i}.
  - The separate budget |w_B| ≤ 1 − A_UA_V + √(d₀d₁) is FALSE (P⊗|0⟩⟨1|).
- **CONJECTURE (TC):** |z_B| + (2/3)|w_B| ≤ 2/3 + √((B₀ + (2/3)d₀)(B₁ + (2/3)d₁)). It passes 140 starts, 300 random frames, and 10⁴ two-product-span frames up to n = 50.
- **PROVED FALSE: abstract closure.** Scalar CE + positive excess + swap symmetry does NOT propagate. An artificial remainder H_B = I + M R^Γ (M = 42) gives Δ = −4/9. The physical H gives Δ = 40/81 on the same frames.
  - The physical excess annihilates p⊗p for sitewise product p; the artificial one does not. Any induction must use this.
- **PROVED: spectator propagation (S).** Appending common spectators p, q (arbitrarily entangled inside their block) gives Δ_AB ≥ hΔ_A + (h − 1)/3.
- **PROVED: CE at n = 2 for normal C** (v_a = u_a up to phase, entangled allowed).
  - Uses the double-antisymmetric lemma ⟨χ|P_A⊗P_A|χ⟩ ≤ 1/2 for Schmidt rank ≤ 2, which gives q_{2,1}(C) ≥ −2σ₁σ₂.
  - Consequence: q_{2,2/5} ≥ (9/25)N − (12/25)σ₁σ₂, which is SV₂ for normal C.
- **Gap:** inequality (*) / TC for vectors entangled across the cut, using the physical H_B.

## SV₂ PROVED in general (chat, 2 Dec). Statement checked numerically here (sv2check.py)
- **(L1)** For rank ≤ 2: ‖Tr₁C‖² + ‖Tr₂C‖² ≤ ‖C‖² + ½(‖C‖_*² + |Tr C|²).
  - Proof: balanced factorisation C = XY† with X†X = Y†Y; logical rotation making ⟨y_i,x_i⟩ = TrC/2; polarisation identity; S(xy†) ≤ ‖x‖²‖y‖² + |⟨x,y⟩|².
  - Related to Fraser–Huber–Pozsgay–Vona.
- **(SV2)** q_{2,s}(C) ≥ (1−s)²(σ₁² + σ₂²) − 2s(1−s)σ₁σ₂ for 0 ≤ s ≤ 1/2. At s = 1/2 this is q ≥ (σ₁ − σ₂)²/4 for every rank-2 C.
- **Adversarial check here** (40 / 30 L-BFGS starts, general complex non-normal C): L1 min slack 1e−9 (tight); SV2 min slack ≤ 3e−8 (tight) at s = 0.2, 1/3, 0.4, 0.45, 0.5. No violation.
- **So CE holds for all orthonormal frames at n = 2.** The base case of the SV route is done.

## Round 2 of the induction chat (2 Dec)
- **H_n (homogeneous CE, any vectors):** |z| ≤ t·D_U·D_V + √(e₀e₁), with t = 2/3 and D = ‖u₀∧u₁‖.
  - PROVED equivalent to SV_n (via the second compound: σ₁σ₂ = |αβ|D_UD_V).
  - So H₂ holds, by SV₂.
- **AH (absolute-sector):** Σ_{S≠∅} |z_S| ≤ t·D_U·D_V + √(e₀e₁), with z_S = t^{|S|}⟨u₀v₁|Π_{j∈S}(I − F_j)|u₁v₀⟩.
  - AH ⇒ TC at every cut.
  - PROVED: AH tensorises across factorised blocks (entanglement allowed inside blocks).
  - PROVED: AH holds for all n when e₀ = 0 or e₁ = 0, with arbitrary entanglement in the other pair (exact sector identity z_S = ᾱγ(−t)^{|S|}⟨v_{1,S}, u_{1,S}⟩).
- **Open:** H_{n−1} ⇒ TC_n across entangled cuts. The exact remaining target is inequality (8), which keeps the slice slack L_B.
- **Check here (ah.py, nonorthogonal unit vectors, 25 L-BFGS starts):** at n = 2, H min slack 1.4e−9 and AH min slack 1.8e−9. Both tight; no violation. n = 3 running.

## Round 3 of the AH chat (2 Dec)
- **PROVED: AH on common code subspaces with no recombination (NR).** For four arbitrary vectors in span{|a⟩ : a ∈ 𝒞}:
  Σ|z_S| ≤ √(e₀e₁) + Σ_{a<b} t^{d(a,b)}|Δ_U(a,b)||Δ_V(a,b)| ≤ t^{d_min}·D_U·D_V + √(e₀e₁).
  - Mechanism: under NR each compressed sector is a sum of blocks Q_ab (proper subsets) and rank-one Q^ε_ab (terminal S = D_ab). The 2×2 determinant identity gives exactly one correction per pair; then one global Cauchy–Schwarz.
  - Example: the cyclic code w_i = 1 at i, 2 at i+1. It is locally full, product-free and entangled across cuts, with d_min = 3, giving q ≥ (19/9)μ_n‖C‖² for ranges in that code.
- **The obstruction is recombination:** partial swaps map a pair {a,b} to a different pair {c,d} inside the support.
- **Refuted intermediate lemmas (AH itself holds on both examples):**
  - (4.1) per-swap-orbit budgets: u = |00⟩, |01⟩; v = |10⟩, |11⟩. The crossed orbit has no diagonal mass of its own.
  - (4.2) atomwise signed-feature bound: tilted product spectator; candidate slack −t²sin²θ.
  - Separate determinant per feature overcounts (Bell frame: 2t + t² vs t).
- **Numerical:** full qutrit adversarial searches at n = 2, 3, 4 with fixed nonzero overlap angles: min AH slack ~1e−14 (tight, no violation). Corrected n = 5 projector: AH slack exactly 740/729.
- **Remaining:** inequality (11), the coupled one-site-cut step with recombination.
- **Structural hint (Claude):** the two-copy space splits into blocks labelled by per-site unordered letter pairs {x_j, y_j}. A block with k differing sites is (C²)^{⊗k}, on which F_j acts as σ_x on qubit j, so L_S|_block = Π_{j∈S}(I − X_j). Recombination = mixing within a block. NR codes are those whose blocks meet the support in a single pair.

## Round 4: the blockwise budget is REFUTED (the block structure itself is confirmed)
- **PROVED:** a block with k differing sites is (C²)^{⊗k}, with M_β = ⊗[(1+t)I − tX_j] − I and (M_β)_{εη} = (1+t)^{k−d}(−t)^d − δ.
- **PROVED FALSE:** |Z_β| ≤ √(e_{0β}e_{1β}) + d_β with Σ_β d_β ≤ tD_UD_V.
  - Family: u₀ = |0ⁿ⟩, u₁ = |0^{n−1}1⟩, v₀ = |1^{n−1}0⟩, v₁ = |1ⁿ⟩, all product vectors.
  - The crossed term sits in the all-differing block, Z = −t(1+t)^{n−1}, while every block has √(e_{0β}e_{1β}) = 0.
  - So the needed Σd_β grows like t(1+t)^{n−1}. AH still holds there, with slack (1−t)[(1+t)^{n−1} − 1].
- **Missing budget:** the global Cauchy–Schwarz gap Γ = √(e₀e₁) − Σ_β√(e_{0β}e_{1β}). Any block proof must transfer diagonal budget between blocks. A possible coupled target is Σd_β ≤ tD_UD_V + Γ.
- **Also checked here:** the crossed-energy Cauchy–Schwarz route (√(e₀₁e₁₀) in place of √(e₀₀e₁₁)) fails on 4.1: 16/9 > 4/3.

## Other agent: one-mismatch theorem (2 Dec)
- **PROVED (all n, any local dimension, 0 < t ≤ 1):** AH holds when u₀ = a⊗p and v₀ = c⊗p, with p a common sitewise product on n−1 sites and a, c arbitrary on one site. Here u₁, v₁ are arbitrary and entangled, and e₀ = t(1 − |⟨a,c⟩|²) can be > 0.
  - Consequence: q_{n,s}(C) ≥ (1−s)ⁿ(‖C‖² − (2s/(1−s))σ₁σ₂) on that class for s ≤ 1/2. So q_{n,1/2} ≥ 2^{−n}(σ₁ − σ₂)² there.
- **Tool:** a Ptolemy inequality for Δ(R,S) = √(TrR·TrS − Tr RS) on PSD matrices. It gives a JOINT pattern budget (Σ_T Δ(R_T,S_T))² ≤ δ₁ + δ_B. This is the first cross-pattern budget-sharing device that works.
- **Quantitative zero-excess geometry (PROVED):** there is a sitewise product p with (1 − |⟨p,u₀⟩|²) + (1 − |⟨p,v₀⟩|²) ≤ 3e₀ at t = 2/3, with the constant independent of n.
- **Refuted:** Ptolemy with the full two-site excess in place of Δ (corners 00, 01, 11, 10: 16/9 > 4/3).
- **Note:** for the plain target this class is already covered (the range contains a product vector). What is new is AH/SV and the s = 1/2 statement on it.
- **Option 1 REFUTED, even including the global gap Γ (lower agent; numbers verified here in bellchk.py).**
  - Frame: u₀ = v₁ = φ⁺, u₁ = v₀ = ψ⁺ at n = 2. Then e₀ = e₁ = 2/3, Γ = 0, z_S = (−1/3, −1/3, −4/9), Σ|z| = 10/9 in one block, which has no matched energy.
  - Blockwise corrections need ≥ 10/9 > 2/3 + Γ. AH holds with slack 2/9.
  - So diagonal energy must move between blocks even when Γ = 0. Any block-based proof needs a genuinely cross-block (Ptolemy-type) mechanism.

## Lifting theorem: orthogonal mismatches (lower agent, 2 Dec)
- **PROVED (conditional on AH_m):** take anchors u₀ = p⊗w and v₀ = q⊗w, with w a common product on B and p, q products on an m-site block A with p_j ⊥ q_j at every site of A. If AH holds at m copies, then AH holds at every n ≥ m with u₁, v₁ ARBITRARY (entangled across the cut).
- **Key tool, the mixed-marginal extension:** e_A = Tr[Ẽ_A(R⊗S)] is bilinear in the marginals R = Tr_B u₁u₁†, S = Tr_B v₁v₁†. On the convex sets with fixed ⟨p|R|p⟩ and ⟨q|S|q⟩, the extreme points have rank one. So pure-state AH on A gives the mixed-marginal inequality (3). This is the first way of handling entanglement across a cut via reduced states.
- **Numerical:** 120 frames per n, n = 2, 3, 4. All steps pass, tight at ~1e−8.
- **CORRECTION (Claude):** SUPER_PROMPT_SV.md wrongly listed "AH holds at n = 1, 2" as proved. Only AH₁ and H₂ (from SV₂) are proved. AH₂ is NUMERICAL only (adversarial min slack ~1e−9). So the m = 2 lifting is CONDITIONAL on AH₂.
- **Next:** (a) prove AH₂, a finite two-qutrit problem, perhaps by the SV₂ technique; (b) drop the orthogonality p_j ⊥ q_j; (c) try the extreme-point mixed-marginal trick for entangled anchors.

## AH₂ overnight agent (agentAH2/RESULTS.md, PROOF.md)
- **PROVED: AH₂(t) is affine in t** after the rank-one/phase reformulation, ℓ_A + ℓ_B + t·ℓ_AB ≥ −2σ₁σ₂ with ℓ_S(C) = Σ_{K⊆S}(−1)^{|K|}‖Tr_K C‖² and C_S = A + λ_S B. So AH₂(0) and AH₂(1) together give all t ∈ [0,1].
- **PROVED: P1, a one-site Ptolemy inequality with an ancilla, in any dimensions.** Equivalently ‖Tr_A C‖² ≤ ‖C‖² + 2D^A_U D^A_V for rank 2. Proof: logical register, compression to d_A = 2, von Neumann, then a Takagi/Uhlmann decomposition for mixed states.
- **PROVED: AH₂(0)** (first order), from P1 at both sites plus Cauchy–Schwarz.
- **Remaining: AH₂(1), the "phased L1":**
  ‖Tr₁C₁‖² + ‖Tr₂C₂‖² + ‖Tr₁C₃‖² + ‖Tr₂C₃‖² ≤ ‖C₁‖² + ‖C₂‖² + ‖C₃‖² + |TrC₃|² + 2σ₁σ₂.
  - It is numerically tight (~1e−9) at d = 2, 2×3, 3, 4. With C₁ = C₂ = C₃ it reduces to the proved L1.
  - AH₂(t) FAILS for t > 1.
  - Stronger (II′), also numerically tight: Σ|ζ| ≤ D^A D^A + D^B D^B + Σ_S √(E^S₀E^S₁).
- **Refuted:**
  - independent phases per sector (u₀ = v₀ = |00⟩, u₁ = v₁ = |11⟩: −10/9);
  - any fixed split of ζ_AB between the sites (needs a cross-site budget, by −1/2);
  - the slice/frame route to P1 for general tensors.

## LIFT agent: general inductive step (agentLIFT/RESULTS.md, PROOF.md)
- **PROVED, Theorem B (orthogonal-site lifting).** Given AH_{n−1} for the slice anchors and H_{n−1}: AH_n holds for all u₁, v₁ whenever the anchors' marginals at some site c have orthogonal supports (⟺ Tr_c(|v₀⟩⟨u₀|) = 0). The anchors can be entangled.
  - Uses an energy lemma, e₁ ≥ (1+t)ε₁ + t(P − Q)². It needs t ≤ 1/√2 and is tight.
- **AMAH (mixed family strengthening):** for a family (u^k, v^k), Σ_k Σ_S|z_S| ≤ t√(Σ‖u₀∧u^k‖²)√(Σ‖v₀∧v^k‖²) + √(e₀·Σ_{k,l}e(u^k,v^l)).
  - PROVED at one site (any dimension).
  - NUMERICAL at n = 2 (tight) and n = 3 (relative slack ≥ 0.08).
- **PROVED, Theorem A (spectator lifting):** AMAH on m-site anchors ⇒ AH_n for (anchor)⊗(common product), with u₁, v₁ arbitrary.
- **PROVED, Theorem C (unconditional, all n):** AH and AMAH hold for anchors (core)⊗(product) with cores of ≤ 3 sites built by the orthogonal-site rule. The core can contain a GHZ on letters {0,1}.
- **Remaining local case:** an "overlap site" where the anchor supports overlap without coinciding: u₀ = a⊗α, v₀ = b⊗β with 0 < |⟨a,b⟩| < 1. The exact inequality is in RESULTS §4. Conjectured route: a hybrid energy lemma, giving AMAH_{n−1} ⇒ AMAH_n.
- **Refuted:** splitting superposed anchors; orthogonal site as two AMAH slices; AH slice-by-slice at a spectator; extreme-point reduction for non-orthogonal anchors; sector-wise splitting at the overlap site (fails by up to 5%).

## PL1 agent: phased L1 (agentPL1/RESULTS.md)
- **Normalisations checked.**
- **NUMERICAL, stronger forms:**
  - GU: arbitrary 2×2 unitaries W_S, holds at d = 2 and 3.
  - GSL: any three rank-2 operators with Λ²C equal up to phase satisfy Σ_S ℓ_S(C_S) ≥ −2σ₁σ₂, at d = 2 and 3.
  - GSL′: the sharper bound −2(D^A_X D^A_Y + D^B_X D^B_Y), at d = 2.
- **PROVED at d = 2:**
  - ℓ_AB(XWY†) = ⟨Nᵀ, N⟩ with N = βW†, β = XᵀJY, J = σ_y⊗σ_y. So ℓ_AB ≥ −2|det β| (exact minimum over unitary W).
  - det β = (A-wedge pairing) + (B-wedge pairing).
  - **Reduction:** P1×_A + P1×_B ⇒ GSL′ ⇒ AH₂(1) and (II′) at d = 2.
- **CONJECTURE P1× (the one missing lemma at d = 2):** ℓ_A(C) ≥ −½‖T_U‖‖T_V‖ + ½|⟨S_U, S_V⟩_det|, and the mirror statement. Min slack ~1e−12; tight at the GSL′ minimisers. It reduces to the proved, concurrence-sharp P1 at X = Y.
- **General d:** compression gives ℓ_AB ≥ −2Σ_J|det N_J|; P1× would need summing over B-site pairs (untested).
- **Refuted:** P1♯ (−0.5), CS2, the 3-tangle bound, flipped and aa-sector P1, and Hermitian SOS certificates (none exist even for AH₁, P1, L1).

## P1X agent: base case AH₂ CLAIMED PROVED at d = 2 and d = 3 (agentP1X/PROOF.md)
- **W2 (stronger than P1×) at d = 2.** Route: GHZ normal form via GL(2)×U(2)×U(2)×GL(2) covariance, Ky Fan/Takagi norm, Cauchy–Schwarz.
- **d = 3.** A Schmidt decomposition of the AB term into planes, a new TWO-POINT LEMMA (complex symmetric 3×3 G, plane ω, V_± with ‖V₊ᵀGV₊‖ + ‖V₋ᵀGV₋‖ ≤ ‖G‖), single-plane P1× at (2,3), then assembly into GSL′ ⇒ AH₂(1). With AH₂(0) and affinity in t, this gives AH₂(t) for all t ∈ [0,1].
- **Caveat (from the agent):** the constants in det β = ¼(⟨T,T⟩ + ⟨S,S⟩) are fixed numerically (residual 5e−28) on top of a structure argument. Needs a symbolic proof.
- **Claude re-ran** verify_chain.py, gsl3_chain.py and twopoint.py: all chain gaps ≥ 0 (min ~1e−15, roundoff level).
- **These are the agent's own checks.** An INDEPENDENT hostile audit is launched (agentAUDIT).

## AUDIT VERDICT (agentAUDIT/AUDIT.md): AH₂ at d = 3 is PROVED for all t ∈ [0,1] (incl. t = 2/3)
- An independent re-implementation from the definitions found no mathematical error.
- The det β constants are now PROVED symbolically (sympy). ‖T‖² = 4(D^A)² and the Lemma 4.1 normal-form identities are also symbolic.
- End-to-end adversarial search (~450 runs): worst ratio 1 + 4e−15, tight only at product frames.
- t = 1 is a sharp endpoint: u₀ = v₀ = |00⟩, u₁ = v₁ = |11⟩ reduces to t² ≤ t.
- **Cosmetic:** Lemma 3.1 should use the homogeneous pencil det(xU₀ + yU₁).
- **To do:** write out the full SV₂/L1 proof (the auditor reconstructed it, closing with remainder ½(δ₁ − δ₂)²).
- **Scope:** n = 2 and local dimension ≤ 3 only.
- **STATUS OF THE ROUTE:**
  - Base case AH₂ (d = 3): PROVED.
  - Inductive step: orthogonal-site (Theorem B) and common-line (Theorem A, needs AMAH) are PROVED. The overlap site is OPEN (agentOVL running). AMAH_m for m ≥ 2 is conjectural.

## OVL agent: overlap site (agentOVL/RESULTS.md, PROOF.md)
- **PROVED, Theorem OVL:** product-at-c anchors u₀ = a⊗α, v₀ = b⊗β with γ = |⟨a,b⟩| and γ² ≤ 1 − t (γ ≤ 1/√3 at t = 2/3). Given AMAH_{n−1} (2-kind families) and H_{n−1}, this gives AMAH_n for all u₁, v₁.
  - Tools: an exact sector formula via the SVD of |b⟩⟨a| − γI, an A-level Plücker identity, and a HYBRID ENERGY LEMMA (sharp; fails at γ = 0.6).
- **NUMERICAL:** for 1/√3 < γ < 1, AH is never violated. The proof chain closes up to γ ≈ 0.9; combined with the joint chain it closes every tested case up to γ = 0.99. No proof.
- **Correction:** O5 was largely a weighting artefact in agentLIFT/t_prodc.py (√(ω_kω_l) instead of ω_kω_l).
- **Refuted:** AMAH with an ℓ¹ D-part (−41%).
- **IMPORTANT GAP, case (E):** the anchor has Schmidt rank ≥ 2 at c with non-orthogonal supports (φ⁺ vs |00⟩, φ⁺ vs φ⁺, GHZ vs |0…0⟩). Local unitaries and Schmidt reduction cannot reduce it to the three proved cases. **Generic anchors are case (E) at EVERY site, so this is the generic core, not an edge case.**
  - The exact sector formula for one-sided (E) is derived. Conjectured route: an OVL chain with an inert-ancilla "matrix-anchor" AMAH.
- (The note in OVL RESULTS that "AH₂ remains open" predates the audit: AH₂ at d = 3 is now PROVED.)

## AMAH2 agent (agentAMAH2/RESULTS.md, PROOF.md)
- AMAH₂ is a CONJECTURE: numerically tight, no violation, for K = 2, 3, 6, 9 and t ∈ {0.3, 2/3, 1}.
- **PROVED:**
  - AMAH₂(t) for t ∈ [0,1] ⟺ the endpoints t = 0 and t = 1.
  - NO inert-ancilla dilation reduces AMAH to AH (cross terms are rank-one and sector-independent).
  - Averaging AH₂ over superpositions reaches at most a 1/√K fraction.
  - Weak AMAH₂ with constant K/m_K (π/2 at K = 2).
  - AMAH₂(0) ⟸ FP1 (family P1). FP1 reduces to 2×2 and a normal form; at p₀ = p₁ it is equivalent to the matrix inequality (MX).
  - Weak FP1 (full wedge D in place of D^A).
  - P1's Wootters roof step is FALSE for families (K = 3 counterexample), so P1's proof does not lift.
- **Remaining:** (MX)/FP1 for AMAH₂(0), and the family phased L1 for AMAH₂(1). K = 3 suffices for the n = 3 step.

## CASEE agent (agentCASEE/RESULTS.md, PROOF.md): case (E) NOT proved
- **PROVED:**
  - general two-sided peeling identities (c-sectors = t(X − Y), with antisymmetrised slice tensors);
  - Route 1 (matrix anchor with inert ancilla) is equivalent to plain AMAH (K-slice Minkowski), so it adds nothing;
  - a Schmidt-rank criterion: case (E) forces rank-2 cross-paired tensors that no AMAH/DMAH/FD instance on n−1 sites has;
  - on the face u₁ = u₀, AH is sector-wise Cauchy–Schwarz;
  - an exact counterexample to the orthogonal/spectator split (ratio → 9/8);
  - **AH₃ is unconditional for anchors with an orthogonal site** (Theorem B + AH₂ + H₂).
- **REFUTED:** nine natural chains (R1–R9), including the adaptive GL(2) decomposition (1.125).
- **NUMERICAL:** case-(E) anchors at n = 2, 3 have relative slack ≥ 5.8%; there is no violation.
- **CONJECTURE:** case (E) cannot be reduced by single-site peeling to product-type hypotheses. It needs either rank-2 cross-paired objects in the induction, or a GLOBAL argument (extend the affine-in-t / GSL′ method, or a dual certificate).

## MX agent (agentMX/PROOF.md, RESULTS.md); proof checks re-run by Claude, all ≥ 0
- **PROVED:** (MX) for all K, via pinching plus a rank-2 trace-norm ≤ √2·Frobenius bound (no convex roof).
- **PROVED:** FP1 for ALL anchors, all d_A, d_B and K, in the strong trace-norm form, via the general normal form U₀ = I, V₀ = Λ and an exact identity verified in sympy. Hence AMAH₂(0) for every d and K.
- **Correction to agentAMAH2:** its √p normal form was not general.
- **PROVED at d = 2:** family P1×, the family AB lemma (Z_AB has rank one), and therefore AMAH₂(1). With affinity, AMAH₂(t) holds for all t ∈ [0,1] at qubit sites, all K.
- **NUMERICAL:** AMAH₂(1) at d = 3 (K = 2, 3, min slack ~0). The two-point construction does not extend to families (ratio 1.044).
- **Open:** AMAH₂(1) at d = 3. It needs a family AB argument, because Ξ gains a Λ²(C^{1+K}) index.

## User's chat: hypercube transfer (morning, 3 Dec)
- **PROVED FALSE:** the absolute-block transfer Σ_β(|z_β| − √(e₀βe₁β)) ≤ tD_UD_V + Γ.
  - Two-mismatch product example (u₀ = |00⟩, v₀ ∝ (2|0⟩−|1⟩)(2|0⟩+|1⟩), u₁ = v₁ ∝ (|0⟩+|1⟩)(|0⟩−|1⟩)): needs 4/5 > √33/10, while AH₂ and H₂ hold.
  - A one-parameter family fails arbitrarily close to zero excess.
- **PROVED:** the signed, sector-coherent block sum (one phase per sector, shared across blocks) is EXACTLY AH_n. It is a reformulation, not a proof.
  - Exact four-index identity for Γ.
- **PROVED FALSE:** the two-site pattern extension of Ptolemy (100/81 > 11/9).
- So block decompositions must keep cross-block cancellations; positive-part or absolute block bounds are dead.

## AMAH3d agent: AMAH₂ CLAIMED PROVED for all d, all K, all t ∈ [0,1] (agentAMAH3d/PROOF.md)
- The Schmidt obstruction is bypassed: the AB term is bounded over ALL plane-pair blocks by the per-block d = 2 argument, and a new lemma pays every block's correction at once.
- **Theorem 1 (FS):** a family P1× at (2, d_B) with a correction covering every B-plane: ‖Z_A‖₁ + ¼‖𝕄̂‖₁ ≤ D^A D^A + √(E₀E₁).
  - Uses the normal form U₀ = [I 0], V₀ = [Λ 0], the receiver basis g_c = εᵀf_c, a new D-cost identity, and an orthogonal energy-slot identity.
- **Theorem 2:** the strong split form Σ_S‖Z_S‖₁ ≤ D^AD^A + D^BD^B + Σ_S√(E^S₀E^S₁) ≤ D_UD_V + √(e₀E₁), all d_A, d_B, K.
- **Corollary:** AMAH₂(t), all t ∈ [0,1], all d, all K. K = 1 gives AH₂ for ALL d (previously only d ≤ 3).
- **Claude re-ran** lemmas_check.py, fs_proof_check.py and amah3_check.py: every gap ≥ 0 (roundoff ≥ −2e−13), identities exact.
- **Consequences, if the audit passes:**
  - Theorem A becomes unconditional for anchors (arbitrary 2-site core)⊗(common product), at every n.
  - Theorems B and OVL with AMAH₂ give AMAH₃ for anchors with an orthogonal / common-line / small-overlap site.
  - The generic case (E) remains open.
- Independent audit launched: agentAUDIT2.

## Super agent (global prompt): CGSL, a signed-concurrence reformulation (3 Dec)
- **PROVED:** ℓ_S(C) = ⟨vec M|P_S^Γ|vec M⟩ with P_S = (U⊗V)†L_S(U⊗V) (4×4, PSD), for C = UMV†.
- **PROVED lemma:** inf_{|det M| = 1}⟨vec M|P^Γ|vec M⟩ = g(P) := r₂ + r₃ + r₄ − r₁ (signed Wootters concurrence). **VERIFIED here** (agentCGSL/lemma_check.py, 8 random P, exact to 6 digits).
- **CONJECTURE CGSL_n:** Σ_{S≠∅} t^{|S|−1} g(P_S) ≥ −2.
  - CGSL ⇒ AH ⇒ SV (proved). It is stronger than AH (independent M per sector).
  - At n = 2 it follows from GSL (P1X Theorem 2, AH₂(0) via P1).
  - NUMERICAL: tight with no violation at n = 3 (qubits, qutrits) and n = 4 (qubits). Equality is attained on the product equality, GHZ, Bell, GSCI and recombination families.
- **PROVED, Bernstein interpolation:** the profiles G_m = (n/m)E_{|K|=m}Σ_{∅≠S⊆K} g(P_S) ≥ −2 for all m imply CGSL for all t ∈ [0,1].
- **PROVED:** the wedge parity accounting D² = Σ_{|T| odd} d(T)², while Σ_i(D^i)² = Σ|T|d(T)², so a naive n-site P1× overcounts.
- **REFUTED:** parity-pattern matching (slack √3/2 − 1); the coarse-parity ancilla bound (slack tb(1/2 − t)).
- **PROVED:** CGSL/AH for all n when the supports are orthogonal on all but one site (saturated by the recombination family).
- Forwarded to the running AH3 agent.
- **Claude: g is concave and homogeneous** (an infimum of linear functionals), hence SUPERADDITIVE: g(P+Q) ≥ g(P) + g(Q) (verified 400/400). So Σ_S g(P_S) ≤ g(Σ_S P_S), and the "single compression of Ẽ" shortcut runs the wrong way. A CGSL proof must use correlations between the P_S directly.

## AUDIT2 VERDICT (agentAUDIT2/AUDIT.md): AMAH₂(t) is PROVED for all t ∈ [0,1], all d_A, d_B ≥ 2 and all K (trace-norm form)
- No mathematical error found.
- The (N4) sign split, Lemma 1.3, agentMX Lemma 2.3 and μ = (τ+σ)/4 are now proved symbolically.
- The dependencies (affinity in t; AMAH₂(0)) are confirmed. Adversarial searches give max ratio ≤ 1 + 1e−15.
- **K = 1 gives AH₂ for ALL local dimensions.**
- It fits Theorem A exactly. Remaining gaps are presentation only.
- **Consequences, now unconditional:**
  - Theorem A with m = 2: AH_n for anchors (arbitrary 2-site core)⊗(common product), all n.
  - Theorems B and OVL with AMAH₂: the n = 3 step for anchors with an orthogonal / common-line / small-overlap site.
- **Open:** case (E) / CGSL for generic anchors.

## AH3 agent (agentAH3/RESULTS.md, PROOF.md): AH₃ NOT proved; the method does not reach t = 1
- **PROVED:**
  - AH₃(t)/t is quadratic in t with an indefinite t² coefficient. The minimal vertex set is the truncations T₁, T₂, T₃, i.e. the Bernstein G₁, G₂, G₃.
  - Weight formula: ℓ_S(C) = Σ_R (1−d)^{|S∖R|}‖C_R‖².
  - Top-sector bound at d = 2 for all n.
  - Twirled Ptolemy holds for single-site patterns only.
- **Exact families:**
  - F1 (u_k = |k⟩⊗φ_BC, v_k = |k⟩⊗b): AH₃(1) is TIGHT, and every component-wise budget fails for t > √3/2. **The P1/P1×/GSL template cannot prove G₃ = CGSL₃(1).**
  - F2: single-site P1 ratio is 4/3.
  - F3: forces c ≥ −3.
- **NUMERICAL:**
  - At t = 2/3, sitewise budgets work, even without a D^{ABC} term.
  - G₁ holds in the sharp form FO♯: Σ_j δ_j ≤ Σ_j D^jD^j − 3D^{ABC}D^{ABC}. Here −3 is sharp.
  - G₂ holds with sitewise budgets (weaker evidence).
  - G₃ holds only with the full D_UD_V.
  - Two-site version holds; one-site fails.
- **Key reduction:** FO♯ in the u = v, no-phase case ⟺ the **4-qubit monogamy inequality Σ_{j∈{A,B,C}} ‖T_{jL}‖² ≤ 3** for pure states (T_{jL} = 2-qubit correlation matrix with the logical qubit L). Numerically max = 3. Possibly KNOWN in the literature (correlation-complementarity / Bell-monogamy).
- **Recommended:** skip Bernstein (it needs G₃). Prove G₁/FO♯ multi-site (via monogamy), then attack CGSL₃(2/3) directly.
- **Literature (Haiku):** the star inequality is NOT published. Markiewicz–Laskowski–Paterek–Żukowski (PRA 87, 034301) prove the TRIANGLE version via anticommuting families.
- **PROVED HERE (Claude, agentCGSL/star.py): star monogamy Σ_{j∈{A,B,C}} ‖T_{jL}‖² ≤ 3 for EVERY 4-qubit state (pure or mixed).**
  - Proof: the 27 observables σ_a^L σ_b^j split into 3 families F_k = {σ_a^L σ_b^{site(a+k mod 3)} : b = x,y,z}, a Latin square.
  - In each family the 9 operators pairwise anticommute: same a means a different Pauli on the same site; different a means anticommuting on L and acting on different sites.
  - So (Σc_iO_i)² = ‖c‖²I, giving Σ⟨O_i⟩² ≤ 1 per family. Sum the three families.
  - It generalises to Σ_{j=1}^m ‖T_{jL}‖² ≤ m for m ≥ 3 (Latin rectangle).
  - This proves the u = v, no-phase case of FO♯ (G₁ at n = 3), via the agentAH3 equivalence.

## CG3 agent (agentCG3/RESULTS.md, PROOF.md): CGSL₃ NOT proved, but major structure
- **PROVED: G₁ at d = 2 for EVERY n (any frames):** Σ_j g(P_j) ≥ −½√(ΣC(ρ_jL)²)√(ΣC(σ_jL)²) ≥ −2D_UD_V.
  - Per-sector: g(P_j) ≥ −½C(ρ_jL)C(σ_jL), with the exact Wootters roof.
  - Monogamy: Osborne–Verstraete CKW (PRL 96, 220503), Σ_jC(ρ_jL)² ≤ 4 det ρ_L = 4D².
  - **So the first-order part of CGSL IS entanglement monogamy of the logical qubit.**
- **PROVED: at d = 2, n = 3, CGSL₃(t) ∀t ⟺ G₁ and G₃.** The top sector has rank one, so g ≤ 0 and F is concave in t. Qubit CGSL₃ = G₃ exactly.
- **PROVED reformulation:** g(P_S) = 2^{|S|}(‖τ_S‖₁ − 2‖τ_S‖_op), with τ_S complex symmetric. The chain S → S∪j is a compression, so singular values interlace. CGSL is a multi-site entanglement-swapping inequality.
- **CONJECTURE (d = 3), "compressed CKW":** Σ_jΣ_{planes π}C(ρ^π_jL)² ≤ 4det ρ_L. Exact at n = 1; numerically max 0.99998 (n = 2) and 0.99999997 (n = 3). It would give G₁ at d = 3 for all n.
- **NUMERICAL:** all G_k and t ∈ {0.5, 2/3, 0.8} are tight with no violation (n = 3 for d = 2, 3; n = 4 for d = 2).
- **REFUTED:** submodularity (c ≤ −2.83); negative-only sector bounds plus monogamy for G₂/G₃ (F1: −4 vs −1); pair uniform monogamy (numerically); CKW with a 4-tangle term (ratio 2). **G₂/G₃ need the positive ‖τ‖₁ parts.**

## CCKW agent (agentCCKW/RESULTS.md, PROOF.md)
- **PROVED:** compressed CKW at n = 2, exactly, for any local dimensions (antisymmetric-part bookkeeping).
- **PROVED:** compressed CKW for all n up to a factor 4/3 (generally 2(d−1)/d), via:
  - OV recast as a steering variance;
  - a new branching inequality with weights Trσ/Trσ_o;
  - plane filters.
  - Corollary: G₁ at d = 3 for all n, but with −(8/3)D_UD_V instead of −2.
- **Literature:** cCKW for a qubit is Ou–Fan–Fei "Corollary 3" (arXiv:0711.2865, PRA 78, 012311); only the tripartite case is proved there.
- **Remaining one-step lemma (⋆), finite 2⊗3:** Σ_π C(ρ^π)² ≤ 4det ρ_L − τ_roof(ρ_LC) for every state on C²⊗C³. Numerically max 0.9999. Two-outcome projective measurements on B seem to suffice. (⋆) ⇒ cCKW for all n ⇒ G₁ = −2 at d = 3.
- **Refuted:** the λ₁ replacement; (λ₁² − Σλ²)₊; summed per-plane OV; isometric reduction to qubits; the Theorem-A split for n ≥ 3.

## G3Q agent (agentG3Q/RESULTS.md, PROOF.md): qubit G₃ NOT proved
- **PROVED:**
  - Homogeneous form: G₃ ⟺ Σ_{S⊆[3]} g(P_S) ≥ 0, with g(P_∅) = 2D_UD_V.
  - Pauli form: g(P_S) = 2^{|S|−3}(‖T_S‖₁ − 2‖T_S‖).
  - Reduction-map form: g(P_S) = inf_{|det A|=1} Tr[ρ^A(𝓡^{⊗S}⊗id)σ]. With ONE shared A the sum is CP and G₃ is trivial, so all the content is the per-sector choice of A.
  - Mixed-state extension of CGSL for any n, d. CGSL₂ with an ancilla holds.
  - g(P₁₂₃) = −2|det(Uᵀε^{⊗3}V)|.
  - A duality certificate criterion.
- **CONJECTURE G₃-Lin (strong, linearised):** F(Ψ) = Σ_S 2^{|S|}(‖Ψ|_{W_S}‖₁ − 2‖Ψ|_{W_S}‖) ≥ 0 for EVERY Ψ ∈ Λ²H⊗Λ²H. G₃ is the case Ψ = ω_U⊗ω_V.
  - Numerically ≥ 0 at n = 3, with exact zeros at non-product Ψ at n = 2.
  - It fails without antisymmetry (−24).
  - Route: explicit dual certificates Z_S, starting at n = 2.
- **Refuted:** Pauli-diagonal relaxation (−2.82); pattern-block pinching (−4.48); the merge inequality (−4); termwise pairing.

## STAR agent (agentSTAR/RESULTS.md, PROOF.md): (⋆) proved except the "frustrated triangle"
- **PROVED:**
  - Exact identity T = F_B + F_C.
  - (⋆) for rank σ ≤ 2.
  - (⋆) for σ supported on L⊗F with dim F = 2; this is tight on a non-aligned family.
  - Lemma K (filter branches see h(n) = C(σ_{n⊥})²).
  - **Forest theorem (any d):** Σ_{π∈forest}C_π² ≤ V. So (⋆) holds whenever some plane has C_π = 0, and in general ΣC² ≤ min{(4/3)V, V + min_πC_π²}.
  - Shift reduction: WLOG σ is singular.
- **OPEN:** singular σ of rank 3–5 with ALL THREE plane compressions entangled (the frustrated triangle).
- **REFUTED:**
  - "two-outcome measurements suffice" (gap 5.6e−4);
  - branch-wise OV with optimised diagonal weights;
  - coordinate-plane POVMs (any proof must use non-basis directions).
- **NUMERICAL:** near-pure adversarial normalised gap min +0.0043. Conjecture (Q): Σ_k w_k h(e_k) ≤ V for every rank-1 POVM.

## TRI agent (agentTRI/RESULTS.md, PROOF.md): frustrated triangle NOT closed
- **PROVED:**
  - Lemma T: h(n) comes from a pencil τ(n) = Σ n_j M_j that is linear in n.
  - Lemma FC (frame CAF bound): Σw h ≤ C_roof(σ)², giving the chain (OV3): C_roof² ≤ V ⇒ (Q) ⇒ (⋆). (OV3) is Osborne–Verstraete with a qutrit B.
  - (OV3) for rank ≤ 2.
  - A rank-3 normal form, with (⋆) when the b_i are orthonormal.
- **NUMERICAL:** (P3*) sup_n[h(n)/(1−p(n)) + V₂(n)] ≥ Σ_c h(e_c) is V-free and implies (⋆). It holds on all tests (min margin +7.8e−5·T). (OV3) holds but is nearly tight near pure states.
- **REFUTED:** superadditivity of √V (rigorous); the rotated forest bound; embedding into qubits; fixed bases; P3 without V₂; axis-restricted P3*.
- **Assessment (Claude):** this sub-branch only feeds the qutrit FIRST-ORDER piece G₁. That piece is needed but not sufficient, so it is deprioritised in favour of the core (G₂/G₃ or direct t = 2/3).

## LIN agent (agentLIN/RESULTS.md, PROOF.md): G₃-Lin NOT proved
- **PROVED:**
  - Magic-basis form: every sector is a principal submatrix; the n = 2 structure F₂ = f(T) + 2f(P) + 2f(Q) − 4|c|.
  - ‖Ψ‖₁ ≥ 4‖Ψ‖ on Λ²⊗Λ² (explicit certificate).
  - The top-point inequality for all n (closed-form certificate h = (−1, ⅓, ⅓, ⅓)^{⊗n}).
  - Diagonal G₂-Lin (exact rational LP certificates, all 256 point choices).
- **REFUTED:** operator-norm-only for S ≠ ∅ (4 < 7); a common-Z certificate (−0.46).
- **NUMERICAL:** G₂-Lin min ~1e−8; G₃-Lin min +1.5e−5; diagonal G_n-Lin holds for n ≤ 5.
- **Assessment:** certificates are forced to be polar(T_S) across a ~40-dimensional tight family, so no simple closed form is likely. This route is expensive.
- **CONJECTURE:** the mixed statement N(T) ≥ 2‖T‖ + 2(3ⁿ−1)|T_{0ⁿ}|.

## T23 agent (agentT23/RESULTS.md, PROOF.md): direct t = 2/3 route
- **NUMERICAL:**
  - At n = 3 the sitewise budget holds up to t* = 3/4 EXACTLY (d = 2, 3), with binding family F4: u_k = |k⟩Φ⁺, v_k = |k⟩Φ⁻.
  - At t = 2/3 the budget can be B_site − ⅓B₃ (sharp).
  - Sharp line c(t) = 4t − 3 at d = 2.
- **PROVED:**
  - Prop 1: one-site core ⊗ arbitrary spectator, t ≤ 3/4, n ≤ 5.
  - Prop 2: two-site core ⊗ spectator at n = 3. With Prop 1, this covers every frame that is a product across a common cut. The open case is again case (E).
  - Lemma 3 (d = 2): CGSL₃(2/3) reduces to four corner statements (FO♯, pair, triple, flat), all numerical.
  - **Lemma 4 (d = 2): FO♯ depends only on the three two-qubit marginals ρ_jL**, via closed Bloch forms for D^j and D^{ABC}. The u = v case follows from star monogamy.
  - **Prop 5 (exact refutation): sitewise budgets FAIL at t = 2/3 for every n ≥ 9** (GHZ_n: F = −2t^{n−1} vs budget n·2^{1−n}). There is no general-n sitewise proof.
- **Candidate for general n:** the t-weighted component budget Σ_K t^{|K|−1}D^KD^K. It passes GHZ_n for all n; untested beyond n = 3.

## FOS agent (agentFOS/RESULTS.md, PROOF.md): FO♯ proved for locally unbiased frames
- **PROVED:**
  - Lorentz form of g_j.
  - Basis form: CGSL at first order = SEP with independent bases per site.
  - **Theorem A: FO♯ (full CGSL form) for all frames with a_j = a′_j = 0.** This includes GHZ, F2, F4, F4ψ. It uses the star inequality and a reverse Cauchy–Schwarz in 1+1 dimensions.
  - General identity: excess = Σ_jΔ_j + S with S ≥ 0.
  - Prop B: FO♯(U,U) ⇒ the refined star inequality RS: Σ_j[τ_j + ¼(C^j₀ − C^j₁)²] ≤ 3. The converse holds modulo a numerical fact.
- **NUMERICAL:** general FO♯ min excess −3e−15, tight on all binding families.
- **Refuted shortcuts:** first-order bound on local-Bloch terms; per-site split; (τ, |a|)-only scalar bounds.
- **NEXT:** prove RS, a single-state 4-qubit monogamy, then its bilinear form.

## TWB agent (agentTWB/RESULTS.md, PROOF.md): t-weighted component budget
- **Statement:** Σ_S t^{|S|−1}g(P_S) ≥ −2B_t, with B_t = Σ_{K odd} t^{|K|−1}D^K_UD^K_V ≤ D_UD_V. It implies CGSL and AH.
- **NUMERICAL at t = 2/3:** holds for n = 3–6 (adversarial max excess ≤ ~0), and for structured families up to n = 10. The only tight frames are one-site frames and the new W-core u = v = (|0ⁿ⟩, |W_n⟩).
- **PROVED: GHZ_n passes for all n and t.**
- **PROVED: the threshold.** F1-W (u_k = |k⟩W_m, v_k = |k⟩|0^m⟩) has excess t − √((m+1)/(2m)). So every component-diagonal budget fails for t > √(n/(2(n−1))) → 1/√2.
  - t = 3/4 fails from n = 10.
  - **t = 2/3 < 1/√2 survives for all n** (excess → −0.040).
- **PROVED: spectator reduction.** On product-cut frames the statement ⟺ core statement + the two-state spectator lemma SL_t: (1−t)e/t ≥ 1 − Σ_E t^{|E|}√(s_Es′_E).
  - SL_t is proved for t ≤ ½ (any m, d) and for t ≤ ¾ with m ≤ 4d/(d−1).
  - Hence at t = 2/3 it holds for (core ≤ 2 sites)⊗(spectator ≤ 8 qubits).
- **CONJECTURE:** SL_t for all m ⟺ t ≤ 1/√2. Supported for m ≤ 5 and Dicke spectators to m = 64. Proving it would settle the product-cut case at t = 2/3 for every n.
- **REFUTED:** per-component additive split (GHZ₃ −9.2).
- **Open:** case (E) again; plus SL_t for m > 8.

## RS agent (agentRS/PROOF.md): REFINED STAR INEQUALITY PROVED (checks re-run by Claude: sympy identity exact; all slacks ≥ 0)
- **Proof:**
  - per-site fidelity identity τ_j + ¼(C₊ − C₋)² = m_j + 1 − F(θρ⁺, ρ⁻);
  - data processing to remove the basis;
  - the Wootters form ‖τ̂_j‖₁²;
  - a split into Frobenius + 2e₂ (second compound);
  - **a NEW 4-qubit invariant identity Σ_{j∈ABC} e₂(Y_j) = ¾H², H = ψᵀσ_y^{⊗4}ψ** (sympy-exact).
- **Stronger, basis-free form QI:** Σ_jF(ρ_jL, ρ̃_jL) ≥ 1 + 2|H|². Tight on GHZ, onesite, F2, W/flip.
- **Corollaries:** FO♯(U,U) given (D1) (still numerical). Closed form g_j(U,U) = 2F − 4Tr(ρρ̃).
- **Open:** FO♯ for u ≠ v. The identity needs four equal copies; with copies (U,V,U,V) a polarised version is needed. GEOM per-site conjecture holds numerically; summing it fails (−0.498).

## SLT agent (agentSLT/PROOF.md): SPECTATOR LEMMA SL_t PROVED FOR ALL m, d at t ≤ 1/√2 (checks re-run by Claude: chk_proof.py all steps ≤ 1e−15; proof read line by line)
- **Theorem 1 (PROVED):** for all unit φ, χ ∈ (C^d)^{⊗m}, t ∈ (0, 1/√2]: (1−t)e/t ≥ 1 − √(s_∅s′_∅) ≥ 1 − B_spec.
  With F1-W (TWB) this gives **SL_t for every m ⟺ t ≤ 1/√2** (TWB conjecture settled).
- **Proof:** X = |T| under the cross-pattern law q_T = ⟨φχ|Π_T|φχ⟩.
  - e = Eλ^X − 1 (λ = 1+2t);
  - P(X odd) = (1 − |⟨φ|χ⟩|²)/2 ≤ ½ (Σ(−1)^{|T|}Π_T = F_[m]);
  - EX = ½Σc_j;
  - √(s_∅s′_∅) ≥ max(p₀, √(1−EX)) (TWB Thm B; purity bound + |E| ≥ 2 for self-patterns + HS Cauchy–Schwarz).
  - Then the one-variable **Lemma R**: κ(Eλ^X − 1) ≥ 1 − max(p₀, √((1−μ)₊)) for every law with P(odd) ≤ ½ — linear minorant h_k ≥ h₁ + D(k−1), reduce to (s, μ) with μ ≥ max(s, 2s−½), two concavity/endpoint checks, both ⟺ t ≤ 1/√2. Tight at law (½,½,0) = W_m limit.
- **Corollary 2 (PROVED):** at t = 2/3 and every n, CGSL_tw and AH_tw hold on every frame that is a product across a common cut, whenever the core satisfies them (one-site core any d; two-site core d = 2, 3; GHZ cores; iterates). The ≤ 8-qubit spectator cap of TWB Cor D is removed.
- **Remaining open: case (E)** (frames entangled across every cut).
- Side: e(φ,χ) ≥ θ[e(φ,φ)+e(χ,χ)] REFUTED for every θ > 0 (Bell^{⊗k} vs orthogonal Bell^{⊗k}).

## POL agent (agentPOL/PROOF.md): FO♯ at u = v now UNCONDITIONAL; u ≠ v reduced to one inequality (checks re-run by Claude: chk_D1, chk_mid, chk_inv, chk_bellpair reproduce exactly; Thm 1 and MID read line by line)
- **Theorem 1 (PROVED):** g_j(U,U) = 2F(ρ_jL, ρ̃_jL) − 4Tr(ρ_jLρ̃_jL) for every frame. Proof: SL(2)×SL(2) invariance → Bell-diagonal normal form (Verstraete) → Klein-group LP over x_m = |a_m|² with det-1 constraints, min at A = I → usc + density. Gives (D1) and RS's attainment remark.
- **Corollary 1 (PROVED):** FO♯(U,U) for all 3-qubit frames (with RS's QI); exc(U,U) = 2·(QI slack).
- **Theorem 2 MID (PROVED):** g_j(U,V) ≥ ½[g_j(U,U)+g_j(V,V)], from the exact split identity (S) (polar C = WQ, polarisation of −4Tr(XY)).
- **Cor 2a:** exc(U,V) = Σβ_j + ½[exc(U,U)+exc(V,V)] − R(U,V), β_j ≥ 0, R = Σ(D^j_U−D^j_V)² − 3(X_U−X_V)² depends only on t-profiles.
- **Cor 2b (PROVED):** FO♯(U,V) whenever t_j(U) = t_j(V) ∀j (all LU-related pairs, F4, F4ψ, Bell). Cor 2c: whenever R ≤ sum of the two QI slacks.
- **Prop 3 (PROVED, sympy):** polarised 4-qubit identities, e.g. Σ_jTr(Y_U^jY_V^j) = ½H_UH_V − 4det N.
- **REFUTED:** MIDX (U = (|000⟩,|011⟩), V = (|000⟩,|101⟩): exc(UV) = 1 < 2); DIST; local per-site lemmas; summed GEOM in D-form; bilinear e₂ chain.
- **Open (FO♯ u ≠ v):** Σβ_j + ½[exc(U,U)+exc(V,V)] ≥ R(U,V).

## SHD agent (agentSHD/PROOF.md): Hermitian rank-2 C — Theorem P (product vector in range) PROVED for all n; PSD case reduced to MON (checks re-run by Claude: chk.py reproduces chk.out exactly; §1–4 read line by line)
- **Pattern form (PROVED):** (5/3)^n[q_n(C) − (3/5)^n(α²+β²−(4/3)αβ)] = Φ_{c1}(C) := Σ_T c1(|T|)p_T, c1(k) = (−1)^k(λ^k−1) + 2t[k odd] (λ = 7/3, t = 2/3). So SV_n for PSD C ⟺ Φ_{c1} ≥ 0 (T1). Hermitian indefinite: SV_n ⟺ Φ_{c3} ≥ 0 (T3). TWB Prop F = Φ_{c2} ≥ 0 (T2) ⇒ T1.
- **Thinning lemma (PROVED):** for a product π and any w, Φ_c(ππ†, ww†) = Σ_x|w_x|² g_c(#excited(x)) with g1 = t + (−t)^m ≥ 0, g2 ≥ 0, g3 = (−t)^m − t ≤ 0.
- **Theorem P (PROVED, all n, d, t ∈ [0,1]):** if range(C) of a Hermitian rank-2 C contains a product vector, then SV_n holds (PSD: T1 and T2; indefinite: T3). Rank-drop C = γππ† ± ww†. Covers GHZ±, W-core, |0ⁿ⟩ ± W (entangled across every cut). All numerically extremal frames lie in this class. Also Φ_{c1,c2} ≥ 0 on all separable operators (any rank).
- **Theorem Sp (PROVED):** C = C_c⊗φφ† ⇒ Φ(C) ≥ E[λ^M]Φ(C_c) (T1 all t ≤ 1, T2 t ≤ √3/2, T3).
- **Reduction (PROVED, any d):** averaging over a random site + 2-design basis: Φ1_n(C) − EΣ_aΦ1_{n−1}(⟨a|C|a⟩_j) = Σ_T c1(|T|)((d−1)n + 2|T|)/((d+1)n) p_T. Hence **T1_{n−1} ∧ MON_{n,d} ⇒ T1_n**, MON_{n,d}: Σ_T c1(|T|)((d−1)n+2|T|)p_T ≥ 0. MON_{3,2} = star inequality (proved).
- **NUMERICAL:** no violation of T1/T2/T3 (d = 2, n ≤ 7; d = 3, n ≤ 4); worst ratio = GHZ_m⊗product closed form (< 1). MON holds numerically d = 2 n ≤ 7, d = 3 n = 3, 4.
- **REFUTED:** rank 3 (I₃/3⊗Φ₃: T1 = −40/243); down-monogamy ([[5,1,3]]: −5/64); up-neighbour; fixed-site induction step (Φ⁺⊗I/2: −5/27); MON route for T2 (GHZ₃⊗|0⟩: −5/18); weight-enumerator LP relaxations (−0.370).
- **Open:** T1 for all n ⟸ MON_{n,d}; T2 on 2-planes with no product vector and no spectator (case (E)).

## OVR agent (agentOVR/PROOF.md): COMMON-PRODUCT-ANCHOR THEOREM for all n; operator-valued Lemma R splits REFUTED (checks re-run by Claude: 5 chk_*.py reproduce exactly; Lemma 1 and Theorem 1 read line by line)
- **Reformulation (PROVED):** Q_T = (U⊗V)†Π_T(U⊗V) is a 4×4 POVM; Σ(−1)^{|T|}Q_T = (O⊗O†)SWAP, O_kl = ⟨u_k|v_l⟩; AH_tw ⟺ g(Σ_T(λ^{|T|}−1)Q_T) ≥ −2tB_t. Basis form g(A) = 2 min_bases(√(ab) − |z|).
- **Lemma 1 (PROVED):** P ⪰ 0, P|00⟩ = 0 ⇒ g(P) = −2|P_{01,10}| exactly.
- **Theorem 1 (PROVED, all n, d, t ∈ (0,1]):** if span U ∩ span V contains a product vector, CGSL_tw(t) and AH_tw(t) hold, with closed forms g(P_S) = −2|Σ_{supp x=S} d̄_xc_x|, g(A) = −2|Σ_x d̄_xc_x(−t)^{|x|}|; budget via Cauchy–Schwarz + (1+t)^k − (1−t)^k ≥ (2t)^k. Equality manifold: single-excitation anchored frames with parallel site amplitudes (⊇ W-core, one-site). Every frame found tight at t = 2/3 is now covered by a proof (anchored: here; F1-W: SLT). Generalises the zero-excess boundary; contains SHD Theorem P (U = V).
- **Corollary 2 (PROVED):** anchored core of any size ⊗ any spectator pair, t ≤ 1/√2.
- **REFUTED:** level/parity/tail splits (GHZ_n, exponential closed forms); linear-minorant Loewner split (GHZ₃ excess +1/4; remainder fails own budget, recombination +7/9); Schur split; Π_∅^C⊗Â split. Reason: GHZ's (−2t)ⁿ cancellation runs across levels.
- **NUMERICAL reductions:** K1 class chain; orthogonal-site class ⟺ four-state inequality (O1) (m = 2..6); half-spectator frames ⟸ three-state SL_t (S1): |⟨χ₀|χ₁⟩| ≤ B_ν + κ√(e(φ,χ₀)e(φ,χ₁)) (m ≤ 6). Reducing (S1) to purities REFUTED (m = 4, gap +0.032, cx_S30_m4.npy).
- **Pairing obstruction:** Lemma R + CS controls the cross entry only against the same pair's energies; AH needs the complementary pair (u₀v₀, u₁v₁).
- **Remaining gap (energy-floor transfer):** |⟨u₀v₁|Â|u₁v₀⟩| ≤ tB_t + √(⟨u₀v₀|Â|u₀v₀⟩⟨u₁v₁|Â|u₁v₁⟩) for frames with no common product vector and no common product cut. Smallest instances: (S1), then (O1), then K1.

## MON agent (agentMON/PROOF.md): PSD rank-2 case NOT closed; gap = MON on planes with no product vector (checks re-run by Claude: chk, thinmon, ghzratio, lpref reproduce exactly)
- **PROVED (all n, d):** Theorem P_MON (product vector in range ⇒ MON ≥ 0; thinning weights g_w(m) = (d−1)n(t+(−t)^m) + m(t − λ(−t)^{m−1}) ≥ 0).
- **PROVED:** one-site block identity Φ1_n(C) = Σ_aΦ1(C_aa) − tΣ_{a≠c}B(C_aa,C_cc) + (1+t)Σ_{a≠c}B(C_ac,C_ca) + 4t(1+t)p_{j|rest}; the obstruction is −tΣB(C_aa,C_cc).
- **PROVED (qubit site):** p_T(gCg†) = |det g|²p_T(C) for T ∋ j; along the diagonal SLOCC orbit Φ1 = (αy² + γy + β)/y; T1_n ⟺ GM step Φ1(C) ≥ (√Φ1(C₀₀) − √Φ1(C₁₁))². No fixed-site fixed-basis step is weaker than T1 itself.
- **PROVED:** Haar-compression transfer: E p_T(QCQ) = κ_a^{|T|}κ_s^{n−|T|}p_T(C) (κ_a = 2/(d(d−1)), κ_s = 6/(d(d+1))) — qubit pattern inequalities transfer to qudits damped by ((d+1)/(3(d−1)))^{|T|}.
- **n = 3:** T1_3 = (40/9)(P₂ − (7/3)P₃); STAR_d ⇒ T1_3, MON_3. Weak qudit star P₂ ≥ ((d+1)/(d−1))P₃ PROVED; qutrits need 7/3, have 2.
- **NUMERICAL:** MON d = 2 n ≤ 9, d = 3 n ≤ 5; max ratio always = GHZ±_m⊗product value, → 1 as n grows (0.99996 at n = 20) — a proof must be asymptotically sharp on GHZ planes. Conjecture M (operator star) holds d = 2, 3.
- **REFUTED:** indefinite C (X = |000⟩⟨000| − |011⟩⟨011|: Φ1 = −20/9); rank 3; PPT-type certificate for M; Pauli-uncertainty + purity/shadow LP at n = 4 (certified A*, −35/162).
- **Gap:** MON_{n,d} for rank-2 PSD planes with no product vector (n ≥ 4 at d = 2, n ≥ 3 at d ≥ 3).

## S1 agent (agentS1/PROOF.md): THREE-STATE SPECTATOR LEMMA (S1) PROVED for all m, d, t ≤ 1/√2; Theorem 4 (one-sided product, one-site core) PROVED for all n (checks re-run by Claude: chk_s1, chk_ah1 reproduce exactly; Thms 2, 3, 4 read line by line)
- **Theorem 2 (S1⁺):** |o| ≤ √(s_∅ν_∅) + (κ/2)(√(e₀e₁) + Re ŵ) ≤ B_ν + κ√(e₀e₁). Proof: polarise 4αβΠ_∅(χ₀⊗χ₁) = Π_∅(ψ₊ψ₊) − Π_∅(ψ₋ψ₋) (Π_∅F = Π_∅); triangle; SLT (ST_t form) ONCE on (φ, ψ₊) — exact quadratic energy keeps linear growth; AM–GM in α/β. Sharp at t = 1/√2 (F1-W).
- **Cor 2.1:** AH_tw on all half-spectator frames, all n.
- **Theorem 4 (PROVED, all n, d, t ≤ 1/√2):** U = (a₀⊗φ, a₁⊗φ) (one-site core c, any spectator φ), V ARBITRARY orthonormal frame (entangled across c|R in any way, using all d levels). g(A) ≥ −2t√(σ^U_{c}σ^V_{c}) ≥ −2tB_t. Proof: exact M-form expansion, AM–GM, Theorem 2 on (η₀₀, η₁₁), Π_∅(η₀₀η₁₁ − η₀₁η₁₀) = conj(det M)Π_∅D. Same with U ↔ V.
- **Theorem 3:** pairing-averaged four-state bound (not (O1)).
- **REFUTED:** linearised S1 (+0.20), linear-gain (+1.6e−4), (Kb) (+0.031).
- **Remaining gap:** (O1) on orthogonal-site frames with φ₀ ≠ φ₁ AND χ₀ ≠ χ₁: t|⟨φ₀χ₁|G|φ₁χ₀⟩| ≤ tB_t + √(e(φ₀,χ₀)e(φ₁,χ₁)). Obstruction (Remark 3.1): product superpositions always produce both pairings → only the pairing average.

## EXT agent (agentEXT/PROOF.md): minimiser-structure route — reduction PROVED, strong form REFUTED (checks re-run by Claude: chk_ext reproduces exactly)
- **Theorem R (PROVED, all n ≥ 3, all d):** with r(U) = −Q/√(SS′) (T1 ⟺ r ≤ 1), r is singular only when u₀ or u₁ is product; limsup there ≤ t = 2/3 (sharp: one-site-core⊗spectator); sup r ≥ 7/9 (GHZ₃⊗0), so the max is at an interior critical point. Hence **T1_n ⟸ T1_{<n} ∧ GM_n**, GM_n: some global maximiser of r lies in class P (product vector in span) or SPEC.
- **PROVED:** every GHZ_m⊗product frame and every Dicke pair (D_k, D_l) is an exact critical point of r. **REFUTED:** "every critical point with r > 0 lies in P ∪ SPEC" — (W₃, W̄₃) = (D₁,D₂) at n = 3, r = 3/4, no product vector (max overlap 3/4).
- **PROVED (qubit SLOCC calculus):** Φ1(gCg†) = Φ1_{n−1}(Tr_j[(g†g⊗1)C]) + det(g†g)Δ_j(C), Δ_j(gCg†) = |det g|²Δ_j(C); if T1_{n−1} and Δ_j(C) ≥ 0 at some qubit site then T1_n on the whole GL(2)_j orbit. Singlet form Φ1 = Σ_{|S|≥2}(−1)^{|S|}((1+t)^{|S|}−1−t)Tr(C_SC̃_S).
- **NUMERICAL:** all ascents (d = 2 n ≤ 7, d = 3 n ≤ 5) end at GHZ_m⊗product (max r = 7/9, 7/9, 259/285, 63/68, 55/57 for n = 3..7). Outside-class critical points are all saddles (Dicke pairs + non-symmetric ones at n = 4); their ascent directions lead to class P. Local SLOCC second-order conditions cannot force the class (Dicke saddles are SLOCC-local maxima).
- **AH_tw:** local-max form REFUTED at n = 2 (continuum of non-anchored local maxima at R′ = 5/6, Bell value); n = 3, 4 ascents end anchored.
- **Gap:** GM_n (global, non-local argument needed).

## AUDIT3 VERDICT (agentAUDIT3/AUDIT.md): all five new all-n items PROVED (independent library, hand re-derivation, adversarial search)
- PROVED: SLT Thm 1 + Lemma R + Cor 2 (with TWB Thms A, B, C; LP over laws: margin 0 for t ≤ 1/√2, negative at 0.72); OVR Prop 0, Lemma 1, Thm 1, Cor 2; S1 Thm 2, Thm 4, Cor 2.1; SHD pattern identity, thinning, Theorem P, Theorem Sp; POL Thm 1 and Thm 2 (MID).
- Fixable presentation gap: POL Thm 1(b) extension to rank-deficient frames — use continuity of Wootters g(P_j) and of 2F − 4Trρρ̃ in the frame + density of full-rank frames. The (D1)/O = I attainment statements still rest on the FOS/RS route (not re-audited).
- Scope notes: SLT Cor 2 two-site cores only d ≤ 3 (as stated); OVR ⊇ SHD Thm P via the chain, not literally; SHD Φ_c ⟺ SV_n only at t = 2/3.

## O1 agent (agentO1/PROOF.md): (O1) NOT proved in general; pairing transfer via wedge Ptolemy + tensor stability (checks re-run by Claude: chk_prod, chk_tensor, chk_s4 reproduce exactly; Lemma W, Prop 1, Thm T read line by line)
- Notation: β = max(2t−1,0), B′_t = Σ_Eβ^{|E|}√(π^U_Eπ^V_E) ≤ B_t; (P1): |Z| ≤ B′_t + √(e₀₀e₁₁) (energy coefficient 1) ⇒ (O1).
- **Lemma W (PROVED):** |⟨a|b⟩⟨f|c⟩ − ⟨a|c⟩⟨f|b⟩| ≤ ‖a∧b‖‖c∧f‖ + ‖a∧c‖‖b∧f‖ (split v = ⟨a|b⟩c − ⟨a|c⟩b into parts ⊥ c and ⊥ b). One-site pairing transfer to COMPLEMENTARY energies.
- **Prop 1:** every m = 1 quadruple satisfies (P1). **Theorem T:** (P1)⊗(P1) ⊆ (P1), (O1)⊗(P1) ⊆ (O1) across product cuts (weight lemma w_{k₁}β^{k₂} ≤ w_{k₁+k₂}; ε₁+ε₂+ε₁ε₂ ≤ √(e₀₀e₁₁)).
- **Theorem P:** all-product quadruples satisfy (P1) ⇒ AH_tw on those orthogonal-site frames (new: not anchored/product-cut/one-sided). **Prop A:** anchored quadruples satisfy (P1) (tight on anchored GHZ).
- **Cor T:** class 𝒫 = tensor closure of one-site + anchored quadruples satisfies (P1); (O1) holds for Q₁⊗Q₂ with Q₂ ∈ 𝒫 and Q₁ half-spectator / anchored / 𝒫.
- **Prop S:** |⟨φ₀|φ₁⟩⟨χ₀|χ₁⟩| ≤ √(π^U_∅π^V_∅) + √(e₀₀e₁₁)/(2t) via entangled superposition aA₀ + bA₁ and Â ⪰ 2t(1 − Π_∅).
- **REFUTED:** AQ1/AQh split (gap t − ½ at m = 1); (P1) in general (Bell⁴, gap 2/9); (O1)⊗(O1) by the same argument.
- **CONJECTURES (numerical):** (Pk) |Z| ≤ B′_t + √(e₀₀e₁₁)/t; **TPA**: (P1) whenever φ₀ and χ₀ are products (m ≤ 4 d = 2, m = 2 d = 3).
- **Gap:** (O1) on 𝒫-irreducible, non-half-spectator quadruples. SLT/κ handles entanglement but one pairing; Ptolemy transfers pairing but site by site with coefficient 1. Real-qubit multi-site Plücker works; complex breaks (antilinearity).

## MON2 agent (agentMON2/PROOF.md): OPERATOR STAR PROVED for every d ⇒ PSD rank-2 case proved for n ≤ 3, all d; GS_n identities; star/GS families provably insufficient at n = 5 (checks re-run by Claude: chk.py and lpsummary.py reproduce exactly; Theorem OS read line by line)
- **Theorem OS (PROVED):** for any m ≥ 3 sites of any dims and any state φ on sites ⊗ qubit L: Σ_k(2φ_kL − φ_k − φ_L) ⪯ 0. Proof: Bloch form in L; Latin-rectangle split Ω = Σ_jΩ_j with Ω_j = Σ_bσ_b⊗O^b_{(b+j) mod m} (three O's on distinct sites); Ω_j² = 1⊗ΣO_b² so ‖Ω_j‖² = Σ‖O_b‖²; ‖O_b‖ = ½|⟨σ_b⊗R_x⟩| with anticommuting reflections ⇒ ≤ ½. Sharp (GHZ₃; Bell(site,L)⊗product). Sites may be blocks.
- **Consequences:** STAR_d (P₂ ≥ 3P₃) all d; T1₃ = (40/9)[(P₂−3P₃) + (2/3)P₃] ≥ 0 and MON_{3,d} ≥ 0 all d — closes the 7/6 qutrit factor. **PSD rank-2 sharp bound proved for n ≤ 3, every d.** Block stars.
- **GS_n := Σ_k(−1)^kC(k,2)P_k = ¼Σ_{i<j}[f(ijL) − f(iL) − f(jL) + f(L)] = (C(n,2)/4)Δ²b₀** (convexity of averaged purities at the top). Φ1 = Σ_{m≥2}2^m(t + (−t)^m)H_m, H₂ = GS. GS ≥ 0 if range has a product vector; GS = 0 on GHZ_m⊗product. **GS₄ ⇒ T1₄ and MON_{4,d}** (exact identities).
- **LP certificates (exact):** n = 4: P* satisfies all star/pattern/mixedness constraints but GS₄ = −1/8, T1₄ = −20/81 ⇒ GS₄ genuinely new. n = 5: P* satisfies GS on all block partitions, stars, T1_{<5}, yet T1₅ = −680/729 ⇒ GS/star families cannot reach n = 5.
- **NUMERICAL:** GS_n ≥ 0 (d = 2 n ≤ 7, d = 3 n ≤ 5). P₂ + 3(P₃+P₄) ≥ 30P₅ at n = 5 (equality at [[5,1,3]]).
- **REFUTED:** GS at rank 3 (−1/9); GS for mixed states; natural block-positive gauge (−1/8); qutrit full purity convexity (Φ₃⊗Φ₃: −4/27); H₄ ≥ 0 ([[5,1,3]]: −5/64); T1₅ − (40/9)GS₅ ≥ 0 (−85/243).
- **Gap:** n = 4 ⟸ GS₄; n ≥ 5 needs a new monogamy controlling the top odd pattern P_n ([[5,1,3]]-type code planes extremal).

## TPA agent (agentTPA/PROOF.md): TPA REFUTED at t ≥ 0.985; (O1)/AH_tw FALSE AT t = 1 (n = 3); TPA proved on a large subclass (checks re-run by Claude: chk_tpa reproduces exactly; counterexample re-verified with Claude's own code, agentTPA/claude_indep_cx_check.py)
- **REFUTED (exact):** m = 2, d = 2, real: c = (cos 1.18, sin 1.18), φ₀ = |00⟩, χ₀ = c⊗c, φ₁ ∝ (1,−.36,−.36,.33), χ₁ ∝ (−.13,.05,.05,1). (O1) gap at t = 1: **+3.53·10⁻³** (Claude independent: +0.003533); at t = 0.99: −0.025; at t = 2/3: −0.577. So **AH_tw(1) fails on an n = 3 orthogonal-site frame**; threshold t* ≈ 0.98. Persists for all m ≥ 2 (pad with |0⟩) and d = 3. **Plain AH(1) (budget D_UD_V = 1) still holds there (−0.0065, Claude).** Consequence: any proof of (O1)/AH_tw must use t < 1 essentially (consistent with the 1/√2 threshold for general n).
- **PROVED (all m, d, t ∈ (0,1]):** Lemma 2 (vector/support-function form: "(P1) for all χ₁" ⟺ v ∈ Σ_Eω_E√π^U_E N_E^{1/2}(Ball) + κ′√e₀₀ Ĥ^{1/2}(Ball)); Theorem 1 (one-sided tensor stability, χ₁ may be entangled across the cut); Cor 1.1 (TPA if additionally φ₁ or χ₁ is product); Cor 1.2 ((O1) for (φ⊗φ₀′, φ⊗φ₁′, χ⊗χ₀′, χ₁ arbitrary), t ≤ 1/√2); **Lemma 3 (energy–Ptolemy):** t(Σ_y‖f_y∧g_y‖)² ≤ e(f,g) (chordal-metric Ptolemy + operator inequality); **Theorem 2:** φ₀ = a⊗z, χ₀ = c⊗z (one non-anchored site, z product) ⇒ (P1) for all entangled φ₁, χ₁; **Cor 2.1:** φ₀, χ₀ products and φ₁ (or χ₁) product across blocks with ≤ 1 non-anchored site each ⇒ (P1), (Pk), (O1) with the other arbitrary ⇒ AH_tw on those frames, all n.
- **REFUTED:** linear real-Plücker split (+0.139); two-site-block Lemma 3 (+0.133); multi-site Ptolemy for energies (+2.2).
- **Gap:** TPA at t ≤ 1/√2 when both φ₁ and χ₁ entangle two non-anchored sites (smallest: m = 2). All proved mechanisms hold for all t ≤ 1, so cannot close it; need the (1/t − 1)√(e₀₀e₁₁) slack.
- **CORRECTION (Claude):** "(O1) false at t = 1" is NOT new. It was already implied: at t = 1, κ = 0 and (O1) ⟺ B ≥ 1, which fails on every entangled half-spectator (φ₀ = φ₁ = |00⟩, χ₀ = χ₁ = Φ⁺: gap +0.134 at t = 1, −0.0099 at t = 0.9, −0.207 at 2/3; Claude check agentTPA/claude_halfspec_t1.py), and TWB's n = 3 threshold is 0.8229. The genuinely new content of the TPA counterexample: (P1) (energy coefficient 1) fails near t = 1 INSIDE the TPA class, so all-t (P1)-mechanisms cannot prove TPA.

## O1B agent (agentO1B/PROOF.md): orthogonal-flip lifting theorem; (O1) still open (checks re-run by Claude: chk_M, chk_R reproduce exactly)
- **Theorem M (PROVED, all m, d):** if (φ′₀, φ′₁) is c-good ((Pk) for c = 1/t, all t ≤ 1; (P1) for c = 1, t ∈ [½,1]) against every V-pair, so is (z₀⊗φ′₀, z₁⊗φ′₁), z₀ = ⊗a_j, z₁ = ⊗b_j with a_j ⊥ b_j; χ's arbitrary across K|R. Proof: Z = (−t)^{|K|}⟨φ′₀ξ₁|G|φ′₁ξ₀⟩, sector span{|x⟩|x̄⟩} invariant under Π_E ⇒ B′ ≥ B′_R[Σω_xχ₀(x)⊗χ₁(x̄)]; non-zero-energy amplitudes are doubly energetic ⇒ CS against e₀₀, e₁₁.
- **Cor M.1:** (i) φ_k = z_k⊗φ′ (φ′ arbitrary) ⇒ (Pk), (O1) for t ≤ 1/√2 (extends half-spectator; frame language: U = GHZ-type core ⊗ arbitrary spectator, V any orthogonal-site frame — new); (ii) φ₀ = z₀⊗a, φ₁ = z₁⊗b ⇒ (P1) t ∈ [½,1]; (iii) fully orthogonal product U-pairs ⇒ (P1). Also U ↔ V. **Cor M.2:** (Pk)⊗(P1) ⊆ (Pk).
- **Identities:** [PT] partial-transpose form; [PL] multi-site Plücker expansion (bilinear; complex on (φ̄₀,φ₁,χ₀,χ̄₁)); [TL] obstruction: network U/V bonds see law(φ̄₀⊗φ₁) ≠ π^U unless real; [NU] product U-pair form Z = ⟨Y|⊗ν_j|X⟩.
- **REFUTED:** real-Plücker split for every constant (Ψ⁺,Ψ⁺,Φ⁺,Φ⁺ at m = 2: excess 1/9).
- **CONJECTURE P:** (Pk) when φ₀, φ₁ are both products, χ's free, t ≤ 1/√2 (numerical m ≤ 4 d = 2, m = 2 d = 3).
- **Gap:** product U-pair with intermediate overlaps at ≥ 2 sites, V entangled; Z sesquilinear vs budget bilinear in (χ₀, χ₁).
