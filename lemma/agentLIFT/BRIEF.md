# Agent LIFT: the general inductive step for AH via the mixed-marginal extreme-point trick

READ FIRST (all in /home/user/MAJOR/lemma/):
- agentSV/NOTES.md: the full history of the SV/CE/AH route, what is proved, and the exact counterexamples to intermediate lemmas. Read ALL of it.
- SUPER_PROMPT_SV.md: problem setup and notation.
- agentSV/ah.py: a numerical evaluator of z_S, e_a, D_U, D_V (reuse it).
- /home/user/anshm123/werner-npt-research/OBSTRUCTIONS.md (READ-ONLY; never write there).

## Setup
- Two copies of (C³)^{⊗n}; F_j swaps site j between the copies; t = 2/3; L_S = Π_{j∈S}(I − F_j) ⪰ 0.
- Ẽ_n = Σ_{S≠∅} t^{|S|}L_S = ⊗_j(I + t(I−F_j)) − I.
- For arbitrary u0, u1, v0, v1:
  - e_a = ⟨u_a v_a|Ẽ|u_a v_a⟩;
  - z_S = t^{|S|}⟨u0 v1|L_S|u1 v0⟩;
  - D_U = ‖u0∧u1‖, D_V = ‖v0∧v1‖.
- **AH_n:** Σ_{S≠∅}|z_S| ≤ t·D_U·D_V + √(e0·e1).
- **H_n** is the same with |Σ z_S| on the left.
- **Proved chain:** AH_n ⇒ H_n ⇔ SV_n ⇒ sharp Werner bound ⇒ NPT bound entanglement in d = 3. So proving AH_n (or H_n) for all n solves the problem.

## Proved so far
- AH₁ and H₂ (via SV₂).
- AH for factorised blocks.
- The zero-excess boundary (e0 = 0).
- No-recombination codes.
- The one-mismatch class (Ptolemy joint budget).
- **The lifting theorem** for product anchors u0 = p⊗w, v0 = q⊗w with p_j ⊥ q_j on an m-site block: AH_m ⇒ AH_n for arbitrary u1, v1.
  - Its key tool is the MIXED-MARGINAL EXTENSION. e_A = Tr[Ẽ_A(R⊗S)] is bilinear in R = Tr_B u1u1†, S = Tr_B v1v1†. On convex sets of density matrices with FIXED anchor probabilities ⟨p|R|p⟩, ⟨q|S|q⟩, every extreme point has rank one. So pure-state AH on A implies the inequality for mixed marginals, i.e. for u1, v1 entangled across the cut.
  - It then combines an exact excitation-pattern formula for z_S on the spectator block B (where u0, v0 share the product w) with two 2-dimensional Cauchy–Schwarz steps and Ẽ_{AB} ⪰ Ẽ_A ⊗ I.

## Known traps (refuted exactly; do not use)
- Any block-local budget: per swap orbit, per rank-one feature, per determinant feature, or per hypercube block {x_j, y_j}, even with the global Cauchy–Schwarz gap Γ added. The Bell frame u0 = v1 = φ⁺, u1 = v0 = ψ⁺ (n = 2) has Γ = 0 but needs 10/9 > 2/3. Diagonal energy must move across blocks.
- A PSD matrix lift with an operator-norm correction (grows like (5/3)ⁿ).
- An abstract induction from scalar CE + positivity + swap symmetry. You MUST use that Ẽ annihilates p⊗p for every sitewise product p.
- Ptolemy with the full two-site excess in place of Δ.

## TASK: the general inductive step
Prove AH_{n−1} (or AH on smaller blocks) ⇒ AH_n for ARBITRARY u0, v0, i.e. remove the product-anchor assumption. Suggested plan:
1. Generalise the mixed-marginal extension. Split the sites A|B. In the lifting proof the anchors (u0, v0) restricted to B were a common product w, which made the B-sector formula exact. For general u0, v0, Schmidt-decompose the anchors across A|B, or use the quantitative zero-excess geometry (small e0 ⇒ u0, v0 near a common product).
   - Identify a constraint set on (R, S) (or on joint objects carrying the anchors' slices) that is convex, whose extreme points are rank one, and on which the needed inequality is bilinear (or concave in the right direction), so it reduces to pure-state AH on the smaller block.
2. Alternatively, do induction one site at a time with the exact one-site cut expansion e_a = B_a + t·d_a, z = z_B + t·w_B (see NOTES), applying the extreme-point trick to the marginal on the remaining block.
3. Check EVERY intermediate inequality numerically before trying to prove it. Use:
   - random non-orthogonal frames at n = 2, 3, 4 (use fixed nonzero overlap angles to avoid trivial optima);
   - GHZ±, GSCI;
   - C_k (x = k|000⟩ − |110⟩, y = k|100⟩ − |002⟩ − |211⟩);
   - the Bell frame above;
   - the block-obstruction family u0 = |0ⁿ⟩, u1 = |0^{n−1}1⟩, v0 = |1^{n−1}0⟩, v1 = |1ⁿ⟩;
   - tilted spectators.
   Every earlier candidate looked fine on random samples and died on one of these.
4. If you prove the general step, write the full proof carefully in PROOF.md, with every inequality stated and each step tested numerically. If you find AH false, check whether H still holds there and report the exact counterexample.

## Rules
- Work only in lemma/agentLIFT/. Run `python3 -I` from there (numpy and scipy are available). No files over 10MB. Do not commit.
- Never modify /home/user/anshm123/werner-npt-research.
- Keep computations lean; another agent is running.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md at the end and return a concise summary.
