# Agent TRI: close (⋆) in the frustrated-triangle case

READ FIRST: lemma/agentSTAR/RESULTS.md and PROOF.md (everything proved: Lemma K, Prop 3, the forest theorem, shift reduction; the open case; the three refuted routes; conjecture (Q)); lemma/agentCCKW/PROOF.md (the setting and the steering variance V). Reuse the scripts and saved counterexample states in agentSTAR.

## Target
(⋆) for σ on C²_L ⊗ C³_B that is singular (WLOG, by the shift reduction), of rank 3–5, with all three coordinate-plane compressions entangled:
  Σ_{c=0,1,2} h(e_c) ≤ V(σ),   h(n) = C(σ_{n⊥})².
- Known: the forest theorem covers any configuration where some plane is unentangled. A two-plane chain loses nothing (tree weights).
- Any proof must use measurement elements outside the coordinate planes.
- Orthonormal-basis (3-outcome) measurements appear to suffice numerically, where two-outcome ones do not.

## Ideas
1. Optimise over orthonormal bases {f_1, f_2, f_3} mixing all coordinates. Use Prop 3-type branch bounds h(f)/(1 − p(f)) + V₂(f) at a well-chosen basis, plus a rotation argument relating h at the basis directions to h at e_c. Is h(n) concave or convex along great circles?
2. Prove (Q) (basis-free): h has a quadratic majorant with trace ≤ V. Then (⋆) is its value on the coordinate basis.
3. Use the singular-σ structure: rank ≤ 5 on a 6-dimensional space gives a kernel vector, which constrains the three plane compressions. Find the exact algebraic relation among C_{π₁}, C_{π₂}, C_{π₃} for singular σ.
4. Near-pure first order (agentSTAR RESULTS §3), as a stepping stone.
Test every statement numerically first, including the saved counterexample states.

## Rules
- Work only in lemma/agentTRI/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
