# agentEXT brief: EXTREMAL REDUCTION — show minimisers lie in the already-proved classes

Situation (all PROVED for all n, d; see lemma/agentSV/NOTES.md last sections):
- agentOVR Theorem 1: AH_tw/CGSL_tw hold when span U ∩ span V contains a product vector ("anchored").
- agentSHD Theorem P / agentMON Theorem P_MON: T1 (= SV_n for PSD rank-2 C) and MON hold when range(C) contains a product vector.
- agentTWB Thm A + agentSLT: product-cut frames reduce to the core (spectator lemma proved for all sizes at t ≤ 1/√2).
- EVERY extremal / tight / worst-ratio configuration found by every adversarial search lies in these classes
  (one-site, W-core, GHZ±_m⊗product, F1-W). Direct inequality-chasing on the remaining "case (E)" has failed repeatedly
  (dozens of refuted splittings: see NOTES and agentOVR/agentMON REFUTED lists).

Idea: for each fixed n the problem is a minimisation over a compact set. Prove a STRUCTURE theorem for minimisers instead of an
inequality: at a minimiser of a suitable normalised functional (e.g. Φ1(C)/(TrC)² for T1; the AH_tw excess for general frames)
either the value is ≥ 0 trivially or the configuration contains a product vector / product cut — contradiction with the proved
classes. Tools: first- and second-order stationarity on the Grassmannian of 2-planes (and frames/M); local SLOCC moves
(agentMON: for a qubit site, p_T(gCg†) = |det g|²p_T(C) for T ∋ j, and along the diagonal orbit Φ1 = (αy² + γy + β)/y, so
Φ1 < 0 somewhere ⇒ an interior critical y — what does stationarity in ALL local SLOCC directions at all sites force?);
degenerations to the boundary of SLOCC orbits (orbit closures contain product-vector planes); induction on n using that branches
⟨a|C|a⟩_j are rank-2 on n−1 sites (T1_{n−1} assumed).

Plan:
 1. Start with T1 (PSD rank-2 C, d = 2 then d = 3): derive the stationarity equations under local GL(d) moves at every site
    and under moves inside the plane. Numerically: run constrained minimisation of Φ1/(TrC)² (and of the ratio −Q/√(SS′) of
    agentSHD §2) from many starts at n = 4..7, and at every converged critical point test whether range(C) contains a product
    vector / C has a spectator factor. Also examine non-global critical points (saddles) — do any lie outside the classes?
 2. If minimisers/critical points with negative-or-small value always lie in the classes, find WHY (the stationarity identity that
    forces it) and prove it. A useful form: "if range(C) has no product vector, there is a local SLOCC/plane direction that
    strictly decreases the normalised Φ1" + compactness/induction.
 3. Then the same for AH_tw excess on general frames (U ≠ V), with the anchored class + product-cut class as the target.
Be careful: normalisation matters (SLOCC changes TrC); pick one that makes the proved classes exactly the boundary. Rank 3 fails
(I₃/3⊗Φ₃), so rank 2 must enter the stationarity argument.

Rules: test before proving; label PROVED / NUMERICAL / CONJECTURE / REFUTED with exact counterexamples (e.g. a critical point
outside the classes). Deliver PROOF.md, RESULTS.md, check script + .out (python3 -I). Work only in lemma/agentEXT/; files < 10MB;
no commits. Don't touch lemma/agentS1 (running). End with what is proved and the single remaining gap.
