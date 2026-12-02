# Agent CG3: prove CGSL₃ (d = 3), then look for the general-n mechanism

READ FIRST: lemma/agentSV/NOTES.md (the whole route; sections "CGSL", "AMAH3d", "AUDIT VERDICT"); lemma/agentP1X/PROOF.md (the proof of GSL/GSL′ at n = 2, d = 3 — the n = 2 case of CGSL); lemma/agentAMAH3d/PROOF.md (the FS lemma, which pays every plane-block correction at once); lemma/agentAH2/PROOF.md (P1). Reuse lemma/agentCGSL/lemma_check.py (the g(P) code).

## Statement
- Notation:
  - For isometries U, V: C² → (C³)^{⊗n}, P_S = (U⊗V)†L_S(U⊗V) with L_S = Π_{j∈S}(I − F_j);
  - g(P) = r₂ + r₃ + r₄ − r₁, the signed Wootters concurrence (r_i = sqrt-eigenvalues of P^{1/2}(JP̄J)P^{1/2}, J = σ_y⊗σ_y, decreasing). Equivalently g(P) = inf_{|det M|=1}⟨vec M|P^Γ|vec M⟩ (verified).
- **CGSL_n:** Σ_{S≠∅} t^{|S|−1} g(P_S) ≥ −2 for t ∈ [0,1]. CGSL_n ⇒ AH_n ⇒ SV_n ⇒ NPT bound entanglement (d = 3).
- **Proved at n = 2** (via P1 at t = 0 and GSL at t = 1, plus affinity).
- **Numerically tight at n = 3, 4.** Tight families: product equality, GHZ, Bell, GSCI, recombination.
- **Bernstein:** G_m = (n/m)·E_{|K|=m} Σ_{∅≠S⊆K} g(P_S) ≥ −2 for every m implies CGSL_n for all t.

## Known (do not retry)
- g is concave and homogeneous, hence superadditive, so Σ_S g(P_S) ≤ g(Σ_S P_S). No convexity shortcut via a single compression.
- Every local/block decomposition of the AH budget is refuted. Matching odd parity patterns: refuted. The coarse-parity ancilla bound: refuted. The naive n-site P1× overcounts the wedge.

## Tasks
1. **Determine the t-structure at n = 3.** CGSL₃(t) is quadratic in t, so endpoints may not suffice. Compute the profiles G₁, G₂, G₃ and test each adversarially (d = 2, 3), including the tight families.
2. **Find inequalities relating the g(P_S) along the chain** L_{S∪j} = L_S(I − F_j). Candidates:
   - g(P_{S∪j}) ≥ g(P_S) + g(P_{{j}}) + c, a submodularity-type inequality over the subset lattice;
   - a 3-site analogue of the n = 2 decomposition (P1 at single sites, the AB plane bound for pairs, FS-type correction sharing, plus a new triple term).
   Test each candidate numerically FIRST, adversarially, at n = 3 (d = 2, 3) and n = 4 (d = 2).
3. **Prove CGSL₃,** or the profile inequalities, with whatever survives. The n = 2 proof (P1, P1×, the two-point lemma, FS) is the template. The new difficulty is the triple sector and pair sectors with a spectator site.
4. **If CGSL₃ falls,** give the exact counterexample and check whether AH₃ still holds there.

## Rules
- Work only in lemma/agentCG3/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Other agents are running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
