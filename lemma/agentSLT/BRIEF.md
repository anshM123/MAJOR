# Agent SLT: prove the spectator lemma SL_t for all m, at t ≤ 1/√2 (t = 2/3 suffices)

READ FIRST: lemma/agentTWB/RESULTS.md and PROOF.md (the definition of SL_t; the spectator reduction; the proofs for t ≤ 1/2 (any m) and t ≤ 3/4 (m ≤ 4d/(d−1)); the F1-W family showing the threshold 1/√2; Dicke numerics up to m = 64; the three refuted strengthenings). Reuse lemma/agentTWB/twb.py and chk_proofs.py.

## Target
SL_t: for two states φ, χ on m sites (local dimension d = 2 or 3):
  (1−t)·e/t ≥ 1 − Σ_E t^{|E|}·√(s_E s′_E),
with e = Σ_{Q≠∅} t^{|Q|}⟨φχ|L_Q|φχ⟩ and s, s′ the pattern distributions of φ⊗φ and χ⊗χ. Check the exact definitions in agentTWB.
- Prove it for ALL m when t ≤ 1/√2, or at least at t = 2/3.
- That settles the t-weighted budget (hence AH) on every frame that is a product across a common cut, at t = 2/3, for every n.

## Ideas
- The t ≤ 1/2 proof is a Cauchy–Schwarz on subsystem purities. Find the sharper inequality that reaches 1/√2. The extremal family is W_m against |0^m⟩, where the threshold is √((m+1)/(2m)) → 1/√2.
- Induction on m: add one spectator site at a time and show SL_t is preserved at t ≤ 1/√2, using an exact one-site recursion for e and the pattern distributions.
- Symmetrisation: reduce to permutation-symmetric spectators (Dicke), where the numerics say W is optimal, via a Schur-concavity or majorisation argument.
Test every step numerically first.

## Rules
- Work only in lemma/agentSLT/; `python3 -I`; no files over 10MB (no torch tensors over 1MB); do not commit.
- Never touch /home/user/anshm123/werner-npt-research.
- Another agent is running, so keep computations lean.
- Label PROVED / NUMERICAL / CONJECTURE. Write RESULTS.md (and PROOF.md if proved) and return a concise summary.
