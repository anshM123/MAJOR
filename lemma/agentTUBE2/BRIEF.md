# Agent TUBE2: close the uniform tube (the cubic term)

READ FIRST:
- lemma/agentTUBE/RESULTS.md and the scripts in lemma/agentTUBE/. Reuse them.
- lemma/user_notes/ROUND5_L1_L3.md.
- lemma/SUPER_PROMPT.md.

## Target: CONJECTURE (T)
There are uniform constants c > 0 and δ₀ > 0 (target c = 1, δ₀ = 1/2; any fixed values are fine) such that, for every n and every rank-≤2 C with d(C, M_n) ≤ δ₀:

  R_n(C) ≥ μ_n(1 + c·d²).

## What is known (from agentTUBE)
- **Exact chart.** F = t²Q₂ + t³Q₃ + t⁴Q₄, with Q₃ = 2Re⟨L₁, KL₂⟩ and Q₄ = F(L₂). Here L₂ has rank ≤ 2, so Q₄ ≥ 0 is circular.
- **Coercivity.** Q₂ ≥ (12/25)μ‖θ‖_w² uniformly in n, in the excitation-weighted norm. Q₂ is block-diagonal in the excitation level k.
- **Lemma F (proved).** The factorised family X ⊗ |p⟩⟨q| has global stability. All numerical extremisers lie in this family.
- **The gap.** The cubic term Q₃ when site 1 is entangled with the spectators.

## Tasks
1. **Avoid Q₄ ≥ 0.** Use a non-circular bound for the quartic term. Options:
   - Q₄ ≥ −(something)·μ‖θ‖_w⁴, from rank-one/rank-two positivity of L₂ = [0;E][A,B]: L₂ is a product of small blocks, so use its structure.
   - Or choose the chart so that the quartic term is controlled by Q₂.
2. **Bound the cubic term.** Prove |Q₃| ≤ K·μ·‖θ‖_w²·‖θ‖_op (or some other norm) with K independent of n. Numerically measure sup |Q₃|/(μ‖θ‖_w²‖θ‖) at n = 2…6 using structured searches (product, Dicke, GHZ spectators; entangled site-1/spectator perturbations). agentTUBE got 1.05 / 1.32 (Frobenius) and 0.88 / 1.02 (weighted) at n = 2 / 3; extend this.
3. **Assemble.** If (1) and (2) hold, the tube follows for ‖θ‖ ≲ (12/25)/K, with the radius independent of n. Write the proof carefully, including how ‖θ‖ relates to d via the normal-slice theorem.
4. If a uniform K fails, find the family where sup |Q₃|/(μ‖θ‖_w²‖θ‖) grows with n, and decide whether (T) itself fails there (exact check).

## Rules
- Label results PROVED / NUMERICAL / CONJECTURE.
- Work only in lemma/agentTUBE2/. Run `python3 -I` from that directory. No files over 10MB. Do not commit.
- Write RESULTS.md and return a concise summary.
