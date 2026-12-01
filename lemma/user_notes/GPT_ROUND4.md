# Round 4, chat 1: attack on D3-F (taken as given, with one correction below)

## Counterexample 1 (valid): GHZ₃
- C = |000⟩⟨000| + |111⟩⟨111|. At every site: p_i = 1, b_i = 13/25, λ°_i = m_i = 1/5, and m(C) = 1/5.
- The certificate LHS is 37/375 and the D3-F right-hand side is 69/625, so the gap is −22/1875.
- The effective κ is 5/9, so **D3-F with κ = 4/5 is FALSE**. The actual score is R₃ = 19/125.
- λ° is attained by a rank-1 traceless contraction (x ⊥ y), so this survives the correction below.

## Counterexample 2 (claimed "no κ ≥ 0"): uses contractions the proof never uses
- C = xy† + uv† with cyclic-shift vectors. The negative λ° bounds come from M_± = cyclic shifts, which have RANK 3.
- The proof of D3.3 uses the separable decomposition of I − P into ORTHOGONAL PRODUCT contractions. These are rank-1 traceless M = |y⟩⟨x| with x ⊥ y.
  - So the correct λ°_i is the minimum over x ⊥ y of R_{n−1}(⟨x|_i C |y⟩_i). That is non-convex, not an 8-dimensional pencil.
- **Checked numerically** (agentD3F/d3chk.py, 40 Nelder–Mead starts per site):
  - rank-1 λ° = 0.360, 0.2935, 0.360, giving LHS = 0.249, 0.252, 0.249;
  - all are ≫ μ₃ = 0.072, and m(C) = μ₂, so the right-hand side is μ₃ for any κ;
  - **so it does NOT refute the corrected certificate.**

## Exact identity behind D3 [derived here]
- Twirling (|x⟩⟨x| ⊗ |ȳ⟩⟨ȳ|) with x ⊥ y over U ⊗ Ū gives (I − P)/8, where P = |Ω⟩⟨Ω|/3.
- Hence, exactly:

      q_n(C) = 8·E_{U}[q_{n−1}(⟨Ux|_i C |Uy⟩_i)] − (1/15)·q_{n−1}(Tr_i C),
      ‖C‖²(1 − p_i/3) = 8·E_U ‖⟨Ux|_i C|Uy⟩_i‖².

- D3.1/D3.3 lose ONLY at the step "average ≥ λ° × norm".
- So SCI is equivalent to an average-versus-minimum statement: the Haar average of the orthogonal-pair contraction scores against the minimum over generalized contractions.

## Status
- D3-F (κ = 4/5) is dead. The corrected certificate (rank-1 λ°) is alive only for κ ≤ 5/9 (GHZ₃).
- Next: an adversarial hunt on the corrected certificate with κ = 1/2, or working directly with the exact average identity.
