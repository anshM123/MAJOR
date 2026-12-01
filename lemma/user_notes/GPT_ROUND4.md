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

## Round 4, chat 2: the C_k family ("D3-F false even at κ = 0")
- x = k|000⟩ − |110⟩, y = k|100⟩ − |002⟩ − |211⟩, C_k = xx† + yy†, m(C_k) = μ₂.
- **The claimed failure again uses rank-2/3 traceless M** (diag(1,−1,0), diag(1,−3,2)). These are outside the separable decomposition.
- **Corrected rank-1 λ°** (agentD3F/ck.py, 60 starts per site):

  | k  | R₃/μ₃ | F/μ₃ at sites 1, 2, 3 |
  |----|-------|------------------------|
  | 5  | 1.892 | 1.287, 1.278, 1.452 |
  | 10 | 1.239 | 1.084, 1.070, 1.114 |
  | 20 | 1.061 | 1.022, 1.018, 1.029 |

- So the corrected certificate PASSES at every site. Since m = μ₂, it passes for every κ. It captures about half of the actual slack as k grows.
- Their "weighted pencil slack" idea is the same as the exact average identity above.
- **Status:** the corrected certificate (rank-1 orthogonal-pair λ°) survives everything tested. The only bound on it is κ ≤ 5/9, from GHZ₃.

## Round 4, chat 1 again (after the correction)
- Sections 3–5 of their long message (n = 4, 5 twisted dimers; "κ → −∞") still use cyclic-shift M of rank 3, so they don't apply.
- **Valid after the correction:** n = 2, C = |00⟩⟨00| − |11⟩⟨11|. Here λ° = m = 1/5, p = b = 1, and LHS = 1/15 < μ₂ = 3/25.
  - This is the BASE case (two-copy sharp theorem, proved). The descent is only needed for n ≥ 3, so it doesn't matter there.
- **Checked n = 3 sign variant** (agentD3F/ghz.py): C = |000⟩⟨000| − |111⟩⟨111| gives F = 0.120 ≥ μ₃, so κ_eff = 1.0. The + sign gives F = 0.0987 (κ = 5/9).
- **Status unchanged:** the corrected certificate is alive for n ≥ 3 with κ ≤ 5/9.

## Round 4, chat 1: valid n = 3 counterexample to the corrected certificate (VERIFIED)
- C = ua† + vb†, with u = 25|000⟩ + |200⟩ + |020⟩ + 5|012⟩, v = 25|111⟩ + 5|201⟩ + 5|021⟩ + |112⟩, a = 5|000⟩ + |011⟩, b = 5|111⟩ + |001⟩.
- The orthogonal pairs (|2⟩,|0⟩), (|2⟩,|0⟩), (|2⟩,|1⟩) give R₂ = 7/51, 3/25, 7/51.
- Certificate upper bounds 0.06006, 0.05227, 0.05787 < μ₃ = 0.072. Also m(C) = μ₂ and R₃ = 639/3320.
- Checked in agentD3F/cex3b.py. (My Nelder–Mead search missed the site-3 minimum; the explicit pair settles it.)
- **D3 descent is DEAD for every κ ≥ 0.** The certificate loses too much by replacing the Haar average with the minimum.
