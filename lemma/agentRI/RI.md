# Agent RI: positivity on real strongly balanced rank-two projectors (RI_N), N = 9 first

Target (from `agentZR/ZR.md` §6): (RI_N) q_N(Π) > 0 for every real rank-two projector Π whose range is a 1-uniform
2-dim subspace (a ((N,2,2))₃ code), at odd N. Dual form: q_N = 2(5/6)^N Σ_j (−1/5)^j B_j, B_j = ½Σ_{wt E=j}‖ΠEΠ‖²_F.

Labels: **[repo]** already in the user's repo or the notes (with citation); **[proved]**; **[exact]** (exact rational
arithmetic or an identity checked to machine precision); **[numerical]** (floating-point SDP/LP; solver and tolerance
stated); **[conjectured]**. Nothing here is committed; the user's repo was only read.

(Sections are filled in below as results come in; see §6 for the summary and the remaining gap.)

## 0. What is already known / ruled out (do not re-derive)

- **Prop 19** [repo] (`support-and-projector-notes/NOTES.md` l. 690–710; certificates `code/global_reductions/check_enumerator_lp.py`):
  the two-replica enumerator relations (A_0 = B_0 = 1, ΣA_j = 3^N/2, B_j ≥ A_j ≥ 0, MacWilliams
  B(x,y) = (2/3^N)A(x+8y, x−y), shadow coefficients of A(4x+2y, x−y) ≥ 0, A_1 = B_1 = 0) give q_3 = 3/2, q_4 ≥ 11/12,
  q_5 ≥ 5/8, q_6 ≥ 9/16, q_7 ≥ 1239/5344, q_8 ≥ 6487/45408, and at N = 9 the LP optimum is −5515759/22425216 (an
  explicit rational enumerator). This LP is exactly the qudit LP of Huber–Eltschka–Siewert–Gühne (arXiv:1708.06298,
  Thm 4, with the shadow inequality) at D = 3, K = 2, d = 2 (`transfers/QCODE_SDP.md` §2b).
- **2-uniformity does not rescue it** [repo] (NOTES l. 998): with A_2 = B_2 = 0 as well the LP is negative at N = 10, 11.
- **t-uniformity needed grows linearly** [repo] (`OBSTRUCTIONS.md` l. 116–122): least t with positive LP optimum is
  1 (N ≤ 8), 2 (N = 9), 3 (10–16), …, 8 (N = 33), ≈ N/4.3.
- **Three-replica U(3) relaxation** [repo] (OBSTRUCTIONS l. 123–125; WORKING_NOTES entry 520(b)): equal to the LP for
  N ≤ 8 except N = 7 (0.252 vs 0.232); Clarabel failed at N = 9 (never computed there).
- **Two-replica real (O(3)) relaxation on real balanced projectors** [repo] (OBSTRUCTIONS l. 700–703,
  `two_replica_balanced.py`): reproduces Prop 19 at t = ½ (negative at N = 9).
- **Facet obstruction** [repo] (OBSTRUCTIONS l. 260): in identity-count coordinates the endpoint is a facet, so no
  finite LP certificate in Pauli weights avoids the endpoint inequality itself. (This concerns general rank-two C; on
  the balanced class Prop 19 shows finite certificates do exist for N ≤ 8.)
- **Fixed-degree certificates modulo balance fail** [repo] (OBSTRUCTIONS l. 707–722) for odd N ≥ 63.
- **CR** [notes] (`agentCR/CR.md` §4): r ≡ 1/5 on the strongly balanced class at n = 3; q_5 ≥ 5/8 reproved; the
  middle-level purities that a fixed family of linear relations cannot control appear at n = 9 (CR.md l. 416–418).
- **ZR** [notes] (`agentZR/ZR.md` §5c): numerical minima on the strongly balanced class 3/2, 0.6316, 0.3927 (N = 3, 5, 7)
  and 0.3106 at N = 9 (cyclically invariant search, not converged). RM₃(2,2)-encoded operators at N = 9 give
  q ≥ 0.1497‖C‖² (NOTES l. 736–743). No balanced zero is known at any N.
- **Four-replica relaxation** [repo] (`four-replica-notes/NOTES.md` §1): exact for all rank-two projectors at n ≤ 4,
  −7.47·10⁻³ at n = 5; its copy-symmetric variable space at N = 9 has C(31, 9) ≈ 2·10⁷ coordinates (C[S_4] is
  23-dimensional per copy), so it is out of reach here.
