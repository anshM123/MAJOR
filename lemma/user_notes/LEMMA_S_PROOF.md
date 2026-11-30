# User's proof of Lemma S (1 Dec 2026; taken as given; several equivalent versions were supplied)

**Theorem S.** Let Q_n = (P_n ⊗ I) W_{2/5}^{⊗n} (P_n ⊗ I), where P_n projects onto Sym^n(ℂ³) in the RANGE laboratory and the co-range is arbitrary.
- Q_n ⪰ 0 for every n ≥ 2 with n ≠ 3, at ANY rank.
- Hence ran C ⊆ Sym^n(ℂ³) implies q_{n,2/5}(C) ≥ 0, at any rank for n ∉ {1,3}.
- For n ∈ {1,3} and rank ≤ 2: q_1 ≥ S/5 and q_3 ≥ (17/375)S.
- By adjoints, the same holds when the co-range is symmetric instead.

## Ingredients
1. **Symmetry.** [Q_n, I ⊗ U_π] = 0 for every π ∈ S_n acting on the co-range sites. So Q_n = ⊕_λ Q_λ ⊗ I_{S_λ}.
2. **Bosonic spectrum.** γ_{n,k}(s) = Σ_j (−s)^j C(n−k,j)C(n+k+2,j)/C(n,j). At s = 2/5:
   - n = 2: (9/25, 0, 1);
   - n = 3: (−1/25, 1/5, 1/15, 1);
   - n = 5: (3/3125, 33/625, 19/625, 3/25, 3/25, 1).
3. **Column identities.** Write M = tI − s|z̄⟩⟨w̄| with t = ⟨z,w⟩. Then
   - ∧²M = (1−s)t²I + st|w⟩⟨z|;
   - ∧³M = (1−s)t³.
4. **Exact block certificates.** In each block the range is symmetric. Columns: co-range type; minimum eigenvalue at s = 2/5.

   | block | co-range | min eigenvalue |
   |---|---|---|
   | Sym² | Sym² | 0 |
   | Sym⁵ | Sym⁵ | 3/3125 |
   | Sym² | ∧² | 2/5 |
   | Sym³ | ∧³ | 3/5 |
   | Sym³ | V ⊗ ∧² | 1/5 |
   | Sym⁴ | V ⊗ ∧³ | 6/25 |

   Exact spectrum of the mixed Sym³ ⊗ (∧² ⊗ V) block, by SU(3) component:

   | component | eigenvalue | at s = 2/5 |
   |---|---|---|
   | (4,1) | 1 | 1 |
   | (2,2) | 1 − 4s/3 | 7/15 |
   | (3,0), antisymmetric | 1 − s | 3/5 |
   | (3,0), mixed | 1 − 2s | 1/5 |
   | (1,1) | 1 − 3s + 5s²/2 | 1/5 |

   This was checked by exact integer arithmetic: (A−1500)(A−700)(A−300)(A−900) = 0 for A = 1500·Q.
5. **Assembly.** Two routes.
   - Young-diagram columns: pair up the singleton columns; if an odd one is left over, absorb it into an antisymmetric column.
   - Alternatively, P⁻_ij Q_n P⁻_ij ⪰ 0 for every pair i, j. So any negative eigenvector would be fully co-range-symmetric. On that sector the result follows from n = 2a + 5b bosonic tensorisation.

   Either way, Sym^n ⊆ ⊗_j Sym^{m_j}, and the Werner form factorises over the blocks.
6. **Exceptional case n = 3.** The only negative mode is P₃/√10. With C_sym = CP₃, rank ≤ 2 gives |Tr C_sym|²/10 ≤ ‖C_sym‖²/5, hence q ≥ (17/375)‖C_sym‖².
7. **Bonus.** For s ≤ 2/5, q_{n,s} ≥ (1 − 5s/2)^n ‖C‖² for rank ≤ 2 with symmetric range.

## Consistency
agentSYMCHK found numerically that, with symmetric range and arbitrary co-range, the any-rank minimum equals the bosonic one for n = 2..7. This agrees with the theorem.

## Coordinator's immediate corollary
Q_{m₁} ⊗ … ⊗ Q_{m_r} ⪰ 0 when every m_j ∉ {1, 3}. So q_{n,2/5}(C) ≥ 0 at ANY rank whenever ran C ⊆ ⊗_j Sym^{m_j}(ℂ³) is block-symmetric with every block size in {2, 4, 5, 6, …}.
