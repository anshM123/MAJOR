# TRANSFERS40: explicit qutrit (D = 3) codes and states

Scope: AME/uniform states (N = 4..12), qutrit stabilizer codes [[N,1,d]]_3, qubit-encoding ((N,2,d))_3 codes, and real-ness flags.
Every explicit object below was checked numerically (symplectic commutation, rank, normalizer-based distance, dense state checks). Items marked **SOURCE** were read in a fetched paper. Items marked **CONSTRUCTED** were built and verified by me, not copied from a source.

## 0. Conventions

- omega = exp(2 pi i / 3). X|j> = |j+1 mod 3>, Z|j> = omega^j |j>.
- Per-site Weyl operator W(a,b) = omega^{ab} Z^b X^a. Written in the file as `X^aZ^b` per site; `I` = identity on that site.
- A stabilizer generator is the tensor product of per-site W's (no extra global phase). Generators in the file commute, so no sign ambiguity arises.
- Symplectic form for commutation: x.z' - z.x' (mod 3).
- Real-ness test used: a stabilizer code's projector is real iff its GF(3) stabilizer subspace is closed under (x|z) -> (x|-z). For a code space, "real" means a real basis exists in the computational basis for which the projector is real (checked numerically for small N).

## 1. Sources fetched

| Source | Status | What was extracted |
|---|---|---|
| Huber-Wyderka AME table, https://www.tp.nt.uni-siegen.de/ame/ame.html | fetched | Data is embedded Bokeh JSON; parsed 526 rows; qutrit (D=3) rows listed in section 2 |
| arXiv:1907.07733 (Huber-Grassl, QMDS codes) | fetched | Table 2 (qutrit QMDS bounds), Theorem 2 (Rains reduction: pure ((n,K,d))_D => pure ((n-1,DK,d-1))_D), 7 qutrit QMDS families |
| arXiv:1404.3586 (Goyeneche-Zyczkowski) | fetched | Appendix B: qutrit 2-uniform 4-qutrit state (B1) |
| arXiv:1306.2879 (Helwig et al., AME qudit graph states) | fetched | Example 8: AME(4,3) from the ternary [4,2,3] Hamming (tetracode) code; Fig. 4 AME(7,3) graph (figure only, not text) |
| arXiv:1506.08857, 1708.05946, quant-ph/9703048 (Rains), quant-ph/0508070 (Ketkar et al.), quant-ph/9802007 (Gottesman), 0708.1021 (Cross et al.) | fetched (full text) | See section 5 |
| arXiv:1708.06298 (shadow bounds) | title and abstract only | Used only for the N = 8, 12 "No (Shadow)" entries of the AME table |
| arXiv:1106.2428 | title only | Cited by the AME table for N = 9, 10, 11 |
| arXiv:quant-ph/0312164 | title only | Cited by the AME table for N = 2, 3 |
| codetables.de qudit tables, https://codetables.de/QECC/Tables_color.php?q=3&n0=3&n1=11&k0=0&k1=11 | **BLOCKED** | Site reachable; response is the text "currently not available for q=3" (the qutrit table is down) |

## 2. AME states, qutrit, N = 4..12 (task a)

### 2.1 Existence status (SOURCE: Huber-Wyderka table, D = 3 rows)

| N | status | stabilizer? | references listed in table |
|---|---|---|---|
| 2 | yes | yes (Bell) | quant-ph/0312164 |
| 3 | yes | yes (GHZ) | quant-ph/0312164 |
| 4 | yes | yes (Stab, OA, CMDS) | 1306.2879, 1506.08857 |
| 5 | yes | yes | 1306.2879, quant-ph/9703048, 1106.2428, 1708.05946 |
| 6 | yes | yes | 1306.2879, quant-ph/9703048 |
| 7 | yes | yes | 1306.2879, 1106.2428 |
| 8 | **no** (shadow) | - | 1708.06298 |
| 9 | yes | yes | 1106.2428 |
| 10 | yes | yes | 1106.2428 |
| 11 | unknown | - | 1106.2428 ("cannot be a stabilizer state") |
| 12 | **no** (shadow) | - | 1708.06298 |

### 2.2 Explicit AME / 1- and 2-uniform states obtained

**(i) GHZ_3 (1-uniform, N = 3) - SOURCE, Goyeneche-Zyczkowski Eq. (3); verified.**
|GHZ_3> = (|000> + |111> + |222>)/sqrt(3). Real.

**(ii) AME(4,3) = 2-uniform 4-qutrit state, tetracode - SOURCE 1306.2879 Ex. 8 and GZ Appendix B (B1), verified.**
|AME_4> = (1/3) sum_{x1,x2 in Z_3} |x1, x2, x1+x2, 2x1+x2> (mod 3). Nine terms:
|0000> + |0112> + |0221> + |1011> + |1120> + |1202> + |2022> + |2101> + |2210>  (times 1/3).
- Verified: all 2-site reductions equal I/9 (max deviation 0), norm 1, real.
- The two sources give the same nine-term state.
- Stabilizer (CSS, tetracode): X^{(1,0,1,2)}, X^{(0,1,1,1)}, Z^{(1,0,1,2)}, Z^{(0,1,1,1)}.
  Per site: g1X = X^1 I X^1 X^2 ; g2X = I X^1 X^1 X^1 ; g1Z = Z^1 I Z^1 Z^2 ; g2Z = I Z^1 Z^1 Z^1.
  Verified: stabilizer residual 7e-16 on the state.

**(iii) AME(N,3) for N = 5..7, 9, 10 - NOT obtained as explicit objects.** Only existence (section 2.1). The AME(7,3) graph state exists in 1306.2879 Fig. 4 but is figure-only in the fetched text, so its edges were not extracted.

**(iv) 2-uniform / 1-uniform beyond N = 4 - NOT obtained.** GZ Appendix B also gives qudit (d = 4, 5) examples but no further qutrit ones.

## 3. Qutrit stabilizer codes [[N,1,d]]_3 (task b)

Quantum Singleton: [[N,1,d]]_3 needs N - 1 >= 2(d-1). Existence checks below use HG Table 2 and Rains' Theorem 2 (fetched).

### 3.1 [[3,1,2]]_3 - CONSTRUCTED (and matches the simplest qutrit code). Real.

Stabilizer generators: **XXX** and **ZZZ** (X on every site; Z on every site).
- Verified: commuting, rank 2, k = 1, distance d = 2 (normalizer minus stabilizer has minimum weight 2).
- Explicit code-space basis (dim 3, verified orthonormal, XXX and ZZZ act as +1, real):
  - |0_L> = (|000> + |111> + |222>)/sqrt(3)
  - |1_L> = (|012> + |120> + |201>)/sqrt(3)
  - |2_L> = (|021> + |102> + |210>)/sqrt(3)
- Dense check: stabilizer residual 1e-15, single-site marginals I/3, projector real (realdev 9e-16).
- NOTE: the task says Gottesman quant-ph/9802007 contains [[3,1,2]]_3 generators. The full text was searched; it contains no example codes and no `[[` notation. Not confirmed from that source.

### 3.2 [[5,1,3]]_3 - CONSTRUCTED (Hermitian GRS over GF(9)). Complex (not real).

Construction: GF(9) = GF(3)[i]/(i^2+1). A Hermitian self-orthogonal generalized Reed-Solomon [5,2]_9 code (points {0,1,2,3,7} of GF(9), multipliers with v^4 = +/-1) gives a GF(3)-stabilizer by reading each GF(9) symbol a + b i as the per-site pair (x,z) = (a,b).

Stabilizer generators (per site, 5 qutrits):
1. X^1Z^0  X^1Z^0  X^1Z^1  X^1Z^0  X^1Z^0
2. X^0Z^1  X^0Z^1  X^2Z^1  X^0Z^1  X^0Z^1
3. I       X^1Z^0  X^2Z^2  X^0Z^1  X^1Z^2
4. I       X^0Z^1  X^1Z^2  X^2Z^0  X^1Z^1

- Verified: commuting, rank 4, k = 1, distance d = 3 (normalizer minus stabilizer, enumerated); dense stabilizer residual 2e-15; single-site marginals I/3.
- Existence source: HG Table 2 and Theorem 2 give [[6,0,4]]_3 => [[5,1,3]]_3 (pure reduction). The explicit generators above are CONSTRUCTED, not copied.
- Real: NO for this instance. All 72 GRS candidates with d = 3 (over all 5-point subsets and sign patterns) are non-real.
- Real [[5,1,3]]_3 search (random CSS-type): no hit, see section 6.1.

### 3.3 [[7,1,3]]_3 - CONSTRUCTED (random Hermitian self-orthogonal [7,3]_9). Complex.

Stabilizer generators (per site, 7 qutrits):
1. X^2Z^2  X^1Z^0  I       X^0Z^1  X^1Z^2  X^2Z^2  X^0Z^2
2. X^1Z^2  X^0Z^1  I       X^2Z^0  X^1Z^1  X^1Z^2  X^1Z^0
3. X^1Z^0  X^1Z^1  X^1Z^1  I       X^2Z^0  X^1Z^1  X^2Z^0
4. X^0Z^1  X^2Z^1  X^2Z^1  I       X^0Z^2  X^2Z^1  X^0Z^2
5. X^2Z^1  X^1Z^1  X^0Z^2  X^1Z^0  I       X^1Z^2  X^0Z^1
6. X^2Z^2  X^2Z^1  X^1Z^0  X^0Z^1  I       X^1Z^1  X^2Z^0

- Verified: commuting, rank 6, k = 1, distance d = 3; dense stabilizer residual 2e-15; single-site marginals I/3. Not real.
- Existence: established by this construction (the random search found it on the first attempts).

### 3.4 [[9,1,5]]_3 - NOT OBTAINED (existence established from sources; explicit generators missing).

- Existence: HG Table 2 gives the qutrit QMDS parent [[10,0,6]]_3 (Glynn code, ref [70] of HG, not fetched). HG Theorem 2 (Rains) gives ((n-1, DK, d-1))_D from a pure ((n,K,d))_D, so ((10,1,6))_3 => ((9,3,5))_3 = [[9,1,5]]_3.
- Attempts (no success):
  - GRS of length 9 on all of GF(9): exhaustive over all 512 sign patterns, no Hermitian self-orthogonal [9,4]_9 code.
  - Cyclic length-10 codes over GF(9): exhaustive over all monic degree-5 divisors of x^10 - 1, no Hermitian self-dual [10,5] code, so no shortened [[9,1,5]].
- Missing: explicit generators. Route to try next: reproduce the Glynn 10-arc parent, or cite it from HG ref [70].

### 3.5 Other N

- [[4,1,?]] and [[6,1,?]] not requested and not computed.
- Quantum Singleton and HG-style bounds used only for the existence arguments above.

## 4. Qubit-encoding ((N,2,d))_3 codes (task c)

- No non-stabilizer qutrit ((N,2,d))_3 code was found in the fetched texts. Cross et al. 0708.1021 (CWS) contains only qubit examples (its text has no qutrit/qudit examples). Rains quant-ph/9703048 has no non-additive qutrit ((N,2,d)) example.
- K = 2 is not a power of 3, so any 2-dimensional qutrit code is automatically NOT a stabilizer code. Non-stabilizer is therefore automatic for K = 2.
- **Derived, verified:** ((3,2,2))_3 = span{|0_L>, |1_L>} from section 3.1.
  - Basis: (|000>+|111>+|222>)/sqrt(3) and (|012>+|120>+|201>)/sqrt(3).
  - Verified: random superpositions have all single-site marginals equal to I/3 (max deviation 2e-16).
  - Real: yes (both vectors are real).
- Derived, not written out: ((5,2,3))_3 and ((7,2,3))_3 as any 2-dim subspace of the section 3.2 / 3.3 code spaces. Same argument applies (distance preserved under taking subspaces).
- The marginal-I/3 property for every vector in a d >= 2 code follows from the Knill-Laflamme condition (single-site errors give a logical-state-independent reduced state). It was verified numerically for ((3,2,2))_3 only.

## 5. Other sources checked

- **Gottesman quant-ph/9802007:** general theory (fault-tolerance for prime d); no explicit [[5,1,3]]_3 or [[3,1,2]]_3 generators, no code examples. The task's premise is not supported by the text.
- **Ketkar et al. quant-ph/0508070:** existence theory for [[n,k,d]]_q (quadratic-residue, Melas-type, [[23,1,d]]_3 example). No explicit small qutrit generators found.
- **Rains quant-ph/9703048:** Theorem 10 (pure [[n,1,(p'+1)/2]]_p MDS for quadratic-residue cyclic codes); no explicit qutrit generators in text.
- **Cross et al. 0708.1021 (CWS):** qubit codes only (e.g. ((5,6,2))_2). No qutrit examples in text.
- **arXiv:1506.08857, 1708.05946:** cited by the AME table; not used for explicit generators in this pass.

## 6. Real-ness flags (task d)

| Object | Real? | Basis |
|---|---|---|
| GHZ_3 (1-uniform, N=3) | yes | amplitudes 1/sqrt(3) |
| AME(4,3) tetracode state (2-uniform 4 qutrits) | yes | all amplitudes 1/3; GZ B1 is the same state |
| [[3,1,2]]_3, code basis | yes | verified (projector realdev ~1e-15) |
| ((3,2,2))_3 subcode | yes | both basis vectors real |
| [[5,1,3]]_3 (GRS, section 3.2) | **no** | projector realdev 0.99 |
| [[7,1,3]]_3 (section 3.3) | **no** | projector realdev 0.999 |
| [[9,1,5]]_3 | unknown | no generators |

- Known real constructions: CSS-type qutrit codes (X-part and Z-part from ternary linear codes) are real by construction, since C = -C in each part. AME(4,3) is of this type (the tetracode). The |chi_L> = sum_{x in L}|x> form in the task is exactly the tetracode state for L = tetracode.
- Real [[5,1,3]]_3 (CSS-type search): no hit, see section 6.1 below.

### 6.1 Real [[5,1,3]]_3 search status

- A random CSS-type search (A-part and B-part ternary codes, X-type A and Z-type B with A perp B, dims summing to 4) ran 30000 trials and found no [[5,1,3]]_3 with d = 3. Treat real [[5,1,3]]_3 as NOT FOUND. This is not a proof that none exists; the search was random, not exhaustive.

## 7. Blocked / not accessible

- codetables.de qutrit table: https://codetables.de/QECC/Tables_color.php?q=3&n0=3&n1=11&k0=0&k1=11 returns "currently not available for q=3". Qudit-section data for [[N,1,d]]_3 was not obtained.
- Glynn 10-arc parent for [[10,0,6]]_3 (HG ref [70]) was not fetched; not blocked, just not pursued.

## 8. Not committed

This file was written only. No git commit was made.
