# Compression lemma: numerical test (ideaP)

Claim tested: for rank-2 C on (C^3)^{⊗k}, exists copy i and rank-2 P,Q with
r((P_i⊗I) C (Q_i⊗I)) ≤ r(C), where r(C)=q_k(1/2,C)/‖C‖².

Files: core.py (r, compression, optimiser, adapted starts), mini.py (minimisers of r, from mk_test.py code),
run_random.py (random rank-2 C), run_hard.py (near-minimisers and rank-2 perturbations, variants),
adversary.py (hill-climb maximising gap = best_compression − r(C)), sanity.py.
Results: results/*.log, results/*.json. Data: data/*.npy (gitignored).

Variants: single = one copy, P,Q free (12 real params); pqeq = P=Q; unit = plus conjugation by
unitaries on other copies (a symmetry of r, so this is a genuinely larger search); pair = rank-2 compression
on two copies at once; adapted = top-2 and bottom-2 eigenprojectors of Tr_{¬i}(Π_ran C) and Tr_{¬i}(Π_ranC*).

## Results (no violation found)

| test | n | lemma holds | worst gap (best − r) | notes |
|---|---|---|---|---|
| random C, k=2, single | 40 | 100% | −0.198 | mean best/r = 0.55 |
| random C, k=3, single | 24 | 100% | −0.125 | mean best/r = 0.75 |
| random C, k=3, pair | 24 | 100% | −0.270 | mean best/r = 0.46 |
| random C, k=3, P=Q | 24 | 100% | −0.107 | mean best/r = 0.76 |
| random C, k=3, +unitaries | 24 | 100% | −0.113 | mean best/r = 0.75 |
| random C, k=3, adapted starts only | 24 | 100% | ≤ −0.110 | adapted choice alone suffices here |
| minimisers of r (t=½), k=2 (8 saved) | 8 | 100% | ≈ −1e-11 | r ≈ 3e-11..3e-10, best ≈ 2e-11 |
| perturbed minimisers, rank-2 kept, k=2, ε=1e-3..1e-1 | 48 | 100% (all 4 variants) | ≤ −5.7e-7 | r ∈ [1e-6, 2e-2] |
| perturbed minimisers, k=3, ε=1e-2, 1e-1 | 12 | 100% (all 4 variants) | ≤ −4.7e-5 | r ∈ [1e-4, 1.3e-2] |
| adversary (hill-climb on gap), k=2 single / P=Q | 150 steps each | — | max gap −0.129 / −0.123 | no violation |
| adversary, k=3 single | 60 steps | — | max gap −0.096 | no violation |

Local support: all tested rank-2 C with random factors had local rank 3 at every copy (the "full support" case).
All perturbed minimisers too.

## Caveats

- Near the minimisers r ≈ 0 to 1e-10, so the lemma is tight there and the numerics cannot distinguish
  "r' ≤ r" from "r' = r" at the 1e-11 level. The 1e-9 tolerance used for "holds" is larger than r itself there,
  so the near-zero "holds" entries are not a sharp test. The meaningful part is that compressions land on r' ≈ 0 too.
- Random C are far from the r≈0 boundary (r ~ 0.5–0.9), where compression lowers r by a lot. That is an easy regime.
- The adversary is a local hill-climb from random starts; it climbs to gap ≈ −0.1 and stops. It is evidence,
  not a proof search.
- Earlier run of the perturbation test used full-rank noise on C (rank 9) and produced spurious negative r; those
  numbers were discarded. The reported perturbation numbers use factor-level perturbations (rank stays 2, asserted).
- The averaging failure you predicted (random P=Q) was not separately re-checked; the tests here use optimised or adapted P, Q.

## Verdict

The compression lemma (strong form, single copy, rank-2 P and Q, optimised or top-2 adapted) survives every test run:
random C at k=2,3; near-minimisers and rank-2 perturbations at k=2,3; adversarial hill-climb at k=2,3.
The variants (P=Q, unitaries on other copies, pair compression) also survive. The adapted top-2 choice alone
succeeded in every random test. Failures would be needed at near-zero r to confirm or refute the sharp form;
the numerics are not sharp enough there to settle it.
