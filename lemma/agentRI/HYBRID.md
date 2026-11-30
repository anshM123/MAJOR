# HYBRID: extraction by bounded conditioning (agentRI, 30 Nov 2026)

Target (coordinator's retarget): every real strongly balanced rank-two Π with q_N(Π) ≤ −δ‖Π‖² should split into
e^{o(N)} structured branches plus branches that carry no Werner score, keeping rank-two residual contractions and a
small escaped weight, so that the user's collapse (A) / hybrid bound (C) push the negative margin to smaller N.

Inputs taken as true (not re-verified): `user_notes/COLLAPSE_AND_HYBRID.md` (A), (C), stabilizer-pair removal, the
V_cat + V_rand counterexample; `user_notes/TWO_THIRDS_AND_FRAME.md` (liminf β_N ≥ (2/3)ℓ, six-frame identity);
`user_notes/STRONGLY_BALANCED.md` (click moments, decorrelated-subset theorem). Classical input: Brandão–Harrow,
arXiv:1310.0017, Lemma 19 (self-decoupling), as quoted in `transfers/TRANSFERS35_fulltext.md` l. 25–27.

Labels: [proved] (argument here, given the inputs), [numerical], [conjectured]. Prior attempts along these lines in
the repo: OBSTRUCTIONS.md mentions flags only as encodings (l. 96, 121, 788) and the "flag contradiction" was found
circular (WORKING_NOTES entry ~6361–6370: "decoupled limit inherits badness"); no regularity / energy-increment
argument appears in the repo or in WORKING_NOTES (searched: flag, regularity, dichotomy, energy increment).

---

## 0. Summary

1. **[proved] Theorem H1 (extraction without interference).** Measure a random set S of fewer than k sites of the
   doubled vector vec C with a fixed finite product POVM Λ that refines the click measurement {P_Ω, I − P_Ω}. This
   writes q_N(C)/‖C‖² EXACTLY as a mixture over ≤ 25^k branches of residual ratios q(C_y)/‖C_y‖², with
   C_y = ⟨u|C|v⟩ (product contraction, rank ≤ 2), plus click-on-S terms of total size ≤ k/(2N). There are no cross
   terms between branches and no escaped weight. Self-decoupling forces every branch whose residual click density is
   ≥ c to have |ratio| ≤ o(1). Hence, if q_N(C) ≤ −δ‖C‖², some branch C_y on N − |S| sites has
   - ratio ≤ −δ + err, with err = k/(2N) + 2^{−s} + [1/(4(N−k)) + √(ln 25/(2k))]/(c − s/(N−k))², and
   - click density ≤ c.

   With c = N^{−1/10} and k = N^{1/2}, err → 0. The structured side of the decomposition is therefore "low click
   density", which is weaker than "separated product flags". The random side generalises (C): it is any
   decorrelated branch of linear click density.
2. **[proved] Lemma H2 (exact orthogonal-support collapse).** Suppose that at every site of A, ran C ⊂ U_i ⊗ … and
   ran C† ⊂ U_i^⊥ ⊗ …. Then q_N(C) = Σ_{αβ} q_{N−|A|}(C_{αβ}), with blocks C_{αβ} of rank ≤ 2 and Σ‖C_{αβ}‖² = ‖C‖².
   Exact low density (zero clicks on A) is exactly this situation.
3. **[proved] Lemma H3 (cheap removal).** Removing a set A by no-click contraction costs at most E[K_A] (the expected
   number of clicks on A) in the margin.
4. **The gap [conjectured, two forms].**
   - (H4) Low click density together with ratio ≤ −δ′ should allow removing all but O(c)·n sites at o(1) cost.
   - (H5) A cleaner sufficient form: for real strongly balanced Π near the 2/3 extremum, the weight W_G of the
     low-density branches in H1 is ≤ 2/3 − η. Then the averaged branch ratio is ≤ (2/3)ℓ/(2/3 − η) < ℓ, which
     contradicts the definition of ℓ, so ℓ = 0 (EP).
   - What is proved: W_G ≤ 5/6 + o(1), from the per-site click bound p_i ≤ 2/3 for rank two (§3).
5. **[proved/analytic] Counterexample check (b).** V_cat + V_rand decomposes exactly, with escaped weight 0:
   - 12 cat flags, whose within-basis off-diagonal dyads are zero-click, so they are low-density branches;
   - one random branch (χ_L, ⌊m/10⌋-uniform), which stays dense and decorrelated after conditioning on k ≪ m sites.

   This is consistent with H1. Caveat: some flag vectors coincide across bases, so the separation of those branches
   comes from the tags, not from per-site distance.
6. **[numerical] Near-minimisers at N = 5, 7** (agentIND):
   - the exact branch identity holds to 1e−16;
   - the planes are entirely of the "random" type: residual densities 0.106–0.112 (≈ 1/9) and mean pair covariance
     ≤ 0.0016;
   - their positivity comes from N/9 < 1 (few clicks are typical), not from any structure. This is the small-N regime
     where H1's error terms are useless.

---

## 1. The click process and an exact branch decomposition [proved]

Let C have rank ≤ 2 on N qutrits and ξ = vec C/‖C‖. On a doubled site put P_Ω = |Ω⟩⟨Ω|/3 and Q = I − P_Ω. The Werner
factor is W = I − (3/2)P_Ω = Q − ½P_Ω. So with X_i = 1{click at i} (the commuting measurements {P_Ω, Q}) and
K = ΣX_i,

    q_N(C)/‖C‖² = E[(−½)^K],   Pr(all of T click) = 3^{−|T|}‖Tr_T C‖²/‖C‖².

For a balanced projector, Pr(K = k) = 2A_{N−k}/3^N, so the click law is the reversed A-enumerator. At the fake
N = 9 LP point, Pr(K = 0) = 0.234 and Pr(K = 1) = 0.711.

**A refining product POVM** (`povm.py`, checked): Λ_0 = P_Ω, and Λ_{(b,k,l)} = (1/3)|e_{bk}⟩⟨e_{bk}| ⊗ conj|e_{bl}⟩⟨e_{bl}|
for k ≠ l over the four qutrit MUBs b. There are 24 elements, they sum to Q exactly, and the alphabet has size 25.
Measuring Λ at every site gives a joint law of Y ∈ {0, …, 24}^N, with X_i = 1{Y_i = 0}.
- **Residuals.** Conditioning on y_S with no click on S leaves the outcome law of the normalised vector
  vec(C_{y_S}), where C_{y_S} = ⊗_{i∈S}⟨e_{b_ik_i}| · C · ⊗_{i∈S}|e_{b_il_i}⟩. It has rank ≤ 2, and
  Pr(y_S) = 3^{−|S|}‖C_{y_S}‖²/‖C‖².
- **Click outcomes.** A click at i ∈ S leaves 3^{−1/2}Tr_i C, also of rank ≤ 2.
- **Exact identity.** With φ(y_S) = E[(−½)^{K_R} | y_S] = ratio(C_{y_S}):

      q_N(C)/‖C‖² = Σ_{y_S} Pr(y_S) (−½)^{k_S(y_S)} φ(y_S).                                          (1.1)

  The branches form a classical mixture: there is no interference and nothing escapes. `hybrid_num.py` checks (1.1)
  on the N = 5, 7 planes to 1e−16.

## 2. Theorem H1 [proved, given BH Lemma 19]

Fix integers k < N/2 and s ≥ 1, and c ∈ (0, 1). Draw k′ uniformly from {0, …, k−1}, then S as a uniformly random
k′-subset. Write R = S^c, n = |R|. For a branch y = y_S put

    ρ(y) = E[K_R | y]/n   (click density),   Γ(y) = average over ordered pairs a ≠ b in R of |Cov(X_a, X_b | y)|.

(i) **Clicks on S are rare.** Given the configuration, E_S[k_S | K] ≤ K k/N. Since |(−½)^K| ≤ 2^{−K} and
    max_K K2^{−K} = ½,

        |E[(−½)^K 1{k_S ≥ 1}]| ≤ k/(2N).

(ii) **Dense decorrelated branches are invisible.** Var(K_R | y) ≤ n/4 + n²Γ(y). For ρ(y) > c, Cantelli gives
     Pr(K_R ≤ s | y) ≤ (1/(4n) + Γ)/(c − s/n)². Since |E(−½)^{K_R}| ≤ Pr(K_R ≤ s) + 2^{−s},

         |φ(y)| ≤ (1/(4n) + Γ(y))/(c − s/n)² + 2^{−s}.

(iii) **Self-decoupling.** BH Lemma 19 with μ uniform gives E_{k′,S,y} E_{a,b} I(Y_a : Y_b | y) ≤ (1/k)·ln 25.
      Data processing and Pinsker give |Cov(X_a, X_b | y)| ≤ TV ≤ √(I(Y_a:Y_b | y)/2). Jensen then gives
      E Γ ≤ √(ln 25/(2k)).

(iv) **Assembling.** Split (1.1) over no-click branches into G = {ρ ≤ c} and D = {ρ > c}:

         Σ_{y∈G} Pr(y) φ(y) ≤ q_N(C)/‖C‖² + k/(2N) + 2^{−s} + (1/(4n) + √(ln 25/(2k)))/(c − s/n)²,

     averaged over the random S. Since Σ_G Pr ≤ 1, some S and some y ∈ G have φ(y) ≤ q/‖C‖² + err. ∎

**Consequences.**
- The residual has rank ≤ 2, lives on N − k′ ≥ N − k sites, and has click density ≤ c.
- The branch count is ≤ 25^k. For k = o(N) this is e^{o(N)}.
- With c_N = N^{−1/10} and k_N = N^{1/2}, err → 0. So the margin is kept up to o(1), with density → 0.
- **Amplification.** If W_G = Σ_{y∈G} Pr(y) (averaged over S), then some good branch has
  φ ≤ (q/‖C‖² + err)/W_G.
- H1 does not use balance. It applies to any rank-two C, and so to the user's residuals at every iteration.
- **H1 alone is not a reduction.** Padding by |0⟩⟨1| at every extra site preserves the ratio and makes the click
  density → 0 at no cost. So "negative and low-density" is no progress unless the low-density sites can be removed
  (H4), or unless the good weight is bounded away from 1 (H5). For a balanced Π the density drop from 1/9 to c is real
  information: it says the negativity lives entirely on branches that are nearly off-diagonal at most sites.

## 3. Low density, orthogonal supports, and what is still missing

**Lemma H2 (exact orthogonal-support collapse) [proved].** Suppose that at every i ∈ A there is a subspace U_i ⊂ ℂ³
with ran C ⊂ (⊗_{i∈A}U_i) ⊗ H_R and ran C† ⊂ (⊗_{i∈A}U_i^⊥) ⊗ H_R. Then every partial trace over a nonempty J ⊆ A
vanishes, because each site-i contraction pairs a U_i vector with a U_i^⊥ vector. So M_{1/2}^{⊗A} acts as the
identity, and q_N(C) = Σ_{α,β} q_R(C_{αβ}) for C = Σ|α⟩⟨β| ⊗ C_{αβ}. The blocks have rank ≤ 2 and
Σ‖C_{αβ}‖² = ‖C‖². It is the off-diagonal analogue of the user's stabilizer-pair removal, and it contains the GHZ/cat
off-diagonal flags (U_i = span{e_0}, U_i^⊥ = span{e_1, e_2}).

**Lemma H3 (cheap removal) [proved].** Measuring A ⊆ R with Λ and keeping only the no-click outcomes gives, from (1.1),
Σ_{no click on A} Pr·φ ≤ q/‖C‖² + E[2^{−K_A}1{K_A ≥ 1}] ≤ q/‖C‖² + E[K_A]. So any set with total click mass ≤ η is
removable at cost η.

**Gap H4 [conjectured].** One wants: if a rank-two C on n sites has ratio ≤ −δ′ and click density ≤ c, then a residual
on O(c)n sites (or ≤ n/2 sites) has ratio ≤ −δ′ + o(1).
- **Why H3 does not suffice.** In C₀ ⊗ (⊗|f_i⟩⟨g_i|) with |⟨g_i|f_i⟩|² = 3ε at every padded site, every site has
  click probability ε. Removal by no-click contraction then costs εn, which is not small.
- The ratio is multiplied by ∏(1 − 3ε/2), so the "right" removal (contract against the dominant flag vectors f_i, g_i,
  i.e. Lemma H2 after projection) amplifies the margin. A proof of H4 therefore needs the user's flag collapse (A) at
  approximate orthogonality, with error ∑ over sites controlled multiplicatively rather than additively.

**Target H5 (sufficient, cleaner) [conjectured].** For real strongly balanced Π with ratio ≤ (2/3 + η₀)ℓ, the
low-density weight satisfies W_G ≤ 2/3 − η. Then H1's amplification gives a residual with ratio
≤ (2/3 + η₀)ℓ/(2/3 − η) + o(1) < ℓ for small η₀, so ℓ = 0.
- **What is proved.** Over branches, the residual densities average to the unconditional density 1/9 − O(k/N).
  Rank-two operators have per-site click probability ≤ 2/3 (attained by P₂ ⊗ ψψ*). So
  W_D ≥ (1/9 − c)/(2/3) and W_G ≤ 5/6 + o(1).
- **What is missing.** The step from 5/6 to below 2/3 needs the dense branches to have density ≤ 1/3 − η′ on average,
  i.e. to be "PSD-like" rather than P₂-concentrated.
- **Remark.** The constant 2/3 is the same as the GHZ no-click probability that makes the user's 2/3 theorem sharp. In
  the GHZ-padded balanced examples the low-density weight is exactly that no-click mass, so H5 cannot hold on them
  with room. It must use that the balanced Π is near-extremal.

## 4. The counterexample V = (V_cat + V_rand)/√2 (task b) [analytic]

**Structured part.** V_cat consists of 12 flag branches |v_{ja}⟩^{⊗m} ⊗ |T_{ja}⟩⟨u_j| (j the basis, a the vector).
- Within a basis the flag vectors are orthogonal at every site, so the dyads f_{ja}f_{ja′}† (a ≠ a′) have zero clicks
  on the m flag sites. These are exactly the H2-type low-density branches.
- Across bases the per-site overlaps are |⟨v_{ja}|v_{kb}⟩|² ∈ {0, ¼, ½, 1}, and some flag vectors coincide across
  bases (for example |2⟩^{⊗m} lies in basis 0 and in the 01-rotated basis). So per-site separation D is NOT Ω(m)
  for every pair. Those branches are separated only by the orthogonal tags T_{ja}, which act as a block flag of fixed
  size. (A) then applies to the merged (flag, tag) branches with D counted on the tag blocks plus the sites where the
  bases differ.
- Diagonal dyads f f† are product states. Their clicks are independent with density ≥ 1/9, so they are dense,
  decorrelated and invisible (ratio ~ 2^{−m}).

**Random part.** χ_L is ⌊m/10⌋-uniform. After conditioning on k ≪ m/10 sites it is still uniform on every pair, so
Cov = 0 and the density is 1/9: an H1 "dense decorrelated" branch, and (C) applies.
- Cross dyads with the flags: the overlap ⟨χ_L | v^{⊗m}⟩ is exponentially small in m for generic L (heuristic, not
  checked).

**Bookkeeping.** The decomposition into 12 flags plus 1 random branch is exact (escaped weight 0, not ½). Its branch
count is 13, and the user's bound ½ + M/(2·3^{|A|}) on flag-captured weight is consistent with it: the random branch
carries the other half, with no Werner score. So the counterexample does not obstruct the hybrid form. It only
obstructs "flags alone".

## 5. Numerics on near-minimisers (task c) [numerical]

`hybrid_num.py` (planes from `agentIND/min_M*_bal_strong_*.npy`; conditioning on site 0 with the 25-outcome Λ):

| plane | N | ratio q/‖Π‖² | click law P(K=0), P(K=1), P(K=2) | mean pair Cov | residual densities | residual ratios |
|---|---|---|---|---|---|---|
| M5 s11_0 | 5 | 0.3169 | 0.524, 0.428, 0.031 | 0.0014 | 0.108–0.111 | 0.399–0.731 |
| M5 s11_1/2/7 | 5 | 0.316 | same to 3 digits | 0.0015 | 0.106–0.112 | 0.391–0.742 |
| M7 s31_0 | 7 | 0.1963 | 0.408, 0.462, 0.091 | 0.0000 | 0.1109–0.1111 | 0.248–0.506 |
| M7 s31_1 | 7 | 0.2053 | 0.411, 0.455, 0.096 | 0.0004 | 0.109–0.112 | 0.252–0.480 |

(The normalisation is q/‖Π‖² = q/2. The minima of q are 0.63 (N = 5) and 0.39–0.41 (N = 7), as in ZR.)

The near-minimisers are entirely "random type": decorrelated (mean pair covariance ≈ 0, nearly 2-uniform; cf.
`agentIND/struct_M7_s0.log`, where 15 of 21 pairs are exactly uniform), with density 1/9 in every branch and no
low-density branch. A greedy flag decomposition captures nothing useful. With N/9 < 1, "few clicks" is the typical
event, so (C)/H1's invisibility estimates are vacuous at these sizes. The extraction picture can only bite at
N ≫ 9. This matches the RI.md finding that at N ≤ 9 positivity is certified by relaxations, not by structure.

## 6. Files

`povm.py` (refining product POVM, checked), `hybrid_num.py` (click laws, conditioning, identity (1.1)).
Everything else is in RI.md.
