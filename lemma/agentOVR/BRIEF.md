# agentOVR brief: an OPERATOR-VALUED Lemma R for case (E), all n

Read first: lemma/agentSV/NOTES.md (route; last sections SLT, POL); lemma/agentSLT/PROOF.md (Lemma R — scalar pattern-law proof of the
spectator lemma for all m); lemma/agentTWB/PROOF.md (CGSL_tw/AH_tw statement, budget B_t, Theorem A, Prop F, threshold 1/√2);
lemma/agentCGSL/lemma_check.py (g via Wootters); agentCCKW, agentFOS, agentPOL (first-order results).

Setup. Orthonormal 2-frames U, V: C² → (C^d)^{⊗n}. Π_T = ⊗_{j∈T}P^a_j ⊗_{j∉T}P^s_j (two copies). Define 4×4 PSD
  Q_T := (U⊗V)† Π_T (U⊗V)   (a POVM on C²⊗C²: Σ_T Q_T = I₄).
Then (verify!) Σ_{S≠∅} t^{|S|} L_S = Σ_T (λ^{|T|} − 1) Π_T with λ = 1+2t, so the AH_tw target is
  (AH_tw)   g( Σ_T (λ^{|T|} − 1) Q_T ) ≥ −2t·B_t,   B_t = Σ_{K odd} t^{|K|−1} D^K_U D^K_V,
with g(P) = inf_{|det M|=1} ⟨vec M|P^Γ|vec M⟩ = signed Wootters concurrence (concave, superadditive, NOT Loewner-monotone).
(Check the exact convention for P_S, Γ and the factor t against agentTWB code before anything else.) AH_tw ⇒ AH ⇒ SV ⇒ the Werner result.

Known constraints on the operator law {Q_T}: Σ_T Q_T = I; Σ_T(−1)^{|T|}Q_T = compressed global swap (U⊗V)†F_[n](U⊗V);
Σ_{T∋j} Q_T = compressed P^a_j (first-order, single-site); odd-|T| parts tied to the wedges D^K.
In the scalar (product-cut / spectator) case these reduced to: P(odd) ≤ ½, mean = ½Σc_j, p₀ bounds — and Lemma R closed it exactly
at t ≤ 1/√2 via the linear minorant h_k ≥ h₁ + D(k−1) (equality at k = 1, 2).

Idea to test FIRST (numerically, adversarially, n = 3..6 at d = 2, n = 3 at d = 3, all TWB families incl. GHZ_n, W-core, F1-W, Bell):
 (i) Loewner split: Σ_T(λ^{|T|}−1)Q_T = [first-order part: h₁(I − Q_∅) + D(Σ_j Q^{(j)} − (I − Q_∅))]·t/(1−t)-scaled + R, with
     R = Σ_{|T|≥3} r(|T|)Q_T ⪰ 0, r(k) = κ-scaled (λ^k − 1) − h₁ − D(k−1) ≥ 0. Then superadditivity: g(total) ≥ g(first-order part) + g(R).
     Is g(first-order part) ≥ −(something) controlled by the proven first-order results, and g(R) ≥ −2t·(Σ_{|K|≥3 odd} t^{|K|−1}D^KD^K)-ish?
     Find exactly which split (if any) passes all tests; find the sharpest per-level budgets.
 (ii) If superadditive splitting loses too much (it lost badly per-pattern in TWB: GHZ₃ −9.2), find the coarsest grouping that survives
     (e.g. by |T| level, or even/odd), and an operator analogue of the parity constraint that pays for the odd levels.
 (iii) Any genuinely operator-valued generalisation of Lemma R (law of X replaced by the POVM; scalars replaced by g of partial sums).
Prove whatever survives, for ALL n. Rank 2 / two-frame structure must be used.

Rules: test before proving; every prior lemma that passed random samples died on a targeted family. Label PROVED / NUMERICAL /
CONJECTURE / REFUTED with exact counterexamples. Deliver PROOF.md, RESULTS.md, check script + .out verifying each step
(python3 -I). Work only in lemma/agentOVR/; files < 10MB; no commits. Do not duplicate lemma/agentSHD (PSD u = v shadow; running).
End with what is proved for all n and the single remaining gap.
