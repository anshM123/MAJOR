# agentO1 brief: the four-state inequality (O1) — beat the pairing obstruction

Read first: lemma/agentS1/PROOF.md (Theorems 2, 3, 4 and Remark 3.1 — the pairing obstruction), lemma/agentOVR/PROOF.md
(Prop 5: AH_tw on orthogonal-site frames ⟺ (O1); Lemma 1/Theorem 1 anchored mechanism), lemma/agentSLT/PROOF.md (Lemma R),
lemma/agentTWB/PROOF.md (budgets, Theorem A), lemma/agentSV/NOTES.md last sections.

Target (t = 2/3, ideally all t ≤ 1/√2; all m, d): for unit φ₀, φ₁, χ₀, χ₁ on m sites,
  (O1)   t|⟨φ₀χ₁|G|φ₁χ₀⟩| ≤ tB_t + √(e(φ₀,χ₀)·e(φ₁,χ₁))
(exact definitions as in agentOVR Prop 5). Proved when φ₀ = φ₁ or χ₀ = χ₁ (agentS1 Thm 4); NUMERICAL m ≤ 6.
(O1) ⟺ AH_tw on ALL orthogonal-site frames u_k = |k⟩φ_k, v_k = |k⟩χ_k, all n.

The obstruction: any argument feeding PRODUCT superpositions Φ⊗X (Φ ∈ span φ, X ∈ span χ) into SLT/Theorem 2 produces
energies of all four pairings, so yields only the pairing average (Theorem 3). AH needs the complementary energies only.
Ideas to test (numerically first):
 - Non-product (entangled-in-the-two-copy-space) superpositions aφ₀χ₀ + bφ₁χ₁ fed into a two-copy SLT-type statement for a
   general vector Ψ ∈ H⊗H (not φ⊗χ): first find the right generalisation of SL_t/ST_t to arbitrary Ψ (with e = ⟨Ψ|Â|Ψ⟩) and
   test it; Π_∅-symmetrisation identities as in Thm 2 step 2.
 - Extend Theorem 4's exact M-form expansion to φ₀ ≠ φ₁ (U = (|0⟩φ₀, |1⟩φ₁)); find the extra terms and whether S1⁺'s
   Re ŵ strengthening or the dropped n₋ slack in (★) pays for them.
 - Rotate the core site c: in a rotated basis U is a general frame entangled across c|R; Theorem 4 handles V arbitrary
   when U is product across c|R — find a symmetric generalisation where neither side is product but both have a one-site core.
 - Interpolation/convexity in the overlap ⟨φ₀|φ₁⟩, or reduction to the anchored case (Lemma 1: P|00⟩ = 0 ⇒ g = −2|P₀₁,₁₀|).
Prove what survives. If (O1) itself is false somewhere, report the exact counterexample (search with φ's fixed to products
AND free — random starts have missed counterexamples before).

Rules: label PROVED / NUMERICAL / CONJECTURE / REFUTED with exact counterexamples. Deliver PROOF.md, RESULTS.md, check script
+ .out (python3 -I). Work only in lemma/agentO1/; files < 10MB; no commits. Don't touch lemma/agentEXT (running).
End with what is proved for all m/n and the single remaining gap.
