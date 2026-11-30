# User's result, 30 Nov 2026 (5): cat-padding obstruction to Σp_i localisation (taken as given)

- **Setting.** s = 2/5 and p_i = ‖Tr_i C‖²/(3‖C‖²). Suppose a negative witness C exists: q = −d‖C‖² with d > 0.
- **Padding operator.** Take m even and B = uv†, where
  - u = √(1−2ε)|0^m⟩ + √ε|1^m⟩ + √ε|2^m⟩,
  - v = √ε|0^m⟩ + √(1−2ε)|1^m⟩ + √ε|2^m⟩.
  - Every padded site is thick (full local support).
- **Score of B.** With τ = 2ε − 3ε² and η = |⟨u,v⟩|²:
  - q_{m,s}(B) = 1 − τ + τ(1−s)^m + (η−τ)(−s)^m, which is ≥ 1 − τ for even m.
- **Consequence.** C ⊗ B has rank 2 and margin d(1−τ) > δ. Every added site has p_i = τ/3. So Σ_{i∉A, thick} p_i ≥ (m−7)τ/3 → ∞ for every |A| ≤ 7.
- **Conclusion.** A Σp_i-localisation lemma for every negative witness is false, conditionally on a witness existing. Proving it for every δ would already be the full result. The irrelevant high-density components must be stripped first.
- The user also reports a corrected lemma: for a witness reduced by no-click contractions, the total density is bounded, but not yet concentrated on 7 sites. Details still to come.

## Coordinator's note
- In the cat padding, clicks on B are block-correlated: K is ~0 or ~m. So B adds almost no SINGLE-click mass.
- H4's core-positivity statement and (DDE) are phrased in terms of single-click mass, P(K = 1 with the click outside the core) ≥ 5δ − 0.04·P(K ≥ 3). They are not phrased in terms of Σp_i.
- So the cat padding obstructs the Σp_i version, which was the coordinator's phrasing, but not the single-click-mass version.
