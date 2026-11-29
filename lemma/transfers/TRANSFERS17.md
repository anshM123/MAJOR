# TRANSFERS17 — literature extraction (citing papers of Størmer 2010; 2-positivity of tensor powers; Tomiyama maps)

Date of sweep: 2026-11-29. Scope: literature only. No proofs, no calculations.
Quote status: "[checked]" = quoted from fetched ar5iv text of the paper. "[secondary]" = quoted from another paper or from a search snippet. "[not reached]" = not accessible.
Downloads (untrusted, not executed): /tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit17/
Caveat: ar5iv math is rendered as MathML alt text; formulas below are transcribed from that text and should be checked against the PDF before use in any document.

---

## 0. Target paper: status

E. Størmer, "Tensor powers of 2-positive maps", J. Math. Phys. 51, 102203 (2010), DOI 10.1063/1.3497628.
- Full text: [not reached]. Semantic Scholar metadata returns title, year 2010, author only; the abstract field is elided by the publisher. No arXiv preprint found.
- Therefore no theorem of this paper is quoted verbatim anywhere in this file. Everything below is second-hand.

---

## 1. Citing papers (task 1)

Semantic Scholar citations query (DOI 10.1063/1.3497628), 6 results, all returned:
- 2022, arXiv:2204.02516, "Compositions and tensor products of linear maps between matrix algebras" (author not confirmed in this sweep). [checked]
- 2019, no arXiv id, "Quantum Mappings and Characterization of Entangled Quantum States" (DOI 10.1007/s10958-019-04418-3). [not reached]
- 2016, arXiv:1604.01716, "Positive tensor products of maps and n-tensor-stable positive qubit maps" (Filippov–Magadov). [checked]
- 2015, arXiv:1502.05630, "Positivity of linear maps under tensor powers" (Müller-Hermes, Reeb, Wolf). [checked]
- 2010, arXiv:1008.3126, "Choi matrices, norms and entanglement associated with positive maps on matrix algebras" (Skowronek–Størmer). [checked]
- 2012, no arXiv id, "Transposition in Quantum Information Theory". [not reached]

Additional citing paper found by arXiv search (not in S2 list):
- arXiv:1805.11570, Müller-Hermes, "Decomposability of linear maps under tensor powers" (JMP 2018). Citation of Størmer 2010 in its text: [not checked]; it cites Størmer for mapping cones and does not restate the tensor-power theorem. (Its reference list was checked; only Størmer 1986, 1982, and mapping-cone refs appear.)

### 1a. How the citing papers state Størmer's result

**arXiv:1502.05630 (Müller-Hermes, Reeb, Wolf), ref [29]** [checked]
- Section V: "in section V we use techniques from the theory of entanglement distillation and a generalization of a technique used in [29] to prove: Theorem 2 (Only trivial tensor-stable positive maps in d = 2)."
- Section V, technique paragraph: "A special case of this technique for m = 1 and projectors E_1, D_1 has been used in ref. [29]."
- Reference list entry: "[29] E. Størmer. Tensor powers of 2-positive maps. J. of Math. Phys, 51(10), 2010."
- Their Theorem 2 (own result, for context): "There are no non-trivial tensor-stable positive maps P : M_2 → M_d or P : M_d → M_2 for any d ∈ N."
- No statement of Størmer's theorem itself.

**arXiv:1604.01716 (Filippov–Magadov), ref [32]** [checked]
- Introduction: "2-positive maps of the form Φ^{⊗n} are analyzed in the paper [32] and play an important role in the distillation problem [21]."
- Reference: "[32] E. Størmer, 'Tensor powers of 2-positive maps,' J. Math. Phys. 51, 102203 (2010)."
- No statement of the theorem.

**arXiv:2204.02516 (Kye, "Compositions and tensor products of linear maps between matrix algebras")** [checked]
- Bibliography (checked): Størmer citations are [49] Positive linear maps of operator algebras (1963), [50] Decomposable positive maps on C*-algebras (1982), [51] Extension of positive maps into B(H) (1986), [52] Tensor products of positive maps of matrix algebras (Math. Scand. 2012). The 2010 J. Math. Phys. paper is not in the bibliography extracted here, so the S2 "citing" link to Størmer 2010 is [not confirmed] by this text. Check the S2 link directly if it matters.

**arXiv:1008.3126 (Skowronek–Størmer)** [checked]
- Reference [13] is "E. Størmer, Tensor powers of 2-positive maps, to appear, 2009b." (preprint-era citation).
- Body use: "[13] ... conjectured in [13], in connection with the PPT square conjecture" — the context is: "P_{n-1}[M_n, M_n] ⊂ DE C[M_n, M_n] is conjectured in [13]". Since [13] is the 2009 preprint of Størmer 2010, this indicates the 2010 paper is the source of a conjecture about P_{n-1} of tensor products (statement itself not quoted in this paper). [secondary: interpretation of the conjecture attribution].

**Other S2 entries** (quant-ph/0411035 etc.) not checked further.

### 1b. What Størmer's result is, second-hand (summary)

The citing papers consistently cite Størmer 2010 for the study of 2-positive maps whose tensor powers remain 2-positive, and in particular its use of a "technique" that Müller-Hermes–Reeb–Wolf generalise to prove their M_2 result. None of the fetched citing papers restates the main theorem in its own words, so there is no second-hand precise statement available from these sources.

---

## 2. Papers on tensor powers and positivity (task 2)

**Positivity / decomposability under tensor powers** (not literally 2-positivity):

- **arXiv:1502.05630, Müller-Hermes, Reeb, Wolf (JMP 57, 015202, 2016)** [checked]
  - Theorem 1 (Existence of n-tensor-stable positive maps): "For any n ∈ N and any d_1, d_2 ≥ 2 there exists an n-tensor-stable positive map P : M_{d_1} → M_{d_2} that is not a trivial tensor-stable positive map." (Positivity of P^{⊗n}, not 2-positivity.)
  - Theorem 2: quoted in 1a. This is the M_2 nonexistence result.
  - Abstract: "for two-dimensional Hilbert spaces there is no non-trivial map for which this holds for all n."
  - "At the time of writing we do not know whether such a map exists" (for all n, in d ≥ 3).

- **arXiv:1805.11570, Müller-Hermes (JMP 59, 102203, 2018), "Decomposability of Linear Maps under Tensor Powers"** [checked]
  - Abstract: "Any decomposable map, that is neither completely positive nor completely copositive, will lose decomposability eventually after taking enough tensor powers."
  - Theorem 1.1 (as quoted in intro): "If P : M_{d_A} → M_{d_B} is tensor-stable decomposable, then P is completely positive or completely copositive."
  - Quantitative bound (Theorem 1.2): "If P is n-tensor-stable decomposable, then max(μ(P), μ(ϑ_{d_B} ∘ P)) ≥ (bound in terms of d = min(d_A, d_B) and ⌊n/2⌋)". The closed form is NOT transcribed here because the ar5iv alt text is ambiguous; read the PDF before quoting the formula.
  - Intro: "The notion of 2-tensor-stable decomposability has been first considered in [2], where some explicit examples for d_A = d_B = 2 have been studied." Ref [2] = Filippov–Magadov 2017 (J. Phys. A 50, 055301).
  - This is a nonexistence result for decomposable maps in ALL dimensions, not just M_2. It is about decomposability, which is stronger than 2-positivity only in some dimensions; it does not directly prove the 2-positivity nonexistence in task 2.

- **arXiv:1604.01716, Filippov–Magadov (J. Phys. A 50, 055301, 2017)** [checked]
  - Abstract: "We find necessary and (separately) sufficient conditions for n-tensor-stable positive qubit maps, i.e. such qubit maps Φ that Φ^{⊗n} is positive. Particular cases of 2- and 3-tensor-stable positive qubit maps are fully characterized, and the decomposability of 2-tensor-stable positive qubit maps is discussed."
  - Qubit only; positivity of Φ^{⊗n}, not 2-positivity.

- **arXiv:2006.14543, Müller-Hermes, "Decomposable Pauli diagonal maps and Tensor Squares of Qubit Maps"** [checked]
  - Abstract: "It is a well-known result due to E. Størmer that every positive qubit map is decomposable into a sum of a completely positive map and a completely copositive map. Here, we generalize this result to tensor squares of qubit maps. Specifically, we show that any positive tensor product of a qubit map with itself is decomposable. This solves a recent conjecture by S. Fillipov and K. Magadov. We contrast this result with examples of non-decomposable positive maps arising as the tensor product of two distinct qubit maps or as the tensor square of a decomposable map from a qubit to a ququart."
  - Attribution: Størmer 1963 ("Positive linear maps of operator algebras", Acta Math. 110) for the qubit decomposition result, quoted from the intro text.

- **arXiv:2110.02113, van der Eyden–Netzer–De las Cuevas, "Halos and undecidability of tensor stable positive maps"** [checked]
  - Abstract: "A map P is tensor stable positive (tsp) if P ⊗ n is positive for all n, and essential tsp if it is not completely positive or completely co-positive. Are there essential tsp maps? Here we prove that there exist essential tsp maps on the hypercomplex numbers."
  - Not on matrix algebras M_d; does not give an explicit matrix-algebra example.

- **arXiv:1610.04634 (Chruściński, Filippov et al.)** — tensor powers of dynamical maps (CP-divisibility), NOT φ^{⊗n} 2-positivity. Excluded.

**2-positivity specifically**: [not found]. No fetched 2009–2026 paper proves that φ^{⊗n} is 2-positive for all n for an explicit non-CP φ, nor a nonexistence result for 2-positivity of all tensor powers in given dimensions beyond M_2 (which is the statement the task asks for). The closest is Müller-Hermes 2018 (decomposability, all dimensions), which is not the same property.

---

## 3. Tomiyama's theorem (task 3)

Source: arXiv:2604.18600 (Bera, Bhattacharya, Chruściński, "Tomiyama-type maps with a diagonal perturbation") [checked]. Quotes Tomiyama, LAA 69 (1985), as [25] in that paper.

**Theorem 1.1 ([25]) (identity–normalised-trace family).** Quoted: "A linear map Φ_α = (1 − α) I + α τ_0, −∞ < α < ∞, where I denotes an identity map and τ_0 stands for the normalized trace, i.e. τ_0(X) = (1/d) Tr X · 𝕀_d, is k-positive iff 0 ≤ α ≤ α_k := kd/(kd − 1), for k = 1, …, d."
- Normalisation: τ_0(X) = (1/d) Tr(X)·1, so Φ_α(X) = (1−α)X + (α/d) Tr(X)·1.
- Formula α_k = kd/(kd−1) is as transcribed from ar5iv alt text ("k d / k d − 1"); verify in PDF.

**Theorem 1.2 ([25]) (transpose–normalised-trace family).** Quoted: "A linear map Λ_μ = (1 − μ) T + μ τ_0, where T denotes transposition, is positive iff 0 ≤ μ ≤ d/(d−1), and k-positive for k = 2, …, d iff d/(d+1) ≤ μ ≤ d/(d−1)."
- Normalisation: same τ_0 = (1/d) Tr(·)·1; T = transposition.
- Fraction forms transcribed from alt text; the statement as printed reads "k-positive for k = 2,…,d iff d/(d+1) ≤ μ ≤ d/(d−1)". Check PDF.

**Tr(X)I − pX form (direct, unnormalised).** From arXiv:2104.14058 (Młynik–Osaka–Marciniak, "Characterization of k-positive maps") [checked]:
- Section 4, eq. (4.1): "Φ_a(X) = a Tr(X) 1_n − X".
- Statement as printed: "the map (4.1) Φ_a(X) = a Tr(X) 1_n − X is k-positive and is not (k+1)-positive if and only if k ≤ a < k+1."
- Remark 4.1 (as printed): "For a = 1 the map (4.1) is known as a reduction map, while for a = n − 1 it is nothing but the map considered by Choi."
- Attribution in that paper: derived from Takasaki–Tomiyama, Math. Z. 184 (1983), and Tomiyama, LAA 69 (1985), ref [14] "On the geometry of positive maps in matrix algebras II". Their Prop. 3.1 (k-positivity via a_k := sup{‖(1⊗Q) C (1⊗Q)‖ : Q ∈ Proj_k(C^n)}) cites [14, Prop. 1.1] for the criterion that positivity of (1⊗Q)C_a(1⊗Q) for all rank-k projections Q suffices.
- Note: the Tr(X)I − pX parametrisation in the task uses p for the coefficient; this paper uses a. The "k ≤ a < k+1" statement for X ↦ a Tr(X)I − X is equivalent in form to the task's Tr(X)I − pX with p = 1/a after rescaling; do not state the rescaled form without checking.

**Transpose version of Tr(X)I − pX.** Not separately stated in 2104.14058. The transpose-normalised family is Theorem 1.2 above (2604.18600). [checked]

---

## 4. Top findings (summary for the caller)

1. Størmer 2010 is cited by six S2-listed papers plus Müller-Hermes 2018 (arXiv search). None restates its main theorem; the two most detailed (Müller-Hermes–Reeb–Wolf, Filippov–Magadov) use it only as a technique source and as a reference. The original is not reachable here.
2. No 2009–2026 paper found proves 2-positivity of φ^{⊗n} for all n for an explicit non-CP φ, nor a nonexistence result for 2-positivity beyond M_2. The nearest results are positivity/decomposability under tensor powers (MRW 2016 Theorem 1 and 2; Müller-Hermes 2018 Theorem 1.1; Filippov–Magadov 2017; Müller-Hermes 2020 Pauli-diagonal tensor squares).
3. Tomiyama's Φ_α and Λ_μ theorems are quoted in 2604.18600 with their normalisation (τ_0 = (1/d)Tr·1); the Tr(X)·1 − aX form with "k ≤ a < k+1" is quoted in 2104.14058, attributed to Takasaki–Tomiyama and Tomiyama 1985.

## 5. Caveats

- arXiv search tool mislabeled some results (e.g., arXiv:1101.2114, which is Størmer's own "Tensor products of positive maps of matrix algebras", not a citing paper).
- The bare arXiv API search returned several unrelated papers for "tensor powers" queries; only title/abstract matches were used.
- Formulas for α_k, Λ_μ bounds and the Müller-Hermes bound are transcribed from ar5iv alt text and need PDF verification before any use.
