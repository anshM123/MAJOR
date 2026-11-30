# LP / shadow tightness and extra necessary conditions: literature extraction

Scope: qutrit (and general qudit) quantum codes, distance 2 focus, K = 2 and 1-uniform subspaces of (C^3)^{⊗N}.
No calculations performed. Quotes marked "[txt]" are verbatim from the downloaded PDF text (pdftotext output). Quotes marked "[abs]" come from WebFetch abstract pages, which are model-paraphrased, so they are not verbatim.

Downloads: `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit40/`
(PDFs and extracted .txt files for quant-ph_9703048, quant-ph_9611001, quant-ph_9704042, 1907.11253, 1701.03359. Untrusted; not executed.)

## Corrections to the brief

- **quant-ph/9704042 is NOT the shadow paper.** It is Rains, "Polynomial invariants of quantum codes" (24 Apr 1997). The shadow paper is **quant-ph/9611001**, "Quantum shadow enumerators" (Rains, Oct 1996; v2 19 Feb 1997). [txt, both files]
- **Alsina–Razavi is arXiv:1907.11253**, not 2001.xxxxx. Published as Phys. Rev. A 103(2), 022402 (2021). [abs, WhiteRose record]
- **Raissi et al. (arXiv:1701.03359)** has the title "Constructing optimal quantum error correcting codes from absolute maximally entangled states" (the brief's title was slightly different). [txt]
- **Rains' "purity" result** is for K > 1 at the Singleton bound, not a K = 2 statement. See item 4.
- **Alsina's thesis** was not located by search (see Not found).

## Top 4

1. **Rains, "Nonbinary quantum codes", quant-ph/9703048 = IEEE TIT 45(6):1827–1832 (1999), DOI 10.1109/18.782103.** The LP/shadow machinery for qudits is not set out in this paper. It contains the qudit quantum Singleton bound (Thm 2) and purity statements, and it gives no tightness discussion for LP or shadow. Verbatim: "Theorem 2 (Quantum Singleton bound). Let C be a ((n, K, d))α with K > 1. Then K ≤ α^{n−2d+2}. If equality holds, then C is pure to weight n − d + 2." [txt] Remark: "The bound part of this result was proved for alphabet size 2, using an essentially equivalent proof, in [5]; the purity result is apparently new, however." [txt]
2. **Rains, "Quantum shadow enumerators", quant-ph/9611001 (the shadow paper).** It tightens the Shor–Laflamme LP and states the shadow for general codes. Verbatim abstract: "We extend their work by introducing another enumerator, based on the classical theory of shadow codes, that tightens their bounds significantly. In particular, nearly all of the codes known to be optimal among additive quantum codes (codes derived from orthogonal geometry ([1])) can be shown to be optimal among all quantum codes." [txt] The paper works over qubits (the shadow is defined via the Shor–Laflamme framework for qubit codes; the general-code shadow appears in Sec. 3, "The shadow enumerator for general codes"). Qudit shadow extensions are treated in the next item; I did not verify the qudit status in this text.
3. **Higher shadow / generalized shadow inequalities.** Rains, "Polynomial invariants of quantum codes", quant-ph/9704042 (abstract, verbatim): "We show that the space of degree k invariants of a code of length n is spanned by a set of basic invariants in one-to-one correspondence with S_k^n. We then present a number of equations and inequalities in these invariants; in particular, we give a higher-order generalization of the shadow enumerator of a code, and prove that its coefficients are nonnegative." [txt] Huber, Eltschka, Siewert, Gühne, "Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity", arXiv:1708.06298, J. Phys. A 51, 175301 (2018), DOI 10.1088/1751-8121/aaade5. [abs] Their generalized shadow inequalities give nonexistence bounds for AME states in local dimension > 2. Huber & Grassl, "Quantum Codes of Maximal Distance and Highly Entangled Subspaces", arXiv:1907.07733, Quantum 4, 284 (2020), DOI 10.22331/q-2020-06-18-284: length bound "for d ≥ 3, n ≤ D² + d − 2" (D = local dimension), and it adds constraints from Rains' shadow inequalities. [abs] Note: the abstract does not explicitly mention qutrits. Distance-3 MDS conjecture confirmed in that case. [abs]
4. **Is the quantum LP for K = 2 known to be weak?** Not established by the papers checked. Rains' Singleton-purity statement (item 1) is for every K > 1, not specifically K = 2, and the "dimension 2 ... purity" phrasing in the brief is not reproduced in these texts. The recent SDP work (Anglès Munné, Nemec, Huber, arXiv:2408.10323) is the best evidence that LP plus shadow is not tight in general, but it is qubit-only: "While the machinery is formally dimension-free, we restrict it to qubit codes through quasi-Clifford algebras." [abs] It states that "((8, 9, 3))_2 and ((10, 5, 4))_2 codes do not exist," results the brief's K-range overlaps in form only. No qudit SDP paper for 2024–2026 was found.

## Detailed notes by item

### 1. Rains, quant-ph/9703048 (Nonbinary quantum codes)
- Notation: "((n, K, d))α refers to a quantum code that encodes K states in n letters from an alphabet of size α, with minimum distance d." [txt]
- Quantum MDS: "A quantum MDS code is defined as a ((n, K, d))α for which equality holds in the quantum Singleton bound; that is, K = α^{n−2d+2}. Two fairly trivial examples of quantum MDS codes are trivial codes ... and certain codes of distance 2 (with some restrictions on n; for instance, over a binary alphabet, n must be even). We will also see below that a ((5, α, 3))α and a ((6, 1, 4))α exist over all alphabets." [txt]
- Realizability: "For binary codes, these are essentially the only examples, as remarked in [2]; however, larger alphabets typically have more examples as well." [txt] (Relevant to the question why qudit LP is not tight: no realizability claim is made for specific parameters.)
- No LP or shadow appears in this paper. [txt grep] It is not a source for LP tightness.

### 2. Alsina–Razavi and AME / qutrit results
- **Alsina & Razavi, arXiv:1907.11253** ("Absolutely maximally entangled states, quantum maximum distance separable codes, and quantum repeaters"), PRA 103, 022402 (2021). Qutrit statement, verbatim [txt]: "Another example is for qutrits: whereas the AME of 12 qutrits does not exist, the [[8, 4, 3]]_3 code, as shown in Theorem 14 of Ref. [32], does exist." Also: "a very recent paper shows that the existence of a [[n − 1, 1, n/2]]_q code implies the existence of the [[n, 0, n/2 + 1]]_q for n even [21]." [txt] They state binary QMDS codes [[6,4,2]]_2 exist without an AME parent. [txt]
- **Raissi, Gogolin, Riera, Acín, arXiv:1701.03359** (title: "Constructing optimal quantum error correcting codes from absolute maximally entangled states"). [abs/txt] No qutrit-specific statement in the text. The general results: closed forms "for q ≥ n − 1" (prime power local dimension), and under a conjecture the codes [[n,1,n/2]]_q saturate the quantum Singleton bound for even n. Verbatim conjecture status [txt]: "we were able to construct incompressible M operators with the conjectured properties for all n ∈ {2, 4, 6, 7, 8}". They also state the conjecture is "equivalent to the existence of a Pauli string that is incompressible." [abs] Qutrit consequence (d = 3, n ≤ 8 or so) is not stated explicitly by the paper. Do not infer more than the text says.
- **Alsina's thesis**: NOT LOCATED. A search returned a 2015 Goyeneche–Alsina paper (AME states, multi-unitary matrices) and a Raissi ICFO thesis (2020). The Alsina thesis itself was not found. See Not found.
- Huber–Grassl (above) is the most direct qudit extension of AME/QMDS nonexistence in the LP/shadow setting.

### 3. Necessary conditions beyond LP and shadow
- **Higher-order shadow**: Rains, quant-ph/9704042, Section on generalized shadow inequalities; nonnegativity of coefficients proved there. [txt]
- **Huber–Eltschka–Siewert–Gühne, arXiv:1708.06298**: Generalized shadow inequalities plus a quantum MacWilliams identity in the Bloch representation; excludes 27 open AME cases of dimension > 2 (per the paper's conclusion, via [abs] search snippet). The fetch did not give the explicit inequalities. Full text needed: arxiv.org/pdf/1708.06298.
- **Huber & Grassl, arXiv:1907.07733**: n ≤ D² + d − 2 for d ≥ 3 (verbatim from abstract page [abs]); shadow constraints added.
- **Grassl, Huber, Winter, "Entropic proofs of Singleton bounds for quantum error-correcting codes", arXiv:2010.07902, IEEE TIT 68(6):3942–3950 (2022).** Entropic (von Neumann) proof of the quantum Singleton bound. [abs/search]. Useful as an entropy-based necessary condition beyond the weight-enumerator LP.
- **Zeng & Zhang, arXiv:2606.01943** (1 June 2026), "An Explicit Scott-Type Bound for Absolutely Maximally Entangled States with Arbitrary Defect": explicit nonexistence bound via a truncated MacWilliams LP with an explicit infeasibility certificate. [abs] Shows LP-type bounds are still being sharpened for k-uniform / defect cases. No shadow comparison in text. [abs]
- **Ning, Shi, Luo, Zhang, arXiv:2503.02222** (Mar 2025), "Linear Programming Bounds on k-Uniform States": LP plus improved shadow bounds for small n, q = 3,4,5. Verbatim [abs]: "we improve the shadow bounds given by Shi et al. (2023) by a constant for q = 3,4,5 and small n." No qutrit-K=2 result stated. No tightness statement. [abs]
- **Polynomial / SDP bounds (2024–2026)**: Anglès Munné, Nemec, Huber, arXiv:2408.10323 (v2 Sep 2025), "SDP bounds on quantum codes" [abs]; follow-up Anglès Munné & Huber, arXiv:2603.19901 (Mar 2026) with rational infeasibility certificates [search snippet]. Qubit only. Lai–Tseng–Yu, arXiv:2311.07111, is SDP for entanglement-assisted CWS codes, where "there are even cases where LP fails to yield meaningful results" [search snippet]. No qudit SDP paper found in searches.
- **"Quantum MacWilliams for higher moments" and "Bhattacharya–Lenz"**: not searched in depth; no reliable source identified in this pass. Treat as unverified.

### 4. Is the quantum LP for K = 2 known to be weak?
- Direct evidence not found. Rains Thm 2 (quant-ph/9703048) gives K ≤ α^{n−2d+2} for all K > 1 with equality implying purity. The brief's "dimension 2 ... purity" statement is not reproduced in the texts checked.
- The shadow paper (quant-ph/9611001) claims the shadow "tightens their bounds significantly" and that "nearly all of the codes known to be optimal among additive quantum codes ... can be shown to be optimal among all quantum codes." [txt] This shows the shadow closes gaps for qubits, not that it is tight in general.
- For qudits, the SDP hierarchy result (2408.10323) shows LP-plus-shadow can be strictly weaker for qubits. No analogous qudit result was found.
- Huber–Grassl (1907.07733) and Ning et al. (2503.02222) address qudit k-uniform/MDS existence with LP/shadow and give improved bounds, implying LP is not always tight. Specific K = 2 qutrit cases are not addressed in the abstracts checked.

## Not found / could not verify
- Alsina PhD thesis (multipartite entanglement and quantum codes): not located.
- Quantum MacWilliams for higher moments; Bhattacharya–Lenz: not verified.
- Qudit SDP bounds (2024–2026): none found; only qubit work.
- Full-text checks of arXiv:1708.06298 (generalized shadow inequalities) and arXiv:1907.07733 (shadow constraints) were not done; only abstracts were fetched.

## BLOCKED: needs user access
- None identified. All items above were accessible as arXiv preprints or abstract pages. Possible paywalled versions: IEEE TIT (Rains 1999, doi 10.1109/18.782103; Grassl–Huber–Winter, TIT 2022), J. Phys. A (Huber et al. 2018, doi 10.1088/1751-8121/aaade5), Phys. Rev. A (Alsina–Razavi 2021, doi unknown in this pass). Arxiv preprints were used in their place.

## Sources
- https://arxiv.org/abs/quant-ph/9703048
- https://arxiv.org/abs/quant-ph/9611001
- https://arxiv.org/abs/quant-ph/9704042
- https://arxiv.org/abs/1907.11253
- https://arxiv.org/abs/1701.03359
- https://arxiv.org/abs/1708.06298
- https://arxiv.org/abs/1907.07733
- https://arxiv.org/abs/2010.07902
- https://arxiv.org/abs/2503.02222
- https://arxiv.org/abs/2606.01943
- https://arxiv.org/abs/2408.10323
- https://arxiv.org/abs/2603.19901
- https://arxiv.org/abs/2311.07111
