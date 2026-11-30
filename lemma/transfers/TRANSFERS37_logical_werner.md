# TRANSFERS37: logical action of local depolarizing-type maps on codes

Scope: literature search only. Abstracts were read via arXiv abs pages or search snippets. Full-text formulas were NOT verified in this pass, so every formula item below is marked UNVERIFIED unless stated otherwise. No derivations.

Setting recap: M(X) = X - (1/2)Tr(X) I on a qutrit, with eigenvalue 1 on traceless operators and -1/2 on I. Target: an isometry E: C^3 -> block of b qutrits with flat single-site marginals such that the compressed M^{tensor b} acts on the logical qutrit like M.

## 1. Logical / effective channels of depolarizing noise

**Rahn, Doherty, Mabuchi, "Exact performance of concatenated quantum codes", arXiv:quant-ph/0206061 (PRA 2002).**
- Verified (abstract): gives a procedure for deriving the map between physical and effective channels for a given code and recovery; the net effect of coding, decoherence and recovery is an exact effective channel on the logical qubit; the map for a concatenation is the composition of the constituent maps; exact threshold error probabilities are computed for certain codes under symmetric depolarizing noise.
- UNVERIFIED: the explicit formula (not in abstract).
- Relevance: supports the composition/effective-channel framework. Does not address qutrits or non-CP maps. Does not directly give eigenvalues of M^{tensor b}.
- Companion preprint: arXiv:quant-ph/0111003, "Exact and Approximate Performance of Concatenated Quantum Codes".

**Shi and Chen, arXiv:2305.01301.** Search snippet only. Derives undetectable-error enumerators from quantum MacWilliams identities and gives exact logical-error asymptotics for small codes under depolarizing noise (e.g. rho_L ~ 16.2 rho^2 for [[9,1,3]]). Qubit-only. UNVERIFIED.

**Tensor-network enumerators, arXiv:2308.05152 ("Quantum Lego Expansion Pack").** Search snippet only. Claims exact logical error expressions under depolarizing and coherent noise for some stabilizer/subsystem codes. Qubit-focused. UNVERIFIED.

**Qutrit/qubit twirl-to-depolarizing templates (search snippets only, not verified):**
- arXiv:1005.3374 ("Quantum Stabilizer Codes for Correlated and Asymmetric Depolarizing Errors"): uses a [[5,1,3]] model p_{k|j} = (1-mu) p_k + mu delta_{kj}. Qubit.
- arXiv:1511.00059 ("Generality of the concatenated five-qubit code"): notes twirling turns any channel into a depolarizing channel with the same channel fidelity, and per-level effective channels are depolarizing. Qubit.
- A 2026 qutrit teleportation preprint (arXiv:2610.03235) uses a four-qutrit code with effective depolarizing strength (1-mu) eps. Not the [[5,1,3]]_3 code.
- Qutrit magic-state paper arXiv:2003.07164: defines depolarizing rate delta = 3 eps/2 in the qutrit setting.

No source found giving the logical depolarizing parameter of [[5,1,3]]_3 or [[3,1,2]]_3.

## 2. Weight enumerators and logical channels

**Rains, "Quantum weight enumerators", arXiv:quant-ph/9612015 (published 1998).**
- Verified (abstract): defines two new enumerators as an alternative to Shor-Laflamme's; they are linked by a simpler duality (MacWilliams-type) transform; gives a simpler minimum-distance criterion; extends to block codes with more than two states per unit (i.e. qudits).
- Not verified: the names A, B and the explicit transform. Shor-Laflamme enumerators are the standard A_j, B_j; the qudit generalization should be checked in the full text.
- Relevance: the natural tool if the logical action of M^{tensor b} is expressible through code/dual weight distributions. The abstract does not state such a formula. This link is an inference, not a verified result.

**Shor-Laflamme enumerators** (cited through Rains): the basis for the A_j, B_j formulas the query asks about. Not separately fetched.

**Rains, "Quantum shadow enumerators", arXiv:quant-ph/9611001.** Listed in search results; not fetched.

## 3. Flat marginals, AME states, enumerators

**Scott, "Multipartite entanglement, quantum-error-correcting codes, and entangling power of quantum evolutions", arXiv:quant-ph/0310137 (PRA 69, 052330, 2004).**
- Verified (abstract): average bipartite entanglement over all cuts is a multipartite entanglement measure; it gives a formula relating a code's weight distribution to the average entanglement of encoded states; it shows average bipartite entanglement singles out self-dual codes (maximally entangled states); it gives an explicit formula for multipartite entangling power.
- UNVERIFIED: the explicit weight-distribution formula.
- Relevance: a route from enumerators to single-site marginal flatness (1-uniform states). It does not give M^{tensor b} eigenvalues.

**Huber and Grassl, "Quantum codes of maximal distance and highly entangled subspaces", arXiv:1907.07733 (Quantum 4, 284, 2020).** Cited in search results only; not fetched. The AME tables are maintained by Huber and Wyderka (URL in BLOCKED).

**Background:** arXiv:1506.08857 (AME states, combinatorial designs, multi-unitary matrices). Shows AME states correspond to designs; search snippet only.

## 4. Positive but not CP maps on codes

**Shabani and Lidar, arXiv:quant-ph/0610028, "Quantum Error Correction Beyond Completely Positive Maps".** Search snippet, not fetched. States that known QEC reversibility conditions are necessary and sufficient only for CP maps. Proposes a linear-QEC framework in which any linear map has an associated CP map.

**Byrd et al., arXiv:2007.11083 (PRA 102, 062415).** Search snippet, not fetched. States that CP code conditions applied to a non-CP map can send the code space outside the map's domain, giving non-positive output; gives sufficient conditions preserving positivity.

No source found computing the logical action of the reduction map (or M = id - (1/2)Tr·I, which is positive but not CP on qutrits) on codes.

## Assessment

- Effective-channel framework (Rahn et al.) and enumerator theory (Rains, Scott) are the right tools, but none of the verified abstracts gives a formula for eigenvalues of M^{tensor b} on a flat-marginal code. The bridge from enumerators to those eigenvalues is not in the literature I could check.
- The M map is positive, not CP. The Shabani-Lidar / Byrd framework says logical action is well-defined only when the associated CP construction is handled, so results for CP channels do not transfer automatically.
- Practical next step: fetch the full text of quant-ph/9612015 and quant-ph/0206061 and check for a qudit enumerator formula for the effective channel, then test numerically on [[3,1,2]]_3 and [[5,1,3]]_3 (not done here).

## BLOCKED / not verified in this pass

- Full-text formulas for Rahn et al. (quant-ph/0206061): https://arxiv.org/pdf/quant-ph/0206061
- Full text of Rains (quant-ph/9612015): https://arxiv.org/pdf/quant-ph/9612015
- Full text of Rains shadow enumerators (quant-ph/9611001): https://arxiv.org/pdf/quant-ph/9611001
- Full text of Scott (quant-ph/0310137): https://arxiv.org/pdf/quant-ph/0310137
- Huber-Grassl (arXiv:1907.07733): https://arxiv.org/abs/1907.07733
- AME table (Huber, Wyderka): https://huberfe.github.io/ame
- Shabani-Lidar (quant-ph/0610028): https://arxiv.org/abs/quant-ph/0610028
- Byrd et al. (arXiv:2007.11083): https://arxiv.org/abs/2007.11083
- Shi-Chen (arXiv:2305.01301): https://arxiv.org/abs/2305.01301
- Quantum Lego (arXiv:2308.05152): https://arxiv.org/abs/2308.05152
