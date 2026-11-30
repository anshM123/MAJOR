# TRANSFERS47: shadow and inversion literature for D(C) = Σ_J (−1)^{|J|} ‖Tr_J C‖²

All sources below were fetched and read this session. Local copies (text extracted from ar5iv HTML) are in `/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/lit47/`.

Summary: none of these sources gives a lower bound on D(C) for non-Hermitian or rank-2 C. The shadow inequalities are proved only for positive semi-definite arguments. The slice reduction is an elementary identity and not a result from these papers.

## Slice reduction (own check, not from a source)

On Tr_J C = 0 for |J| ≥ 2, only J = ∅ and the singletons survive, so
D(C) = ‖C‖² − Σ_i ‖Tr_i C‖².
The target D(C) ≥ −‖C‖² is therefore equivalent to Σ_i ‖Tr_i C‖² ≤ 2‖C‖². No source below proves this.

## 1. Rungta, Bužek, Caves, Hillery, Milburn, quant-ph/0102040 (read: https://ar5iv.labs.arxiv.org/html/quant-ph/0102040)

- Universal inverter, Eq. (1.3): 𝒮_D(ρ) = ν_D (I − ρ), with ν_D > 0 a constant. For trace-one input this is the same as Tr(ρ)I − ρ. The paper calls it "positive, but not completely positive" and notes it is not a quantum dynamics.
- I-concurrence, Eq. (1.4), for a pure state of a D1×D2 system: C(Ψ_AB) = ⟨Ψ|𝒮_{D1}⊗𝒮_{D2}(|Ψ⟩⟨Ψ|)|Ψ⟩^{1/2} = 2ν_{D1}ν_{D2}[1 − tr ρ_A²]. The paper takes ν_D = 1.
- Trace-preserving family, Eq. (2.29): 𝒢_{DT} = (1 − Dν_D)ℐ + ν_D 𝐈, where 𝐈 is a flip-type superoperator. This is the universal-NOT family. The paper gives no identity involving alternating partial-trace sums.
- Verdict: the paper gives only the map and single-pure-state identities. It supplies no sum over subsets J. It does not bound D(C) for rank-2 C.

## 2. Hall, quant-ph/0504154 (read: https://ar5iv.labs.arxiv.org/html/quant-ph/0504154)

- Reduction map, Eq. (1): Λ(ρ) = Tr(ρ)𝟙 − ρ. This is the universal inverter with ν = 1.
- Eq. (2): (I⊗Λ)(ρ) = ρ_A⊗𝟙 − ρ ≥ 0 is necessary for separability. The text notes I⊗Λ(|Ψ+⟩⟨Ψ+|) = 𝟙/2 − |Ψ+⟩⟨Ψ+|, which is the qubit "1 − 2Φ"-type operator up to normalisation.
- Inversion formula, Eq. (7): Λ(ρ) = Tr_A[D(ρ^T⊗𝟙)] with D = (I⊗Λ)(P_+).
- Verdict: the paper gives Λ and its inversion, but no alternating sum over subsets J. Λ is positive and not completely positive, so the paper gives no lower bound on D(C) for non-Hermitian C.

## 3. Rains, quant-ph/9611001 and quant-ph/9704042

3a. Rains, "Quantum shadow enumerators", quant-ph/9611001 (https://ar5iv.labs.arxiv.org/html/quant-ph/9611001)
- Shadow enumerator S_d(M,N) for PSD operators. The text states S_d(M,N) ≥ 0 for 0 ≤ d ≤ n, as a consequence of its Theorem 6 and Theorem 3.
- Theorem 5 (qubit case): S(0,1) > 0. The proof shows that this quantity is a sum of nonnegative terms, at least one strictly positive.
- Verdict: these are positivity results for PSD M, N and for codes. They do not apply to non-Hermitian C.

3b. Rains, "Polynomial invariants of quantum codes", quant-ph/9704042 (https://ar5iv.labs.arxiv.org/html/quant-ph/9704042)
- Generalized shadow inequality, stated and proved in the paper: for PSD Hermitian M, N on V_1⊗…⊗V_n and any T ⊆ {1,…,n},
  Σ_{S⊆[n]} (−1)^{|S∩T|} Tr[Tr_{S^c}(M) · Tr_{S^c}(N)] ≥ 0.
  The paper first states it as a conjecture from [3], then proves it by writing the sum as Σ_{π∈S_2^n} (−1)^{|S(π)∩T|} A'_π(M,N) ≥ 0. The generalisation to k operators is Σ_{π∈S_k^n} λ(π) A'_π(M_1,…,M_k) ≥ 0 for PSD M_i.
- Specialisation M = N = ρ with T = [n] gives Σ_S (−1)^{|S|} Tr(ρ_S²) ≥ 0 (S retained).
- Sign convention for our D(C): our sum traces out J, so J = S^c and (−1)^{|J|} = (−1)^n (−1)^{|S|}. Our D(C) has the Rains sign times (−1)^n. This matters for the sign.
- Verdict: the inequality needs M, N PSD. With M = C and N = C†, C is non-PSD, so it does not apply. Rains gives no lower bound on D(C) for rank-2 or non-Hermitian C.

## 4. Non-Hermitian / rank-constrained shadows, and Huber–Eltschka–Siewert–Gühne, arXiv:1708.06298

- Source: Huber, Eltschka, Siewert, Gühne, "Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity" (https://ar5iv.labs.arxiv.org/html/1708.06298). Eq. (1) is Rains' generalized shadow inequality for PSD M, N. For M = N = ρ it is a set of monogamy relations on marginal purities.
- Their derivation of the quantum MacWilliams identity "did not require M, N to be positive semi-definite", so the identity holds for non-positive Hermitian pairs. The inequality (Eq. 1) is still stated only for PSD operators.
- Shadow enumerator for qudits, Eq. (37): S_MN(x,y) = A_MN( ((D−1)x + (D+1)y)/D, (y−x)/D ). This is a transform of the Shor–Laflamme enumerator, not a sign result.
- Rank-constrained operators: this search did not find a source. Nothing is claimed.
- Verdict: the MacWilliams identity extends to non-positive operators, but the positivity that would bound D(C) does not. No lower bound on D(C) for rank-2 C follows from this paper.

## BLOCKED

None. All five ar5iv pages returned HTTP 200 and were read.
Not located in this session: a shadow or alternating-purity result for non-Hermitian or rank-constrained operators. No source was searched for it, so none is cited.

## Conclusion for the target D(C) ≥ −‖C‖² on the slice

No source supports the bound. The usable tools are PSD-only (Rains, Huber et al.), so a route to D(C) ≥ −‖C‖² would need a new argument, for example bounding Σ_i ‖Tr_i C‖² ≤ 2‖C‖² directly.
