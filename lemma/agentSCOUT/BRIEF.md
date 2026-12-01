# Agent SCOUT: find a genuinely new global mechanism (test fast, prove only what survives)

READ FIRST:
- /home/user/anshm123/werner-npt-research/OBSTRUCTIONS.md (READ-ONLY): the barriers.
- lemma/SUPER_PROMPT.md: the problem, everything proved, the dead routes.
- lemma/agentSTI/RESULTS.md and lemma/agentSTI2/RESULTS.md: these show that every finite-parameter single-site descent is dead. The product chain amplifies any loss by 10/9 per level.
- lemma/agentTUBE/RESULTS.md: Lemma F's proof uses the exact identity R/μ = ρ₁·⟨p⊗q|⊗_j(Π_S + (7/3)Π_A)|p⊗q⟩ plus the Harrow–Montanaro product test.
- lemma/user_notes/SUPER_RUN1.md and SUPER_RUN2.md.

## Setting
- s = 2/5, r = 3/5, μ_n = r^n/3.
- Goal: q_n(C) ≥ 0 (or ≥ μ_n‖C‖²) for all rank-≤2 C on (ℂ³)^{⊗n}, for all n.

## A reformulation to exploit
Write C = Σ_{k=1,2} x_k y_k†, and define X = Σ_k x_k ⊗ |k⟩_L and Y = Σ_k y_k ⊗ |k⟩_L in (ℂ³)^{⊗n} ⊗ ℂ². Then (verify numerically first):

  q(C) = ⟨X ⊗ Y, [(I − sF)^{⊗n} ⊗ F_L] X ⊗ Y⟩,   ‖C‖² = ⟨X ⊗ Y, [I ⊗ F_L] X ⊗ Y⟩.

Here F swaps the two parties' copies of each site, and F_L swaps the logical qubits. Get the conjugations right.

So the conjecture says: Z_μ = [(I − sF)^{⊗n} − μ_n] ⊗ F_L is BLOCK-POSITIVE across the X | Y cut.
- Sitewise, (I − sF) = rΠ_S + (1 + s)Π_A ≥ 0. The only indefiniteness comes from F_L = Π_S^L − Π_A^L.
- Equivalently: for product vectors, the weight in "logical-antisymmetric" sectors is dominated by the "logical-symmetric" weight, with sitewise factors (7/3)^{#antisym sites}.

## Tasks
1. Verify the reformulation numerically (n = 1, 2, 3).
2. In this language, find candidate mechanisms that are NOT single-site descent and NOT fixed convex relaxations. Fixed convex relaxations are dead, because pseudomoments defeat them. The mechanism must use productness of X ⊗ Y non-convexly. Candidates:
   - **(a) Product-test / de Finetti.** For product vectors, sector weights obey Harrow–Montanaro-type inequalities that are dimension-free. Is there a product-test inequality strong enough to dominate the logical-antisymmetric weight w_A(T) by Σ_{T′⊇T}(7/3)^{|T′|−|T|}w_S(T′)?
   - **(b) Sector-weight inequalities for product vectors.** Treat the 2^n × 2 sector weights w_{L,T} of a product vector X ⊗ Y as a vector in a polytope-like set. Characterise its extreme rays at small n numerically: what is the set of achievable (w_{S,T}, w_{A,T}) for product X ⊗ Y? Then check whether the linear functional Σ_T r^{n−|T|}(1+s)^{|T|}(w_{S,T} − w_{A,T}) − μ_n Σ_T(w_{S,T} − w_{A,T}) is nonnegative on it, and why.
     - Careful: OBSTRUCTIONS.md may contain a barrier stating that linear inequalities on click/sector laws are equivalent to the conjecture. Read it and avoid re-deriving a known barrier.
   - **(c) The swap-test interpretation.** The quantity is an expectation of sitewise swap tests on two copies, with a logical swap. Look for a coupling or monotonicity argument.
3. For each candidate: test it numerically at n = 2, 3, 4 on the killer families before trying to prove anything:
   - GHZ₃⁺;
   - the GSCI pair a³, b³ with |⟨a,b⟩| = ½;
   - C_k;
   - the ua† + vb† certificate-killer;
   - the n = 30 three-branch B3₂ example structure;
   - Dicke sign-flip near-equality planes.
   Kill fast. Report what survives.
4. If something survives at n ≤ 4, try to prove it for all n, or reduce it to a crisp finite lemma.

## Rules
- Label results PROVED / NUMERICAL / CONJECTURE. Be honest; a clean "this is dead because…" is valuable.
- Work only in lemma/agentSCOUT/. Run `python3 -I` from there. No files over 10MB. Do not commit.
- Write RESULTS.md and return a concise summary.
