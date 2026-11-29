# ice/: cluster jobs for EP₄(3). Status: partial (stopped early by the coordinator)

**EP₄(3) is not proved here.** No relaxation value at k = 4 was obtained, here or anywhere.
- Job A's builder (the site-reduced four-replica SDP) is written and validated at k = 1 and k = 2.
- Job B, Job C and the exact-rounding script are **not written**.
- Nothing was committed.

## What exists and is validated

| file | content |
|---|---|
| `lib/` | Unmodified copies of agentO's `rep.py`, `relax.py`, `admm.py`, `sizes.py`, `test_phys.py`, `sdp_explicit.py`. |
| `symred.py` | The new S_k site-symmetry reduction. |
| `jobA.py` | Driver: builds the problem, caches it in `results/<tag>_prob.npz`, solves it with Clarabel, and writes `<tag>.json` and `<tag>_sol.npz`. |
| `validate_phys.py` | Checks the relaxation against random physical pairs. |
| `run.sh`, `slurm/jobA.sbatch`, `requirements.txt` | Cluster files. |

### What `symred.py` does (exact reductions)

- **Families.** Each family keeps G_f invariance through X_λ = B_λ Y B_λᵀ, as in agentO.
- **Site symmetry (new).** Only one block per S_k-orbit of λ is kept. Y_λ is restricted to the symmetric matrices
  that commute with R_σ = BᵀΠ_σB for σ ∈ Stab(λ), using an orthonormal invariant basis.
- **Gram classes.** Each class (F, rows) is computed only on orbit representatives ν of the codomain blocks. Every
  block is block-diagonalised numerically into one isotypic piece per irrep. The symmetry group used is
  Stab_site(ν) × {replica permutations π with π(F) = F that preserve the row set}. Irreps are found from eigenspaces
  of a random commutant element, grouped by character, with intertwiner-consistent copies.
- **Equalities.** Marginals and Stiefel contrasts at an a-replica are imposed on orbit-representative target blocks.
  Rows are reduced per block by SVD, plus a global QR when it fits in memory.
- **Objective.** c_t, with normalisation τ = Tr X_aaab = 1.
- **Variants** (`tomar_classes`):
  - `tomar1`: Tomar's three families with the partial-transpose (PT) cuts and the first coupled block. His value
    at k = 4 is −2.614e−3.
  - `tomar2`: `tomar1` plus the second coupled block. His value: −1.867e−3.
  - `complete`: five families plus the four-copy classes. His value: −1.307e−3.
  - `full`: every charge class for F = ∅, {4} and {3,4}. This is the strongest four-replica relaxation, and it
    contains `complete`.

### Measured here (numerical; Clarabel; 2 threads)

**Physical-pair validation** (`python validate_phys.py --k K --variant full`, two random pairs, rank-2 C):

| k | variables | PSD pieces (max size) | min eig / scale | max equality residual | \|c·y − q_k\| | full-moment reconstruction |
|---|---|---|---|---|---|---|
| 1 | 48 | 156 (18) | −1.0e−16 | 1.1e−15 | 6.7e−16 | 5.8e−17 |
| 2 | 388 | 527 (46) | −1.0e−17 | 1.8e−15 | 5.6e−16 | 7.3e−18 |

**SDP solves**, `tomar2`, k = 2: 358 variables (agentO had 599), 582 PSD cones (max 60), 16 460 svec rows. Build
takes 3 s; the solve takes about 19 s and 0.9 GB.

| t | value (primal / dual) | status | expected |
|---|---|---|---|
| 0.5 | −1.04e−8 / −1.08e−8 | AlmostSolved | 0, i.e. EP₂; agentO's explicit solve gave −3.1e−9 |
| 0.7 | −0.2000000 / −0.2000000 | AlmostSolved | negative, since t > ½ |

The cross-check of t = 0.7 against agentO's `sdp_explicit.py` was started but killed before it finished. That
comparison is still open.

**k = 3, `tomar1`.** This was build-only, and the run was killed partway through the Gram classes.
- Sizes: 2374 variables (aaab 577, aabb 1220, abbb 577) and 406 reduced equality rows.
- Pieces seen so far: up to 132 per class, max piece size 30.
- Each class took 0.6–14 s to build.
- No k = 3 value was obtained. Validation at k = 3 (expected value ≈ 0, which is EP₃ / Ano26) is still to do.

**k = 4 was not attempted.** The extrapolation below is an estimate, not a measurement:
- variables: about 1–1.5e4, which matches agentO's estimate of 2.4e5 / 24;
- PSD pieces: max size about 100;
- constraint matrix: nearly dense, so about 1e5 svec rows × 1e4 columns, which is 10–80 GB.

The Clarabel KKT factorisation (qdldl by default) is then the bottleneck. On the cluster, try `--method faer`, or a
MOSEK backend (MOSEK has free academic licences; not wired in).

## How to run what exists (GT ICE)

```bash
rsync -av lemma/ice/ <user>@login-ice.pace.gatech.edu:~/ice/
ssh ...; cd ~/ice
module load python/3.12        # or any Python 3.11+
python -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt
python validate_phys.py --k 2 --variant tomar2       # sanity check, about 10 s
./run.sh 3 tomar1                                    # k = 3 validation: expect a value of about 0 (not yet measured)
# edit partition and account in slurm/jobA.sbatch, then:
sbatch slurm/jobA.sbatch tomar1                      # then tomar2, then complete
```

- **Resources.** The template asks for 24 cores, 192 GB and 8 h. These are guesses, not measurements.
- **If a job times out.** Re-submitting reuses the cached `_prob.npz`, so the build is not repeated. The Clarabel
  solve itself cannot be checkpointed.
- **What to send back:** `results/*.json` and `logs/*.out`. The `.json` file holds the value, status, sizes,
  timings and peak memory; the logs show the per-class sizes and Clarabel's iteration log. `_sol.npz` is only needed
  for later rounding.
- **How to read the value.**
  - First check the run: it should reproduce Tomar's −2.61e−3, −1.87e−3 and −1.31e−3 for `tomar1`, `tomar2` and
    `complete`.
  - `full` is a new number.
  - A value ≥ −1e−7 would call for facial reduction and exact rounding in Tomar's Lemma 3.6 slack form. The script
    for that is not written.

## Not done (remaining work)

- **Job B (`jobB.py` does not exist).** `jobA.py --ep3/--ep4loc` imports it and will fail until it is written.
  `symred.SDP.add_class(..., post=[(fout, Tmat), ...])` is the hook already in place for localizing classes.
  - (i) EP₃ on one-copy slices. Rows are 'ab'+x₃x₄ with F ⊆ {3,4}. The post-map is X ↦ Tr₁₂[(K ⊗ I) ·], where
    K = |x⟩⟨x| ⊗ |y⟩⟨y| at one site (codomain `symred.FullFactor(3, 2)`), I − ½F at the other sites, and F_Q at Q.
    Take a grid of c = |⟨x|y⟩|. With site_sym and rep_sym turned off, the blocks are at most 18 × 18.
    - The degree-0 version reduces to two linear inequalities, α ≥ 0 and α + β ≥ 0.
  - (ii) The same construction with K = Z_{0.4979} on every factor. Its blocks are at most 2 × 2, so it is cheap
    but probably weak.
- **Job C** (five replicas, X14/X41, matrix-free ADMM with checkpoints) is not written.
  - Even site-reduced, the X14 blocks reach P ≈ 6480 per codomain block.
  - The PT maps act on a full commutant of about 4.7e9 coordinates, roughly 38 GB per vector. Expect hundreds of GB
    for the ADMM state unless the PT classes are restricted.
  - Note: Stiefel at the b-replicas is not valid in the gauge Tr_H|a⟩⟨a| = I/2 that the four-replica families use.
- **Exact rounding**: not written. Adapt it from `agentF/exact4_round.py`: known zeros give facial reduction, then
  rational rounding of Z_b, then the slack ν against the residual bound.
  - In these orthonormal coordinates a rigorous residual bound is |ρ(X)| ≤ Σ_f (Σ_v r_v²/|orbit_v|)^{1/2} · Tr X_f.
  - That bound still needs either a rigorous floating-point error analysis or an exact re-check in Tomar's
    rational word basis.
