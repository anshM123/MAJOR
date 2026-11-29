# Exact verifier for the factorisation certificate

Independent checker, written from the definitions only (not from any other agent's code).
All arithmetic is exact (`fractions.Fraction`, with a small Gaussian-rational class for complex
entries). No floating point is used in any verdict.

## Files

| file | purpose |
|---|---|
| `verify.py` | the checker: `python3 verify.py INPUT.json` (exit 0 = all required checks PASS) |
| `make_faisal_d8.py` | builds the d=8 inputs from the paper's formulas (App. A, eq. (1)) |
| `examples/faisal_d8.json` | Faisal's certificate, reconstructed from the text |
| `examples/faisal_d8_broken.json` | same, with `Q[0,0]` perturbed by +1/40 |
| `test_verify.py` | self-tests of the exact PSD test (hand cases + random vs numpy) |

Run with `OMP_NUM_THREADS=1 python3 verify.py examples/faisal_d8.json` (about 30 s; the
4096x4096 matrices are handled through their block structure).

## What is checked

Let `J` be the Choi matrix of `C = L (x) M` on the ordering
`(Alice input, Bob input, Alice output, Bob output)`, each factor of dimension `d`
(in general, `in_A, in_B` for the middle space and `out_A = out_B = d` for the output).

| check | condition |
|---|---|
| structure | dimensions consistent, `J` and `Q` Hermitian (exact) |
| P0 | `(L (x) M)(|u><u|) = c * rho(d, alpha)` exactly, with `c > 0` and `rho(d,alpha) = (I + alpha F)/(d^2 + alpha d)` |
| (2a) | `J + Q >= 0` (exact PSD) |
| (2b) | `J - Q >= 0` (exact PSD) |
| (2c) | `Q^{Gamma_in} >= 0` (exact PSD), where `Q^{Gamma_in}[(x,o),(y,p)] = Q[(y,o),(x,p)]` |
| (2d) | `(J - Q)(|u> (x) I_out) = 0` entrywise |
| INFO | `L`, `M` completely positive (Choi PSD); not part of the verdict |

PSD is decided by exact Gaussian elimination with symmetric pivoting (zero-diagonal rows
must vanish; positive pivots are eliminated via Schur complements). Block structure is
found as connected components of the exact sparsity pattern (union-find), so no symmetry
of the input is assumed. For Faisal's d=8 case this gives 708 blocks, largest 42, which
matches Table I of the paper.

## Input format (JSON)

```json
{
  "name": "optional free text",
  "d": 8,
  "alpha": "-3/23",
  "L": {"in": 8, "out": 8, "choi": <MATRIX>},
  "M": {"in": 8, "out": 8, "choi": <MATRIX>},
  "u": ["1", "0", ..., "1", ...],
  "Q": <MATRIX>
}
```

* `d`: integer. `alpha`: exact rational string (`"-3/23"`). Requires `L.out = M.out = d`.
* `L`, `M`: local maps. Give **either** `"choi"` **or** `"kraus"`:
  * `"choi"`: the Choi matrix `J_L = sum_{a,a'} |a><a'| (x) L(|a><a'|)` of size
    `(in*out) x (in*out)`, with row/column index `a*out + alpha`.
  * `"kraus"`: a list of Kraus operators `A_k` (each `out x in`, as a MATRIX). Then
    `L(X) = sum_k A_k X A_k^dagger` and `J_L = sum_k v_k v_k^dagger`, `v_k[a*out+alpha] = (A_k)[alpha][a]`.
* `u`: the middle vector, length `L.in * M.in`, index `a*M.in + b` (a = Alice middle index,
  b = Bob middle index). A dense list, or `{"len": n, "entries": [[i, value], ...]}`.
  Faisal's case: `u_{(i,i)} = 1`, all else 0.
* `Q`: the Choi matrix of `S`, size `N x N` with `N = in_A*in_B*out_A*out_B`, index
  `((a*in_B + b)*out_A + alpha)*out_B + beta`.

### MATRIX

Either a sparse object (recommended for large matrices):
```json
{"shape": [N, N], "entries": [[row, col, VALUE], [row, col, VALUE], ...]}
```
(entries not listed are zero, duplicates are refused), or a dense list of rows.

### VALUE (exact; floats are refused)

* a real rational as a string: `"5"`, `"-3"`, `"1/40"`, `"-525/40"`;
* a complex (Gaussian) rational as a pair `["re", "im"]`, e.g. `["0", "-1/2"]` for `-i/2`.

Integers given as JSON numbers are also accepted, but strings are preferred.

## Output

One line per check, `[PASS]`, `[FAIL]` or `[INFO]`, then `OVERALL: PASS|FAIL`. Exit code 0 only if
every required check passes. A failing PSD check names the first failing block (as its
leading 4-index tuple) and the reason.

## Results

* `examples/faisal_d8.json`: all required checks PASS. Proportionality constant
  `c = 53576 = 37 * 1448`, as in Lemma 2.
* `examples/faisal_d8_broken.json`: FAIL on (2b) and (2d) (the perturbation is in column
  `(0,0,0,0)` of `J - Q`, and `J - Q` loses positivity at block `(0,0,0,0)`).

## Conventions worth knowing

* "Partial transpose on the second system" for `B_pi` (Appendix A) is taken as the
  transpose of the second tensor factor (Bob input, index 1 in the 4-system ordering).
  With this convention the certificate passes. I did not test the other possible readings
  (e.g. transposing system 1 or 3). The verifier itself does not depend on the convention:
  it checks whatever `Q` it is given.
* `Q` from Appendix A is generated as `(1/40) sum_pi m_pi B_pi`, with permutations in
  `itertools.permutations` order (lexicographic), `(U_pi)_{r,c} = prod_i delta(r_i, c_{pi(i)})`.
