# Ready-to-run job: rational certificate for RI_9 (agentRI)

`run_cert9.sh` runs `../cert_rep3.py 9`: it builds the exact (rational) data of the copy-symmetrised three-replica
relaxation of RI.md §4 (families Z, cap, PT, PTcap, COV, COVcap, plus Λ³, strong balance, the enumerator LP), solves
it with Clarabel, rounds the dual to rationals and prints a rigorous lower bound
`certificate: ... rigorous lower bound q_N >= ...`.

- Local numerics (same relaxation, float data, `solve_rep3.py 9 pt cov`, Clarabel "optimal_inaccurate"): 0.154780.
- At N = 7 the same pipeline finished locally in ~1 min and certified q_7 >= 0.297967.
- UPDATE: the local N = 9 run did finish (`../run_cert.log`): value 0.12758, dual 0.1322, residual penalty 0.157,
  rigorous bound −0.0246 (not a certificate). Before rerunning, eliminate A via the two-replica link (only |T| ≤ 8
  in the penalty) and tighten solver tolerances.
- (Earlier note) At N = 9 the local run was thought stuck during the exact build (pure-Python Fraction dictionaries, > 3.6 GB and still
  growing after 15 min on 2 threads). Expected on a 128 GB node: build 1–2 h, solve ~10 min, certification 1–2 h;
  memory probably 15–30 GB. 8-hour wall time should suffice.
- Output: `ice/cert9.log`, pickle `cert_N9_Z_cap_PT_PTcap_COV_COVcap.pkl` (bound, dual value, residual penalty,
  primal point). The bound is rigorous if the line reads `0 PSD duals rejected` and the bound is positive.
- `RUN11=1 ./run_cert9.sh` also attempts N = 11.
