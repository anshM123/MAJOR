#!/usr/bin/env python3
"""Exact checker for an UNFLAGGED sum-of-products certificate.
Same checks as ../verifier/verify.py (imported unchanged), but C = sum_t w_t L_t (x) M_t is given as
  "terms": [{"weight": "p/q", "L": {...}, "M": {...}}, ...]   (L, M in verify.py's map format)
in place of "L", "M".  Separability of C is checked by construction: every w_t >= 0 and every
J_{L_t}, J_{M_t} is exactly PSD (required checks here, not INFO).
Usage: python3 verify_sum.py INPUT.json"""
import json, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'verifier'))
import verify as V
from verify import G, ZERO

def run(data, out=print):
    d = int(data["d"]); alpha = V.parse_rat(data["alpha"])
    J = {}; sep_ok = True; dims0 = None
    for t, term in enumerate(data["terms"]):
        w = V.parse_rat(term["weight"])
        nAin, nAout, JL = V.load_map(term["L"], f"L[{t}]")
        nBin, nBout, JM = V.load_map(term["M"], f"M[{t}]")
        dims = (nAin, nBin, nAout, nBout)
        if dims0 is None: dims0 = dims
        if dims != dims0: raise ValueError("terms have inconsistent dimensions")
        for Jl, nin_, nout_ in ((JL, nAin, nAout), (JM, nBin, nBout)):
            n_ = nin_ * nout_
            ok, _ = V.psd_exact([[Jl.get((i, j), ZERO) for j in range(n_)] for i in range(n_)])
            sep_ok &= ok
        sep_ok &= (w >= 0)
        for k, v in V.choi_composite(JL, nAin, nAout, JM, nBin, nBout).items():
            J[k] = J.get(k, ZERO) + G(w) * v
    J = {k: v for k, v in J.items() if not v.is_zero()}
    nAin, nBin, nAout, nBout = dims0
    out(f"[{'PASS' if sep_ok else 'FAIL'}] separability: {len(data['terms'])} terms, all weights >= 0, all J_L_t, J_M_t PSD (exact)")
    # Re-use verify.run_checks by feeding it a fake single product? No: inline the remaining checks.
    nmid = nAin * nBin; Kout = nAout * nBout; N = nmid * Kout
    u = V.parse_vector(data["u"], nmid, "u"); Q = V.parse_matrix(data["Q"], (N, N), "Q")
    res = [sep_ok]
    def rec(label, ok, detail=""):
        res.append(ok); out(f"[{'PASS' if ok else 'FAIL'}] {label}" + (f"  -- {detail}" if detail else ""))
    rec("J Hermitian", V.hermitian_violation(J) is None); rec("Q Hermitian", V.hermitian_violation(Q) is None)
    R = {}
    for (r, c), v in J.items():
        x, o = divmod(r, Kout); y, op = divmod(c, Kout)
        if x in u and y in u: R[(o, op)] = R.get((o, op), ZERO) + v * u[x] * u[y].conj()
    R = {k: v for k, v in R.items() if not v.is_zero()}
    rho = V.rho_werner(d, alpha); k0 = next(iter(rho)); c0 = R.get(k0, ZERO) / rho[k0]
    ok = c0.im == 0 and c0.re > 0 and all(R.get(k, ZERO) == c0 * rho.get(k, ZERO) for k in set(R) | set(rho))
    rec(f"P0: C(|u><u|) = c * rho({d},{alpha}), c > 0", ok, f"c = {c0.re}")
    keys = set(J) | set(Q); dims = dims0
    for lab, s in (("(2a) J + Q >= 0", 1), ("(2b) J - Q >= 0", -1)):
        nb, mx, bad = V.psd_by_blocks(N, keys, lambda r, c, s=s: J.get((r, c), ZERO) + G(s) * Q.get((r, c), ZERO), dims)
        rec(lab, not bad, f"{nb} blocks, largest {mx}")
    QG = {}
    for (r, c), v in Q.items():
        y, o = divmod(r, Kout); x, p = divmod(c, Kout); QG[(x * Kout + o, y * Kout + p)] = v
    nb, mx, bad = V.psd_by_blocks(N, set(QG), lambda r, c: QG.get((r, c), ZERO), dims)
    rec("(2c) Q^{Gamma_in} >= 0", not bad and V.hermitian_violation(QG) is None, f"{nb} blocks, largest {mx}")
    W = {}
    for k in keys:
        val = J.get(k, ZERO) - Q.get(k, ZERO)
        if val.is_zero(): continue
        r, c = k; x, o = divmod(c, Kout)
        if x in u: W[(r, o)] = W.get((r, o), ZERO) + val * u[x]
    W = {k: v for k, v in W.items() if not v.is_zero()}
    rec("(2d) (J - Q)(|u> (x) I_out) = 0", not W)
    allok = all(res); out("OVERALL: " + ("PASS" if allok else "FAIL")); return allok

if __name__ == "__main__":
    with open(sys.argv[1]) as fh: data = json.load(fh)
    sys.exit(0 if run(data) else 1)
