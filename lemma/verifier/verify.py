#!/usr/bin/env python3
"""Exact checker for a factorisation certificate of a Werner-type state.

Given local maps L (Alice) and M (Bob), a middle vector u, and a Hermitian Q,
it checks in exact arithmetic (no floating point anywhere):

  P0  (L x M)(|u><u|) is a positive multiple of rho(d, alpha) = (I + alpha F)/(d^2 + alpha d)
  2a  J + Q >= 0
  2b  J - Q >= 0
  2c  Q^{Gamma_in} >= 0        (partial transpose on the two input systems)
  2d  (J - Q)(|u> (x) I_out) = 0

J is the Choi matrix of C = L (x) M, on the ordering
  (Alice input, Bob input, Alice output, Bob output),
built from the Choi (or Kraus) data of L and M.
Choi convention: J_L = sum_{a,a'} |a><a'| (x) L(|a><a'|), so J_L[(a,al),(a',al')] = <al|L(|a><a'|)|al'>.

PSD is decided exactly by Gaussian elimination with symmetric pivoting over
Gaussian rationals. Block structure is found from the exact sparsity pattern
(connected components), so no symmetry of the input is assumed.

Usage:  python3 verify.py INPUT.json      (exit code 0 = all required checks PASS)
Input format: see README.md.
"""
import json
import re
import sys
from fractions import Fraction

_RAT_RE = re.compile(r"^[+-]?\d+(/\d+)?$")


class G:
    """Exact Gaussian rational re + i*im."""
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = re if isinstance(re, Fraction) else Fraction(re)
        self.im = im if isinstance(im, Fraction) else Fraction(im)

    @staticmethod
    def of(x):
        return x if isinstance(x, G) else G(x)

    def __add__(self, o):
        o = G.of(o)
        return G(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = G.of(o)
        return G(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        o = G.of(o)
        return G(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def conj(self):
        return G(self.re, -self.im)

    def __truediv__(self, o):
        o = G.of(o)
        den = o.re * o.re + o.im * o.im
        if den == 0:
            raise ZeroDivisionError("division by zero")
        n = self * o.conj()
        return G(n.re / den, n.im / den)

    def is_zero(self):
        return self.re == 0 and self.im == 0

    def __eq__(self, o):
        o = G.of(o)
        return self.re == o.re and self.im == o.im

    def __repr__(self):
        return f"G({self.re}, {self.im})"


ZERO = G(0, 0)


# ---------------------------------------------------------------- parsing

def parse_rat(s):
    if isinstance(s, bool):
        raise ValueError("boolean is not a scalar")
    if isinstance(s, int):
        return Fraction(s)
    if isinstance(s, str):
        t = s.strip()
        if not _RAT_RE.match(t):
            raise ValueError(f"not an exact rational string: {s!r} (floats are refused)")
        return Fraction(t)
    raise ValueError(f"unsupported scalar {s!r} (floats are refused)")


def parse_scalar(x):
    """Real rational "p" / "p/q", or complex as the pair ["re", "im"]."""
    if isinstance(x, list):
        if len(x) != 2:
            raise ValueError(f"complex scalar must be [re, im], got {x!r}")
        return G(parse_rat(x[0]), parse_rat(x[1]))
    return G(parse_rat(x), 0)


def parse_matrix(obj, shape, name):
    """Return {(r, c): G} of the nonzero entries.

    obj is either {"shape": [n, m], "entries": [[r, c, value], ...]} (sparse; missing = 0)
    or a dense list of rows.
    """
    n, m = shape
    ents = {}
    if isinstance(obj, dict):
        if list(obj["shape"]) != [n, m]:
            raise ValueError(f"{name}: shape {obj['shape']} != expected {[n, m]}")
        seen = set()
        for r, c, v in obj["entries"]:
            if not (0 <= r < n and 0 <= c < m):
                raise ValueError(f"{name}: index ({r},{c}) out of range")
            if (r, c) in seen:
                raise ValueError(f"{name}: duplicate entry ({r},{c})")
            seen.add((r, c))
            g = parse_scalar(v)
            if not g.is_zero():
                ents[(r, c)] = g
    elif isinstance(obj, list):
        if len(obj) != n or any(len(row) != m for row in obj):
            raise ValueError(f"{name}: dense data is not {n}x{m}")
        for r, row in enumerate(obj):
            for c, v in enumerate(row):
                g = parse_scalar(v)
                if not g.is_zero():
                    ents[(r, c)] = g
    else:
        raise ValueError(f"{name}: expected a dict or a list")
    return ents


def parse_vector(obj, n, name):
    """Dense list of length n, or {"len": n, "entries": [[i, v], ...]}."""
    out = {}
    if isinstance(obj, dict):
        if int(obj["len"]) != n:
            raise ValueError(f"{name}: length {obj['len']} != {n}")
        for i, v in obj["entries"]:
            g = parse_scalar(v)
            if not g.is_zero():
                out[int(i)] = g
    else:
        if len(obj) != n:
            raise ValueError(f"{name}: length {len(obj)} != {n}")
        for i, v in enumerate(obj):
            g = parse_scalar(v)
            if not g.is_zero():
                out[i] = g
    return out


def load_map(spec, name):
    """Return (n_in, n_out, Choi dict on (n_in*n_out)^2, index a*n_out+alpha)."""
    nin, nout = int(spec["in"]), int(spec["out"])
    n = nin * nout
    if "choi" in spec:
        J = parse_matrix(spec["choi"], (n, n), name + ".choi")
    elif "kraus" in spec:
        J = {}
        for k, A in enumerate(spec["kraus"]):
            Ad = parse_matrix(A, (nout, nin), f"{name}.kraus[{k}]")
            # v_k[(a, al)] = A_k[al, a];  J = sum_k v_k v_k^dagger
            vs = [(a * nout + al, g) for (al, a), g in Ad.items()]
            for r, g1 in vs:
                for c, g2 in vs:
                    J[(r, c)] = J.get((r, c), ZERO) + g1 * g2.conj()
        J = {k: v for k, v in J.items() if not v.is_zero()}
    else:
        raise ValueError(f"{name}: needs 'choi' or 'kraus'")
    return nin, nout, J


def choi_composite(JL, nAin, nAout, JM, nBin, nBout):
    """Choi matrix of L (x) M on ordering (A_in, B_in, A_out, B_out)."""
    J = {}
    for (r1, c1), v1 in JL.items():
        a, al = divmod(r1, nAout)
        a2, al2 = divmod(c1, nAout)
        for (r2, c2), v2 in JM.items():
            b, be = divmod(r2, nBout)
            b2, be2 = divmod(c2, nBout)
            row = ((a * nBin + b) * nAout + al) * nBout + be
            col = ((a2 * nBin + b2) * nAout + al2) * nBout + be2
            J[(row, col)] = v1 * v2
    return J


def flat_to_tuple(i, dims):
    out = []
    for dd in reversed(dims):
        out.append(i % dd)
        i //= dd
    return tuple(reversed(out))


# ---------------------------------------------------------------- exact PSD

def psd_exact(A):
    """A: square list of lists of G, Hermitian. Exact PSD test by Gaussian
    elimination with symmetric pivoting. Returns (ok, reason)."""
    n = len(A)
    M = [row[:] for row in A]
    active = list(range(n))
    while active:
        for i in active:
            d = M[i][i]
            if d.im != 0:
                return False, f"non-real diagonal at local index {i}"
            if d.re < 0:
                return False, f"negative diagonal entry at local index {i}"
        for i in active:
            if M[i][i].re == 0:
                for j in active:
                    if not M[i][j].is_zero():
                        return False, f"zero diagonal at {i} with nonzero entry in row ({i},{j})"
        k = next((i for i in active if M[i][i].re > 0), None)
        if k is None:
            return True, ""  # remaining rows are zero
        d = M[k][k]
        rest = [i for i in active if i != k]
        for i in rest:
            aik = M[i][k]
            if aik.is_zero():
                continue
            f = aik / d
            for j in rest:
                akj = M[k][j]
                if akj.is_zero():
                    continue
                M[i][j] = M[i][j] - f * akj
        active = rest
    return True, ""


def hermitian_violation(D):
    for (r, c), v in D.items():
        w = D.get((c, r), ZERO)
        if not (w == v.conj()):
            return (r, c)
    return None


def components(N, keys):
    parent = list(range(N))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for r, c in keys:
        if r != c:
            ra, rb = find(r), find(c)
            if ra != rb:
                parent[ra] = rb
    groups = {}
    for i in range(N):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def psd_by_blocks(N, keys, getter, dims):
    """Block-diagonal exact PSD test. keys = union of nonzero patterns."""
    blocks = components(N, keys)
    bad = []
    for idx in blocks:
        A = [[getter(i, j) for j in idx] for i in idx]
        ok, why = psd_exact(A)
        if not ok:
            bad.append((flat_to_tuple(idx[0], dims), len(idx), why))
    return len(blocks), max(len(b) for b in blocks), bad


# ---------------------------------------------------------------- checks

def rho_werner(d, alpha):
    """rho(d, alpha) = (I + alpha F)/(d^2 + alpha d) on C^d (x) C^d, as {(i,j): G}."""
    den = d * d + alpha * d
    if den == 0:
        raise ValueError("d^2 + alpha d = 0")
    rho = {}
    for i in range(d):
        for j in range(d):
            r = i * d + j
            rho[(r, r)] = rho.get((r, r), ZERO) + G(1 / den, 0)
            s = j * d + i  # F |i,j> = |j,i>
            rho[(r, s)] = rho.get((r, s), ZERO) + G(alpha / den, 0)
    return {k: v for k, v in rho.items() if not v.is_zero()}


def run_checks(data, out=print):
    results = []  # (label, ok, required, detail)

    def rec(label, ok, detail="", required=True):
        results.append((label, ok, required, detail))
        tag = "PASS" if ok else ("FAIL" if required else "INFO")
        out(f"[{tag}] {label}" + (f"  -- {detail}" if detail else ""))

    d = int(data["d"])
    alpha = parse_rat(data["alpha"])
    nAin, nAout, JL = load_map(data["L"], "L")
    nBin, nBout, JM = load_map(data["M"], "M")
    if nAout != d or nBout != d:
        raise ValueError("local output dimensions must equal d (Werner state on C^d (x) C^d)")
    nmid = nAin * nBin
    u = parse_vector(data["u"], nmid, "u")
    Kout = nAout * nBout
    N = nmid * Kout
    Q = parse_matrix(data["Q"], (N, N), "Q")
    dims = (nAin, nBin, nAout, nBout)
    out(f"verify: d={d} alpha={alpha} dims(in_A,in_B,out_A,out_B)={dims} N={N}")

    # Structure and Hermiticity
    J = choi_composite(JL, nAin, nAout, JM, nBin, nBout)
    rec("input structure consistent", True, f"|u| support {len(u)}, Q {N}x{N}, {len(Q)} nonzeros")
    bad = hermitian_violation(J)
    rec("J (Choi of L (x) M) is Hermitian", bad is None, f"violation at {bad}" if bad else "exact")
    bad = hermitian_violation(Q)
    rec("Q is Hermitian", bad is None, f"violation at {bad}" if bad else "exact")

    # INFO: CP of local maps (not part of the required conditions)
    for name, Jl, nin_, nout_ in (("L", JL, nAin, nAout), ("M", JM, nBin, nBout)):
        n_ = nin_ * nout_
        ok, _ = psd_exact([[Jl.get((i, j), ZERO) for j in range(n_)] for i in range(n_)])
        rec(f"INFO {name} is completely positive (Choi PSD)", ok, required=False)

    # P0: proportionality (L (x) M)(|u><u|) = c * rho(d, alpha), c > 0
    supp = u
    R = {}
    for (r, c), v in J.items():
        x, o = divmod(r, Kout)
        y, op = divmod(c, Kout)
        if x in supp and y in supp:
            R[(o, op)] = R.get((o, op), ZERO) + v * supp[x] * supp[y].conj()
    R = {k: v for k, v in R.items() if not v.is_zero()}
    rho = rho_werner(d, alpha)
    keys = set(R) | set(rho)
    k0 = next(iter(rho))
    c_const = R.get(k0, ZERO) / rho[k0]
    prop_ok = c_const.im == 0 and c_const.re > 0 and all(
        R.get(k, ZERO) == c_const * rho.get(k, ZERO) for k in keys)
    rec(f"P0: (L x M)(|u><u|) = c * rho({d},{alpha}) exactly, c > 0", prop_ok,
        f"c = {c_const.re}" if prop_ok else f"c would be {c_const}, or entries differ")

    # (2a), (2b): block-diagonal exact PSD of J +- Q
    keysJQ = set(J) | set(Q)
    getP = lambda r, c: J.get((r, c), ZERO) + Q.get((r, c), ZERO)
    getM = lambda r, c: J.get((r, c), ZERO) - Q.get((r, c), ZERO)
    nb, mx, bad = psd_by_blocks(N, keysJQ, getP, dims)
    rec("(2a) J + Q >= 0 (exact)", not bad,
        f"{nb} blocks, largest {mx}" + (f"; first failing block {bad[0][0]}: {bad[0][2]}" if bad else ""))
    nb, mx, bad = psd_by_blocks(N, keysJQ, getM, dims)
    rec("(2b) J - Q >= 0 (exact)", not bad,
        f"{nb} blocks, largest {mx}" + (f"; first failing block {bad[0][0]}: {bad[0][2]}" if bad else ""))

    # (2c): Q^{Gamma_in}[(x,o),(y,p)] = Q[(y,o),(x,p)], x,y input pairs, o,p output pairs
    QG = {}
    for (r, c), v in Q.items():
        y, o = divmod(r, Kout)
        x, p = divmod(c, Kout)
        QG[(x * Kout + o, y * Kout + p)] = v
    bad_h = hermitian_violation(QG)
    getG = lambda r, c: QG.get((r, c), ZERO)
    nb, mx, bad = psd_by_blocks(N, set(QG), getG, dims)
    rec("(2c) Q^{Gamma_in} >= 0 (exact)", not bad and bad_h is None,
        f"{nb} blocks, largest {mx}" + (f"; Hermitian violation {bad_h}" if bad_h else "")
        + (f"; first failing block {bad[0][0]}: {bad[0][2]}" if bad else ""))

    # (2d): (J - Q)(|u> (x) I_out) = 0, entrywise
    V = {}
    D = {}
    for k in keysJQ:
        val = J.get(k, ZERO) - Q.get(k, ZERO)
        if not val.is_zero():
            D[k] = val
    for (r, c), v in D.items():
        x, o = divmod(c, Kout)
        if x in supp:
            V[(r, o)] = V.get((r, o), ZERO) + v * supp[x]
    V = {k: v for k, v in V.items() if not v.is_zero()}
    rec("(2d) (J - Q)(|u> (x) I_out) = 0 (exact)", not V,
        "all entries zero" if not V else f"{len(V)} nonzero entries, e.g. {next(iter(V))}")

    ok_all = all(ok for (_, ok, req, _) in results if req)
    out("OVERALL: " + ("PASS" if ok_all else "FAIL"))
    return ok_all, results


def main(argv):
    if len(argv) != 2:
        print(__doc__)
        return 2
    with open(argv[1]) as fh:
        data = json.load(fh)
    ok, _ = run_checks(data)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
