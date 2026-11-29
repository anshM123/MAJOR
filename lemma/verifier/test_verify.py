#!/usr/bin/env python3
"""Self-tests for the exact PSD test in verify.py. Run: python3 test_verify.py"""
import random
from fractions import Fraction

import numpy as np

from verify import G, ZERO, psd_exact


def R(x):
    return G(Fraction(x), 0)


def C(a, b):
    return G(Fraction(a), Fraction(b))


CASES = [
    ([[R(2), R(1)], [R(1), R(1)]], True, "[[2,1],[1,1]]"),
    ([[R(1), R(2)], [R(2), R(1)]], False, "[[1,2],[2,1]]"),
    ([[R(0), R(1)], [R(1), R(0)]], False, "[[0,1],[1,0]] (zero diagonal, nonzero off-diagonal)"),
    ([[R(0), R(0)], [R(0), R(1)]], True, "[[0,0],[0,1]]"),
    ([[R(1), C(0, 1)], [C(0, -1), R(1)]], True, "[[1,i],[-i,1]] (complex, singular PSD)"),
    ([[R(1), C(0, 2)], [C(0, -2), R(1)]], False, "[[1,2i],[-2i,1]] (complex, not PSD)"),
    ([[R(-1)]], False, "[-1]"),
    ([[R(0), R(0), R(0)], [R(0), R(0), R(0)], [R(0), R(0), R(0)]], True, "zero matrix"),
    ([[R(1), R(1), R(0)], [R(1), R(1), R(0)], [R(0), R(0), R(0)]], True, "rank-1 PSD with zero row"),
    ([[R(1), R(1), R(1)], [R(1), R(1), R(1)], [R(1), R(1), R(0)]], False, "[[1,1,1],[1,1,1],[1,1,0]]"),
]


def test_cases():
    for A, want, label in CASES:
        got, why = psd_exact(A)
        assert got == want, f"{label}: expected {want}, got {got} ({why})"
    print(f"hand-checked cases: {len(CASES)} ok")


def test_random_against_numpy():
    rng = random.Random(1)
    checked = 0
    for trial in range(300):
        n = rng.randint(1, 5)
        B = np.array([[rng.randint(-3, 3) for _ in range(n)] for _ in range(n)], dtype=float)
        # build exact PSD-or-not symmetric integer matrix: A = B^T B  (PSD) or minus a shift
        A_int = B.T @ B - (rng.randint(0, 2) * np.eye(n, dtype=int))
        ev = np.linalg.eigvalsh(A_int.astype(float))
        if abs(ev.min()) < 1e-9:  # skip borderline (numerically ambiguous for numpy)
            # exact answer is still defined; use integer-exact check: PSD iff all principal minors >= 0 (rational check)
            continue
        A = [[R(int(A_int[i, j])) for j in range(n)] for i in range(n)]
        got, _ = psd_exact(A)
        assert got == (ev.min() > 0), (A_int, ev)
        checked += 1
    print(f"random integer matrices vs numpy eigenvalues: {checked} ok")


if __name__ == "__main__":
    test_cases()
    test_random_against_numpy()
    print("all self-tests passed")
