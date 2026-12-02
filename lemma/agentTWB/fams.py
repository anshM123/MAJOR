"""Structured frames for general n (d=2 unless noted). Each entry: (u0,u1,v0,v1) as flat vectors."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from twb import kron, ket
e = np.eye(2, dtype=complex)
Pp = (ket('00') + ket('11')) / np.sqrt(2); Pm = (ket('00') - ket('11')) / np.sqrt(2)
Sp = (ket('01') + ket('10')) / np.sqrt(2); Sm = (ket('01') - ket('10')) / np.sqrt(2)
def ghz(m, sign=1):
    return (ket('0' * m) + sign * ket('1' * m)) / np.sqrt(2)
def wst(m):
    return sum(ket('0' * j + '1' + '0' * (m - 1 - j)) for j in range(m)) / np.sqrt(m)
def zeros(m): return ket('0' * m) if m > 0 else np.array([1.0 + 0j])

def core1(phi, chi):
    """one-site core: u_k = |k> phi, v_k = |k> chi"""
    return (kron(e[0], phi), kron(e[1], phi), kron(e[0], chi), kron(e[1], chi))

def ghzcore(m, phi, chi):
    """GHZ_m core (u=v=(|0^m>,|1^m>)) times spectators phi (u side), chi (v side)"""
    return (kron(ket('0' * m), phi), kron(ket('1' * m), phi), kron(ket('0' * m), chi), kron(ket('1' * m), chi))

def families(n):
    F = {}
    F['onesite'] = (ket('0' * n), ket('1' + '0' * (n - 1)), ket('0' * n), ket('1' + '0' * (n - 1)))
    F['GHZ'] = (ket('0' * n), ket('1' * n), ket('0' * n), ket('1' * n))
    F['recomb'] = (ket('0' * n), ket('0' * (n - 1) + '1'), ket('1' * (n - 1) + '0'), ket('1' * n))
    F['Wcore'] = (zeros(n), wst(n), zeros(n), wst(n))
    F['Wcore-1site'] = (zeros(n), wst(n), zeros(n), ket('1' + '0' * (n - 1)))
    F['F1-Wfull'] = core1(wst(n - 1), zeros(n - 1))
    F['Bell(x)0'] = (kron(Pp, zeros(n - 2)), kron(Sp, zeros(n - 2)), kron(Sp, zeros(n - 2)), kron(Pp, zeros(n - 2)))
    m = n - 1
    sp = {'Bell': (kron(Pp, zeros(m - 2)), kron(Pm, zeros(m - 2))),
          'GHZ': (ghz(m), ghz(m, -1)),
          'W': (wst(m), ghz(m))}
    if m >= 4:
        sp['BB'] = (kron(Pp, Pp, zeros(m - 4)), kron(Pm, Pm, zeros(m - 4)))
        sp['BB2'] = (kron(Pp, Pp, zeros(m - 4)), kron(Pp, Pm, zeros(m - 4)))
    if m >= 6:
        sp['BBB'] = (kron(Pp, Pp, Pp, zeros(m - 6)), kron(Pm, Pm, Pm, zeros(m - 6)))
    for nm, (a, b) in sp.items():
        F['F2-' + nm] = core1(a, a)
        F['F1-' + nm] = core1(a, zeros(m))
        F['F4-' + nm] = core1(a, b)
    for mc in range(2, n - 1):   # GHZ_mc core with F4-type spectators on the rest
        r = n - mc
        if r >= 2:
            F[f'GHZ{mc}xF4'] = ghzcore(mc, kron(Pp, zeros(r - 2)), kron(Pm, zeros(r - 2)))
            F[f'GHZ{mc}x0'] = ghzcore(mc, zeros(r), zeros(r))
        if r >= 3:
            F[f'GHZ{mc}xG{r}'] = ghzcore(mc, ghz(r), ghz(r, -1))
    return F
