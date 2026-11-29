"""Checks of crlib against the definitions (floating point, tolerance 1e-10). Prints PASS at the end."""
import numpy as np
from crlib import Forms, qform, bform, two_replica_ops, transfer, mps_vector

rng = np.random.default_rng(7)
FAIL = []


def ok(name, c, info=''):
    print(('ok   ' if c else 'FAIL ') + name + ('  ' + info if info else ''))
    if not c:
        FAIL.append(name)


def close(a, b, tol=1e-10):
    return abs(a - b) <= tol * max(1, abs(a), abs(b))


A1, B1 = two_replica_ops()
for n in (1, 2, 3):
    fo = Forms(n)
    z = rng.normal(size=3 ** n) + 1j * rng.normal(size=3 ** n)
    z /= np.linalg.norm(z)
    fa, fb = fo.values(z)
    Pz = np.outer(z, z.conj()); Pzb = np.outer(z.conj(), z)
    ok(f'n={n}: Delta/4 = q(zz*)', close(fa, qform(Pz, n)))
    bb = bform(Pz, Pzb, n)
    ok(f'n={n}: eps/4 = b(zz*, zbar z^T), real', close(fb, bb.real) and abs(bb.imag) < 1e-12)
    An, Bn = A1, B1
    for _ in range(n - 1):
        An = np.kron(An, A1); Bn = np.kron(Bn, B1)
    # two-replica ordering: copies of replica 1 then replica 2 -> reorder to per-copy pairs
    zz = np.kron(z, z).reshape([3] * (2 * n))
    perm = [x for s in range(n) for x in (s, n + s)]
    w = np.transpose(zz, perm).reshape(-1)
    ok(f'n={n}: Delta/4 = <zz|A^n|zz>, eps/4 = <zz|B^n|zz>',
       close(fa, np.vdot(w, An @ w).real) and close(fb, np.vdot(w, Bn @ w).real))
    for al in (0.7, -1.3):
        ok(f'n={n}: q(P_z + a P_zbar) = (Delta/4)(1 + a^2) + a eps/2 at a={al}',
           close(qform(Pz + al * Pzb, n), fa * (1 + al ** 2) + 2 * al * fb))
    # gradient check
    fa, fb, ga, gb = fo.values(z, grad=True)
    dz = rng.normal(size=z.shape) + 1j * rng.normal(size=z.shape)
    h = 1e-6
    fa2, fb2 = fo.values(z + h * dz); fa1, fb1 = fo.values(z - h * dz)
    ok(f'n={n}: gradients', close((fa2 - fa1) / (2 * h), np.vdot(ga, dz).real, 1e-6)
       and close((fb2 - fb1) / (2 * h), np.vdot(gb, dz).real, 1e-6))

# special values
e = np.eye(3)
iso = (e[0] + 1j * e[1]) / np.sqrt(2)
ok('one copy: r(real) = 1, r(isotropic) = -1', close(Forms(1).ratio(e[0]), 1) and close(Forms(1).ratio(iso), -1))
x = rng.normal(size=27); x /= np.linalg.norm(x)
ok('real z on 3 copies: r = 1 exactly', close(Forms(3).ratio(x), 1))
# multiplicativity over arbitrary (non-isotropic) tensor products
z1 = rng.normal(size=9) + 1j * rng.normal(size=9); z1 /= np.linalg.norm(z1)
z2 = rng.normal(size=3) + 1j * rng.normal(size=3); z2 /= np.linalg.norm(z2)
f1, f2, f12 = Forms(2).values(z1), Forms(1).values(z2), Forms(3).values(np.kron(z1, z2))
ok('Delta/4 and eps/4 multiply on arbitrary products (2 x 1)', close(f12[0], f1[0] * f2[0]) and close(f12[1], f1[1] * f2[1]))
# MPS transfer
for D in (1, 2, 3):
    As = rng.normal(size=(3, D, D)) + 1j * rng.normal(size=(3, D, D))
    EA, EB = transfer(As, A1), transfer(As, B1)
    for n in (1, 2, 3, 4):
        z = mps_vector(As, n)
        fa, fb = Forms(n).values(z)
        ok(f'MPS D={D} n={n}: Tr E_A^n = Delta/4, Tr E_B^n = eps/4 (unnormalised)',
           close(np.trace(np.linalg.matrix_power(EA, n)).real, fa, 1e-9)
           and close(np.trace(np.linalg.matrix_power(EB, n)).real, fb, 1e-9))
print()
print('PASS' if not FAIL else 'FAIL: ' + '; '.join(FAIL))
