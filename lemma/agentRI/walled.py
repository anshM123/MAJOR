"""Partial-transpose and covariance constraints on the three-replica data T(tau) = Tr[Pi^{(x)3} tau].
For Hermitian Pi: Tr[(Pi (x) Pi (x) conj Pi) PT_2(sigma)] = T(sigma), so twirl_{U U Ubar}(Pi (x) Pi (x) conj Pi) >= 0
is a PSD constraint on T in the walled Brauer algebra B_{2,1}(3) (ops PT_2(sigma)).  The covariance block
Y = Pi (x) |vec Pi><vec Pi| (vec Pi in H (x) Hbar) has moments Tr[Y PT_2(sigma)] = T(kappa(sigma)) (kappa found below)."""
import itertools
import numpy as np
import rep3 as R


def pt2(M):
    T = M.reshape((3,) * 6)
    return T.transpose(0, 1, 5, 3, 4, 2).reshape(27, 27)


OPS_PT = [pt2(R.perm_op(p)) for p in R.PERMS]
OPS_S3 = [R.perm_op(p) for p in R.PERMS]


def cartan_pt():
    h = np.diag([0.0, 1.0, np.sqrt(2) + 0.3])
    I = np.eye(3)
    return np.kron(np.kron(h, I), I) + np.kron(np.kron(I, h), I) - np.kron(np.kron(I, I), h)


def cartan_s3():
    h = np.diag([0.0, 1.0, np.sqrt(2) + 0.3])
    I = np.eye(3)
    return np.kron(np.kron(h, I), I) + np.kron(np.kron(I, h), I) + np.kron(np.kron(I, I), h)


def kappa():
    rng = np.random.default_rng(11)
    def herm():
        X = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3)); return X + X.conj().T
    A, B, C = herm(), herm(), herm()
    vb = B.reshape(9); vc = C.reshape(9)
    Y = np.kron(A, np.outer(vb, vc.conj()))
    res = {}
    for name in ('ABC', 'ACB'):
        X1, X2, X3 = (A, B, C) if name == 'ABC' else (A, C, B)
        out = {}
        for k, p in enumerate(R.PERMS):
            lhs = np.trace(Y @ OPS_PT[k])
            m = [k2 for k2 in range(6) if abs(np.trace(np.kron(np.kron(X1, X2), X3) @ OPS_S3[k2]) - lhs) < 1e-9]
            if len(m) != 1:
                break
            out[k] = m[0]
        else:
            res[name] = out
    return res
    for k, p in enumerate(R.PERMS):
        lhs = np.trace(Y @ OPS_PT[k])
        cands = []
        for k2, p2 in enumerate(R.PERMS):
            for name, (X1, X2, X3) in {'ABC': (A, B, C), 'ACB': (A, C, B)}.items():
                v = np.trace(np.kron(np.kron(X1, X2), X3) @ OPS_S3[k2])
                cands.append((abs(v - lhs), k2, name))
        good = {k2 for (e, k2, nm) in cands if e < 1e-9}
        assert len(good) == 1, (k, cands)
        out[k] = good.pop()
    return out


if __name__ == '__main__':
    print('kappa', kappa())
