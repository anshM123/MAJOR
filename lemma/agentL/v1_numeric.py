"""Numerical check of Faisal Lemma 3 conditions (2a)-(2d) for d=8.
Systems ordered (A_in, B_in, A_out, B_out)."""
import numpy as np, itertools, sys

d = int(sys.argv[1]) if len(sys.argv) > 1 else 8
perms = sorted(itertools.permutations(range(4)))
m = [88, 77, 16, 24, 24, 16, 380, 40, -288, 128, -525, 760, -288, -525,
     884, -876, 612, -756, 128, 760, -876, 2060, -756, -172]

def U(pi):
    # (U)_{r,c} = prod_i delta(r_i, c_{pi(i)})
    D = d**4
    M = np.zeros((D, D))
    for c in itertools.product(range(d), repeat=4):
        r = tuple(c[pi[i]] for i in range(4))
        M[np.ravel_multi_index(r, (d,)*4), np.ravel_multi_index(c, (d,)*4)] = 1
    return M

def ptrans(M, sys_list):
    T = M.reshape((d,)*8)
    ax = list(range(8))
    for s in sys_list:
        ax[s], ax[s+4] = ax[s+4], ax[s]
    return T.transpose(ax).reshape(d**4, d**4)

I = np.eye(d)
F = np.zeros((d*d, d*d))
for i in range(d):
    for j in range(d):
        F[i*d+j, j*d+i] = 1
uu = np.zeros(d*d); uu[[i*d+i for i in range(d)]] = 1
JL = 5*np.eye(d*d) - 3*F            # on (A_in, A_out)
JM = 18*np.eye(d*d) + 37*np.outer(uu, uu)  # on (B_in, B_out)
# J on (A_in,B_in,A_out,B_out): JL (x) JM is on (A_in,A_out,B_in,B_out)
J = np.kron(JL, JM).reshape((d,)*8).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(d**4, d**4)

Q = sum(mp * ptrans(U(p), [1]) for mp, p in zip(m, perms)) / 40.0
print("Q hermitian:", np.abs(Q - Q.T).max())
for name, X in [("J+Q", J + Q), ("J-Q", J - Q), ("Q^Gin", ptrans(Q, [0, 1])), ("J", J)]:
    e = np.linalg.eigvalsh(X)
    print(name, "min eig %.6g  max %.6g" % (e.min(), e.max()))
# (2d): (J-Q)(|u> (x) I_out)
u_in = np.zeros(d*d); u_in[[i*d+i for i in range(d)]] = 1
R = (J - Q).reshape(d*d, d*d, d*d, d*d)  # (in_row,out_row,in_col,out_col)
res = np.einsum('abcd,c->abd', R, u_in)
print("(2d) residual:", np.abs(res).max())
np.save('Q_d%d.npy' % d, Q)
