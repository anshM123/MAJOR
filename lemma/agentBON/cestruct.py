import sys, numpy as np, itertools
fn, n, d = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); D = d**n
z = np.load(fn); x = z[:D].reshape([d]*n); y = z[D:].reshape([d]*n)
def marg(T, J):
    rest = [a for a in range(n) if a not in J]
    A = np.transpose(T, list(J)+rest).reshape(d**len(J), -1); return A @ A.conj().T
# local basis: eigenbasis of rho^x_i + rho^y_i
for i in range(n):
    w, V = np.linalg.eigh(marg(x,(i,)) + marg(y,(i,))); V = V[:, ::-1]
    x = np.moveaxis(np.tensordot(V.conj().T, x, axes=([1],[i])), 0, i); y = np.moveaxis(np.tensordot(V.conj().T, y, axes=([1],[i])), 0, i)
for name, T in (("x",x),("y",y)):
    a = np.abs(T.ravel()); idx = np.argsort(-a)[:14]
    print(name, [(np.unravel_index(k,T.shape), round(a[k]**2,4)) for k in idx])
    # weight by number of zeros (spike index 0)
    zc = np.zeros(n+1)
    for idx_ in itertools.product(range(d), repeat=n): zc[sum(1 for t in idx_ if t==0)] += abs(T[idx_])**2
    print(name, "weight by #zeros:", np.round(zc,4))
print("rho^x_1 in this basis:\n", np.round(marg(x,(0,)),3)); print("rho^y_1:\n", np.round(marg(y,(0,)),3))
