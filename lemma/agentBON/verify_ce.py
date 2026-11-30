import sys, numpy as np, itertools
fn, n, d = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); D = d**n
z = np.load(fn); x = z[:D]; y = z[D:]; x = x/np.linalg.norm(x); y = y/np.linalg.norm(y)
X = x.reshape([d]*n); Y = y.reshape([d]*n)
def marg(T, J):
    rest = [a for a in range(n) if a not in J]
    A = np.transpose(T, list(J)+rest).reshape(d**len(J), -1); return A @ A.conj().T
ov = {J: np.trace(marg(X,J) @ marg(Y,J)).real for k in range(n+1) for J in itertools.combinations(range(n),k)}
S = [sum(v for J,v in ov.items() if len(J)==k) for k in range(n+1)]
print("S_k:", np.round(S,6)); print("S1 - S2 =", S[1]-S[2])
# independent: partial traces of X = x y^dag
Xop = np.outer(x, y.conj()).reshape([d]*(2*n))
def ptr_norm2(J):
    L = 'abcdefghijklmnop'; ins = list(L[:2*n])
    for j in J: ins[j+n] = ins[j]
    out = ''.join(ins[i] for i in range(n) if i not in J) + ''.join(ins[n+i] for i in range(n) if i not in J)
    return np.linalg.norm(np.einsum(''.join(ins)+'->'+out, Xop))**2
print("via ||Tr_J xy*||^2: S1-S2 =", sum(ptr_norm2((i,)) for i in range(n)) - sum(ptr_norm2(J) for J in itertools.combinations(range(n),2)))
mu_all = sum((-1)**len(J)*v for J,v in ov.items())/2**n
print("2^n mu_all =", 2**n*mu_all, " single spectra x:", [np.round(np.linalg.eigvalsh(marg(X,(i,)))[::-1][:4],3) for i in range(n)])
print("single spectra y:", [np.round(np.linalg.eigvalsh(marg(Y,(i,)))[::-1][:4],3) for i in range(n)])
print("singles", [round(ov[(i,)],4) for i in range(n)], "pairs", [round(ov[J],4) for J in itertools.combinations(range(n),2)])
print("triples", [round(ov[J],4) for J in itertools.combinations(range(n),3)], "full", round(ov[tuple(range(n))],4))
