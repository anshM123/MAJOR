import itertools, numpy as np
import rep3 as R
N = 2
rng = np.random.default_rng(5)
Q,_ = np.linalg.qr(rng.standard_normal((9,2))+1j*rng.standard_normal((9,2)))
Pi = Q@Q.conj().T
md = R.Rep3(N)
Tsum = np.zeros(md.M, complex); cnt = np.zeros(md.M)
Tall = {}
for taus in itertools.product(R.PERMS, repeat=N):
    v = R.T_explicit(Pi, N, taus); Tall[taus]=v
    k = md.vec(md.counts_of(taus)); Tsum[k]+=v; cnt[k]+=1
T = Tsum/cnt
print('T imag', abs(T.imag).max())
# explicit Z from symmetric T
ops = [R.perm_op(p) for p in R.PERMS]
g = np.array([[np.trace(a@b) for b in ops] for a in ops])
gi = np.linalg.inv(g)
Z = 0
for taus in itertools.product(range(6), repeat=N):
    cvec = 1.0
    # c(tau) = sum_tau' prod gi[tau_nu, tau'_nu] T(tau')
    pass
# do via tensor: c = gi^{(x)N} T_full
Tfull = np.array([T[md.vec(md.counts_of([R.PERMS[i] for i in taus]))] for taus in itertools.product(range(6), repeat=N)]).reshape((6,)*N)
c = np.einsum('ab,cd,bd->ac', gi, gi, Tfull)
Z = sum(c[i,j]*np.kron(ops[i],ops[j]) for i in range(6) for j in range(6))
ev = np.sort(np.linalg.eigvalsh((Z+Z.conj().T)/2))
blocks = md.blocks()
evb=[]
for mu,C,info in blocks:
    B = np.tensordot(C, T.real, axes=([2],[0]))
    assert np.allclose(B,B.T), info
    evb += list(np.repeat(np.linalg.eigvalsh(B), mu))
evb=np.sort(evb)
print('dims', len(evb), len(ev), 'spectrum diff', abs(evb-ev).max(), ev[-3:])
# trace3 map check
Mt = md.trace3_matrix()
Tp = Mt@T
D=9
P2I = np.kron(np.kron(Pi,Pi),np.eye(D))
# explicit Tr[(Pi(x)Pi(x)I) tau] symmetrised
import numpy as np
def T_gen(X3, taus):
    shape=(3,)*(3*N); X=X3.reshape(shape*2)
    letters=iter('abcdefghijklmnopqrstuvwxyz')
    inl=[[next(letters) for nu in range(N)] for i in range(3)]
    outl=[[None]*N for i in range(3)]
    for nu,p in enumerate(taus):
        for i in range(3): outl[p[i]][nu]=inl[i][nu]
    rows=''.join(inl[i][nu] for i in range(3) for nu in range(N)); cols=''.join(outl[i][nu] for i in range(3) for nu in range(N))
    return np.einsum(rows+cols+'->',X)
Ts=np.zeros(md.M,complex)
for taus in itertools.product(R.PERMS, repeat=N):
    Ts[md.vec(md.counts_of(taus))]+=T_gen(P2I,taus)
Ts/=cnt
print('trace3 map err', abs(Ts-Tp).max())
# Lambda^3 check
for taus in list(itertools.product(R.PERMS, repeat=N))[:5]:
    s = sum(R.SGN[k]*Tall[tuple(R.pmul(R.PERMS[k],t) for t in taus)] for k in range(6))
    print('L3', abs(s))
print('moments', T[md.vec([N,0,0,0,0,0])], T[md.vec([0,N,0,0,0,0])], T[md.vec([0,0,0,0,N,0])])
