import numpy as np, rep3 as R, solve_rep3 as S
# [[3,1,2]]_3 code: span{|k,k+j,k+2j>...}: code words c_j = sum_k |k, k+j, k+2j> /sqrt3, j=0,1,2
cw=[]
for j in range(3):
    v=np.zeros(27)
    for k in range(3): v[9*k+3*((k+j)%3)+(k+2*j)%3]=1/np.sqrt(3)
    cw.append(v)
cw=np.array(cw).T
rng=np.random.default_rng(2)
Q,_=np.linalg.qr(cw@(rng.standard_normal((3,2))+1j*rng.standard_normal((3,2))))
Pi=Q@Q.conj().T
for s in range(3):
    rho=np.einsum('aijbij->ab',(Q[:,0:1]@Q[:,0:1].conj().T).reshape(3,3,3,3,3,3))
bv=S.balance_values()
err=max(abs(R.T_explicit(Pi,3,(R.PERMS[t],R.PERMS[s],R.PERMS[s]))-bv[(t,s)]) for t in range(6) for s in range(6))
print('balance values agree on a random complex plane of [[3,1,2]]_3:', err)
