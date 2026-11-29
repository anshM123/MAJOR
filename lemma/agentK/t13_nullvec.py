import numpy as np, itertools, sys
from t11_tangent2 import forms
np.set_printoptions(precision=4, suppress=True, linewidth=160)
n=int(sys.argv[1]); k=n-1
v=np.array([1,1j,0])/np.sqrt(2); vb=v.conj(); e2=np.array([0,0,1.])
ghz=np.zeros(2**k); ghz[0]=ghz[-1]=1/np.sqrt(2); a=np.kron(v,ghz); dims=[3]+[2]*k
NN,DD,_=forms(dims,a)
pred=2+2/(2**(n-2)-(n%2))
M=NN+pred*DD; ev,U=np.linalg.eigh(M)
# null space modulo kernel of NN (trivial directions)
evN,UN=np.linalg.eigh(NN); kerN=UN[:,evN<1e-9*evN.max()]
print('eig of NN+g*DD (lowest 12):',ev[:12])
print('dim ker NN', kerN.shape[1])
m=len(a)
for j in range(12):
    if abs(ev[j])>1e-8: continue
    x=U[:,j]; x=x-kerN@(kerN.T@x)
    if np.linalg.norm(x)<1e-6: continue
    x/=np.linalg.norm(x)
    al=x[0:2*m:2]+1j*x[1:2*m:2]; be=x[2*m::2]+1j*x[2*m+1::2]
    print('--- null vector',j)
    for name,z in [('al',al),('be',be)]:
        Z=z.reshape(3,2**k)
        for sname,sv in [('v',v),('vb',vb),('e2',e2)]:
            comp=sv.conj()@Z
            if np.linalg.norm(comp)>1e-6:
                # GHZ basis expansion
                out=[]
                for s in itertools.product([0,1],repeat=k):
                    if s[0]==1: continue
                    i=int(''.join(map(str,s)),2); j2=2**k-1-i
                    for sg in (1,-1):
                        c=(comp[i]+sg*comp[j2])/np.sqrt(2)
                        if abs(c)>1e-6: out.append((''.join(map(str,s))+('+' if sg>0 else '-'),np.round(c,4)))
                print(f'  {name} site0={sname}: norm {np.linalg.norm(comp):.4f}', out[:12])
