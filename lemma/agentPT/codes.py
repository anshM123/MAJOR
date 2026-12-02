import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, itertools
from ptlib import *
P1={'I':np.eye(2),'X':sig[0],'Y':sig[1],'Z':sig[2]}
def pauli(s):
    O=np.ones((1,1))
    for ch in s: O=np.kron(O,P1[ch])
    return O
def code(gens,n):
    P=np.eye(2**n,dtype=complex)
    for g in gens: P=P@(np.eye(2**n)+pauli(g))/2
    w,v=np.linalg.eigh(P); return v[:,w>0.5]
n=5
gens=['XZZXI','IXZZX','XIXZZ','ZXIXZ']
U=code(gens,n); ZL=pauli('ZZZZZ'); XL=pauli('XXXXX')
# logical basis: eigenvectors of ZL within code
w,v=np.linalg.eigh(U.conj().T@ZL@U); U=U@v[:,::-1]   # |0_L>,|1_L>
x=U.conj().T@XL@U; ph=x[1,0]; U[:,1]*=ph  # make XL|0_L>=|1_L>
print('check logical X',np.round(U.conj().T@XL@U,3).tolist())
res=[]
Ls={'I':np.eye(2),'X':sig[0],'Y':sig[1],'Z':sig[2],'H':np.array([[1,1],[1,-1]])/np.sqrt(2),'S':np.diag([1,1j]),'T':np.diag([1,np.exp(1j*np.pi/4)])}
for k in [1,2]:
    for sites in itertools.combinations(range(n),k):
        for ps in itertools.product('XYZ',repeat=k):
            s=['I']*n
            for i,p_ in zip(sites,ps): s[i]=p_
            E=pauli(''.join(s)); Wp=E@U
            for ln,L in Ls.items():
                I=info(U,Wp@L,n,2)
                res.append((I['slack'],I['ratio'],''.join(s),ln,np.abs(U.conj().T@Wp).max()))
res.sort()
for r_ in res[:8]: print('slack=%.4f lmin/q=%.4f E=%s L=%s  |<U,EU>|max=%.2f'%r_)
print('max slack',res[-1][:2])
# also C = P_code (identity-like) : U=W'
for ln,L in Ls.items():
    I=info(U,U@L,n,2); print('E=I L=%s slack=%.4f ratio=%.4f'%(ln,I['slack'],I['ratio']))
