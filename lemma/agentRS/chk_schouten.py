# check the hand derivation of Step 6d: contraction values I(pi_A,pi_B,pi_C,pi_L)
import numpy as np, itertools
ep=np.array([[0,1],[-1,0]],dtype=complex)
def pair(p):  # 4-index tensor over copies (x1,x2,x3,x4) at one site
    if p=='a': return np.einsum('ab,cd->abcd',ep,ep)
    if p=='b': return np.einsum('bc,da->abcd',ep,ep)
    if p=='g': return np.einsum('ac,bd->abcd',ep,ep)
rng=np.random.default_rng(0); psi=(rng.standard_normal(16)+1j*rng.standard_normal(16)).reshape(2,2,2,2)
def I(ps):
    t=[pair(p) for p in ps]  # sites A,B,C,L ; copies 1..4 indices
    return np.einsum('ABCL,EFGM,IJKN,OPQR,AEIO,BFJP,CGKQ,LMNR->',psi,psi,psi,psi,*t)
sy=np.array([[0,-1j],[1j,0]]); Y4=np.kron(np.kron(sy,sy),np.kron(sy,sy)); H=psi.reshape(16)@Y4@psi.reshape(16)
print('H^2 - I(aaaa):',abs(H**2-I('aaaa')))
print('Schouten g=a-b (site A):',abs(I('gaaa')-I('aaaa')+I('baaa')))
print('swap a<->b:',abs(I('abba')-I('baab')))
print('single beta = H^2/2:',[abs(I(s)-H**2/2) for s in ['baaa','abaa','aaba','aaab']])
Sig=np.kron(sy,sy)
def Psi(j):
    rest=[k for k in range(3) if k!=j]; return np.transpose(psi,[j,3]+rest).reshape(4,4)
for j,s in zip(range(3),['abba','baba','bbaa']):
    Yj=Psi(j).T@Sig@Psi(j)@Sig; print('Tr Y_%d^2 - I(%s):'%(j,s),abs(np.trace(Yj@Yj)-I(s)))
