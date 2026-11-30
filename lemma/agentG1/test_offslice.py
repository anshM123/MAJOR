# exact off-slice counterexample: D1 = |phi><phi| (x) |0><0|, D2 = |phi><phi| (x) |1><1|, n=3: gamma = -4/3
import torch
from g1lib import *
phi=(ket([0,0])+ket([1,1])+ket([2,2]))/3**.5
x=torch.stack([torch.kron(phi,ket([0])),torch.kron(phi,ket([1]))],1); y=x.clone()
for rho in [1.,0.5]: print(report(x,y,rho,3))
D1,D2=dyads(x,y); print('Tr_12 C nonzero:',ptr(D1+D2,(0,1),3))
# family: D_k = (phi phi^dag)^{(x)m} (x) |k><k|, n=2m+1: gamma = -(4/3)^m
import sys
sys.argv=['x','5','0','0']
exec(open('g1fast.py').read().split('for k in range(ns)')[0])
p2=torch.kron(phi,phi)
x=torch.stack([torch.kron(p2,ket([0])),torch.kron(p2,ket([1]))],1)
print('n=5 gamma',gam(x,x).item(),' (4/3)^2 =',16/9)
