# exact off-slice counterexample: D1 = |phi><phi| (x) |0><0|, D2 = |phi><phi| (x) |1><1|, n=3: gamma = -4/3
import torch
from g1lib import *
phi=(ket([0,0])+ket([1,1])+ket([2,2]))/3**.5
x=torch.stack([torch.kron(phi,ket([0])),torch.kron(phi,ket([1]))],1); y=x.clone()
for rho in [1.,0.5]: print(report(x,y,rho,3))
D1,D2=dyads(x,y); print('Tr_12 C nonzero:',ptr(D1+D2,(0,1),3))
