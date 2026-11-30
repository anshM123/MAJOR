# [check] on qubits, C = A sigma_y^{(x)n} with A antisymmetric (any rank) is a zero of q_{1/2}; W_{1/2} is PSD on qubits.
import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
torch.manual_seed(0)
sy=torch.tensor([[0,-1j],[1j,0]],dtype=CD)
for n in (2,3,4,5):
    Sy=sy
    for _ in range(n-1): Sy=torch.kron(Sy,sy)
    for rank in (2,4):
        G=torch.randn(2**n,rank,dtype=CD); A=G[:,:rank//2*1]@G[:,rank//2:].T if False else None
        x=torch.randn(2**n,rank,dtype=CD); A=sum(torch.outer(x[:,2*k],x[:,2*k+1])-torch.outer(x[:,2*k+1],x[:,2*k]) for k in range(rank//2))
        Cq=A@Sy
        C=torch.zeros(3**n,3**n,dtype=CD); idx=torch.tensor([int(''.join(map(str,w)),3) for w in itertools.product([0,1],repeat=n)]); C[idx[:,None],idx[None,:]]=Cq
        nr=torch.sum(abs(C)**2)
        print('n=%d rank %d: q1/2/|C|^2 = %.2e   q2/5/|C|^2 = %.4f  S1/|C|^2=%.3f'%(n,torch.linalg.matrix_rank(Cq).item(),(q(C,n,.5)/nr).item(),(q(C,n,.4)/nr).item(),S_k(C,n)[0]))
