import sys; sys.path.insert(0,'.')
from remlib import *
for n,f in [(3,'P_sci_n3_zc1_s21.npy'),(4,'P_sci_n4_best.npy')]:
    C=torch.tensor(np.load(f)); C=C/C.abs().pow(2).sum().sqrt(); Y,Z=rank2_factors(C)
    T=C.reshape([3]*(2*n)); Us=[]
    for i in range(n):
        A=Y.T.reshape(2,*([3]*n)).movedim(i+1,1).reshape(2,3,-1); B=Z.T.reshape(2,*([3]*n)).movedim(i+1,1).reshape(2,3,-1)
        M=torch.einsum('kap,kbp->ab',A,A.conj())/torch.einsum('kap,kap->',A,A.conj())+torch.einsum('kap,kbp->ab',B,B.conj())/torch.einsum('kap,kap->',B,B.conj())
        e,V=torch.linalg.eigh(M); Us.append((e.numpy()/e[-1].item(), V[:,1:]))
    Pq=Us[0][1]@Us[0][1].conj().T
    for i in range(1,n): Pq=torch.kron(Pq,Us[i][1]@Us[i][1].conj().T)
    Cq=Pq@C@Pq; leak=(C-Cq).abs().pow(2).sum().item(); Cq=Cq/Cq.abs().pow(2).sum().sqrt()
    m,per,_=min_contraction(Cq,n,starts=60,rng=np.random.default_rng(1))
    print(f, 'joint local spectra (min/max):',[round(u[0][0],6) for u in Us],'leak',f'{leak:.2e}','qubit-projected: R/mu',R(Cq,n).item()/mu(n),'SCI ratio',R(Cq,n).item()/(0.6*m))
    # rotate to qubit basis and check: is it Hermitian / normal?
    print('   herm defect',(Cq-Cq.conj().T).abs().pow(2).sum().sqrt().item(), ' eig', np.round(np.sort_complex(np.linalg.eigvals(Cq.numpy()))[-2:],4))
    np.save(f.replace('.npy','_qubitproj.npy'), Cq.numpy())
