import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
np.set_printoptions(precision=4, suppress=True)
arr=np.load(sys.argv[1]); 
for p in arr:
  p=torch.tensor(p); psi=t_psi(p).detach().numpy(); v,parts=t_rs(p)
  print('RS',v.item(),[(round(a,4),round(b,4)) for a,b in parts])
  U = psi.reshape(8,2)*np.sqrt(2)
  Y3=np.kron(np.kron(Y,Y),Y); eps=U[:,0]@Y3@U[:,1]; print('|eps|^2',abs(eps)**2)
  for j in range(3):
    R=Rmat(psi,j); a=R[1:,0]; T=R[1:,1:]; print(' site',j,'a',a,'|a|^2',a@a,'sv T',np.linalg.svd(T)[1], 'T^Ta',T.T@a)
  # 3-qubit reduced / schmidt structure: singular values across cuts of psi
  P=psi.reshape(2,2,2,2)
  for cut in [(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,3),(1,3),(2,3)]:
    rest=[i for i in range(4) if i not in cut]
    M=np.transpose(P,list(cut)+rest).reshape(2**len(cut),-1); print('  cut',cut,np.linalg.svd(M)[1]**2)
