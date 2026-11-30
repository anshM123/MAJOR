import sys,torch
from s22lib import *
from omega import omega, PT, F
for f in sys.argv[2:]:
    n=int(sys.argv[1]); p=torch.load(f); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
    f0,s1,s2,_=stats(X,Y,n,3); Xi,Om=omega(X,Y,n); trO=torch.trace(Om).real
    print(f,'S2/S=%.2e'%(s2/f0).item(),'eig(Om^G)/Tr=',(torch.linalg.eigvalsh(PT(Om))/trO).tolist(),'eig(Om)/Tr',(torch.linalg.eigvalsh(Om)/trO).tolist())
