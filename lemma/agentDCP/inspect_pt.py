import torch,sys
from dlib import *
def localranks(C,n,tol=1e-6):
    x,y,s=svdframe(C); out=[]
    for v in (x,y):
        T=v.reshape((3,)*n+(2,)); r=[]
        for i in range(n):
            M=torch.movedim(T,i,0).reshape(3,-1); sv=torch.linalg.svdvals(M); r.append(int((sv>tol*sv[0]).sum()))
        out.append(r)
    return out
if __name__=='__main__':
    n=int(sys.argv[1]); C=torch.load(sys.argv[2]); st=dcp_stats(C,n)
    print('s',st['s'],'slice',st['slice']); print('M',st['M']); e,V=torch.linalg.eigh(st['M']); print('eig',e,'null',V[:,0])
    print('local ranks (ran C, ran C*)',localranks(C,n))
    x,y,s=svdframe(C); print('null dir / (s1,s2) normalized', (V[:,0]/V[0,0]).tolist(), (s/s[0]).tolist())
