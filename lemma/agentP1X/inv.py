import sys; sys.path.insert(0,'.')
import numpy as np; from core import *
rng=np.random.default_rng(2)
def I0(X,Y): return np.einsum('ac,bd,kl,abk,cdl->',eps,eps,eps,ten(X),ten(Y))
def sym(M): return (M+M.T)/2
def cands(X,Y):
    out={}
    for nm,F in [('T',Tm),('S',Sm),('R',Rm)]:
        out['<%s,%s>'%(nm,nm)]=dp(F(X,X),F(Y,Y))
        out['det%ssym'%nm]=np.linalg.det(sym(F(X,Y)))
    out['I0^2']=I0(X,Y)**2
    return out
rows=[];keys=None
for i in range(40):
    X,Y=rnd(rng),rnd(rng); c=cands(X,Y); keys=list(c); rows.append([c[k] for k in keys])
A=np.array(rows); print(keys); s=np.linalg.svd(A,compute_uv=False); print(s/s[0])
u,s,vh=np.linalg.svd(A); 
for v in vh[np.sum(s>1e-9*s[0]):]:
    v=v/v[np.argmax(abs(v))]; print(np.round(v,6))
print('---- express each det?sym and <R,R> in basis <T,T>,<S,S>,I0^2 + ...')
B=A[:,[0,2,6]]
for j in [1,3,4,5]:
    c,res,_,_=np.linalg.lstsq(B,A[:,j],rcond=None); print(keys[j],np.round(c,6),'res',res)
print('---- basis <T,T>,<S,S>,<R,R>,I0^2')
B=A[:,[0,2,4,6]]
for j in [1,3,5]:
    c,res,_,_=np.linalg.lstsq(B,A[:,j],rcond=None); print(keys[j],np.round(c,6),'res',res)
