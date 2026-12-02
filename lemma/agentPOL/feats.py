import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pol import *
S4=np.kron(np.kron(Y,Y),np.kron(Y,Y)); S3=np.kron(np.kron(Y,Y),Y)
def Psi_jr(psi,j):
    T=psi.reshape(2,2,2,2); others=[x for x in range(3) if x!=j]
    return np.transpose(T,[j,3]+others).reshape(4,4)
def feats(U,V):
    pu=frame_psi(U); pv=frame_psi(V)
    g=np.array([gval_P(Pj(U,V,j)) for j in range(3)])
    DU,XU,mU=comps(pu); DV,XV,mV=comps(pv)
    hU=abs(pu@S4@pu); hV=abs(pv@S4@pv); cU=np.sqrt(max(0,1-hU**2)); cV=np.sqrt(max(0,1-hV**2))
    F=[];t=[];Fp=[];tp=[];e2=[]
    for j in range(3):
        l=wootters_lams(rho_jL(pu,j)); F.append(l.sum()**2); t.append((l**2).sum())
        l=wootters_lams(rho_jL(pv,j)); Fp.append(l.sum()**2); tp.append((l**2).sum())
        YU=Psi_jr(pu,j).T@SS@Psi_jr(pu,j)@SS; YV=Psi_jr(pv,j).T@SS@Psi_jr(pv,j)@SS
        e2.append(0.5*(np.trace(YU)*np.trace(YV)-np.trace(YU@YV)))
    N=pu.reshape(8,2).T@S3@pv.reshape(8,2)
    exc=g.sum()+2*DU@DV-6*XU*XV
    return dict(g=g,DU=DU,DV=DV,XU=XU,XV=XV,hU=hU,hV=hV,cU=cU,cV=cV,F=np.array(F),t=np.array(t),Fp=np.array(Fp),tp=np.array(tp),
                e2=np.array(e2),HUHV=(pu@S4@pu)*(pv@S4@pv),detN=np.linalg.det(N),exc=exc)
def fam_list():
    from importlib import util
    e=np.eye(2,dtype=complex)
    def kron(*a):
        o=np.array([1.0+0j])
        for x in a: o=np.kron(o,x)
        return o
    phi=(kron(e[0],e[0])+kron(e[1],e[1]))/np.sqrt(2); phim=(kron(e[0],e[0])-kron(e[1],e[1]))/np.sqrt(2)
    psi=(kron(e[0],e[1])+kron(e[1],e[0]))/np.sqrt(2)
    k=lambda s: kron(*[e[int(ch)] for ch in s]); ghz=(k('000')+k('111'))/np.sqrt(2)
    W=(k('001')+k('010')+k('100'))/np.sqrt(3)
    return {'onesite':([k('000'),k('100')],[k('000'),k('100')]),'GHZ':([k('000'),k('111')],[k('000'),k('111')]),
     'F2':([kron(e[0],phi),kron(e[1],phi)],[kron(e[0],phi),kron(e[1],phi)]),'F1':([kron(e[0],phi),kron(e[1],phi)],[k('001'),k('101')]),
     'recomb':([k('000'),k('001')],[k('110'),k('111')]),'Bell':([kron(phi,e[0]),kron(psi,e[0])],[kron(psi,e[0]),kron(phi,e[0])]),
     'F4':([kron(e[0],phi),kron(e[1],phi)],[kron(e[0],phim),kron(e[1],phim)]),'F4psi':([kron(e[0],phi),kron(e[1],phi)],[kron(e[0],psi),kron(e[1],psi)]),
     'GHZvs0':([ghz,k('000')],[ghz,k('000')]),'Wcore':([k('000'),W],[k('000'),W]),'GHZ-F2':([k('000'),k('111')],[kron(e[0],phi),kron(e[1],phi)]),
     'onesite-GHZ':([k('000'),k('100')],[k('000'),k('111')])}
def orthf(U):
    Q,_=np.linalg.qr(np.stack(U,1)); return [Q[:,0],Q[:,1]]
def fams():
    return {k:(orthf(U),orthf(V)) for k,(U,V) in fam_list().items()}
