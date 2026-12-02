# Numerical check of every step of PROOF.md (RS theorem).  python3 -I chk_proof.py > chk_proof.out
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
from scipy.linalg import sqrtm
Sig=np.kron(Y,Y); Y4=np.kron(Sig,Sig); Y3=np.kron(np.kron(Y,Y),Y)
def PsiM(psi,j):
    T=psi.reshape(2,2,2,2); rest=[k for k in range(3) if k!=j]
    return np.transpose(T,[j,3]+rest).reshape(4,4)
def F(r,s):
    a=sqrtm(r); return np.real(np.trace(sqrtm(a@s@a)))**2
def Fq(a,b):  # qubit fidelity from Bloch vectors
    return 0.5*(1+a@b+np.sqrt(max(0,1-a@a))*np.sqrt(max(0,1-b@b)))
def e2(M): return 0.5*(np.trace(M)**2-np.trace(M@M))
def bloch(r): return np.array([np.real(np.trace(r@p)) for p in PA[1:]])
e=np.eye(2,dtype=complex); k=lambda s: np.array([1.0+0j]) if s=='' else np.kron(e[int(s[0])],k(s[1:]))
phi=(k('00')+k('11'))/np.sqrt(2)
def fam(rng):
    chi0=rng.standard_normal(4)+1j*rng.standard_normal(4); chi0/=np.linalg.norm(chi0)
    chi1=rng.standard_normal(4)+1j*rng.standard_normal(4); chi1/=np.linalg.norm(chi1)
    tB=lambda x,c: np.einsum('b,ac->abc',e[x],c.reshape(2,2)).reshape(8)   # |x>_B chi_AC
    W=(k('001')+k('010')+k('100'))/np.sqrt(3)
    return {'GHZ':[k('000'),k('111')], 'onesite':[k('000'),k('100')], 'F2':[np.kron(e[0],phi),np.kron(e[1],phi)],
            'tightfam(|x>_B chi_x)':[tB(0,chi0),tB(1,chi1)], 'W/flip':[W,(k('110')+k('101')+k('011'))/np.sqrt(3)],
            'W/000':[W,k('000')]}
rng=np.random.default_rng(11)
frames=[(n,f) for n,f in fam(rng).items()]+[('rand%d'%i,rand_frame(rng)) for i in range(300)]
err={s:0.0 for s in ['S1','S2','S4','S5','S6b','S6d_tr','S6d']}; slack={'S4':9,'S6c':9,'QI':9,'RS':9}
for name,U in frames:
    u0,u1=U; u0=u0/np.linalg.norm(u0); u1=u1-np.vdot(u0,u1)*u0; u1/=np.linalg.norm(u1)
    psi=psi_of(u0,u1); H=psi@Y4@psi
    ms=[]; Fs=[]; Ys=[]; trs=[]; rsl=0
    for j in range(3):
        R=Rmat(psi,j); a=R[1:,0]; T=R[1:,1:]; tau=np.sum(T**2); m=tau-a@a; ms.append(m)
        q=rng.standard_normal(3); q/=np.linalg.norm(q)
        ap=a+T@q; am=a-T@q; Cp=np.sqrt(max(0,1-ap@ap)); Cm=np.sqrt(max(0,1-am@am))
        Fth=Fq(-ap,am)
        err['S1']=max(err['S1'],abs(tau+0.25*(Cp-Cm)**2-(m+1-Fth)))
        rsl+=tau+0.25*(Cp-Cm)**2
        # S4: measurement form and data processing
        r=rho_jL(psi,j); rt=Sig@r.conj()@Sig
        Pp=np.kron(np.eye(2),0.5*(np.eye(2)+sum(qq*p for qq,p in zip(q,PA[1:])))); Pm=np.kron(np.eye(2),np.eye(2))-Pp
        Mr=Pp@r@Pp+Pm@r@Pm; Mrt=Pp@rt@Pp+Pm@rt@Pm
        err['S4']=max(err['S4'],abs(F(Mr,Mrt)-Fth)); Fjl=F(r,rt); slack['S4']=min(slack['S4'],Fth-Fjl)
        tauj=PsiM(psi,j).T@Sig@PsiM(psi,j); sv=np.linalg.svd(tauj,compute_uv=False)
        err['S5']=max(err['S5'],abs(sv.sum()**2-Fjl)); Fs.append(sv.sum()**2)
        tr=np.real(np.trace(r@rt)); trs.append(tr)
        err['S6b']=max(err['S6b'],abs(np.sum(sv**2)-tr),abs(tr-0.25*(1-a@a+tau)))
        Yj=tauj@Sig; Ys.append(Yj); err['S6d_tr']=max(err['S6d_tr'],abs(np.trace(Yj)-H))
        e2s=sum(sv[i]*sv[l] for i in range(4) for l in range(i+1,4)); slack['S6c']=min(slack['S6c'],e2s-abs(e2(Yj)))
    err['S2']=max(err['S2'],abs(sum(ms)-1-2*abs(H)**2))
    err['S6d']=max(err['S6d'],abs(sum(e2(y) for y in Ys)-0.75*H**2))
    slack['QI']=min(slack['QI'],sum(Fs)-1-2*abs(H)**2); slack['RS']=min(slack['RS'],3-rsl)
    if not name.startswith('rand'):
        print('%-24s |H|^2=%.4f  sum_j F(rho,rho~)=%.4f  QI slack=%.3e  RS(random q) slack=%.3e'%(name,abs(H)**2,sum(Fs),sum(Fs)-1-2*abs(H)**2,3-rsl))
print('max identity errors:',{k_:float('%.2e'%v) for k_,v in err.items()})
print('min slacks (must be >= 0):',{k_:float('%.2e'%v) for k_,v in slack.items()})
