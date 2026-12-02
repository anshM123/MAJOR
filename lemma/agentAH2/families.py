import numpy as np,sys,itertools
sys.path.insert(0,'.')
from gen import *
t=2/3
def allq(U0,U1,V0,V1):
    f=fsg(U0,V1,U1,V0); z=np.array([f@[1,-1,0,0],f@[1,0,-1,0],f@[1,-1,-1,1]])
    g=[fsg(U,V,U,V) for U,V in [(U0,V0),(U1,V1)]]
    E=np.array([[(x@w).real for x in g] for w in ([1,-1,0,0],[1,0,-1,0],[1,-1,-1,1])])
    D=wedge(U0,U1)*wedge(V0,V1); dA=D1(U0,U1)*D1(V0,V1); dB=D2(U0,U1)*D2(V0,V1)
    e=[t*E[0,a]+t*E[1,a]+t*t*E[2,a] for a in (0,1)]
    ah=t*D+np.sqrt(max(e[0]*e[1],0))-(t*abs(z[0])+t*abs(z[1])+t*t*abs(z[2]))
    h=t*D+np.sqrt(max(e[0]*e[1],0))-abs(t*z[0]+t*z[1]+t*t*z[2])
    r=lambda k: np.sqrt(max(E[k,0]*E[k,1],0))
    p1a=dA+r(0)-abs(z[0]); p1b=dB+r(1)-abs(z[1])
    II=dA+dB+r(0)+r(1)+r(2)-abs(z).sum()
    return dict(AH=ah,H=h,P1A=p1a,P1B=p1b,IIp=II)
e=np.eye(3); k=lambda a,b: np.outer(e[a],e[b])
phip=(k(0,0)+k(1,1))/np.sqrt(2); phim=(k(0,0)-k(1,1))/np.sqrt(2); psip=(k(0,1)+k(1,0))/np.sqrt(2); psim=(k(0,1)-k(1,0))/np.sqrt(2)
fam={}
fam['4.1']=(k(0,0),k(0,1),k(1,0),k(1,1))
fam['4.1 mirror']=(k(0,0),k(1,0),k(0,1),k(1,1))
fam['Bell u0=v1=phi+,u1=v0=psi+']=(phip,psip,psip,phip)
bells=[phip,phim,psip,psim]
for th in [0.3,0.9,1.4]:
    a=e[0]; b=np.cos(th)*e[0]+np.sin(th)*e[1]
    fam['P(x)|a><b_th| th=%.1f'%th]=(np.outer(e[0],a),np.outer(e[1],a),np.outer(e[0],b),np.outer(e[1],b))
for nm,fr in fam.items():
    print(nm,{k_:round(v,6) for k_,v in allq(*fr).items()})
mins={}
for p in itertools.product(range(4),repeat=4):
    for k_,v in allq(*[bells[i] for i in p]).items(): mins[k_]=min(mins.get(k_,9),v)
print('all 256 Bell frames min slacks',{k_:round(v,6) for k_,v in mins.items()})
# qutrit maximally entangled / GSCI-like frames
w=np.exp(2j*np.pi/3); X=np.roll(np.eye(3),1,axis=0); Z=np.diag([1,w,w*w])
W=[np.linalg.matrix_power(X,a)@np.linalg.matrix_power(Z,b)/np.sqrt(3) for a in range(3) for b in range(3)]
mins={}
for p in itertools.product(range(9),repeat=4):
    for k_,v in allq(*[W[i] for i in p]).items(): mins[k_]=min(mins.get(k_,9),v)
print('all 6561 qutrit Weyl max-entangled frames min slacks',{k_:round(v,6) for k_,v in mins.items()})
rng=np.random.default_rng(0); mins={}
for s in range(3000):
    M=[rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)) for _ in range(4)]
    M[1]=M[1]+rng.uniform(0,3)*M[0]; M[3]=M[3]+rng.uniform(0,3)*M[2]
    M=[X_/np.linalg.norm(X_) for X_ in M]
    for k_,v in allq(*M).items(): mins[k_]=min(mins.get(k_,9),v)
print('3000 random nonorthogonal min slacks',{k_:round(v,6) for k_,v in mins.items()})
