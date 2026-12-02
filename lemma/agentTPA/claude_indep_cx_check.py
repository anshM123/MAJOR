import numpy as np, itertools, sys
d=2; m=2; D=d**m
def unit(v): v=np.asarray(v,complex); return v/np.linalg.norm(v)
# two-copy space: index (copy1 sites..., copy2 sites...)
I=np.eye(d*d)
F1=np.zeros((d*d,d*d))
for a in range(d):
    for b in range(d): F1[b*d+a,a*d+b]=1
Ps=(I+F1)/2; Pa=(I-F1)/2
# build per-site operators on pair (copy1 site j, copy2 site j); reorder to (copy1, copy2)
def op_on_pairs(ops):
    # ops: list of dxd ⊗ dxd operators acting on (c1_j, c2_j); full ordering c1_0 c1_1 c2_0 c2_1
    M=ops[0]
    for o in ops[1:]: M=np.kron(M,o)  # ordering (c1_0,c2_0,c1_1,c2_1)
    # permute to (c1_0,c1_1,c2_0,c2_1)
    perm=[0,2,1,3]  # new axes from old
    T=M.reshape([d]*8)
    T=T.transpose(perm+[p+4 for p in perm])
    return T.reshape(D*D,D*D)
def Pi(E): return op_on_pairs([Pa if j in E else Ps for j in range(m)])
def G(t): return op_on_pairs([I+2*t*Pa for j in range(m)])
def kr(a,b): return np.kron(a,b)
def gap(p0,p1,c0,c1,t):
    Gt=G(t); A=Gt-np.eye(D*D)
    Z=np.vdot(kr(p0,c1),Gt@kr(p1,c0))
    e00=np.vdot(kr(p0,c0),A@kr(p0,c0)).real; e11=np.vdot(kr(p1,c1),A@kr(p1,c1)).real
    B=0
    for r in range(m+1):
        for E in itertools.combinations(range(m),r):
            P=Pi(E); pu=np.vdot(kr(p0,p1),P@kr(p0,p1)).real; pv=np.vdot(kr(c0,c1),P@kr(c0,c1)).real
            w=t**r if r%2==0 else t**(r-1)
            B+=w*np.sqrt(max(pu,0)*max(pv,0))
    return t*abs(Z)-t*B-np.sqrt(max(e00*e11,0))
c=np.array([np.cos(1.18),np.sin(1.18)])
p0=unit([1,0,0,0]); c0=unit(np.kron(c,c))
p1=unit([1,-0.36,-0.36,0.33]); c1=unit([-0.13,0.05,0.05,1])
for t in [2/3,0.9,0.95,0.99,1.0]: print(t, gap(p0,p1,c0,c1,t))
# sanity: SLT-type check, one-site product quadruple should be <=0
r=np.random.default_rng(1)
mx=-9
for _ in range(300):
    vs=[unit(r.standard_normal(D)+1j*r.standard_normal(D)) for _ in range(4)]
    mx=max(mx,gap(*vs,2/3))
print("random max gap t=2/3:",mx)
def gap_plain(p0,p1,c0,c1,t):
    Gt=G(t); A=Gt-np.eye(D*D)
    Z=np.vdot(kr(p0,c1),Gt@kr(p1,c0))
    e00=np.vdot(kr(p0,c0),A@kr(p0,c0)).real; e11=np.vdot(kr(p1,c1),A@kr(p1,c1)).real
    return t*abs(Z)-t*1.0-np.sqrt(e00*e11)
print("plain AH budget gap t=1:", gap_plain(p0,p1,c0,c1,1.0))
