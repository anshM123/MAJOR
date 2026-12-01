"""V1 (best separable Z <= W = I - sF on the doubled site) at fixed C: LP/SDP over a product-vector dictionary.
 minimise sum z_a q_{n-1}(C_a) s.t. sum z_a |C_a|^2 >= (1-s)|C|^2, sum z_a |a b><a b| <= W, z >= 0.
 V1 holds at (C,i) iff opt <= q_n(C).  Dictionary restriction => reported ratio q_n/opt is a LOWER bound on the true one.
 usage: python3 v1_sdp.py n NDICT file1 [file2 ...]"""
import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentREM')
from remlib import *
import cvxpy as cp
n=int(sys.argv[1]); ND=int(sys.argv[2]); s=s0
rng=np.random.default_rng(3)
F=np.zeros((9,9)); 
for a in range(3):
    for b in range(3): F[3*a+b,3*b+a]=1
W=np.eye(9)-s*F
def dictionary(C,i):
    A,B=forms(C,n,i,s); A=A.numpy(); B=B.numpy()
    _,res=prod_min(A,B,20,rng)
    vecs=[(xb.conj(),y) for (_,xb,y) in res]
    E=np.eye(3)
    vecs+=[(E[a]+0j,E[b]+0j) for a in range(3) for b in range(3)]
    for k in range(ND):
        a=rng.standard_normal(3)+1j*rng.standard_normal(3); b=rng.standard_normal(3)+1j*rng.standard_normal(3)
        if k%3==0: b=a.copy()
        vecs.append((a/np.linalg.norm(a),b/np.linalg.norm(b)))
    # local perturbations of the contraction minimisers
    for (x,y) in list(vecs[:20]):
        for k in range(10):
            a=x+0.3*(rng.standard_normal(3)+1j*rng.standard_normal(3)); b=y+0.3*(rng.standard_normal(3)+1j*rng.standard_normal(3))
            vecs.append((a/np.linalg.norm(a),b/np.linalg.norm(b)))
    return vecs
for f in sys.argv[3:]:
    C=torch.tensor(np.load(f)) if f.endswith('.npy') else None
    if f.startswith('Mn'): Y,Z=Mn_point(n,g=0,rng=rng,generic=False); C=from_YZ(Y,Z)
    if f.startswith('tilt'): Y,Z=tilted(n,float(f[4:])); C=from_YZ(Y,Z)
    C=C/C.abs().pow(2).sum().sqrt(); qn=q(C,n,s).item()
    rat=[]
    for i in range(n):
        vecs=dictionary(C,i)
        with torch.no_grad():
            qa=[]; ca=[]; P=[]
            for (a,b) in vecs:
                X=contract(C,n,i,torch.tensor(a),torch.tensor(b)); qa.append(q(X,n-1,s).item()); ca.append(nrm2(X).item())
                v=np.kron(a,b); P.append(np.outer(v,v.conj()))
        z=cp.Variable(len(vecs),nonneg=True)
        Pm=np.array([Pk.reshape(-1) for Pk in P]).T
        Zr=cp.reshape(Pm.real@z,(9,9),order='C'); Zi=cp.reshape(Pm.imag@z,(9,9),order='C')
        Mbig=cp.bmat([[W-Zr, Zi],[-Zi, W-Zr]])
        cons=[np.array(ca)@z>=(1-s), 0.5*(Mbig+Mbig.T)>>0]
        pr=cp.Problem(cp.Minimize(np.array(qa)@z),cons); pr.solve(solver='SCS',eps=1e-7,max_iters=20000)
        rat.append(qn/pr.value)
    print(f'{f}: R_n/mu={qn/mu(n):.4f}  V1 ratio per site (>=1 holds; dictionary lower bound) {np.round(rat,4)}  best={max(rat):.4f}',flush=True)
