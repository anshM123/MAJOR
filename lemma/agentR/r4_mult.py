"""Is ||X (x) Y||_(2) <= max(||X||_(2)||Y||_(1), ||X||_(1)||Y||_(2)) for PSD X on A1B1, Y on A2B2 (cut A1A2|B1B2)?
||.||_(r) = max over Schmidt rank <= r unit psi of <psi|X|psi>."""
import numpy as np
rng=np.random.default_rng(int(__import__('sys').argv[1]) if len(__import__('sys').argv)>1 else 0)
def srnorm(X,dA,dB,r,starts=30,iters=300):
    # X acting on A (x) B, psi = vec(M) with M dA x dB, rank r: M = U W^dag, alternate
    X4=X.reshape(dA,dB,dA,dB); best=-1
    for s in range(starts):
        V=np.linalg.qr(rng.standard_normal((dB,r))+1j*rng.standard_normal((dB,r)))[0]; old=-1
        for it in range(iters):
            # psi = sum_j a_j (x) conj? use psi[a,b] = sum_j Xa[a,j] V[b,j]
            K=np.einsum('aibj,ip,jq->apbq'.replace('aibj','aibj'),X4,np.eye(1),np.eye(1)) if False else None
            Mx=np.einsum('bj,aibk,ck->ajic'.replace('ajic','ajic'),V.conj(),X4.transpose(0,1,2,3),V) if False else None
            # build effective operator on A (x) C^r: E[(a,j),(c,l)] = sum_{b,d} conj(V[b,j]) X[a,b,c,d] V[d,l]
            E=np.einsum('bj,abcd,dl->ajcl',V.conj(),X4,V).reshape(dA*r,dA*r)
            w,v=np.linalg.eigh(E); val=w[-1]; Ua=v[:,-1].reshape(dA,r)
            Mm=Ua@V.T   # psi[a,b]
            # now fix A side: orthonormal basis of column space of Mm
            U=np.linalg.svd(Mm)[0][:,:r]
            E=np.einsum('aj,abcd,cl->jbld',U.conj(),X4,U).reshape(r*dB,r*dB)
            w,v=np.linalg.eigh(E); val=w[-1]; Wb=v[:,-1].reshape(r,dB)
            Mm=U@Wb; V=np.linalg.svd(Mm)[2][:r].T
            if val-old<1e-13: break
            old=val
        best=max(best,val)
    return best
def rpsd(d,rank):
    G=rng.standard_normal((d*d,rank))+1j*rng.standard_normal((d*d,rank)); return G@G.conj().T
if __name__=="__main__":
    d=int(__import__("sys").argv[3]) if len(__import__("sys").argv)>3 else 2
    worst=-1
    for trial in range(int(__import__('sys').argv[2]) if len(__import__('sys').argv)>2 else 20):
        X=rpsd(d,rng.integers(1,d*d+1)); Y=rpsd(d,rng.integers(1,d*d+1))
        X/=np.trace(X).real; Y/=np.trace(Y).real
        x1,x2=srnorm(X,d,d,1),srnorm(X,d,d,2); y1,y2=srnorm(Y,d,d,1),srnorm(Y,d,d,2)
        # X (x) Y on (A1B1)(A2B2) -> reorder to (A1A2)(B1B2)
        Z=np.kron(X,Y).reshape(d,d,d,d,d,d,d,d).transpose(0,2,1,3,4,6,5,7).reshape(d**4,d**4)
        z2=srnorm(Z,d*d,d*d,2,starts=40)
        bd=max(x2*y1,x1*y2); worst=max(worst,z2/bd)
        print(f"trial {trial}: ||XY||_2={z2:.6f} bound={bd:.6f} ratio={z2/bd:.6f}",flush=True)
    print("worst ratio",worst)
