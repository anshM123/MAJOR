import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
torch.set_num_threads(4)
pts=load_points()
rows=torch.load(L+'agentPROBE/t3_rows.pt',weights_only=False)
assert len(rows)==len(pts)
mid=[(k,p,r) for k,(p,r) in enumerate(zip(pts,rows)) if r[5]==9 and r[8]<0]
print('middle points',len(mid))
res=[]
for k,(src,n,C),r in mid:
    X,Y,s=frames(C); nr=(s**2).sum().item()
    js=joint_support(C,n); lam3=max(j[0] for j in js)
    Us=[j[1] for j in js]; Cr=rotate_local(C,n,Us)
    Cq,idx=qubit_block(Cr,n); leak=1-torch.sum(abs(Cq)**2).item()/torch.sum(abs(Cr)**2).item()
    sfd=spinflip_defect(Cq,n)
    Sk=S_k(C,n); sl=sum(Sk[1:])
    q5=(q(C,n,.5)/nr).item(); q4=(q(C,n,.4)/nr).item()
    pdx=prod_dist2([X[:,0],X[:,1]],n,starts=6,iters=60); pdy=prod_dist2([Y[:,0],Y[:,1]],n,starts=6,iters=60)
    # per-site local ranks (relative tol 1e-9) of range and corange separately
    lr=[sum(torch.linalg.eigvalsh(rho1(X,n,i)).real>1e-9*2) for i in range(n)]
    lc=[sum(torch.linalg.eigvalsh(rho1(Y,n,i)).real>1e-9*2) for i in range(n)]
    lam3s=[j[0] for j in js]
    res.append(dict(k=k,src=src,n=n,ratio=(s[1]/s[0]).item(),q5=q5,q4=q4,R=Sk[0],slice=sl,lam3=lam3,lam3s=lam3s,leak=leak,sfd=sfd,pdx=pdx,pdy=pdy,lr=lr,lc=lc))
    print(f"{k:3d} {src[:42]:42s} n={n} s2/s1={s[1]/s[0]:.3f} q1/2={q5:.2e} q2/5={q4:.3f} R={Sk[0]:.4f} slice={sl:.1e} maxlam3(joint)={lam3:.1e} leak={leak:.1e} SFdef={sfd:.2e} pd2(ran)={pdx:.3f} pd2(cor)={pdy:.3f} lr={lr} lc={lc}",flush=True)
torch.save(res,'m1_rows.pt')
