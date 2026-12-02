import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
sys.argv=['x','mix:L+O:0.1','2','free','0','3']
exec(open('/home/user/MAJOR/lemma/agentCASEE/t_adapt.py').read().split('best=9\nfor s in range(starts)')[0])
for g in [0.1,0.01]:
    u0,v0=mix(g,2,'L+O'); Al=peel(u0,nA); be=peel(v0,nA)[0]
    for c in [-2.0,-1.0,1.0]:
        a=c*g; v1=a*kv([0,0])+np.sqrt(1-a*a)*kv([1,1]); u1=u0.clone()
        U=peel(u1,nA); V=peel(v1,nA)
        y=inner(U,V); Gs=[torch.complex(y[8*i:8*i+4],y[8*i+4:8*i+8]).reshape(2,2) for i in range(2)]
        rhs,zs=ah_rhs(u0,u1,v0,v1,2)
        print('g=%g c=%g: chain/RHS=%.4f trueLHS/RHS=%.4f'%(g,c,(chain(U,V,Gs)/rhs).item(),(zs[1:].abs().sum()/rhs).item()),flush=True)
# random configs
rng2=np.random.default_rng(11)
for g in [0.3,0.7]:
    u0,v0=mix(g,2,'L+O'); Al=peel(u0,nA); be=peel(v0,nA)[0]; worst=0
    for tr in range(6):
        u1=unit(torch.tensor(rng2.standard_normal(9)+1j*rng2.standard_normal(9),dtype=CD)); v1=unit(torch.tensor(rng2.standard_normal(9)+1j*rng2.standard_normal(9),dtype=CD))
        U=peel(u1,nA); V=peel(v1,nA); y=inner(U,V); Gs=[torch.complex(y[8*i:8*i+4],y[8*i+4:8*i+8]).reshape(2,2) for i in range(2)]
        rhs,zs=ah_rhs(u0,u1,v0,v1,2); worst=max(worst,(chain(U,V,Gs)/rhs).item())
    print('g=%g random configs: max chain/RHS = %.4f'%(g,worst),flush=True)
