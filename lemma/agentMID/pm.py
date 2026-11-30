import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
torch.set_num_threads(4)
for n in (3,4,5,6):
    C=torch.load(L+'agentPROBE/t1_n%d_s0.4.pt'%n,weights_only=False)['q']
    nr=torch.sum(abs(C)**2); v=(q(C,n,.4)/nr).item(); mu=0.2*0.6**(n-1)
    print('n=%d q/|C|^2=%.8f mu_n=%.8f slack=%.1e dist2_M=%.2e'%(n,v,mu,v-mu,dist2_M(C,n,starts=3)),flush=True)
