import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentGS')
import torch, collections
from load_pts import middle_and_mins
pts = middle_and_mins()
print(collections.Counter((p[0].split(':')[0], p[1]) for p in pts))
out=[]
for l,n,C in pts:
    if n>5: continue
    U,S,Vh=torch.linalg.svd(C)
    out.append((l,n,(U[:,:2]*S[:2]).contiguous(),Vh[:2].conj().T.contiguous(), (S[2]/S[0]).item()))
torch.save(out, '/home/user/MAJOR/lemma/agentGS/middle_YZ.pt')
