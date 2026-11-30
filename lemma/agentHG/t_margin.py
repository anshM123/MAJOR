import sys, torch; sys.path.insert(0, '/home/user/MAJOR/lemma/agentHG')
from hglib import *; from load_pts import middle_and_mins; from plib import q
torch.set_num_threads(4)
pts = middle_and_mins(); res = []
for lab, n, C in pts:
    B = frame_of(C); G = Gmat(B, n); ev = torch.linalg.eigvalsh(G)
    qc = (q(C, n, .4) / torch.sum(abs(C) ** 2)).item()
    res.append((lab, n, ev[0].item(), ev[-1].item(), qc, theoremG_slack(B, n) if n <= 5 else float('nan')))
    print(f'{lab:60s} n={n} m(P)=lmin G={ev[0].item():.5f} lmax={ev[-1].item():.3f} q(C)/|C|^2={qc:.4f} mu_n={0.2*0.6**(n-1):.5f} (13/15)^n={(13/15)**n:.4f} thmG(block)={res[-1][-1]:.3f}', flush=True)
torch.save(res, 't_margin.pt')
print('count', len(res))
