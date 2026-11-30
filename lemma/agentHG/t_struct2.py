"""structure of test points: qubit leakage max_i lambda_3(rho_i), pair-flattening tails."""
import sys, itertools, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentHG')
from hglib import *; from load_pts import middle_and_mins
torch.set_num_threads(1)
rows = []
for lab0, n, C0 in middle_and_mins():
  for side, (lab, C) in enumerate([(lab0, C0), ("ADJ" + lab0, C0.conj().T)]):
      if n > 5: continue
      B = frame_of(C); T = B.T.reshape([2] + [3] * n)
      lam3 = []
      for i in range(n):
          M = torch.movedim(T, 1 + i, 0).reshape(3, -1); ev = torch.linalg.eigvalsh(M @ M.conj().T).real / 2
          lam3.append(ev[0].item())
      tails = []
      for (i, j) in itertools.combinations(range(n), 2):
          rest = [k for k in range(n) if k not in (i, j)]
          M = T.permute([1 + i, 1 + j, 0] + [1 + k for k in rest]).reshape(9, -1)
          sv = torch.linalg.svdvals(M) ** 2 / 2
          tails.append((sv[2:].sum().item(), sv[6:].sum().item()))   # weight beyond rank 2 / beyond rank 6
      rows.append((lab, n, max(lam3), min(t[0] for t in tails), min(t[1] for t in tails)))
      print(f"{lab[:52]:52s} n={n} qubit-leak max_i lam3={max(lam3):.2e}  min_pair tail>2={rows[-1][3]:.2e} tail>6={rows[-1][4]:.2e}", flush=True)
torch.save(rows, 't_struct2.pt')
