"""max over product x of ||P_range x||^2 (1 = plane contains a product vector => proved product-ray class); also co-range."""
import sys, torch; sys.path.insert(0, '/home/user/MAJOR/lemma/agentHG')
from hglib import *; from load_pts import middle_and_mins
torch.set_num_threads(1)
exec(open('t_ref.py').read().split('class Ref')[0].split('def best_product(')[1].join(['def best_product(', '']) if False else '')
src = open('t_ref.py').read(); a = src.index('def best_product('); b = src.index('class Ref')
exec(src[a:b])
res = []
for lab, n, C in middle_and_mins():
    if n > 5: continue
    g = torch.Generator().manual_seed(3); out = []
    for M in (C, C.conj().T):
        B = frame_of(M); ov, xs = best_product_in_plane(B, n, g, starts=10); out.append(1 - ov ** 2)
    m = lmin(Gmat(frame_of(C), n)).item()
    res.append((lab, n, m, out[0], out[1]))
    print(f"{lab[:52]:52s} n={n} m={m:.4f}  1-max|Px|^2: range {out[0]:.2e}  corange {out[1]:.2e}", flush=True)
torch.save(res, 't_prodov.pt')
