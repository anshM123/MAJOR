import torch, itertools, numpy as np, sys
sys.argv = ['x','3','3','1','1','exact']
src = open('slice_cs.py').read().split('best = 1e9')[0]
exec(src)
p = [torch.randn(D, 2, generator=g).requires_grad_() for _ in range(4)] + [torch.rand(1, generator=g).mul(1.5).requires_grad_()]
x = torch.linalg.qr(torch.complex(p[0], p[1]))[0]; print(x.shape, (x.conj().T@x).abs())
