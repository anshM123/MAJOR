"""torch helpers in the magic basis."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from lin import magic, subsets, sector_idx
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
class Mag:
    def __init__(self, n):
        self.n = n; self.D = 2**n
        self.Mg = torch.tensor(magic(n))
        self.idx = {S: torch.tensor(sector_idx(S, n)) for S in subsets(n)}
    def T_from_p(self, p):
        D = self.D; m = D**4
        Y = torch.complex(p[:m], p[m:]).reshape(D,D,D,D)
        Y = Y - Y.permute(1,0,2,3); Y = Y - Y.permute(0,1,3,2)
        Psi = Y.permute(0,2,1,3).reshape(D*D, D*D)/4
        return self.Mg.T @ Psi @ self.Mg
    def projT(self, T):
        """project a magic-basis symmetric matrix onto V"""
        D = self.D; Psi = self.Mg.conj() @ T @ self.Mg.conj().T
        Y = Psi.reshape(D,D,D,D).permute(0,2,1,3)
        Y = (Y - Y.permute(1,0,2,3))/2; Y = (Y - Y.permute(0,1,3,2))/2
        Psi = Y.permute(0,2,1,3).reshape(D*D, D*D); return self.Mg.T @ Psi @ self.Mg
    def F(self, T, detail=False):
        tot = 0; out = {}
        for S, I in self.idx.items():
            sv = torch.linalg.svdvals(T[I][:, I]); v = 2**len(S)*(sv.sum()-2*sv[0]); out[S] = v; tot = tot + v
        return (tot, out) if detail else tot
