import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
sys.argv = ['advP.py', 'ratio', '3', '0', '0']
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'advP.py')).read().split('st = {')[0])
from vplane import Vplane_x
from slib import sigma
rng = np.random.default_rng(1)
P = np.load('starA_counter.npy'); P = P/np.linalg.norm(P)
y = rng.standard_normal(3)
print(VA(torch.tensor(P), torch.tensor(y)).item(), Vplane_x(sigma(P), y, rng))
