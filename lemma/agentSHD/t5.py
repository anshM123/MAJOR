import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from lp1 import mats
import itertools
n = 4; d = 2
torch.manual_seed(0)
V = torch.randn(16, 2, dtype=CT); C = V @ V.conj().T; C = C / torch.trace(C).real
Pa = [torch.eye(2, dtype=CT), torch.tensor([[0, 1], [1, 0]], dtype=CT), torch.tensor([[0, -1j], [1j, 0]], dtype=CT), torch.tensor([[1, 0], [0, -1]], dtype=CT)]
A = np.zeros(n + 1); B = np.zeros(n + 1)
for idx in itertools.product(range(4), repeat=n):
    P = Pa[idx[0]]
    for i in idx[1:]: P = torch.kron(P, Pa[i])
    w = sum(1 for i in idx if i)
    A[w] += abs(torch.trace(P @ C).item()) ** 2; B[w] += torch.trace(P @ C @ P @ C).real.item()
MP, MB, MG = mats(n)
Pk = agg(walsh(purity_profile(V / torch.trace(V @ V.conj().T).real.sqrt(), n, d), n), n).numpy()
print('P direct', Pk.round(6)); print('P from A', (MP @ A).round(6)); print('B direct', B.round(6)); print('B from A', (MB @ A).round(6))
