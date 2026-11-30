"""Product POVM on a doubled qutrit site refining {P_Omega, Q = I - P_Omega} (P_Omega = |Omega><Omega|/3):
Lambda_0 = P_Omega,  Lambda_{(b,k,l)} = (1/3) |e_bk><e_bk| (x) conj(|e_bl><e_bl|), k != l, over the 4 qutrit MUBs.
(Check: these 24 product projectors sum to Q.)"""
import numpy as np
w = np.exp(2j * np.pi / 3)
def mubs():
    B = [np.eye(3)]
    for c in range(3):
        M = np.array([[w ** (j * k + c * j * j) for k in range(3)] for j in range(3)]) / np.sqrt(3)
        B.append(M)
    return B
B = mubs()
Om = np.eye(3).reshape(9) ; POm = np.outer(Om, Om) / 3
ELEM = []
for b in range(4):
    for k in range(3):
        for l in range(3):
            if k != l:
                u = B[b][:, k]; v = B[b][:, l]
                ELEM.append((b, k, l, 1 / 3))
if __name__ == '__main__':
    S = sum(np.kron(np.outer(B[b][:, k], B[b][:, k].conj()), np.outer(B[b][:, l], B[b][:, l].conj()).conj())
            for (b, k, l, _) in ELEM) / 3
    print('sum of product elements = I - P_Omega:', np.allclose(S, np.eye(9) - POm))
