import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adv import *
import lib
F1t = torch.tensor(lib.FS[1], dtype=CT); F2t = torch.tensor(lib.FS[2], dtype=CT); I = torch.eye(64, dtype=CT)
LB = I - F1t @ F2t
L0 = LST[(0,)]
A_np = None
def mk(Q):
    def extra(U, V, P):
        A = AUV(U, V); PB = A.conj().T @ (Q @ LB) @ A
        return -gtorch(PB)
    def ex(U, V, P):
        A = lib.AUV(U, V); PB = A.conj().T @ (Q.numpy() @ LB.numpy()) @ A
        return -lib.g(PB)
    return extra, ex
# merge inequality, Q = I: g(P_1)+g(P_2)+g(P_12) - g(P_B) >= 0 ?
ext, ex = mk(I)
v, x = run({(1,): 1.0, (2,): 1.0, (1,2): 1.0}, starts=6, seed=2, extra=ext, exact_extra=ex)
print('merge Q=I min', v, flush=True)
ext, ex = mk(L0)
v, x = run({(0,1): 1.0, (0,2): 1.0, (0,1,2): 1.0}, starts=6, seed=3, extra=ext, exact_extra=ex)
print('merge Q=L0 min', v, flush=True)
# CGSL2 at (2,4): g(P_e)+g(P_0)+g(P_B)+g(P_0B)
def ext2(U,V,P):
    A = AUV(U, V); return gtorch(A.conj().T @ LB @ A) + gtorch(A.conj().T @ (L0@LB) @ A)
def ex2(U,V,P):
    A = lib.AUV(U, V); return lib.g(A.conj().T @ LB.numpy() @ A) + lib.g(A.conj().T @ (L0@LB).numpy() @ A)
v, x = run({(): 1.0, (0,): 1.0}, starts=6, seed=4, extra=ext2, exact_extra=ex2)
print('CGSL2(2,4) merged min', v, flush=True)
