"""Start from Faisal's d=8 certificate, output-filtered to 3x3 by V (3x8) on both sides: exact certified (PPT) 3x3 state, middle D=8."""
import numpy as np, sys
sys.path.insert(0, '/home/user/MAJOR/lemma/verifier')
import make_faisal_d8 as MF
import xlib as X
def build(VA, VB):
    D = 8
    JL = MF.choi_by_definition(MF.L_map).astype(float); JM = MF.choi_by_definition(MF.M_map).astype(float)
    Q = MF.build_Q().astype(float) / 40          # (A_in,B_in,A_out,B_out)
    I8 = np.eye(8)
    JLf = np.kron(I8, VA) @ JL @ np.kron(I8, VA).T
    JMf = np.kron(I8, VB) @ JM @ np.kron(I8, VB).T
    T = Q.reshape(8, 8, 8, 8, 8, 8, 8, 8)
    T = np.einsum('xc,yd,abcdefgh,ug,vh->abxyefuv', VA, VB, T, VA, VB, optimize=True)  # filter outputs
    # reorder (A_in,B_in,A_out,B_out) -> (A_in,A_out,B_in,B_out)
    T = T.transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(576, 576)
    return JLf, JMf, T
if __name__ == '__main__':
    rng = np.random.default_rng(0)
    VA = np.eye(8)[:3]; VB = VA
    JL, JM, Q = build(VA, VB)
    J = np.kron(JL, JM)
    U = X.umat(8, 8)
    s = np.trace(U.T @ J @ U); J /= s; Q /= s
    print("resid 2d", np.abs((J - Q) @ U).max())
    print("min J-Q", np.linalg.eigvalsh(J - Q)[0], "min J+Q", np.linalg.eigvalsh(J + Q)[0]*576, "min QG", np.linalg.eigvalsh(X.gamma_in(Q, 8, 8))[0]*576)
    sig = U.T @ J @ U; print("TrF", np.trace(X.F3() @ sig), "lmin", X.lmin_pt(sig)[0])
