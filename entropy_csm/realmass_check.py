#!/usr/bin/env python3
"""F-theorem along BBP's real-mass chain  T_M[N_c,N_f] -> OS[N_c,N_f-1] (W=V_-) -> T_0[N_c,N_f-2]
(BBP 1703.08460 sec. 4 end and sec. 7).  Incremental output to realmass_check_output.txt.
Usage: python3 realmass_check.py Nc Nf [Nf ...]"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scan_monopole import FZ, T0, onesided, Fch

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "realmass_check_output.txt")
if not os.path.exists(OUT):
    with open(OUT, "w") as f:
        f.write("Nc Nf | F(T_M) | F(OS,Nf-1) R_Q eta R[V+-] | F(T0,Nf-2)@1/2 F(T0,Nf-2)max R* | "
                "T_M>OS  OS>T0  T_M>T0 | ratio7/8test\n")
done = set()
for l in open(OUT):
    p = l.split()
    if len(p) > 2 and p[0].isdigit():
        done.add((int(p[0]), int(p[1])))

Nc = int(sys.argv[1])
for Nf in [int(a) for a in sys.argv[2:]]:
    if (Nc, Nf) in done:
        continue
    RQ = 1 - (Nc + 1) / Nf
    if Nf == Nc + 2:
        FTM = 9 * Fch(2 / 3) if Nc == 1 else Nf * Nf * Fch(0.5)
    else:
        FTM = FZ(Nc, Nf, RQ, h=0.01)[0]
        if 2 * RQ < 0.5:
            FTM += Nf * Nf * (Fch(0.5) - Fch(2 * RQ))
    os_ = onesided(Nc, Nf - 1)
    if os_ is None:
        FOS, DOS, eta, RVm = np.nan, np.nan, np.nan, np.nan
    else:
        DOS, eta, RVm, FOS, CT, edge = os_
    F0half = FZ(Nc, Nf - 2, 0.5, h=0.01)[0] if (Nf - 2) * 0.5 > Nc - 1 else np.nan
    D0, F0max, RV0, flags = T0(Nc, Nf - 2)
    line = (f"{Nc} {Nf} | {FTM:.5f} | {FOS:.5f} {DOS:.4f} {eta:.4f} 2/{RVm:.3f} | {F0half:.5f} {F0max:.5f} {D0:.4f} "
            f"{','.join(flags)} | {FTM > FOS} {FOS > F0max} {FTM > F0max}")
    print(line, flush=True)
    with open(OUT, "a") as f:
        f.write(line + "\n")
