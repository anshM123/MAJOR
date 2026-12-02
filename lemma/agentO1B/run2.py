import sys; sys.path.insert(0,'.')
import blib as B
m=int(sys.argv[1]); t=eval(sys.argv[2]); which=sys.argv[3]; c=float(sys.argv[4]); mode=sys.argv[5] if len(sys.argv)>5 else 'real'
f=B.make_Y1(c) if which=='Y1' else B.make_Yr(c)
g,nm,top,vs,tm=B.adv(f,m,2,t,mode,nrand=3,maxiter=300)
print(f'{which} c={c} {mode} m={m} t={t:.4f}: max gap {g:+.3e} from {nm}; top {[(a,float("%.3g"%b)) for a,b in top]} {tm:.0f}s',flush=True)
