import numpy as np, time, warnings
warnings.filterwarnings("ignore")
import symdps
t=time.time(); B=symdps.build(3); print("build %.0fs nvar %d"%(time.time()-t,B[9]),flush=True)
t=time.time()
print("maxP1 V1", symdps.solve(3,'maxP1',M=1,built=B)[:2], "%.0fs"%(time.time()-t))
print("minr1/2", symdps.solve(3,'minr',sigma=0.5,built=B)[:2])
print("TFP dist", symdps.solve(3,'dist',target=(np.array([1/7,6/7,0,0]),np.array([17/7,0,4/7,0])),built=B)[:2])
