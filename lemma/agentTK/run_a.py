import numpy as np, sys
from thick8 import family
from examples import run
n=8
for sg in [(1,1,1,1),(1,-1,1,-1)]:
    z,b,a,v=family(n,sg)
    run(z,b,a,v,n,f"fully thick n=8 signs {sg}")
