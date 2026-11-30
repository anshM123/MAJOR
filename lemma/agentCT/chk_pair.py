import torch, numpy as np
from ctlib import *
from geo_pair import build, tail
for m,e in [(1,0.3),(2,0.4)]:
    U,V=build(m,e); n=2*m
    print(m,e,np.round(click_law(U,V,n),6), np.round(tail(m,e,0)[1],6))
