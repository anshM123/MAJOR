#!/bin/bash
# K1-chain (anchored site + spectator, Y/Z split) and AH_tw on the anchored/K1 classes
cd "$(dirname "$0")"
timeout 1500 python3 -I oadv.py 3 3 2/3 K1Yz 3 2 250 0.05 K1
timeout 2400 python3 -I oadv.py 5 2 2/3 K1Yz 3 2 200 0.05 K1
timeout 1500 python3 -I oadv.py 4 2 0.7 K1Yz 3 3 250 0.05 K1
timeout 1500 python3 -I oadv.py 4 2 0.75 K1Yz 3 3 250 0.05 K1
