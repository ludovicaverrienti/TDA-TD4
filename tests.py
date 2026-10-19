from time import time
from Code_Tda import *

F = read_filtration("triangle")
barcode_pipeline("triangle_bc", F)

## 7
dir = "filtrations/"
deb = 0
res = 0

# May take a lot of time
for X in "ABCD":
    deb = time()
    fn = f"filtration_{X}.txt"
    F = read_filtration(dir+fn)
    barcode_pipeline("bc_" + fn, F)
    res = time() - deb
    print(f"It took {res}s to compute the filtration and barcode of {fn}")
    
## On my (very low) machine :
# A : 5m19s 
# B : 16s
# C : 47s
# D : 25m51s

# On Diane’s machine :
# A : 195 s = 3m15s
# B : 9s
# C : 23s
# D : 892s = 14m52