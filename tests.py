from top_persistence import *

F = read_filtration("triangle")
barcode_pipeline("triangle_bc", F)

## 7
# May take a lot of time
for X in "ABCD":
    dir = "filtrations/"
    fn = f"filtration_{X}.txt"
    F = read_filtration(dir+fn)
    barcode_pipeline("bc_" + fn, F)
    
## On my (very low) machine :
# A : 5m19s 
# B : 16s
# C : 47s
# D : 25m51s