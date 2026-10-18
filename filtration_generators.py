from Code_Tda import *
from collections.abc import Iterable
from typing import Any

def output_filtration(fn, F):
    with open("filtrations/" + fn, "w") as f:
        for s in F:
            f.write(f"{s.val} {s.dim} {" ".join(map(str,s.vert))}\n")

# Allows to build simplicial complexes (by adding sets of verticies) and to turn them in filtrations
class Builder:
    faces: set[frozenset[int]]

    def __init__(self, faces=[]):
        self.faces = set(map(frozenset, faces))
    def __len__(self):
        return len(self.faces)
    def __iter__(self):
        yield from self.faces
    def __repr__(self):
        return sorted(self.faces, key=len).__repr__()
    def nb_vert(self):
        return sum(1 for f in self.faces if len(f) == 0)
    def relabel(self, n):
        return Builder(set(v+n for v in f) for f in self.faces) 
    def __add__(self, other) -> Any:
        if type(other) is int:
            return self.relabel(other)
        elif type(other) is Filtration:
            return self.to_filtration() + other
        elif type(other) is Builder:
           return Builder(self.faces.union(other.faces)) 
        elif type(other) is frozenset[int] | set[int]:
           return Builder(self.faces.union([other]))
        elif isinstance(other, Iterable): 
           return Builder(self.faces.union(map(frozenset,other))) 
        raise NotImplementedError
    def to_filtration(self):
        n = max(map(max,self.faces))+1
        F = Filtration([simplex(len(f)-1, round( len(f)+max(f)/n, 2 ), set(f)) for f in self.faces])
        F.sort()
        return F
    def save(self, fn):
        output_filtration(fn, self.to_filtration())

def rsimplex(r, dval=0):
    v = r
    if r == 0:
        return Builder([{v}])
    B = rsimplex(r-1)
    B += Builder([{v}] + [f.union([v]) for f in B.faces])
    return B
    
def bound_rsimplex(r):
    B = rsimplex(r)
    B.faces.discard(frozenset(range(r+1)))
    return B

point = rsimplex(0)
segment = rsimplex(1)
triangle2 = rsimplex(2)

# n triangles in a band
# 0 - 2 - ..  n
#  \ / \ ... / \
#   1 -  ..   - n+1
def band(n):
    if n == 0:
        return Builder()
    B = triangle2
    for _ in range(n-1):
        B = triangle2 + (B + 1)
    return B

def triangle(a,b,c):
    return Builder([{a},{b},{c},{a,b},{b,c},{c,a},{a,b,c}])

def gen_moebius():
    B = band(4)
    B += triangle(0,4,5)
    B += triangle(0,1,4)
    return B.to_filtration()

# Build a 2d n-polygon with n+1 vertices:
# 0   : a center vertex 
# 1-n : 1 vertex by corner
def polygon(n):
    assert(n >= 3)
    B = point
    for i in range(1,n+1):
        a,b = i, (i%n)+1
        B += [{a},{0,a},{a,b},{0,a,b}]
    return B

def gen_torus():
    Torus = polygon(6)
    # vertices 1-6 around the hexagon
    for i in range(1,7):
        Torus += triangle(i, (i%6)+1, (i+2)%6+1)
    Torus += triangle(1,3,5)
    Torus += triangle(2,4,6)
    return Torus.to_filtration()

def gen_dball(d):
    return rsimplex(d).to_filtration()

def gen_klein():
    Klein = polygon(7)
    # loop the polygon to a tube with only one transversal segment 3-4
    # (we have 2 sides of the tube : 1-2-3 and 4-5-6)
    Klein += triangle(7,3,4) + triangle(7,1,3) + triangle(7,6,4)
    # bind both sides with one in the reversed order
    # (avoiding using a 3-4 edge since it already exists)
    Klein += triangle(3,5,6) + triangle(1,6,4) + triangle(2,4,5)
    Klein += triangle(4,1,2) + triangle(5,2,3) + triangle(6,3,1)
    return Klein.to_filtration()

## 5
def generate_filtrations():
    output_filtration("moebius", gen_moebius())
    output_filtration("torus", gen_torus())
    for d in range(11):
        output_filtration(f"{d}-ball", gen_dball(d))
    output_filtration("klein", gen_klein())

shapes = ["moebius", "torus", "klein"] + [f"{d}-ball" for d in range(11)]

def generate_barcodes():
    for s in shapes:
        F = read_filtration("filtrations/" + s)
        barcode_pipeline("bc_"+s, F)
    