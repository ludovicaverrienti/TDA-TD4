from math import inf

class simplex:
    dim: int
    val: float
    vert: set[int]

    def __init__(self, d=-1, v=0., vert=set()):
        self.dim, self.val, self.vert = d, v, set(vert)

    def __repr__(self):
        return f"S({self.dim}, {self.val}, {self.vert})"
    def __add__(self, n):
        return simplex(self.dim, self.val, set(v+n for v in self.vert))

class Filtration:
    faces: list[simplex]

    def __init__(self, faces=[]):
        self.faces = faces

    def compute_vtof(self):
        vtof = {frozenset(s.vert):i for i,s in enumerate(self.faces)}
        return vtof

    def sort(self):
        n = len(self.faces)
        self.faces.sort(key=lambda s: (s.val,s.dim))

    def __len__(self):
        return len(self.faces)
    # for f in self
    def __iter__(self):
        yield from self.faces
    # Concatenate 2 filtrations (consider they have distinct vertices [0,self.nv_vert()-1])
    def nb_vert(self):
        return sum(1 for f in self.faces if f.dim == 0)
    def relabel(self, n):
        return Filtration([f+n for f in self.faces]) 
    def __add__(self, other):
        if type(other) is int:
            return self.relabel(other)
        elif type(other) is Filtration:
            res = other + self.nb_vert()
            res.faces += self.faces
            res.sort()
            return res

def read_filtration(fn):
    K = []
    with open(fn) as f:
        for l in f.readlines():
            els = l.split()
            val = float(els[0])
            d = int(els[1])
            vert = map(int, els[2:])
            s = simplex(d,val,vert)
            if d != -1:
                K.append(s)
    F = Filtration(K)
    F.sort()
    return F


## 1
# Can be replaced with sparse matrix implementation
class matrix:
    #vals: list[list]
    shape: tuple[int,int]
    

    def __init__(self, n, m=None):
        if m is None: m=n
        self.shape = n,m
        #self.vals = [[0 for _ in range(m)] for _ in range(n)]
        #array in which each position represents the row and 
        #inside has the ordered indexes of column non zero
        self.rows = [[] for _ in range(n)]

    def last_index_row(self,r):
        #if the row is empty None, 
        #else last element, since it is already ordered
        if len(self.rows[r]) == 0:
            return None
        else: 
            return self.rows[r][-1]
    
    def add_row(self,r,r2):
        i=0
        j=0   
        x = self.rows[r] 
        y = self.rows[r2]
        a = len(x)
        b = len(y)
        aus =[]
        #new sparse row, if an index is in r2 and r then
        #that index disappear in the new one (im module 2)
        #whereas if an index was just in one of them it appears
        #in the sum. Then i insert also the elements i did not visit
        #beacuse r2 and r can have different lengths
        while i<a and  j<b:
            if x[i]<y[j]:
                aus.append(x[i])
                i+=1
            elif x[i]>y[j]:
                aus.append(y[j])
                j+=1
            else: 
                j+=1
                i+=1
        aus.extend(x[i:])
        aus.extend(y[j:])
        self.rows[r] = aus

def boundary(F: Filtration):
    n = len(F)
    M = matrix(n)
    vtof = F.compute_vtof()
    for i,s in enumerate(F):
        if s.dim == 0:
            continue
        vert = frozenset(s.vert)
        #create an empty list for a row of my
        #sparse matrix, the idea is that i put inside the 
        #new r-row the index corresponding the edge of the r-simplex
        nr = []
        for v in s.vert:
            edge = vert.difference([v])
            i_edge = vtof[edge]
            nr.append(i_edge)
        nr.sort()
        M.rows[i]=nr
    return M

## 2
def reduction(M):
    n = M.shape[0]
    seen = [-1 for _ in range(n)]
    low = [None] * n
    for r in range(n):
        c = M.last_index_row(r)
        while c is not None and seen[c] != -1:
            r2 = seen[c]
            M.add_row(r,r2)
            c = M.last_index_row(r)
        if c is not None:
            seen[c] = r
        low[r] = c
    return low, seen


def compute_barcodes(F: Filtration, low, seen):
    barcodes = []
    for r, s in enumerate(F):
        if low[r] is not None:
            continue
        end = F.faces[seen[r]].val if seen[r] != -1 else inf
        barcodes.append((s.dim, s.val, end))
    return barcodes


def output_barcodes(fn, F, low, seen):
    with open(fn, "w") as f:
        for d, b, e in compute_barcodes(F, low, seen):
            f.write(f"{d} {b} {e}\n")


def barcode_pipeline(fn, F):
    M = boundary(F)
    low, seen = reduction(M)
    output_barcodes(fn, F, low, seen)