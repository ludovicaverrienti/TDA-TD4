from math import inf

class simplex:
    dim: int
    val: float
    vert: set[int]

    def __init__(self, d=-1, v=0., vert=set()):
        self.dim, self.val, self.vert = d, v, set(vert)

    def __repr__(self):
        return f"S({self.dim}, {self.val})"

class Filtration:
    faces: list[simplex]
    vtof: dict[frozenset[int], int]

    def __init__(self, faces=[]):
        self.faces = faces
        self.compute_vtof()

    def compute_vtof(self):
        self.vtof = {frozenset(s.vert):i for i,s in enumerate(self.faces)}

    def sort(self):
        n = len(self.faces)
        self.faces.sort(key=lambda s: s.val)
        self.compute_vtof()

    def __len__(self):
        return len(self.faces)
    # for f in self
    def __iter__(self):
        yield from self.faces
    # self[v]
    def __getitem__(self, v):
        return self.vtof[frozenset(v)]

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
    vals: list[list]
    shape: tuple[int,int]

    def __init__(self, n, m=None):
        if m is None: m=n
        self.shape = n,m
        self.vals = [[0 for _ in range(m)] for _ in range(n)]

    def last_index_row(self,r):
        n = self.shape[1]
        for i in range(n-1,-1,-1):
            if self.vals[r][i] != 0:
                return i
        return None
    def is_zero_row(self,r):
        return all(self.vals[r][i] == 0 for i in range(self.shape[1]))
    def add_row(self,r,r2):
        for i in range(self.shape[1]):
            a = self.vals[r][i] 
            b = self.vals[r2][i]
            self.vals[r][i] = (a+b)%2

    # self[i,j] = value
    def __setitem__(self, key, value):
        i,j = key
        self.vals[i][j] = value
    # self[i,j]
    def __getitem__(self, key):
        i,j = key
        return self.vals[key]


def boundary(F: Filtration):
    n = len(F)
    M = matrix(n)
    for i,s in enumerate(F):
        if s.dim == 0:
            continue
        for v in s.vert:
            edge = s.vert.difference([v])
            i_edge = F[edge]
            M[(i,i_edge)] = 1
    return M

## 2
def reduction(M):
    n = len(M.vals)
    seen = [-1 for _ in range(n)]
    for r in range(n):
        c = M.last_index_row(r)
        while not M.is_zero_row(r) and seen[c] != -1:
            r2 = seen[c]
            M.add_row(r,r2)
            c = M.last_index_row(r)

        if not M.is_zero_row(r):
            seen[c] = r

## 4
def compute_barcodes(F: Filtration, R: matrix):
    n = len(F)
    killer = [None for r in range(n)]
    for r in range(n):
        idx_killed = R.last_index_row(r)
        if idx_killed is not None:
            killer[idx_killed] = r
    barcodes = []
    for i,s in enumerate(F):
        idx_killer = killer[i]
        dim = s.dim
        val_start = s.val
        val_end = F.faces[idx_killer].val if idx_killer is not None else inf
        barcodes.append((dim, val_start, val_end))

    return barcodes

def output_barcodes(fn, F, R):
    barcodes = compute_barcodes(F,R)
    with open(fn, "w") as f:
        for d, s, e in barcodes:
            f.write(f"{d} {s} {e}\n")


        

