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
        return Filtration(f+n for f in self.faces) 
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
    vtof = F.compute_vtof()
    for i,s in enumerate(F):
        if s.dim == 0:
            continue
        vert = frozenset(s.vert)
        for v in s.vert:
            edge = vert.difference([v])
            i_edge = vtof[edge]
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
    barcodes = []
    for r in range(n-1,-1,-1):
        s = F.faces[r]
        idx_killed = R.last_index_row(r)
        # New element in Ker
        if idx_killed is None:
            idx_killer = killer[r]
            val_end = F.faces[idx_killer].val if idx_killer is not None else inf
            barcodes.append((s.dim, s.val, val_end))
        # New dimension in Im, killing the pivot
        else:
            killer[idx_killed] = r
    return list(reversed(barcodes))

def output_barcodes(fn, F, R):
    barcodes = compute_barcodes(F,R)
    with open(fn, "w") as f:
        for d, s, e in barcodes:
            f.write(f"{d} {s} {e}\n")


def barcode_pipeline(fn, F):
    M = boundary(F)
    reduction(M)
    output_barcodes(fn, F, M)
