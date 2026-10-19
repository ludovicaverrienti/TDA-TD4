from math import inf
import os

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
        """Returns a dictionary linking the set of vertices of each face with its index, so we’ll know where each face is located"""
        vtof = {frozenset(s.vert):i for i,s in enumerate(self.faces)}
        return vtof

    def sort(self):
        """Sorts faces of the filtration by time of appearing, then by dimension of the faces"""
        self.faces.sort(key=lambda s: (s.val,s.dim))

    def __len__(self):
        return len(self.faces)
    # for f in self
    def __iter__(self):
        yield from self.faces

    def nb_vert(self):
        return sum(1 for f in self.faces if f.dim == 0)
    def relabel(self, n):
        return Filtration(f+n for f in self.faces)

    def __add__(self, other):
        """Concatenate 2 filtrations (consider they have distinct vertices [0,self.nv_vert()-1])"""
        if type(other) is int:
            # We want to shift our ids of "other" positions
            return self.relabel(other)
        elif type(other) is Filtration:
            # We want to concatenate 2 filtrations
            res = other + self.nb_vert() # Shifting ids of the 2nd filtration to avoid overlapping of vertices ids
            res.faces += self.faces # Adding the 1st filtration
            res.sort()
            return res

def read_filtration(fn):
    """Read a filtration from a file and returns the associated Filtration object"""
    K = []
    with open(fn) as f:
        for l in f.readlines():
            els = l.split()
            val = float(els[0])
            d = int(els[1])
            vert = map(int, els[2:]) # Transform each string into its integer value
            s = simplex(d,val,vert)
            if d != -1: # -1 is the default value, adds s to K only if there is no problem with it (d ≠ -1)
                K.append(s)
    F = Filtration(K)
    F.sort()
    return F


## Question 1 :
class matrix_list:
    vals: list[list]
    shape: tuple[int,int] # Size of the matrix

    def __init__(self, n, m=None):
        """Creates a matrix of size n*m filled with zeroes"""
        if m is None: m=n
        self.shape = n,m
        self.vals = [[0 for _ in range(m)] for _ in range(n)]

    def last_index_row(self,r):
        """Searches the index of the last column in the raw r with a non-zero value"""
        n = self.shape[1]
        for i in range(n-1,-1,-1):
            if self.vals[r][i] != 0:
                return i
        return None
    def is_zero_row(self,r):
        return all(self.vals[r][i] == 0 for i in range(self.shape[1]))
    def add_row(self,r,r2):
        """Addition modulo 2 of two rows given by their indices"""
        for i in range(self.shape[1]):
            a = self.vals[r][i] 
            b = self.vals[r2][i]
            self.vals[r][i] = (a+b)%2


    def __setitem__(self, key, value):
        """Allows the usage of " self[i,j] = value " to modify the value of 1 case of the matrix"""
        i,j = key
        self.vals[i][j] = value

    def __getitem__(self, key):
        """Allows the usage of " self[i,j]" to get the value of a case"""
        i,j = key
        return self.vals[key]

class matrix_sparse:
    rows: list[list]
    shape: tuple[int,int]
    

    def __init__(self, n, m=None):
        """Creates an array of n rows, with no values inside it at start.
        The values c inside a row correspond to the columns where m[r][c] ≠ 0.
        The column array is ordered """
        if m is None: m=n
        self.shape = n,m
        self.rows = [[] for _ in range(n)]

    def last_index_row(self,r):
        """if the row is empty None,
        else last element, since it is already ordered"""
        if len(self.rows[r]) == 0:
            return None
        else: 
            return self.rows[r][-1]
    
    def add_row(self,r,r2):
        """We create a new sparse row aus.
        If a column index is in r2 and r then it disappears in aus because of modulo 2,
        whereas if an index was just in one of them it appears in the sum.
        At the end, I insert also the elements not visited since r2 and r can have different lengths"""
        i=0
        j=0   
        x = self.rows[r] 
        y = self.rows[r2]
        a = len(x)
        b = len(y)
        aus =[]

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
    
    def init_row(self,r,cols):
        self.rows[r] = sorted(cols)

    def __setitem__(self, key, value):
        r,c = key
        i = 0
        l = len(self.rows[r])
        while i < l and self.rows[r][i] < c:
            i += 1
        self.rows[r].insert(i, c)

matrix = matrix_sparse

def boundary(F: Filtration):
    """Creates the boundary matrix of a filtration F"""
    n = len(F)
    M = matrix(n)
    vtof = F.compute_vtof()
    for i,s in enumerate(F): # For each simplex that is not a vertex (dim ≠ 0)
        if s.dim == 0:
            continue
        vert = frozenset(s.vert)
        # Fills the matrix M by linking each simplex s (on a row r) with its faces by adding the corresponding columns
        # This is made by searching the index of the v-th face of s, given by vtof[edge], then adding this index to the row of s

        #create an empty list for a row of my
        #sparse matrix, the idea is that i put inside the 
        #new r-row the index corresponding the edge of the r-simplex
        cols = []
        for v in s.vert:
            edge = vert.difference([v])
            i_edge = vtof[edge]
            cols.append(i_edge)
        M.init_row(i, cols)
    return M

## 2
def reduction(M):
    """Reduces a matrix M using the algorithm seen in class.
    seen records the height of all already found pivots, and at which row it corresponds.
    For each row r, if line is not empty, and another pivot of the same size exists, we add the 2 columns, and reiterates until r is empty, or creates a new pivot.
    seen contains the number of pivots once every line is reduced.
    """
    n = M.shape[0]
    seen = [-1 for _ in range(n)]
    for r in range(n):
        c = M.last_index_row(r)
        while c is not None and seen[c] != -1:
            r2 = seen[c]
            M.add_row(r,r2)
            c = M.last_index_row(r)
        if c is not None:
            seen[c] = r
    return seen


## 4
def compute_barcodes(F: Filtration, M: matrix, seen):
    """Creates a list of barcodes of the Filtration F using matrix M.
    Creates a new barcode when s becomes a face of another simplex S (given by seen[r]).
    Each barcode records the dimension of s, its starting time (s.val) and its ending time (given by the value of S).
    """
    barcodes = []
    for r, s in enumerate(F):
        if M.last_index_row(r) is not None:
            continue
        end = F.faces[seen[r]].val if seen[r] != -1 else inf
        barcodes.append((s.dim, s.val, end))
    return barcodes

def output_barcodes(fn, F, M, seen):
    """Write the barcodes computed inside a file named fn,  located in a directory output automatically created if not existing."""
    #creates directory automatically
    os.makedirs("output", exist_ok=True)
    barcodes = compute_barcodes(F,M,seen)
    with open("output/" + fn, "w") as f:
        for d, s, e in barcodes:
            f.write(f"{d} {s} {e}\n")


def barcode_pipeline(fn, F):
    """Wrapping of output_barcodes(...), eliminating the calculable parameters (M, seen)"""
    M = boundary(F)
    seen = reduction(M)
    output_barcodes(fn, F, M, seen)
