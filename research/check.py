"""Finite checks for PACKING.md. Run with Python 3 and sympy 1.14, assertions on."""
import itertools as it
import math
import random
from collections import Counter
from sympy import Matrix, eye, zeros, gcdex
from sympy.polys.matrices import DomainMatrix

if not __debug__:
    raise RuntimeError("Run without -O")
# Coefficients in ascending order. Omit the monic leading term.
F = [1, 12, 10, -1]
N, H = 16, len(F)
S = math.prod([17, 23, 29, 37, 41, 43, 47, 59, 67, 73])
Z = [[0,0,0,0], [4,0,-2,0], [2,-1,2,-2], [6,3,2,-2],
     [4,0,-1,-2], [8,0,3,0], [8,3,-1,0], [10,-1,1,0],
     [6,2,0,3], [10,-2,2,3], [12,1,0,-1], [10,3,0,-1],
     [12,0,-1,3], [0,14,7,-3], [34,-17,3,15], [30,-5,-11,-9]]
A = [[S*x + (i if j==0 else 0) for j,x in enumerate(z)] for i,z in enumerate(Z)]

def mult(a, f=F):
    h = len(f)
    T = zeros(h)
    for j in range(h-1):
        T[j+1,j] = 1
    T[:,h-1] = -Matrix(f)
    return sum((c*T**i for i,c in enumerate(a)), zeros(h))

points = list(map(mult,A))
def eval_matrix(ids, r):
    return Matrix.vstack(*(Matrix.hstack(*(points[i]**j for j in range(r)))
                           for i in ids))[:,:-1]

def minors(B):
    return [int(B.minor_submatrix(i,j).det()) for i in range(B.rows)
            for j in range(B.cols)]

def certify():
    bad = mult([2,1,1], [1,1,0])
    assert bad * Matrix([-1,1,0]) == Matrix([-3,0,0])
    assert math.gcd(*minors(bad)) == 3
    print("Primitive counterexample: det =",bad.det(),"gcd of codimension-one minors = 3")
    norms = []
    prod = 1
    for i,j in it.combinations(range(N),2):
        B = points[i]-points[j]
        d = abs(int(B.det()))
        assert d and math.gcd(d,prod) == 1
        assert math.gcd(*minors(B)) == 1
        prod *= d
        norms.append(d)
    assert len(norms) == 120
    print("Passed",len(norms),"pairs. Nonunit integer determinants:",sum(d>1 for d in norms))
    print("Max point bits:",max(abs(v).bit_length() for a in A for v in a),
          "max norm bits:",max(norms).bit_length())

def left_inverse(E):
    # Signed maximal minors via a single square adjugate.
    m = E.cols
    assert E.rows == m+1
    # Choose a nonsingular square block, using exact rational pivot positions.
    ids = list(E.T.rref()[1])
    assert len(ids) == m
    ids += [j for j in range(m+1) if j not in ids]
    P = eye(m+1)[ids,:]
    B = P*E
    adj, d = DomainMatrix.from_Matrix(B[:m,:]).adj_det()
    adj, d = adj.to_Matrix(), int(d)
    row = (-B[m:,:]*adj).row_join(Matrix([[d]]))
    assert row*B == zeros(1,m)
    u = zeros(m+1,1)
    g = 0
    for i,v in enumerate(row):
        if v == 0:
            continue
        a,b,g = gcdex(g,v)
        u *= a
        u[i] += b
        if g == 1:
            break
    assert (row*u)[0] == 1
    # Project onto the column lattice, then invert the square block.
    L = (adj * (eye(m+1)-u*row)[:m,:] * P) / d
    assert all(v.is_Integer for v in L)
    assert L*E == eye(m)
    return L

def privacy(ids,r):
    # Polynomial identity E_secret = E_mask * W over Z.
    # Compute Y^j modulo the product of the selected linear factors.
    t = len(ids)
    c = [eye(H)]
    for i in ids:
        nxt = [zeros(H) for _ in range(len(c)+1)]
        for j,a in enumerate(c):
            nxt[j] -= points[i]*a
            nxt[j+1] += a
        c = nxt
    R = [-a for a in c[:-1]]
    blocks = []
    for j in range(t,r):
        blocks.append(Matrix.vstack(*R))
        R = [(R[i-1] if i else zeros(H))-c[i]*R[-1] for i in range(t)]
    W = Matrix.hstack(*blocks)[:,:-1]
    E = eval_matrix(ids,r)
    assert E[:,:H*t]*W == E[:,H*t:]

def hss():
    # Four servers over Z/12, t=1, d=2. Seven independent products.
    rng = random.Random(1701)
    q = 12
    G = eval_matrix(range(4),2).T
    right = {I:left_inverse(eval_matrix(I,2)).T for I in it.combinations(range(4),2)}
    for _ in range(10):
        a,b = [Matrix(7,4,[rng.randrange(q) for _ in range(28)]) for _ in range(2)]
        y = zeros(4*H,1)
        for i,j in it.product(range(4),repeat=2):
            # Piece i is hidden only from server i. Assign this monomial
            # to the first two servers that see both pieces.
            I = tuple(k for k in range(4) if k not in (i,j))[:2]
            v = right[I]*a[:,i].multiply_elementwise(b[:,j])
            for u,k in enumerate(I):
                y[k*H:(k+1)*H,:] += v[u*H:(u+1)*H,:]
        check = (a*Matrix.ones(4,1)).multiply_elementwise(b*Matrix.ones(4,1))
        assert all(z%q == 0 for z in (G*y-check))
    print("Z/12 HSS: 10 batches x 7 products, 4 servers x 4 downloads")

def main():
    certify()
    for pair in it.combinations(range(N),2):
        left_inverse(eval_matrix(pair,2))
    print("120 direct integer left inverses at r=2")
    for r in (3,4,6):
        left_inverse(eval_matrix(range(r),r))
        left_inverse(eval_matrix(range(N-r,N),r))
    print("Two direct integer left inverses per r in {3,4,6}")
    for pair in it.combinations(range(N),2):
        privacy(pair,4)
    print("120 exact mask-translation identities at t=2, r=4")
    # Direct distribution check for one pair, two secrets, and all 256 masks.
    E = eval_matrix([1,7],4)
    def hist(x):
        return Counter(tuple(int(v)%2 for v in E*Matrix(list(u)+x))
                       for u in it.product(range(2),repeat=8))
    assert hist([0]*7) == hist([1]*7)
    print("Z/2 view histograms agree for the two tested secrets")
    hss()

if __name__ == "__main__":
    main()
