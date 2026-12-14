"""Exact local-to-global test for the one-output loss in the HSS screen.
Small test sizes use a single field block per small prime.
Only the Python standard library is required.
"""
from itertools import combinations, product
from math import gcd, prod, comb


def primes(b):
    return [p for p in range(2,b+1) if all(p%d for d in range(2,p))]


def det(A):
    # Only small square matrices in this test.
    if len(A) == 1:
        return A[0][0]
    return sum((-1)**k*x*det([r[:k]+r[k+1:] for r in A[1:]])
               for k,x in enumerate(A[0]) if x)


def rem(c, f, p):
    c = list(c)
    while len(c) >= len(f):
        for k,x in enumerate(f):
            c[-len(f)+k] = (c[-len(f)+k]-x*c[-1])%p
        c.pop()
    return c


def irr(p,j):
    divisors = [r+(1,) for d in range(1,j//2+1)
                for r in product(range(p),repeat=d)]
    for coeff in product(range(p),repeat=j):
        f = coeff+(1,)
        if all(any(rem(f,g,p)) for g in divisors):
            return f
    raise AssertionError("irreducible polynomial missing")


def mult(i,p,j,f):
    v = [(i//p**k)%p for k in range(j)]
    cols = [rem([0]*k+v,f,p) for k in range(j)]
    return list(map(list,zip(*cols)))


def diff(A,B):
    return [[x-y for x,y in zip(a,b)] for a,b in zip(A,B)]


def adddiag(A,t,x):
    return [[v+((k+1)*t+x)*(k==l) for l,v in enumerate(row)]
            for k,row in enumerate(A)]


def cyclic(A):
    n = len(A)
    rows = [[1]*n]
    for _ in range(n-1):
        rows.append([sum(a*b for a,b in zip(rows[-1],col)) for col in zip(*A)])
    return det(rows)


def peel(a,b):
    # Split a into its largest factor coprime to b and its complement.
    v = a
    while (d := gcd(v,b)) > 1:
        v //= d
    return v,a//v


def decoder_test(M,s,j):
    # Eliminate M_0 from the middle rows. This makes the two distinguished
    # blocks and one normalized column from H_1 an explicit integral basis.
    m = s*j
    eps = [[int(i==k) for k in range(j)] for i in range(j)]
    cols = [eps[k] + [A[r][k]-M[0][r][k] for r in range(j)] + [i]
            for i,A in enumerate(M) for k in range(j)]
    cols += [[0]*j+eps[k]+[0] for k in range(j)]
    last = cols[j][:-1]
    pivots = list(range(j))+list(range(m-j,m))+[j]
    G = []
    for a,col in enumerate(cols):
        if a in pivots:
            continue
        row = [0]*m
        row[a] = 1
        for b in range(2*j):
            row[pivots[b]] = col[-1]*last[b]-col[b]
        row[j] = -col[-1]
        G.append(row)
    assert len(G)==(s-2)*j-1
    assert all(sum(x*y for x,y in zip(row,h))==0 for row in G for h in zip(*cols))
    # Supplemental finite-field survivor checks, distinct from the all-prime gcd test.
    for i,h in combinations(range(s),2):
        for p in (2,3,5,7,101):
            basis = {}
            for row in G:
                v = [x%p for a,x in enumerate(row) if a//j not in (i,h)]
                for k in range(len(v)):
                    if not v[k]:
                        continue
                    if k in basis:
                        v = [(x-v[k]*y)%p for x,y in zip(v,basis[k])]
                    else:
                        basis[k] = [x*pow(v[k],-1,p)%p for x in v]
                        break
            assert len(basis)==len(G)


def check(s):
    n = s-1
    j = (n-1).bit_length()
    pairs = list(combinations(range(n),2))
    B = j*len(pairs)
    S = primes(B)
    P = prod(S)
    R = [[[0]*j for _ in range(j)] for _ in range(n)]
    for p in S:
        f = irr(p,j) if p < n else None
        w = (P//p) * pow(P//p,-1,p)
        for i,A in enumerate(R):
            T = mult(i,p,j,f) if p<n else adddiag([[0]*j for _ in range(j)],0,i)
            for k,l in product(range(j),repeat=2):
                A[k][l] = (A[k][l]+w*T[k][l]) % P
    for t in range(1+len(pairs)*comb(j,2)):
        C = [adddiag(A,i*P*t,0) for i,A in enumerate(R)]
        K = abs(prod(cyclic(diff(C[i],C[h])) for i,h in pairs))
        if K:
            break
    assert K
    K,_ = peel(K,P)
    initial = K
    x,modulus = 0,1
    choices = []
    for b in range(B+1):
        if K==1:
            break
        F = prod(det(adddiag(diff(C[i],C[h]),0,(i-h)*P*b)) for i,h in pairs)
        good,K = peel(K,F)
        if good>1:
            choices.append(b)
            x += ((b-x)*pow(modulus,-1,good)%good)*modulus
            modulus *= good
    assert K == 1 and modulus == initial
    M = [adddiag(A,0,i*P*x) for i,A in enumerate(C)]
    unit_top = 0
    for i,h in pairs:
        V = diff(M[i],M[h])+[[i-h]*j]
        minors = [det(V[:l]+V[l+1:]) for l in range(j+1)]
        assert gcd(*minors)==1
        unit_top += (abs(minors[-1])==1)
    decoder_test(M,s,j)
    print("s",s,"j",j,"outputs",(s-2)*j-1,"t",t,"CRT choices",choices,
          "finite pairs",len(pairs),"unit top minors",unit_top)


if __name__ == "__main__":
    for s in (4,5,6,7,8,10):
        check(s)
