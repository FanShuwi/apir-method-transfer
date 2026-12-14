"""Check masking ranks for a toy common-circuit symmetric PIR wrapper.
No APIR instance generation. All ranks are exact prime-field ranks.
"""
from itertools import product, combinations_with_replacement
from collections import Counter


def rank(rows, p):
    pivots = {}
    for r in rows:
        row = [x % p for x in r]
        for k in range(len(row)):
            if row[k]:
                if k in pivots:
                    row = [(v-row[k]*u) % p for u,v in zip(pivots[k],row)]
                else:
                    inv = pow(row[k], -1, p)
                    pivots[k] = [v*inv % p for v in row]
                    break
    return len(pivots)


def mask(n, m, v, transpose=False, slopes=(1,2)):
    # R[i,j] = sum_s h_s[i+s*j]. Output Rv or -R^T v.
    rows = [[] for _ in range(m if transpose else n)]
    for s in slopes:
        part = [[0]*(n+s*(m-1)) for _ in rows]
        for i,j in product(range(n),range(m)):
            if transpose:
                part[j][i+s*j] -= v[i]
            else:
                part[i][i+s*j] += v[j]
        for row, sub in zip(rows,part):
            row.extend(sub)
    return rows


def tag(q,p):
    g = [x*(x-1) % p for x in q]
    conv = [0]*(2*len(q)-1)
    for i,x in enumerate(q):
        for j,y in enumerate(g):
            conv[i+j] += x*y
    return g+conv


def side(q,p):
    # Valid bit pairs obey x1 XOR x2 = y1 XOR y2 (one toy consistency check).
    # One field-valued pad scalar multiplies the difference of these parities.
    r,x,y = q
    f = [1,x,y]
    first = mask(3,3,f)
    second = mask(3,3,f,transpose=True)
    extra = tag(q,p)
    reject = mask(3,len(extra),extra)
    parity = x+y-2*x*y
    return [[(1-r)*a+r*b for a,b in zip(first[i],second[i])]
            + [(1-2*r)*parity if i == 0 else 0] + reject[i] for i in range(3)]


def check(p):
    counts = Counter()
    Q = list(product(range(p),repeat=3))
    side_rows = {q:side(q,p) for q in Q}
    for x,y in combinations_with_replacement(Q,2):
        rows = side_rows[x]+side_rows[y]
        if x == y:
            kind, want = "identical", 3
        elif max(x+y) > 1:
            kind, want = "nonbit", 6
        elif x[0] == y[0]:
            kind, want = "same_role", 6
        elif x[1]^x[2]^y[1]^y[2]:
            kind, want = "mismatch", 6
        else:
            kind, want = "honest_shape", 5
            decoder = (1,y[1],y[2],1,x[1],x[2])
            assert all(sum(a*b for a,b in zip(col,decoder)) % p == 0 for col in zip(*rows))
        assert rank(rows,p) == want
        counts[kind] += 1
    print("F",p, "pairs",sum(counts.values()),dict(counts))
    # Keeping only one diagonal family loses a dimension on distinct same-role queries.
    for slopes,want in [((1,),4),((1,2),6)]:
        rows = mask(3,3,[1,0,0],slopes=slopes)+mask(3,3,[1,1,0],slopes=slopes)
        assert rank(rows,p) == want


if __name__ == "__main__":
    for p in (2,3,5):
        check(p)
    # A decoupled pair of branch addresses leaks both coordinates as a linear form.
    assert all(len({(-2*x+3*y)%5 for x,y in product(range(5),repeat=2)
                    if (x,y)[i] == 0}) == 5 for i in (0,1))
