"""Regenerate check.py's small certificate. This is a heuristic search, not
the asymptotic Las Vegas sampler of PACKING.md. Python 3.12 random stream.
"""
import math
import random
from itertools import combinations
from check import A, F, H, N, S, mult, points

def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * z * determinant([r[:j]+r[j+1:] for r in rows[1:]])
               for j,z in enumerate(rows[0]) if z)

def matrix(a):
    # Independent multiplication by X via shift and monic reduction.
    cols = [a]
    for _ in range(H-1):
        v = cols[-1]
        cols.append([x-y*v[-1] for x,y in zip([0]+v[:-1], F)])
    return cols  # transposed

def check_trial(a, previous, product):
    for b in previous:
        c = matrix([u-v for u,v in zip(a,b)])
        d = abs(determinant(c))
        if d == 0 or math.gcd(d,product) != 1:
            return None
        minors = [determinant([row[:j]+row[j+1:] for row in c[:-1]]) for j in range(H)]
        if math.gcd(d,*minors) != 1:
            return None
        product *= d
    return product

def generate():
    rng = random.Random(77)
    # Replay the prefix used to choose the public polynomial.
    for _ in range(100000):
        if [rng.randrange(-12,13) for j in range(H)] == F:
            break
    else:
        raise RuntimeError("polynomial not reached")
    a = [[0]*H]
    prod = 1
    counts = []
    for i in range(1,N):
        for attempt in range(20000):
            r = 1 + attempt//25
            v = [S*(((i>>j)&1)+2*rng.randint(-r,r)) for j in range(H)]
            v[0] += i*(S+1)
            new = check_trial(v,a,prod)
            if new is not None:
                prod = new
                a.append(v)
                counts.append(attempt+1)
                break
        else:
            raise RuntimeError("no point found")
    if a != A or list(map(mult,a)) != points:
        raise RuntimeError("certificate mismatch")
    print("Reproduced all 16 points. Trials per added point:",counts)
    return a

if __name__ == "__main__":
    generate()
    smallest = None
    for i,j in combinations(range(N),2):
        c = (points[i]-points[j])[:,:-1]
        minors = [abs(int(c[[k for k in range(H) if k!=u],:].det())) for u in range(H)]
        if math.gcd(*minors) != 1 or min(minors) <= 1:
            raise RuntimeError("unexpected minor profile")
        smallest = min(minors+[smallest]) if smallest is not None else min(minors)
    print("120 rectangular differences: gcd 1, no unit minor. Smallest absolute minor:",smallest)
