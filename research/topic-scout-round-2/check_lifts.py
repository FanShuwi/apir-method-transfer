"""Try binary representatives of multiplication maps in GF(2^j)."""
from itertools import combinations


def det(a):
    n = len(a)
    if n == 1:
        return a[0][0]
    return sum((-1)**i * x * det([r[:i]+r[i+1:] for r in a[1:]])
               for i, x in enumerate(a[0]) if x)


def mul(a, b, f):
    j = f.bit_length()-1
    z = 0
    for _ in range(j):
        if b & 1:
            z ^= a
        b >>= 1
        a <<= 1
        if a >> j:
            a ^= f
    return z


def binary_lift(basis, f):
    j = len(basis)
    table = {0: 0}
    for i, b in enumerate(basis):
        if b in table:
            return None
        table.update({x^b: v|(1 << i) for x,v in table.items()})
    return [[[(table[mul(a,b,f)] >> i) & 1 for b in basis] for i in range(j)]
            for a in range(2**j)]


def delta(A, B):
    return det([[x-y for x,y in zip(a,b)] for a,b in zip(A,B)])


def test(j, f):
    poly = binary_lift([1 << i for i in range(j)], f)
    bad = [(a,b,delta(A,B)) for (a,A),(b,B) in combinations(enumerate(poly),2)
           if abs(delta(A,B)) != 1]
    print("power basis", j, "bad pairs", len(bad), bad[:4])
    if j > 4:
        return
    # Normalize the first vector by scaling the whole basis, then sort
    # the remaining vectors. Multiplication commutes with scalar scaling.
    count = good = 0
    first = None
    for tail in combinations(range(2,2**j),j-1):
        B = (1,) + tail
        L = binary_lift(B, f)
        if L is None:
            continue
        count += 1
        if all(abs(delta(A,C)) == 1 for A,C in combinations(L,2)):
            good += 1
            first = first or B
    print("normalized bases", count, "good", good, "first", first)


# Each string encodes a 4-by-4 integer matrix in row-major order.
# Witness found by backtracking on signs of the power-basis supports.
SIGNED = [
    "0000000000000000",
    "+0000+0000+0000+",
    "000--00-0-0000-0",
    "--0000-0000--000",
    "00-000---00-0-00",
    "0--00-0--0-0+-0-",
    "-00--+0-0--000--",
    "---0000--000+-00",
    "-0-00+---0--0-0+",
    "0-000--000+-+00-",
    "+-0-+0+-0-0--0-0",
    "00---0-0-+0-0--0",
    "0-0-+---0-+--0-+",
    "-0-+-+-0---+0--+",
    "+----000--00+--0",
    "0----+00---0+---",
]


def check_signed():
    V = []
    for word in SIGNED:
        assert len(word) == 16
        v = ["-0+".index(c)-1 for c in word]
        V.append([v[i:i+4] for i in range(0,16,4)])
    support = binary_lift([1,2,4,8],19)
    assert len(V) == 16
    assert {tuple(abs(x) for row in M for x in row) for M in V} == {
        tuple(x for row in M for x in row) for M in support}
    vals = [delta(A,B) for A,B in combinations(V,2)]
    assert len(vals) == 120 and set(map(abs,vals)) == {1}
    print("signed j=4", "negative", vals.count(-1), "positive", vals.count(1))


if __name__ == "__main__":
    # x^2+x+1, x^3+x+1, x^4+x+1, x^5+x^2+1
    for param in [(2,7),(3,11),(4,19),(5,37)]:
        test(*param)
    check_signed()
