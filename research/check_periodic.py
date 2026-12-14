"""Exact local tests for the integer filters and periodic translation identity.
Python >= 3.10, standard library. No network or precomputed tables.
"""
from collections import Counter
from itertools import permutations, product
from math import comb, gcd, prod


def choose(n, j):
    if n < 0:
        return (-1)**j * comb(j - 1 - n, j)
    return comb(n, j)


def minimum(roots, t):
    def w(x):
        return prod(x - y for y in roots)
    return abs(w(t)) // gcd(*(w(j) for j in range(len(roots)+1)))


def preliminary():
    answers = [minimum(r, 11) for r in ([3, 7], [2, 5, 8], [3], [5])]
    assert answers == [32, 81, 8, 6]
    print("v6 primitive multipliers, complete and thinned:", answers)
    laws = []
    for i in range(2):
        law = Counter()
        for alpha, beta in product(range(2), range(4)):
            c = next(j for j in range(3) if j not in (beta, (beta+1) % 4))
            law[i ^ alpha, (beta+alpha) % 4, c] += 1
        assert Counter((u, y) for (u, y, c) in law.elements()) == Counter(product(range(2), range(4)))
        laws.append(law)
    counts = [law[0, 0, 2] for law in laws]
    assert counts == [1, 0]
    print("cut disclosure event counts out of 8:", counts)


# Work with M[g,h] = T^(slope[g] h), h=0,1,2. This is the first
# coordinate of the ternary probe (the second variable is set to 1).
slopes = (1, 0, -1)


def series_determinant(rows, cols, length):
    # Expand a Laurent determinant at T=1+X by the permutation formula.
    result = [0] * length
    for pm in permutations(cols):
        inv = sum(x > y for j, x in enumerate(pm) for y in pm[j+1:])
        degree = sum(slopes[g]*h for g, h in zip(rows, pm))
        for j in range(length):
            result[j] += (-1)**inv * choose(degree, j)
    return result


def periodic_table(s):
    modulus = 2**s
    abc = (0, 1, 2)
    d = series_determinant(abc, abc, 8*s+1)
    alpha = next(j for j, v in enumerate(d) if v % 2)
    assert alpha == 4 and d[3] % 4 == 2
    top = alpha*s

    def mul(a, b):
        return [sum(a[j]*b[r-j] for j in range(r+1)) % modulus for r in range(top+1)]

    one = [1] + [0]*top
    lo = d[:alpha] + [0]*(top+1-alpha)
    hi = [0]*alpha + d[alpha:top+1]
    # U = H^(s-1)-L H^(s-2)+...+(-L)^(s-1)
    u = [0]*(top+1)
    hpow = one
    for _ in range(s):
        u = [(x-y) % modulus for x, y in zip(hpow, mul(lo, u))]
        hpow = mul(hi, hpow)
    assert mul(d, u) == hpow
    assert not any(hpow[:top]) and hpow[top] % 2 == 1
    normalizer = 3 * pow(hpow[top], -1, modulus)
    columns = []
    for g in abc:
        cof = series_determinant(tuple(i for i in abc if i != g), (1, 2), top+1)
        poly = mul(cof, u)
        columns.append([(normalizer * (-1)**g * poly[top-j]) % modulus for j in range(top+1)])

    def evaluate(g, y):
        return sum(c * choose(y, j) for j, c in enumerate(columns[g])) % modulus

    period = 2**(s+top.bit_length()-1)
    table = [[evaluate(g, y) for y in range(period)] for g in abc]
    for g in abc:
        for y in range(-2*period, 2*period):
            assert table[g][y % period] == evaluate(g, y)

    def first_error(m):
        for h, b in product(abc, range(m)):
            row = [table[g][(b+h*slopes[g]) % m] for g in abc]
            if sum(row) % modulus != 3*(h == 0) % modulus:
                return (h, b, row)
        return None

    assert first_error(period) is None
    assert first_error(2) is not None
    naive = mul(d, one)
    for _ in range(s-1):
        naive = mul(naive, d)
    if s == 3:
        assert any(naive[:top])
    print(f"mod {modulus}: det order mod 2={alpha}, extraction={top}, period={period}, "
          f"{3*period} scalar equations passed, first failure at period 2={first_error(2)}")
    if s == 2:
        print("mod 4 Newton coefficients, increasing degree:", columns)
        print("mod 4 first failure if folded to period 4:", first_error(4))
    return table


def test_low_modes(table):
    # k=3, d=2, each of the three ternary symbols forms its own group.
    # A constant marginal sum for each fixed symbol kills both nonzero
    # characters on that symbol. This avoids complex floating point arithmetic.
    period = len(table[0])
    cases = 0
    triples = list(product(range(3), repeat=3))
    for h in range(3):
        rows = [[table[g][(b+h*slopes[g]) % period] for g in range(3)] for b in range(period)]
        for a, b, c in product(rows, repeat=3):
            marg = [[0]*3 for _ in range(3)]
            for i, j, k in triples:
                x, y, z = a[i], b[j], c[k]
                t = x*y + x*z + y*z - 2*x*y*z
                marg[0][i] += t
                marg[1][j] += t
                marg[2][k] += t
            assert all(v % 4 == 9*(h == 0) % 4 for r in marg for v in r)
            assert sum(marg[0]) % 4 == 27*(h == 0) % 4
            cases += 1
    print(f"mod 4, k=3, d=2: {cases} (h,B) cases, constant and 6 single-site modes passed")


if __name__ == "__main__":
    preliminary()
    for s in (1, 2, 3):
        tab = periodic_table(s)
        if s == 2:
            test_low_modes(tab)
