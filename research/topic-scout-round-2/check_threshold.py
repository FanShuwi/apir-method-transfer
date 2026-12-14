"""Only the fixed-grid scalar obstruction in 01-threshold.md."""
from fractions import Fraction
from math import comb, prod


def check(t):
    n = 2 * t
    authorized = range(t + 1, n + 1)
    forbidden = range(1, t)
    lagrange = prod(Fraction(-j, n - j) for j in authorized if j != n)
    sweep = prod(1 - Fraction(n, j) for j in forbidden)
    want = (-1)**(t - 1) * comb(n - 1, t - 1)
    assert lagrange == sweep == want
    # Two independent blocks on dilated grids with local rescalings.
    dot = 0
    for b, s, dilation, local in ((-8, 2, 5, 7), (9, 3, 7, -11)):
        x = dilation * n
        lam = Fraction(b, s * local) * prod(
            Fraction(-dilation*j, x - dilation*j) for j in authorized if j != n)
        delta = s * local * prod(1 - Fraction(x, dilation*j) for j in forbidden)
        dot += lam * delta
    assert dot == want**2
    return (n, lagrange, sweep, dot)


if __name__ == "__main__":
    for t in range(2, 65):
        result = check(t)
        if t in (4, 8, 16):
            print(*result)
