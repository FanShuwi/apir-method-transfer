"""Three-transcript algebra only. Span and Bezout checks use integer arithmetic.
The Fourier estimates are floating-point diagnostics, not interval certificates.
Requires Python 3 and NumPy.
"""
from itertools import combinations
from math import gcd
import numpy as np

P, Q = 11, 13
F = P * Q
E = (0, 1, 109, 81, 80, 139, 115, 85)
U = [j for j in range(F) if gcd(j,F) == 1]


def min_span(exps):
    return min(F - max(y-x, z-y, x+F-z)
               for u in U for tri in combinations(exps,3)
               for x,y,z in [sorted((a*u) % F for a in tri)])


def phi_pq():
    # Phi_pq(X) = (1-X)(1-X^pq)/((1-X^p)(1-X^q)).
    deg = (P-1)*(Q-1)
    seq = [0]*(deg+1)
    for i in range(0,deg+1,P):
        for j in range(i,deg+1,Q):
            seq[j] += 1
    phi = [seq[0]] + [seq[i]-seq[i-1] for i in range(1,deg+1)]
    assert phi[-1] == 1 and sum(phi) == 1
    return phi


PHI = phi_pq()


def diff(poly, a, b):
    return [poly[(i-a)%F]-poly[(i-b)%F] for i in range(F)]


def reciprocal(a,b):
    # X^(-a) * ((Phi(Y)-1)/(Y-1)) at Y=X^(b-a).
    assert gcd(b-a,F) == 1
    out = [0]*F
    for j in range(len(PHI)-1):
        out[((b-a)*j-a)%F] += sum(PHI[j+1:])
    return out


def check_one(poly):
    # The input has already been reduced modulo X^F-1.
    v = list(poly)
    v[0] -= 1
    for j in reversed(range(F-len(PHI)+1)):
        t = v[j+len(PHI)-1]
        for k, x in enumerate(PHI):
            v[j+k] -= t*x
    assert not any(v)


def embeddings(poly):
    return np.fft.fft(poly)[U]


def try_triple(a,b,c):
    init = reciprocal(a,b)
    check_one(diff(init,a,b))
    roots = np.exp(-2j*np.pi*np.asarray(U)/F)
    d = roots**a-roots**b
    e = roots**a-roots**c
    y = np.zeros(F,dtype=complex)
    y[U] = np.conjugate(e)/((abs(d)**2+abs(e)**2)*d)
    coeff = np.fft.ifft(y)
    assert np.max(abs(coeff.imag)) < 1e-7
    # Nearest-integer rounding is a heuristic for this finite check only.
    w = [int(round(x)) for x in coeff.real]
    A = [i-j for i,j in zip(init,diff(w,a,c))]
    B = diff(w,a,b)
    check_one([i+j for i,j in zip(diff(A,a,b),diff(B,a,c))])
    before = max(abs(embeddings(A))) + max(abs(embeddings(B)))
    # Optional greedy one-coordinate changes along the exact kernel.
    # Stop at the first local minimum or at the iteration cap.
    shift = np.exp(-2j*np.pi*np.outer(np.arange(F),U)/F)
    candidates = np.vstack((shift,-shift))
    for _ in range(32):
        lhs, rhs = embeddings(A), embeddings(B)
        scores = np.max(abs(lhs - e*candidates),axis=1) + np.max(abs(rhs + d*candidates),axis=1)
        k = int(np.argmin(scores))
        if scores[k] >= max(abs(lhs))+max(abs(rhs))-1e-7:
            break
        v = [0]*F
        v[k%F] = 1 if k<F else -1
        A = [i-j for i,j in zip(A,diff(v,a,c))]
        B = [i+j for i,j in zip(B,diff(v,a,b))]
    check_one([i+j for i,j in zip(diff(A,a,b),diff(B,a,c))])
    return (max(abs(embeddings(init))),before,max(abs(embeddings(A)))+max(abs(embeddings(B))))


if __name__ == "__main__":
    assert all(gcd(a-b,F) == 1 for a,b in combinations(E,2))
    print("span, interval and test set",min_span(range(len(E))),min_span(E))
    results = [try_triple(*abc) for abc in combinations(E,3)]
    print("integral identities checked",len(results))
    print("worst pair, nearest, refined (numerical)",
          *(round(max(col),6) for col in zip(*results)))
