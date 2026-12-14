"""Exhaustive one-layer DPF check. Python >= 3.10, standard library only.
Point indices are two-bit tuples. (1,1) is reserved for a dummy point.
The two full-support ternary directions each have two masks modulo 8.
"""
from itertools import product
from check_periodic import periodic_table, slopes

bits = tuple(product(range(2), repeat=2))
points, dummy = bits[:-1], bits[-1]
pads = tuple(product(range(4), repeat=3))
directions = (1, -1)
table = periodic_table(2)
assert all(row == 4*row[:8] for row in table)


def xor(a, b):
    return a[0] ^ b[0], a[1] ^ b[1]


def prefix(i, seed):
    alpha, beta = seed
    u = xor(i, alpha)
    y = []
    for t, j in enumerate(directions):
        g = (u[0] - j*u[1]) % 3
        for k in (0, 1):
            y.append((beta[2*t+k] + alpha[k]*slopes[g]) % 8)
    return u, tuple(y)


def phase(z, u, j, alpha):
    # The two conjugate characters at +/-(1,j) sum to 2 or -1.
    w = xor(z, alpha)
    return 2 if (u[0]-w[0]+j*(u[1]-w[1])) % 3 == 0 else -1


def public_value(tau, z):
    u, y = tau
    total = 0
    for t, j in enumerate(directions):
        c00, c01, c10, c11 = (phase(z, u, j, x) for x in bits)
        g = (u[0] - j*u[1]) % 3
        b0, b1 = slopes[g]-y[2*t], slopes[g]-y[2*t+1]
        # Expand in alpha, applying the periodic estimate separately to
        # each subword, including ONE lookup for the entire degree-two term.
        total += (c00 + (c10-c00)*table[g][b0 % 8]
                  + (c01-c00)*table[g][b1 % 8]
                  + (c11-c10-c01+c00)*table[g][(b0+b1) % 8])
    return total % 4


def seed_coefficients(seed, z):
    # Compute the residual as a function of the four possible u values.
    # No actual target or actual prefix is supplied.
    vals = []
    for u in bits:
        hypothetical = xor(u, seed[0])
        vals.append((int(hypothetical == z)-public_value(prefix(hypothetical, seed), z)) % 4)
    a, b, c, d = vals
    assert (a-b-c+d) % 4 == 0
    return a, (c-a) % 4, (b-a) % 4


def shifted(h, u):
    return (h[0]+1) % 4, (h[1]+u[0]) % 4, (h[2]+u[1]) % 4


def dot(c, h):
    return (c[0]*h[0]+c[1]*h[1]+c[2]*h[2]) % 4


def generate_bit(i, bit, seed, h):
    tau = prefix(i if bit else dummy, seed)
    return tau, (seed, h), (seed, shifted(h, tau[0]))


def evaluate_bit(keys, z):
    tau, (r, h), (r2, h2) = keys
    return (public_value(tau, z), -dot(seed_coefficients(r, z), h) % 4,
            dot(seed_coefficients(r2, z), h2))


def verify():
    size = 4*8**4
    seedspace = [(a, b) for a in bits for b in product(range(8), repeat=4)]
    assert len(seedspace) == size
    for i in bits:
        assert {prefix(i, r) for r in seedspace} == set(seedspace)
        assert {shifted(h, i) for h in pads} == set(pads)
    print(f"Each of 4 targets permutes all {size} prefixes. Each u permutes all {len(pads)} pads.")
    # Cache each evaluation separately. Check every primitive key triple
    # on every genuine evaluation point, including the dummy target.
    count = 0
    for r in seedspace:
        row = {i: prefix(i, r) for i in bits}
        for z in points:
            c = seed_coefficients(r, z)
            inner = {h: dot(c, h) for h in pads}
            for i, tau in row.items():
                v = public_value(tau, z)
                for h in pads:
                    assert (v-inner[h]+inner[shifted(h, tau[0])]) % 4 == int(i == z)
                    count += 1
    print(f"All {count} (seed, pad, target, evaluation point) checks passed.")
    # Fixed independent-tape examples for two-bit payload assembly.
    runs = [(seedspace[457], pads[23]), (seedspace[11938], pads[51])]
    for i, payload, z in product(points, range(4), points):
        evals = [evaluate_bit(generate_bit(i, (payload >> j) & 1, r, h), z)
                 for j, (r, h) in enumerate(runs)]
        shares = [(a+2*b) % 4 for a, b in zip(*evals)]
        assert sum(shares) % 4 == payload*int(i == z)
    print("36 two-bit payload examples passed. Full two-tape correctness follows by addition.")


if __name__ == "__main__":
    verify()
