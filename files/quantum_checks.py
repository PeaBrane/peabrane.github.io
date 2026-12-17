"""Exact checks for Eqs. (5), (14) and (21) of Phys. Rev. A 95, 042314."""

from fractions import Fraction as Q
from itertools import product


def check_filter():
    # Each array gives amplitudes up to a common normalization.
    # Rows index X and columns index Y.
    def marginal(amplitudes):
        gram = multiply(transpose(amplitudes), amplitudes)
        norm = gram[0][0] + gram[1][1]
        return [[Q(x, norm) for x in row] for row in gram]

    bell = [[1, 0], [0, 1]]
    projected = multiply([[1, 0], [0, 0]], bell)
    rho, sigma = marginal(bell), marginal(projected)
    assert sigma == [[1, 0], [0, 0]]
    fidelity_squared = rho[0][0]
    assert fidelity_squared == Q(1, 2)
    print("Eq. (5) squared fidelity:", fidelity_squared, "  claimed lower bound: 1")


def check_swap():
    swap = [[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]]
    identity = [[int(i == j) for j in range(4)] for i in range(4)]
    assert multiply(swap, swap) == identity
    # H = SWAP, t = pi/2. Drop the global phase -i.
    p = swap[1][2] ** 2
    x = multiply(multiply(swap, pauli(1, "X", 2)), swap)
    z = pauli(2, "Z", 2)
    xz, zx = multiply(x, z), multiply(z, x)
    comm = [[xz[i][j] - zx[i][j] for j in range(4)] for i in range(4)]
    assert multiply(transpose(comm), comm) == [[4*v for v in row] for row in identity]
    c = 2
    assert p == 1 and p > c * (2 - c)
    print("Eq. (14) probability:", p, "  claimed upper bound:", c * (2 - c))


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def pauli(site, axis, n=4):
    # Qubit 1 is the most significant bit.
    mask = 1 << (n - site)
    indices = range(1 << n)
    if axis == "X":
        return [[int(i == (j ^ mask)) for j in indices] for i in indices]
    return [[int(i == j) * (-1 if j & mask else 1) for j in indices] for i in indices]


def check_transport():
    # sqrt(2) times the four-qubit unitary. Apply H on 3, CNOT from
    # 3 to 4, then send input positions 1,2,3 to 2,3,1 respectively.
    t = [[0] * 16 for _ in range(16)]
    for j, (a, b, c, d) in enumerate(product((0, 1), repeat=4)):
        for h in (0, 1):
            i = 8*h + 4*a + 2*b + (d ^ h)
            t[i][j] = (-1)**(c*h)
    assert multiply(transpose(t), t) == [
        [2 * int(i == j) for j in range(16)] for i in range(16)
    ]
    # X and Z generate the full local matrix algebra at each site.
    for source, target in ((1, 3), (1, 4), (2, 4)):
        for p, q in product("XZ", repeat=2):
            a = multiply(multiply(t, pauli(source, p)), transpose(t))
            b = pauli(target, q)
            assert multiply(a, b) == multiply(b, a)
    probs = [Q(row[0]**2, 2) for row in t]
    z1, z4 = pauli(1, "Z"), pauli(4, "Z")

    def mean(op):
        return sum(p * op[i][i] for i, p in enumerate(probs))

    covariance = mean(multiply(z1, z4)) - mean(z1) * mean(z4)
    assert covariance == 1
    print("Eq. (21) covariance:", covariance, "  claimed upper bound: 0")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_swap()
    check_filter()
    check_transport()
