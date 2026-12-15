"""Read the adjoint gradient and Hessian directly from the classical root lists."""

from fractions import Fraction
from itertools import combinations, product


def roots(family, n):
    for i, j in combinations(range(n), 2):
        for left, right in product((-1, 1), repeat=2):
            yield {i: left, j: right}
    if family != "D":
        step = 1 if family == "B" else 2
        for i in range(n):
            for sign in (-1, 1):
                yield {i: sign*step}


def check(family, n):
    z = [Fraction(i+3, i+2) for i in range(n)]
    x = [v+1/v for v in z]
    w = [v-1/v for v in z]
    epsilon = 1 if family == "C" else -1
    tau = sum(x) + int(family == "B")
    c = [Fraction(0)]*n
    jacobian = [[Fraction(0)]*n for _ in range(n)]
    for root in roots(family, n):
        value = 1
        for i, exponent in root.items():
            value *= z[i]**exponent
        for i, left in root.items():
            c[i] += left*value
            for j, right in root.items():
                jacobian[i][j] += left*right*value

    diagonal = [tau*v+2*epsilon*v*v-4*epsilon for v in x]
    for i in range(n):
        u = x[i]
        quartic = (u*u-4)*(tau+epsilon*u)**2
        derivative = 2*u*(tau+epsilon*u)**2 + 2*epsilon*(u*u-4)*(tau+epsilon*u)
        assert c[i] == w[i]*(tau+epsilon*u)
        assert c[i]**2 == quartic
        assert c[i]*w[i]*derivative == 2*quartic*diagonal[i]
        for j in range(n):
            assert jacobian[i][j] == w[i]*w[j] + (diagonal[i] if i == j else 0)


if __name__ == "__main__":
    for group, minimum in [("B", 2), ("C", 2), ("D", 4)]:
        for rank in range(minimum, 9):
            check(group, rank)
        print(f"{group}: root gradients, Hessians and quartic derivative checked "
              f"over Q in ranks {minimum} through 8.")
