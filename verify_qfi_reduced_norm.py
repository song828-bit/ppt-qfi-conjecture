"""Exact subdivision certificate for the weighted matrix norm reduction.

The certificate uses the Perron coordinate bounds and the affine prices
with c=1 from the analytical large-d proof. Here the extremal profile is
retained explicitly, including its least diagonal entry. The small-total
analytical bound covers T<=1/(8*sqrt(d)).
"""

from fractions import Fraction as F

from verify_qfi_spectral_bound import sqrt_upper


GRID = 10**18


def sqrt_lower(q):
    return sqrt_upper(q) - F(1, GRID)


def profile(d, total):
    return [max(F(0), min(F(1), total - i // 2)) for i in range(d)]


def certifies_box(d, lo, hi, k_lo, k_hi, gamma):
    bounds_lo, bounds_hi = profile(d, lo), profile(d, hi)
    d_max = gamma * bounds_hi[0]
    diameter = gamma * (bounds_hi[0] - bounds_lo[-1])
    diagonal_trace = gamma * sum(bounds_hi)
    e_max = (1 - d_max / k_lo) ** -2
    excess = sum((1 - gamma * v / k_lo) ** -2 - 1 for v in bounds_hi)
    c0 = e_max * diagonal_trace / (k_lo * d - e_max * diagonal_trace)
    initial_positive_mass = d * c0 + (1 + c0) * excess
    c1 = diameter * initial_positive_mass * (2 + c0) / (d * k_lo - diagonal_trace)

    # The smaller mass-ratio side has at most `excess` positive deviation.
    positive_a = excess
    positive_b = d * c1 + (1 + c1) * excess
    marginal_min = 1 - positive_b
    if marginal_min <= 0:
        return False
    base = 1 - (d - 1) * c1**2 - (2 + c1**2) * excess
    zeta = marginal_min / (1 + c1)
    # The pair denominator is at least base+zeta*(T-1+Q_ij)/d.
    # If the intercept is positive, Q_ij/(pair denominator) is
    # bounded by its estimate at Q_ij=1.
    if base + zeta * (lo - 1) / d > 0:
        denominator = base + zeta * lo / d
    else:
        denominator = base + zeta * max(F(0), lo - 1) / d
    if denominator <= 0:
        return False

    point_positive = (1 + c1) * e_max - 1
    # The positive-positive product contributes at most P_a P_b and
    # the negative-negative part at most P_a P_b/denominator. The
    # mixed part is at most -(2 P_a P_b - point_positive T P_b)/
    # (1 + point_positive), since the deleted weights sum to T.
    coefficient = max(F(0), 1 / denominator - (1 - point_positive) / (1 + point_positive))
    error = coefficient * positive_a * positive_b + (
        point_positive * hi * positive_b / (1 + point_positive)
    )
    diagonal_reward = min(e_max * diagonal_trace, diagonal_trace + diameter * positive_b) / d
    return diagonal_reward < k_lo and (
        lo >= error + d * (2 * k_hi * diagonal_reward - diagonal_reward**2)
    )


def certify(d):
    k_hi = sqrt_upper(F(d))
    k_lo = k_hi - F(1, GRID)
    gamma = 1 / (2 * k_lo + 1 + 2 * sqrt_lower(k_lo * (k_lo + 1)))
    boundaries = [F(1, 8) / k_hi] + [F(i) for i in range(1, (d + 1) // 2 + 1)]
    stack = [(lo, hi, 0) for lo, hi in zip(boundaries, boundaries[1:])]
    leaves, max_depth = 0, 0
    while stack:
        lo, hi, depth = stack.pop()
        max_depth = max(max_depth, depth)
        if certifies_box(d, lo, hi, k_lo, k_hi, gamma):
            leaves += 1
            continue
        if depth == 30:
            raise AssertionError(f"Uncertified box at d={d}: {lo}, {hi}")
        mid = (lo + hi) / 2
        stack.extend([(lo, mid, depth + 1), (mid, hi, depth + 1)])
    print(f"d={d}: {leaves} boxes, maximum depth {max_depth}", flush=True)


if __name__ == "__main__":
    for dimension in range(4, 64):
        certify(dimension)
