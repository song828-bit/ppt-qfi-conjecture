"""Rational subdivision certificate for the QFI upper bound from spectral marginals."""

from fractions import Fraction
from math import isqrt


def sqrt_upper(value):
    scale = 10**18
    floor_squared = (value.numerator * scale**2) // value.denominator
    return Fraction(isqrt(floor_squared) + 1, scale)


def certify(d, fisher_upper):
    upper = fisher_upper / 16
    n = d * d
    s_hi = sqrt_upper(Fraction(d))
    s_lo = s_hi - Fraction(1, 10**18)
    c_hi = sqrt_upper(Fraction(2 * (d - 1), n))
    p_star_hi = s_hi / (1 + s_hi)
    p_hi = p_star_hi + 1 / ((1 + s_lo) * (1 + s_lo + d))
    assert p_star_hi < upper < p_hi

    stack = [(upper, p_hi, Fraction(0), Fraction(1), 0)]
    verified = 0
    while stack:
        lo, hi, slack_lo, slack_hi, depth = stack.pop()
        cap = s_hi * (1 - lo) * (1 - slack_lo)
        assert 0 <= cap <= lo < 1
        scalar = hi - (lo - cap)**2 / (1 - cap)
        if scalar <= upper:
            verified += 1
            continue

        g = n * slack_hi * (2 - slack_hi)
        y = (g * c_hi + sqrt_upper((g * c_hi)**2 + 4 * g)) / 2
        odd_cap = 1 + c_hi * y
        spectral_cap = 1 + 2 * y**2 / n
        switch = s_hi * odd_cap
        z_below = min(switch, sqrt_upper(switch**2 + 2 * lo * odd_cap / (1 - lo) + spectral_cap) - switch)
        z_above = max(switch, sqrt_upper(spectral_cap))
        estimate = hi
        # Each rational z is a valid estimator choice throughout this box.
        for z in (Fraction(1), z_below, z_above):
            numerator = lo - s_hi * (1 - lo) / 2 * (z + spectral_cap / z)
            denominator = 1 + max(1, switch / z)
            estimate = min(estimate, hi - max(numerator, 0) / denominator)
        if estimate <= upper:
            verified += 1
            continue

        if depth == 44:
            raise AssertionError(f'Unverified box at d={d}: {lo}, {hi}, {slack_lo}, {slack_hi}')
        if hi - lo >= (slack_hi - slack_lo) / 2:
            mid = (lo + hi) / 2
            stack.extend([(lo, mid, slack_lo, slack_hi, depth + 1),
                          (mid, hi, slack_lo, slack_hi, depth + 1)])
        else:
            mid = (slack_lo + slack_hi) / 2
            stack.extend([(lo, hi, slack_lo, mid, depth + 1),
                          (lo, hi, mid, slack_hi, depth + 1)])

    print(f'd={d}: F_Q <= {fisher_upper}, certified on {verified} boxes', flush=True)


if __name__ == '__main__':
    for d, threshold in [(2, '9.625'), (3, '10.322'), (4, '10.803'), (8, '11.887')]:
        certify(d, Fraction(threshold))
