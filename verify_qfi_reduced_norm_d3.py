"""Exact rational vertex certificates for the three-dimensional matrix reduction."""

from fractions import Fraction as F
from itertools import product

from verify_qfi_reduced_norm import certifies_box, profile, sqrt_lower, sqrt_upper


def clip(vertices, a, b, c):
    """Intersect a convex polygon with a*x + b*y <= c."""
    result = []
    if not vertices:
        return result
    p = vertices[-1]
    s = a * p[0] + b * p[1] - c
    for q in vertices:
        t = a * q[0] + b * q[1] - c
        if s * t < 0:
            result.append(tuple((t * x - s * y) / (t - s) for x, y in zip(p, q)))
        if t <= 0:
            result.append(q)
        p, s = q, t
    return list(dict.fromkeys(result))


def polygon(box, cap):
    x0, x1, y0, y1 = box
    x0, x1 = max(x0, F(1, 3)), min(x1, cap[0])
    y0, y1 = max(y0, (1 - cap[0]) / 2), min(y1, cap[1], F(1, 2))
    if x0 > x1 or y0 > y1:
        return []
    vertices = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    # The remaining coordinate is 1-x-y. The coordinates are sorted.
    for a, b, c in [(-1, 1, 0), (-1, -2, -1), (1, 1, 1),
                    (-1, -1, cap[2] - 1)]:
        vertices = clip(vertices, a, b, c)
    return [(x, y, 1-x-y) for x, y in vertices]


def center(vertices):
    return [sum(col) / len(vertices) for col in zip(*vertices)]


def prices(a, b, weight):
    left = [F(1, 6) + weight * (x - F(1, 3)) for x in a]
    right = [F(1, 6) + weight * (y - F(1, 3)) for y in b]
    # Only the sums matter. A nonnegative split exists exactly when
    # every pairwise sum is nonnegative.
    if min(left) + min(right) <= 0:
        return None
    return [1 / (x + y) for x, y in product(left, right)]


def price_works(a_vertices, b_vertices, start, stop, k, gamma, weights):
    lower_profile = profile(3, start)
    upper_profile = profile(3, stop)
    integer = int(start)
    width = stop - start
    left_costs = [
        (k - gamma * sum(x * v for x, v in zip(a, lower_profile)),
         gamma * sum(x * (u-v) for x, v, u in zip(a, lower_profile, upper_profile)) / width)
        for a in a_vertices
    ]
    right_costs = [
        (k - gamma * sum(x * v for x, v in zip(b, lower_profile)),
         gamma * sum(x * (u-v) for x, v, u in zip(b, lower_profile, upper_profile)) / width)
        for b in b_vertices
    ]
    for (a, (a0, a1)), (b, (b0, b1)) in product(
            zip(a_vertices, left_costs), zip(b_vertices, right_costs)):
        scores = sorted(w * x * y for w, (x, y) in zip(weights, product(a, b)))
        derivative = -scores[integer]
        intercept = sum(scores[integer:]) + (start - integer) * derivative
        difference = intercept - a0 * b0
        slope = derivative + a0 * b1 + a1 * b0
        curvature = a1 * b1
        if difference > 0 or difference + slope * width - curvature * width**2 > 0:
            return False
        if curvature > 0 and 0 < slope < 2 * curvature * width:
            if 4 * curvature * difference + slope**2 > 0:
                return False
    return True


def cap_at(lo, hi, k, gamma):
    low = profile(3, lo)
    high = profile(3, hi)
    e_max = (1-gamma*high[0]/k)**-2
    excess = sum((1-gamma*x/k)**-2-1 for x in high)
    trace = gamma*sum(high)
    diameter = gamma*(high[0]-low[-1])
    c0 = e_max*trace/(3*k-e_max*trace)
    p0 = 3*c0+(1+c0)*excess
    c1 = diameter*p0*(2+c0)/(3*k-trace)
    return [(1+c1)*(1-gamma*x/k)**-2/3 for x in high]


def certify():
    d = 3
    low_k, high_k = sqrt_lower(F(d)), sqrt_upper(F(d))
    gamma = 1/(2*low_k+1+2*sqrt_lower(low_k*(low_k+1)))
    low = F(1, 8)/high_k
    unit = (F(0), F(1), F(0), F(1))
    stack = [(low, F(1), unit, unit, 0), (F(1), F(2), unit, unit, 0)]
    count = 0
    deepest = 0
    while stack:
        lo, hi, a_box, b_box, depth = stack.pop()
        if certifies_box(d, lo, hi, low_k, high_k, gamma):
            count += 1
            continue
        cap = cap_at(lo, hi, low_k, gamma)
        av, bv = polygon(a_box, cap), polygon(b_box, cap)
        if not av or not bv:
            count += 1
            continue
        ac, bc = center(av), center(bv)
        for rate in (F(1), F(3, 4), F(1, 2), F(0)):
            w = prices(ac, bc, rate)
            if w and price_works(av, bv, lo, hi, low_k, gamma, w):
                break
        else:
            if depth >= 60:
                raise AssertionError(f"Uncertified box: {lo}, {hi}, {a_box}, {b_box}")
            endpoints = [lo, hi] + [
                edge for v in (av, bv) for p in (0, 1)
                for edge in (min(x[p] for x in v), max(x[p] for x in v))
            ]
            widest = max(range(5), key=lambda i: (endpoints[2*i+1]-endpoints[2*i]) / (8 if i == 0 else 1))
            mid = (endpoints[2*widest]+endpoints[2*widest+1])/2
            for bound in (2*widest, 2*widest+1):
                sub = endpoints.copy()
                sub[bound] = mid
                stack.append((sub[0], sub[1], tuple(sub[2:6]), tuple(sub[6:10]), depth+1))
            deepest = max(deepest, depth+1)
            continue
        count += 1
    print(f"d=3: {count} boxes certified, maximum depth {deepest}")


if __name__ == "__main__":
    certify()
