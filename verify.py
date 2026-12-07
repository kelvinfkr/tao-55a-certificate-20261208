#!/usr/bin/env python3
"""Check a rational supersolution for the 55a unordered witness-tree bound."""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb

from flint import arb, ctx

RECORD_GAMMA = Fraction(131, 125)


@lru_cache(maxsize=8)
def tree_counts(limit):
    """Coefficients by size and number of internal nodes, using multiset products.

    Each term stores the ordinary multiset count and the alternating count by
    the number of children. Their mean selects even multiset sizes.
    """
    counts = [{} for _ in range(limit + 1)]
    multisets = [{} for _ in range(limit)]
    multisets[0][0] = (1, 1)
    counts[1][0] = 1

    for size in range(1, limit + 1, 2):
        if size > 1:
            pair_counts = defaultdict(int)
            for left in range(1, size - 1, 2):
                right = size - 1 - left
                for left_i, left_count in counts[left].items():
                    for right_i, right_count in counts[right].items():
                        pair_counts[left_i + right_i] += left_count * right_count
                if left == right:
                    for internal, count in counts[left].items():
                        pair_counts[2 * internal] += count

            for internal, (ordinary, alternating) in multisets[size - 1].items():
                surviving = (ordinary + alternating - pair_counts[internal]) // 2
                if surviving:
                    counts[size][internal + 1] = surviving

        for internal, count in counts[size].items():
            # Update in descending size so a source is still from the old product.
            factors = [comb(count + k - 1, k) for k in range((limit - 1) // size + 1)]
            for degree in range(limit - 1 - size, -1, -1):
                for sub_internal, (ordinary, alternating) in multisets[degree].items():
                    for k in range(1, (limit - 1 - degree) // size + 1):
                        target = multisets[degree + k * size]
                        key = sub_internal + k * internal
                        old_ordinary, old_alternating = target.get(key, (0, 0))
                        factor = factors[k]
                        target[key] = (
                            old_ordinary + ordinary * factor,
                            old_alternating + alternating * factor * (-1 if k % 2 else 1),
                        )

    return tuple(tuple(sorted(row.items())) for row in counts)


def ball(value):
    return arb(value.numerator) / arb(value.denominator)


def supersolution_parts(weight, point, n, j):
    """Compute the two exponent sums as affine functions of the trial value y."""
    r = weight.root(4) * point
    if not 0 < r < 1:
        raise ValueError("need 0 < A**(1/4) * z < 1")
    counts = tree_counts(n)
    ordinary = arb(0)
    alternating = arb(0)
    ordinary_slope = arb(1)
    alternating_slope = arb(-1)
    point_power = point
    weight_power = weight
    for index in range(2, j + 1):
        point_power *= point
        weight_power *= weight
        z_power = arb(1)
        a_powers = [weight_power**internal for internal in range(n // 4 + 1)]
        value = arb(0)
        for size in range(1, n + 1):
            z_power *= point_power
            if counts[size]:
                value += z_power * sum(count * a_powers[i] for i, count in counts[size])
        slope = r**((index - 1) * (n + 1))
        if index == 2:
            second_value, second_slope = value, slope
        sign = -1 if index % 2 else 1
        ordinary += value / index
        alternating += sign * value / index
        ordinary_slope += slope / index
        alternating_slope += sign * slope / index

    # Sum the geometric continuation X_j = X_2 r^(j-2) after index j.
    positive_tail = -(1 - r).log() - sum(r**k / k for k in range(1, j + 1))
    negative_tail = -(1 + r).log() - sum((-r)**k / k for k in range(1, j + 1))
    positive_tail /= r**2
    negative_tail /= r**2
    return (
        ordinary + second_value * positive_tail,
        ordinary_slope + second_slope * positive_tail,
        alternating + second_value * negative_tail,
        alternating_slope + second_slope * negative_tail,
        second_value,
        second_slope,
    )


def margin(weight, point, value, parts):
    ordinary, ordinary_slope, alternating, alternating_slope, second, second_slope = parts
    even = ((ordinary + ordinary_slope * value).exp() +
            (alternating + alternating_slope * value).exp()) / 2
    allowed = even - 1 - (value**2 + second + second_slope * value) / 2
    return value - point * (1 + weight * allowed)


def verify(gamma, weight, point, value, n, j):
    if not (gamma > 0 and weight >= 1 and 0 < point < 1 and value > 0):
        raise ValueError("need positive gamma and y, A ≥ 1, and 0 < z < 1")
    if not (1 <= n <= 128 and 2 <= j <= 128):
        raise ValueError("supported truncations are 1 ≤ N ≤ 128 and 2 ≤ J ≤ 128")
    gamma_ball = ball(gamma)
    q = 1 - (-1 / gamma_ball).exp()
    required_weight = 1 / (gamma_ball * q)
    weight_ball, point_ball, value_ball = map(ball, (weight, point, value))
    if not (point_ball > q and weight_ball >= required_weight):
        raise ValueError("could not certify z > q and A ≥ 1/(gamma*q)")
    parts = supersolution_parts(weight_ball, point_ball, n, j)
    return margin(weight_ball, point_ball, value_ball, parts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("gamma", "weight", "point", "value"):
        parser.add_argument(key, type=Fraction)
    parser.add_argument("--n", type=int, default=60)
    parser.add_argument("--j", type=int, default=60)
    args = parser.parse_args()
    ctx.prec = 256
    try:
        result = verify(args.gamma, args.weight, args.point, args.value, args.n, args.j)
    except ValueError as exc:
        parser.exit(2, f"invalid certificate: {exc}\n")
    print(f"supersolution margin: {result.str(45)}")
    if not result > 0:
        parser.exit(1, "certificate failed\n")
    print(f"certified C_55a <= {2 + args.gamma}")
    print(f"improvement relative to 3.048: {RECORD_GAMMA - args.gamma}")


if __name__ == "__main__":
    main()
