#!/usr/bin/env python3
"""Independent integer cycle-index enumeration and Arb certificate for Tao 55a."""
import argparse
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import re

import flint
from flint import arb, ctx, fmpq, fmpz_poly


def load_candidate(path):
    content = path.read_text()
    target = re.search(r'^Tao 55a target C_55a <= ([0-9.]+) \(([0-9/]+)\)\.$', content, re.M)
    assert target and Fraction(target[1]) == Fraction(target[2])
    lines = re.findall(
        r'^gamma=([0-9.]+)\nA=([0-9/]+)\nz=([0-9/]+)\ny=([0-9.]+)\nN=(\d+) J=(\d+)$',
        content, re.M,
    )
    assert len(lines) == 2
    tuples = [tuple(map(Fraction, row[:4])) + tuple(map(int, row[4:])) for row in lines]
    assert tuples[0][0] + 2 == Fraction(target[1])
    assert tuples[1][0] + Fraction(1, 10**9) == tuples[0][0]
    return tuples


def exact_quotient(poly, divisor):
    coefficients = poly.coeffs()
    assert all(c % divisor == 0 for c in coefficients)
    return fmpz_poly([c // divisor for c in coefficients])


def stretch(poly, factor):
    result = fmpz_poly()
    for k, count in enumerate(poly.coeffs()):
        result[factor * k] = count
    return result


def enumerate_trees(limit):
    """Use the z-logarithmic derivative of the multiset cycle index."""
    trees = [fmpz_poly() for _ in range(limit + 1)]
    trees[1] = fmpz_poly([1])
    multisets = [fmpz_poly([1])]
    logarithmic_derivative = [fmpz_poly()]
    internal = fmpz_poly([0, 1])
    for size in range(1, limit):
        deriv = fmpz_poly()
        for tree_size in range(1, size + 1, 2):
            copies, remainder = divmod(size, tree_size)
            if remainder == 0:
                deriv += tree_size * stretch(trees[tree_size], copies)
        logarithmic_derivative.append(deriv)
        convolution = sum(logarithmic_derivative[k] * multisets[size - k]
                          for k in range(1, size + 1))
        multisets.append(exact_quotient(convolution, size))
        # All children have odd size, so even total size means even arity.
        if size >= 4 and size % 2 == 0:
            pairs = sum(trees[k] * trees[size - k] for k in range(1, size, 2))
            pairs += stretch(trees[size // 2], 2)
            trees[size + 1] = internal * (multisets[size] - exact_quotient(pairs, 2))
        for count in trees[size + 1].coeffs():
            assert count >= 0
        assert 4 * trees[size + 1].degree() <= size
    return trees


def small_tree_check(trees, limit=15):
    """Cross-check using canonical tuples and direct multisets of small trees."""
    catalog = {1: [()]}
    internal_counts = {(): 0}

    def child_lists(pool, remaining, start, children):
        if remaining == 0:
            if len(children) >= 4 and len(children) % 2 == 0:
                yield tuple(children)
            return
        for index in range(start, len(pool)):
            size, tree = pool[index]
            if size > remaining:
                break
            yield from child_lists(pool, remaining - size, index, children + [tree])

    for size in range(3, limit + 1, 2):
        pool = [(s, tree) for s, batch in catalog.items() for tree in batch]
        catalog[size] = list(child_lists(pool, size - 1, 0, []))
        counts = fmpz_poly()
        for tree in catalog[size]:
            nodes = 1 + sum(internal_counts[child] for child in tree)
            internal_counts[tree] = nodes
            counts[nodes] += 1
        assert counts == trees[size]
    print(f'Canonical tree cross-check through n={limit}: PASS')


def ball(value):
    return arb(fmpq(value.numerator, value.denominator))


def evaluate(tree_rows, z, weight, n_limit):
    value = arb(0)
    for n in range(n_limit, 0, -1):
        row_value = arb(0)
        for count in reversed(tree_rows[n].coeffs()):
            row_value = count + weight * row_value
        value = z * (value + row_value)
    return value


def inventory(trees, z, weight, n_limit, j_limit):
    return {j: evaluate(trees, z**j, weight**j, n_limit) for j in range(2, j_limit + 1)}


def exponent_parts(terms):
    even = sum((p / j for j, p in terms.items() if j % 2 == 0), arb(0))
    odd = sum((p / j for j, p in terms.items() if j % 2 == 1), arb(0))
    return even, odd, terms[2]


def cycle_tail(p2, r, first_j):
    """Enclose one parity of the geometric envelope beyond J."""
    stop = first_j + 128
    prefix = sum((r**(j - 2) / j for j in range(first_j, stop, 2)), arb(0))
    remainder = p2 * r**(stop - 2) / (stop * (1 - r**2))
    return p2 * prefix + arb(0).union(remainder), remainder


def residual(x, z, A, even, odd, p2):
    psi = even.exp() * (x + odd).cosh() - 1 - (x**2 + p2) / 2
    return z * (1 + A * psi) - x


def derivative(x, z, A, even, odd, _p2):
    return z * A * (even.exp() * (x + odd).sinh() - x) - 1


def value(label, x, endpoints=False):
    print(f'{label} = {x.str(40)}')
    if endpoints:
        for name, endpoint in (('lower', x.lower()), ('upper', x.upper())):
            mantissa, exponent = endpoint.man_exp()
            print(f'  {name} = {mantissa} * 2^({exponent})')


def replay(label, params, trees, passes):
    gamma, A, z, y, n_limit, j_limit = params
    print(f'\n{label}: gamma={gamma} A={A} z={z} y={y} N={n_limit} J={j_limit}')
    gamma, A, z, y = map(ball, (gamma, A, z, y))
    q = 1 - (-1 / gamma).exp()
    a = 1 / (gamma * q)
    r = z * A.sqrt().sqrt()
    assert gamma > 1 and 0 < q < z < 1 and 1 < a < A and 0 < r < 1 and y > 0
    value('q', q)
    value('a', a)
    value('z-q', z - q, endpoints=True)
    value('A-a', A - a, endpoints=True)
    value('r = z*A^(1/4)', r)
    value('q/z', q / z)
    partial = inventory(trees, z, A, n_limit, j_limit)
    omitted_sizes = {j: y * r**((j - 1) * (n_limit + 1)) for j in partial}
    upper_terms = {j: p + omitted_sizes[j] for j, p in partial.items()}
    value('first size-tail cap', omitted_sizes[2])
    even, odd, p2 = exponent_parts(upper_terms)
    tails = []
    for parity in (0, 1):
        first_j = j_limit + 1
        if first_j % 2 != parity:
            first_j += 1
        tail, remainder = cycle_tail(p2, r, first_j)
        value(f'Pólya envelope tail (parity {parity})', tail)
        value(f'Pólya envelope remainder cap (parity {parity})', remainder)
        tails.append(tail)
    full_margin = -residual(y, z, A, even + tails[0], odd + tails[1], p2)
    value('full supersolution margin y-Phi(y)', full_margin, endpoints=True)
    if passes:
        assert full_margin > 0
        return
    assert full_margin < 0
    positive_residual = residual(y, z, A, *exponent_parts(partial))
    value('lower-map residual Phi_lower(y)-y', positive_residual, endpoints=True)
    assert positive_residual > 0

    # Prove failure even at (q,a) by bounding the global minimum of the lower map.
    lower_parts = exponent_parts(inventory(trees, q, a, n_limit, j_limit))
    pad = ball(Fraction(1, 10**5))
    slope_left = derivative(y - pad, q, a, *lower_parts)
    slope_right = derivative(y + pad, q, a, *lower_parts)
    slope_center = derivative(y, q, a, *lower_parts)
    center_residual = residual(y, q, a, *lower_parts)
    value('lower-map derivative at y-0.00001 (q,a)', slope_left)
    value('lower-map derivative at y+0.00001 (q,a)', slope_right)
    value('lower-map derivative at y (q,a)', slope_center)
    value('lower-map residual at y (q,a)', center_residual)
    assert y - pad > 0 and slope_left < 0 < slope_right
    convex_min_bound = center_residual - pad * abs(slope_center)
    value('lower bound on minimum lower-map residual (q,a)', convex_min_bound, endpoints=True)
    assert convex_min_bound > 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate', type=Path, default=Path('inputs/candidate.txt'))
    parser.add_argument('--bits', type=int, default=256)
    parser.add_argument('--counts', type=Path)
    parser.add_argument('--public-benchmark', action='store_true')
    args = parser.parse_args()
    ctx.prec = args.bits
    print(f'python-flint {flint.__version__}; Arb precision {ctx.prec} bits')
    passed, failed = load_candidate(args.candidate)
    trees = enumerate_trees(max(passed[4], failed[4]))
    small_tree_check(trees)
    if args.counts:
        with args.counts.open('w') as file:
            print('nodes\tinternal_nodes\tcount', file=file)
            for n, row in enumerate(trees):
                for i, count in enumerate(row.coeffs()):
                    if count:
                        print(n, i, count, sep='\t', file=file)
    margin = Fraction('3.048') - (passed[0] + 2)
    print(f'Exact registered-record improvement = {margin} = '
          f'{Decimal(margin.numerator) / Decimal(margin.denominator)}')
    replay('Candidate', passed, trees, passes=True)
    replay('Stronger threshold', failed, trees, passes=False)
    if args.public_benchmark:
        reference = tuple(map(Fraction, ('1.048', '775923406171079/500000000000000',
                                         '153719977366963/250000000000000', '6197/5000')))
        replay('Public Rex benchmark', reference + (60, 60), trees, passes=True)
    print('\nPASS: positive candidate and negative control confirmed')


if __name__ == '__main__':
    main()
