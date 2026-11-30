"""Exact Bernstein certificates for the 87 sextic cells of the strong −23 bound."""

from fractions import Fraction
from itertools import pairwise
from math import comb, lcm


SCALE = 10**12
POW = [(i, j) for j in range(5) for i in range(5 - j)] + [(0, 5), (0, 6), (1, 4)]


def constant(value):
    return {(0, 0): value}


def add(*polynomials):
    result = {}
    for poly in polynomials:
        for powers, value in poly.items():
            result[powers] = result.get(powers, 0) + value
    return {key: value for key, value in result.items() if value}


def scale(poly, factor):
    return {powers: value * factor for powers, value in poly.items() if value and factor}


def multiply(first, second):
    result = {}
    for (i, j), a in first.items():
        for (k, l), b in second.items():
            powers = i + k, j + l
            result[powers] = result.get(powers, 0) + a * b
    return {key: value for key, value in result.items() if value}


def powers(poly, degree):
    result = [constant(1)]
    for _ in range(degree):
        result.append(multiply(result[-1], poly))
    return result


def bernstein_net(poly):
    """Power to tensor Bernstein basis on the unit square, up to a positive scale."""
    n = max((i for i, j in poly), default=0)
    m = max((j for i, j in poly), default=0)
    net = [[0] * (m + 1) for _ in range(n + 1)]
    for (k, l), value in poly.items():
        coefficient = Fraction(value, comb(n, k) * comb(m, l))
        for i in range(k, n + 1):
            for j in range(l, m + 1):
                net[i][j] += coefficient * comb(i, k) * comb(j, l)
    den = lcm(*(value.denominator for row in net for value in row))
    return [[int(value * den) for value in row] for row in net]


def split_line(row):
    """de Casteljau subdivision at 1/2. Multiply both child nets by 2**degree."""
    left, right = [], []
    while row:
        denominator = 1 << (len(row) - 1)
        left.append(row[0] * denominator)
        right.append(row[-1] * denominator)
        row = [a + b for a, b in pairwise(row)]
    return left, right[::-1]


def split_net(net, axis):
    if axis == 0:
        halves = [split_line(column) for column in zip(*net)]
        return [list(zip(*(pair[side] for pair in halves))) for side in (0, 1)]
    halves = [split_line(row) for row in net]
    return [[pair[side] for pair in halves] for side in (0, 1)]


def nonnegative(net):
    return all(min(row) >= 0 for row in net)


def check_square(fields):
    stack = [(list(map(bernstein_net, fields)), 0)]
    visited = deepest = 0
    while stack:
        nets, depth = stack.pop()
        positive, negative, edge, condition = nets
        visited += 1
        deepest = max(deepest, depth)
        if nonnegative(positive) and (
            nonnegative(negative) or (nonnegative(condition) and nonnegative(edge))
        ):
            continue
        if depth >= 56:
            raise ArithmeticError("sextic Bernstein certificate exceeded depth 56")
        children = [split_net(net, depth % 2) for net in nets]
        stack.extend(([pair[side] for pair in children], depth + 1) for side in (0, 1))
    return visited, deepest


def pointwise(row, co, slack, domain):
    """Prove P + Q*r − C*r² <= 1[X+r>0] on the clipped domain, including ties.

    co gives the integer numerator at each monomial in POW. The shared mother
    fields Q,C,center,width are snapped to the model's 10^-12 rational grid.
    Return the visited box count and the greatest subdivision depth.
    """
    xmin, xmax, zmin, zmax, distance = map(Fraction, domain)
    slack = Fraction(slack)

    def quantized(value):
        # Use the exact same binary64-to-grid convention as the quartic,
        # projection and curvature calculations for the shared fields.
        return Fraction(round(float(value) * SCALE), SCALE)

    cap, center, width = map(quantized, row[2:5])
    q_coefs = list(map(quantized, row[1]))
    if not (cap > 0 and width > 0 and slack >= 0 and len(co) == len(POW)
            and len(q_coefs) == 3 and all(isinstance(v, int) for v in co)):
        raise ValueError("invalid sextic cell")
    if not (xmin < xmax and zmin < zmax and distance >= 0
            and xmin < zmin + distance and xmax > zmax - distance):
        raise ValueError("empty or unsupported clipped strip")

    # Cut wherever a clipped X endpoint switches between constant and affine.
    cuts = {zmin, zmax}
    for boundary in (xmin - distance, xmin + distance, xmax - distance, xmax + distance):
        if zmin < boundary < zmax:
            cuts.add(boundary)
    total = deepest = 0
    for z0, z1 in pairwise(sorted(cuts)):
        low0, low1 = max(xmin, z0 - distance), max(xmin, z1 - distance)
        high0, high1 = min(xmax, z0 + distance), min(xmax, z1 + distance)
        # X(u,v) interpolates between the two affine boundaries at each Z(u).
        z = {(0, 0): z0, (1, 0): z1 - z0}
        x = {(0, 0): low0, (1, 0): low1 - low0, (0, 1): high0 - low0,
             (1, 1): (high1 - low1) - (high0 - low0)}
        xp = powers(scale(add(x, constant(-center)), 1 / width), 4)
        zp = powers(scale(add(z, constant(-center)), 1 / width), 6)
        p = add(constant(-slack), *(scale(multiply(xp[i], zp[j]), Fraction(v, SCALE))
                                    for (i, j), v in zip(POW, co, strict=True)))
        q = add(*(scale(poly, v) for poly, v in zip(xp, q_coefs)))
        # The unrestricted residual parabola peaks at Q/(2C). On r <= -X
        # that same bound works if its maximum is <= 0. Alternatively, if
        # Q + 2CX >= 0, it suffices to test the boundary r = -X.
        negative = add(scale(p, -4 * cap), scale(multiply(q, q), -1))
        positive = add(constant(4 * cap), negative)
        edge = add(multiply(q, x), scale(multiply(x, x), cap), scale(p, -1))
        condition = add(q, scale(x, 2 * cap))
        boxes, depth = check_square((positive, negative, edge, condition))
        total += boxes
        deepest = max(deepest, depth)
    return total, deepest
