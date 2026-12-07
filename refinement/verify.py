#!/usr/bin/env python3
"""Check a numerical exponent in the Althoefer and BSSZ sum-product argument."""

import argparse
from fractions import Fraction

from flint import arb, ctx


def ball(value):
    return arb(value.numerator) / arb(value.denominator)


def margins(discriminant, s, regulator, y, log_x, factor, saving):
    if not (discriminant > 1 and s > 1 and regulator > 0 and y >= 1 and log_x > 0
            and 0 < factor < 1 and saving > 0):
        raise ValueError("expected positive parameters, C and s above 1, and 0 < q < 1")
    c, s, regulator, y, log_x, factor, saving = map(
        ball, (discriminant, s, regulator, y, log_x, factor, saving)
    )
    epsilon = ball(Fraction("0.2360679774"))
    phi = (1 + arb(5).sqrt()) / 2
    if not (1 + epsilon < phi * (1 - epsilon) and 2 / phi.log() < ball(Fraction(104, 25))):
        raise ArithmeticError("could not enclose the unit separation constants")
    regulator_factor = s.zeta() * (s / 2).gamma() * ((c / arb.pi()).log() * s / 2).exp() / 2
    m2 = regulator**2 * c / epsilon**2
    m1 = 4 * (1 + epsilon) * m2
    x_upper = log_x.exp()
    x_lower = x_upper - 1  # floor(exp(log_x)) lies between these two values.
    if not x_lower > 0:
        raise ValueError("could not certify X > 0")
    product = 4 * regulator / y
    additive = (m1 * y.exp() / x_lower + m2 / x_lower**2) / y**2
    growth = (ball(Fraction(104, 25)) * y + 1).log() + (2 * epsilon * x_upper + 1).log()
    return {
        "regulator slack": regulator - regulator_factor,
        "product slack": factor - product,
        "sum slack": factor - additive,
        "exponent slack": -factor.log() - saving * growth,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("discriminant", "s", "regulator", "y", "log_x", "factor", "saving"):
        parser.add_argument(key, type=Fraction)
    args = parser.parse_args()
    ctx.prec = 256
    try:
        result = margins(**vars(args))
    except ValueError as exc:
        parser.exit(2, f"invalid certificate: {exc}\n")
    for key, value in result.items():
        print(f"{key}: {value.str(42)}")
    if not all(value > 0 for value in result.values()):
        parser.exit(1, "certificate failed\n")
    print(f"certified exponent <= {2 - args.saving}")
    print("uses the cited construction and a totally real tower at the supplied discriminant bound")


if __name__ == "__main__":
    main()
