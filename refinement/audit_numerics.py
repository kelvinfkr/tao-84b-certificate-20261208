#!/usr/bin/env python3
"""Rigorous 84b replay. Decimal inputs are exact rationals, enclosed in Arb."""
from dataclasses import dataclass, replace
from fractions import Fraction

import flint
from flint import arb, ctx, fmpq


@dataclass(frozen=True)
class Parameters:
    name: str
    discriminant: str
    s: str
    regulator_cap: str
    y: int
    log_x: str
    q: str
    saving: str


HMR = Parameters("HMR", "857.57", "1.37197", "101.95608", 1124,
                 "1131.455", "0.36283303", "0.00088996")
FS = Parameters("FS", "833.243646812032", "1.37382", "99.96184", 1102,
                "1109.426", "0.36283790", "0.00090751")
EPSILON = "0.2360679774"


def point(value):
    rational = Fraction(value)
    return arb(fmpq(rational.numerator, rational.denominator))


def show(label, value):
    print(f"{label} = {value.str(34)}")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def integer_x(log_x):
    saved = ctx.dps
    try:
        # Enough digits to resolve a floor of a roughly 492-digit integer.
        ctx.dps = 650
        enclosure = point(log_x).exp()
        floor = enclosure.floor().unique_fmpz()
        require(floor is not None, "floor is not certified")
        floor = int(floor)
        require(enclosure > arb(floor) and enclosure < arb(floor + 1),
                "floor endpoints not strictly verified")
        return floor
    finally:
        ctx.dps = saved


def replay(p, *, reject=False):
    print(f"\n{p}")
    eps = point(EPSILON)
    q = point(p.q)
    c = point(p.saving)
    r = point(p.regulator_cap)
    d_bound = point(p.discriminant)
    s = point(p.s)
    y = p.y
    x = integer_x(p.log_x)
    print(f"floor(exp(log_x)) = {x}")
    exp_x = point(p.log_x).exp()
    min_x = exp_x - 1
    require(min_x > 0 and eps * min_x > 1 and y >= 1, "lattice radii")
    require(s > 1 and 0 < q < 1 and c > 0, "parameter ranges")

    half_s = s / 2
    base = s.zeta() * half_s.gamma() * ((d_bound / arb.pi()).log() * half_s).exp() / 2
    product = 4 * r / y
    coefficient = r**2 * d_bound / (eps * y)**2
    sum_exact = coefficient * (4 * (1 + eps) * arb(y).exp() / arb(x) + 1 / arb(x)**2)
    sum_worst = coefficient * (4 * (1 + eps) * arb(y).exp() / min_x + 1 / min_x**2)
    l_units = (point("4.16") * y + 1).log()
    l_exact = l_units + (2 * eps * arb(x) + 1).log()
    l_worst = l_units + (2 * eps * exp_x + 1).log()

    show("f(s)", base)
    show("4R/Y", product)
    show("sum base, floor", sum_exact)
    show("sum base, interval-floor upper surrogate", sum_worst)
    show("L, floor", l_exact)
    show("L, interval-floor upper surrogate", l_worst)
    show("safe growth base eps*X*Y/(sqrt(D)*R)", eps * arb(x) * y / (d_bound.sqrt() * r))
    require(eps * arb(x) * y / (d_bound.sqrt() * r) > 1, "growth base <= 1")

    for label, gap in (
        ("R - f(s)", r - base),
        ("q - 4R/Y", q - product),
        ("q - sum base, floor", q - sum_exact),
        ("q - sum base, interval floor", q - sum_worst),
    ):
        show(label, gap)
        require(gap > 0, label)

    for label, ceiling in (("floor", l_exact), ("interval floor", l_worst)):
        margin = -q.log() - c * ceiling
        show(f"-log(q) - c*L, {label}", margin)
        require(margin < 0 if reject else margin > 0, f"exponent margin, {label}")

    show("maximum c with fixed q and exact floor", -q.log() / l_exact)
    if reject:
        # Even the product constraint alone prevents rescuing this threshold
        # by shrinking q with the same R, Y, X and translation estimate.
        margin = -product.log() - c * l_exact
        show("-log(4R/Y) - c*L, floor", margin)
        require(margin < 0, "negative control could pass after changing q")
    print("EXPECTED REJECTION" if reject else "PASS")


def main():
    ctx.dps = 100
    print("python-flint", flint.__version__, "Arb decimal precision", ctx.dps)
    eps = point(EPSILON)
    phi = (1 + arb(5).sqrt()) / 2
    directness = phi - (1 + eps) / (1 - eps)
    packing = point("4.16") - 2 / phi.log()
    show("phi - (1+eps)/(1-eps)", directness)
    show("4.16 - 2/log(phi)", packing)
    require(directness > 0 and packing > 0, "common constants")
    replay(HMR)
    replay(FS)
    replay(replace(FS, name="FS stronger fixed-parameter control", saving="0.00090753"),
           reject=True)

    listed = Fraction("1.9993")
    endpoints = [2 - Fraction(p.saving) for p in (HMR, FS)]
    for p, cap in zip((HMR, FS), endpoints):
        print(f"{p.name} exact upper bound = {cap}; exact improvement = {listed - cap}")
    print("FS improvement over HMR candidate =", endpoints[0] - endpoints[1])


if __name__ == "__main__":
    main()
