#!/usr/bin/env python3
"""Independently verify the two frozen 84b refinements with Arb balls."""

import hashlib
import json
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

from flint import __version__, arb, ctx, fmpq


INPUT = Path(__file__).with_name("signed-parameters.json")
INPUT_SHA256 = "5535794ce27353b23bc2db89c15bd864bc7b2f4b96a0bfc063720a4fffd64ce3"
EPSILON = Fraction("0.2360679774")
GRID_STEP = Fraction("0.00000000001")
PUBLIC = Fraction("1.9993")
PREVIOUS = {"HMR": Fraction("1.99911004"), "FS": Fraction("1.99909249")}
CLAIMED = {"HMR": Fraction("1.99911002956"), "FS": Fraction("1.99909247608")}


def ball(value):
    rational = Fraction(value)
    return arb(fmpq(rational.numerator, rational.denominator))


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def sign(label, enclosure, *, negative=False):
    print(f"{label} = {enclosure.str(24)}")
    certified = enclosure < 0 if negative else enclosure > 0
    require(certified, f"uncertified sign for {label}")


def audit(name, proposal):
    print(f"\n{name}")
    cap, s, regulator, radius, log_x, q, c = map(Fraction, proposal["parameters"])
    print("(D, s, R, Y, ell, q, c) =", tuple(map(str, (cap, s, regulator, radius, log_x, q, c))))
    require(cap > 1 and s > 1 and regulator > 0 and radius > 1 and log_x > 0,
            "field, regulator or radius range")
    require(0 < q < 1 and c > 0, "density or exponent range")
    if name == "HMR":
        require(cap == Fraction("857.57"), "HMR tower input changed")
        require(13 * 43877301079692647552556883635770629**2 < cap**24, "HMR cap")
    else:
        require(cap == Fraction("833.243646812032"), "FS tower input changed")
        require(232367875875013824000000 < cap**8, "FS cap")

    exp_log_x = ball(log_x).exp()
    floor_lo = exp_log_x.lower().floor().unique_fmpz()
    floor_hi = exp_log_x.upper().floor().unique_fmpz()
    require(floor_lo is not None and floor_lo == floor_hi, "unresolved floor of exp(ell)")
    x = int(floor_lo)
    print(f"X = {x}")
    sign("exp(ell) - X", exp_log_x - arb(x))
    sign("X + 1 - exp(ell)", arb(x + 1) - exp_log_x)
    additive_radius = EPSILON * x
    require(additive_radius > 1, "epsilon * X <= 1")
    require((additive_radius * radius) ** 2 > cap * regulator**2, "growth base <= 1")
    sign("log growth base", (ball(additive_radius * radius / regulator) / ball(cap).sqrt()).log())

    half_s = ball(s / 2)
    regulator_base = ((ball(cap) / arb.pi()) ** half_s) * half_s.gamma() * ball(s).zeta() / 2
    sign("R - f(s)", ball(regulator) - regulator_base)
    product_base = 4 * regulator / radius
    sign("q - 4R/Y", ball(q - product_base))
    sum_base = (
        ball(4 * (1 + EPSILON)) * ball(radius).exp() / arb(x) + ball(Fraction(1, x**2))
    ) * ball(cap * (regulator / (EPSILON * radius)) ** 2)
    sign("q - S", ball(q) - sum_base)

    log_size_base = ball((1 + Fraction("4.16") * radius) * (1 + 2 * additive_radius)).log()
    density_saving = -ball(q).log()
    sign("-log(q) - cL", density_saving - ball(c) * log_size_base)
    stronger_c = ball(c + GRID_STEP)
    sign("-log(q) - (c + 1e-11)L", density_saving - stronger_c * log_size_base, negative=True)
    sign("-log(4R/Y) - (c + 1e-11)L", -ball(product_base).log() - stronger_c * log_size_base,
         negative=True)

    bound = 2 - c
    require(bound == Fraction(proposal["value"]) == CLAIMED[name], "claimed exponent mismatch")
    comparisons = {"bound": bound, "improvement over pinned public bound": PUBLIC - bound,
                   "improvement over previous audit": PREVIOUS[name] - bound}
    require(bound < PUBLIC and bound < PREVIOUS[name], "claimed record comparison failed")
    for label, value in comparisons.items():
        print(f"{label} = {Decimal(value.numerator) / Decimal(value.denominator):f} ({value})")
    print(f"{name} PASS, adjacent stronger threshold rejected")
    return bound


def main():
    ctx.dps = 650
    raw = INPUT.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == INPUT_SHA256, "frozen input hash changed")
    proposals = json.loads(raw)["strict_frozen_proposals"]
    print(f"python-flint {__version__}, Arb decimal precision {ctx.dps}")
    require(0 < EPSILON < 1, "epsilon range")
    phi = (1 + arb(5).sqrt()) / 2
    sign("phi - (1 + epsilon)/(1 - epsilon)", phi - ball((1 + EPSILON) / (1 - EPSILON)))
    sign("4.16 - 2/log(phi)", ball("4.16") - 2 / phi.log())
    hmr = audit("HMR", proposals["HMR"])
    fs = audit("FS", proposals["FS"])
    require(fs < hmr, "starred FS candidate should give a lower upper bound")
    print(f"FS improvement over refined HMR = {hmr - fs}")


if __name__ == "__main__":
    main()
