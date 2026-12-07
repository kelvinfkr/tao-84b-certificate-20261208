#!/usr/bin/env python3
"""Exact checks on FS residue-field witnesses and the two GS inequalities."""
from fractions import Fraction
from math import isqrt

QUARTIC = (1, 0, -9, 0, 19)
ETA = (-534, -684, 2868, 5643)
RADICANDS = (
    (1, 0, -2), (2, -1, -10, 10), (3,), (10, -16, -56, 95),
    (3, 0, -8), (1, -4, 5), (1, 0, -1), (2, -3, -10, 22),
)
PUBLISHED = {
    (29, 17): 87, (61, 12): 226, (61, 29): 168, (109, 61): 249,
    (139, 91): 182, (149, 34): 39, (149, 115): 167, (151, 66): 7,
}


def value(coeffs, x):
    result = 0
    for coefficient in coeffs:
        result = result * x + coefficient
    return result


def prime(n):
    return n > 1 and all(n % factor for factor in range(2, isqrt(n) + 1))


def slope(s):
    return 4 * s**3 - 18 * s


def mask(p, s):
    if value(QUARTIC, s) % p or slope(s) % p == 0:
        return None
    squares = {x*x % p for x in range(1, p)}
    if value(ETA, s) % p not in squares:
        return None
    residues = [value(b, s) % p for b in RADICANDS]
    if 0 in residues:
        return None
    return sum(1 << i for i, residue in enumerate(residues) if residue not in squares)


def span_size(rows):
    # Construct the span explicitly. There are only 256 possible vectors.
    span = {0}
    for row in rows:
        span |= {v ^ row for v in span}
    return len(span)


def main():
    published = {}
    for p, s in PUBLISHED:
        assert prime(p) and p != 2
        published[p, s] = mask(p, s)
    assert published == PUBLISHED and span_size(published.values()) == 256
    print("Published masks, recomputed by enumerating squares:", published)
    print("Published mask rank: 8")

    witnesses = {}
    for p in range(3, 400):
        if not prime(p):
            continue
        for s in range(p):
            if (p, s) in published:
                continue
            row = mask(p, s)
            if row is not None and span_size([*witnesses.values(), row]) > 2**len(witnesses):
                witnesses[p, s] = row
        if len(witnesses) == 8:
            break
    assert span_size(witnesses.values()) == 256
    print("Disjoint full-rank witness set:", witnesses)

    p, s = 11, -1
    e_at_s = value(ETA, s) % p
    f_at_s = value(QUARTIC, s)
    assert prime(p) and f_at_s % p == 0 and f_at_s % p**2 != 0 and slope(s) % p != 0
    assert e_at_s != 0 and pow(e_at_s, (p-1)//2, p) == p-1
    assert (s-1) % p != 0
    print(f"At simple root -1 mod 11: f(-1)={f_at_s}, f'(-1)={slope(s)}, eta(-1)={e_at_s} mod 11")
    print("Local K/k is unramified quadratic; v_11(y^2-1)=1 at this prime; norm=121.")

    # FS r <= d+8 after cutting, and d^2/4-(d+8)=(d-8)(d+4)/4.
    assert 1 - 8 * Fraction(1, 4) + 16 * Fraction(1, 4)**2 == 0
    t = Fraction(2, 9)
    hmr = 1 - 9*t + 20*t**2 + t**4
    assert hmr == Fraction(-65, 6561)
    print("FS GS boundary at t=1/4: 0; HMR refined GS polynomial at t=2/9:", hmr)
    print("PASS")


if __name__ == "__main__":
    main()
