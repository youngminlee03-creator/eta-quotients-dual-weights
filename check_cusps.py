"""Verify Step 4 from the CSV alone, using cusp orders and leading terms.

The order of the derivative at a cusp is computed by the formula proved in
Section 3, including the two possible corrections at the prime 2. The test
certifies the supplied identities. Exhaustiveness is checked separately.
"""

import argparse
import csv
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def v2(t):
    return (t & -t).bit_length() - 1


def jump(d, a, blocks, row):
    """Return J_d. Each block lists the active indices with a fixed odd part."""
    if sum(row[t] * a[t] for t in a) != 0:
        return 0
    values = []
    i = v2(d)
    for indices in blocks.values():
        first, last = indices[0], indices[-1]
        order = min(row[t] for t in indices)
        if (v2(first) == i-1 and v2(last) == i+1 and a[first] == a[last]):
            order *= 4 if a[2*first] == -3*a[first] else 2
        values.append(order)
    return min(values)


def check(record):
    n, k = int(record["N"]), int(record["k"])
    require(n > 0 and k > 0, "expected positive N and k")
    ds = [d for d in range(1, n+1) if n % d == 0]
    r = tuple(map(int, record["r"].split()))
    s = tuple(map(int, record["s"].split()))
    require(len(r) == len(s) == len(ds), "incorrect vector length")
    require(sum(r) == 2-2*k and sum(s) == 2+2*k, "incorrect weights")
    a = dict(zip(ds, r))
    b = {t: y-x for t, x, y in zip(ds, r, s)}
    support = [t for t in ds if a[t]]
    require(support and gcd(*support) == 1, "zero or imprimitive input")
    require(lcm(*support) == n, "incorrect input level")
    if k == 1:
        require(gcd(*r) == 1 and a[support[0]] > 0, "unnormalized representative")

    # Modularity of g/f with weight 2k and trivial character.
    require(sum(b.values()) == 4*k, "incorrect weight of g/f")
    require(sum(t*b[t] for t in ds) % 24 == 0, "first congruence")
    require(sum((n//t)*b[t] for t in ds) % 24 == 0, "second congruence")
    # The square condition only depends on the parity of b[t], even for b[t]<0.
    square = prod(t for t in ds if b[t] % 2)
    require(isqrt(square)**2 == square, "square condition")

    blocks = {}
    for t in support:
        blocks.setdefault(t >> v2(t), []).append(t)
    for d in ds:
        width = n // gcd(n, d*d)
        row = {t: Fraction(width*gcd(d,t)**2, t) for t in ds}
        j = jump(d, a, blocks, row)
        require(sum(row[t]*b[t] for t in ds) == 24*j,
                f"cusp order mismatch for denominator {d}")

    rho = Fraction(sum(t*a[t] for t in ds), 24)
    t0 = support[0]
    expected = rho**k if rho else -a[t0]*t0**k
    require(Fraction(record["C"]) == expected, "incorrect leading constant")
    return n, k, r


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv_file", type=Path, nargs="?",
                        default=Path(__file__).with_name("solutions.csv"))
    args = parser.parse_args()
    seen = set()
    with args.csv_file.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ["N", "k", "r", "s", "C"]:
            parser.error("expected header N,k,r,s,C")
        for row in reader:
            try:
                require(None not in row and None not in row.values(), "wrong field count")
                key = check(row)
                require(key not in seen, "duplicate input")
                seen.add(key)
            except (ValueError, ZeroDivisionError) as exc:
                parser.error(f"{args.csv_file}, line {reader.line_num}: {exc}")
    if not seen:
        parser.error("empty results file")
    print(f"Verified {len(seen)} identities by modularity, cusp orders and leading terms.")


if __name__ == "__main__":
    main()
