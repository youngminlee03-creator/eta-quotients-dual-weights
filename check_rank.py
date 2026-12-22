"""Check Step 3 for every Step 2 choice by integer row elimination.

Only the input data for Steps 1 and 2 are taken from classify.py.
This check ignores all required nonzero conditions, including the conditions
on endpoints. It does not call space(), restrict(), lines(), or identity().
"""
from collections import Counter
from math import gcd

import classify as c


def add(echelon, row):
    """Adjoin an equation, using fraction-free row operations over Q."""
    for pivot, basis_row in echelon:
        if row[pivot]:
            u, v = basis_row[pivot], row[pivot]
            row = tuple(u*x-v*y for x, y in zip(row, basis_row))
    g = gcd(*row)
    if not g:
        return echelon
    j = next(i for i, a in enumerate(row) if a)
    return echelon + ((j, tuple(a//g for a in row)),)


def check(n, k, shape, weights):
    support = tuple(u << j for u, lo, hi, mode in shape for j in range(lo, hi+1))
    r = len(support)
    eqs = ()
    for u, lo, hi, mode in shape:
        if mode:
            a, b, d = u << lo, u << (lo+1), u << hi
            eqs = add(eqs, tuple(int(t == a)-int(t == d) for t in support))
            if mode == 2:
                eqs = add(eqs, tuple(3*int(t == a)+int(t == b) for t in support))
    if k == 1:
        eqs = add(eqs, (1,)*r)
    cases = sorted(zip(weights, c.divisors(n)), reverse=True)
    # A nonzero rescaling of each row is harmless for a rank test.
    rows = [tuple(n*gcd(d,t)**2//t for t in support) for w,d in cases]
    suffix = [0]*(len(cases)+1)
    for j in range(len(cases)-1,-1,-1):
        suffix[j] = suffix[j+1]+cases[j][0]

    def visit(j, echelon, needed, selected):
        if r-len(echelon) <= 1 or suffix[j] < needed:
            return
        if needed <= 0:
            raise ArithmeticError((n,k,shape,selected,r-len(echelon)))
        w, d = cases[j]
        visit(j+1, add(echelon,rows[j]), needed-w, selected+(d,))
        visit(j+1, echelon, needed, selected)

    visit(0,eqs,k*c.index(n)//6,())


def main():
    counts = Counter()
    for n,k,m in c.levels():
        for u in c.odd_supports(m,k):
            for shape,weights in c.shapes(n,k,u):
                check(n,k,shape,weights)
                counts[k] += 1
    print("Step 2 choices by k:", sorted(counts.items()))
    if sum(counts.values()) != 10032:
        raise ValueError("Unexpected number of choices")
    print("All 10032 choices passed. No set of weight at least T leaves dimension >= 2.")


if __name__ == "__main__":
    main()
