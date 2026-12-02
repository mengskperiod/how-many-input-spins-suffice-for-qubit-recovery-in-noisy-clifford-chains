#!/usr/bin/env python3
"""Period-end cumulative Pauli site counts by bivariate Cartier sections.

The row s=0 of the two generating functions is the state *after one
period*, so T rows count periods 1,...,T. Given the site polynomials (a,b)
and f, their numerators are (fa+b)+za and a+zb, respectively, over the
common denominator D=1+zf+z^2, in GF(2). If N/D is a generating function,
N/D=ND/D^2. Taking coefficients with time/space parities (i,j) therefore
replaces N by section_ij(ND) and leaves D unchanged. Section the two
numerators together; at each terminal state count the union of the sites
in their zeroth-time rows. Negative spatial coordinates have ordinary
Euclidean remainders. Splitting is on the infinite lattice.

Each level of the finite graph aggregates four disjoint residue classes.
All printed W values are integers. The finite witness comparisons use
outward interval arithmetic, not rounded printed fidelities.
"""

import argparse
import csv
import sys
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING, localcontext

BARE = (((0,), ()), ((), (0,)), ((0,), (0,)))
# P=X0 Z1, Q=Z0 Z2, and PQ up to phase.
ENCODED = (((0,), (1,)), ((), (0, 2)), ((0,), (0, 1, 2)))


def terms(poly, time):
    return frozenset((time, site) for site in poly)


def multiply(left, right):
    product = set()
    for t1, x1 in left:
        for t2, x2 in right:
            product.symmetric_difference_update(((t1+t2, x1+x2),))
    return frozenset(product)


def section(poly, time_parity, site_parity):
    return frozenset((t//2, x//2) for t, x in poly
                     if t % 2 == time_parity and x % 2 == site_parity)


class Graph:
    def __init__(self, offsets, probes):
        f = terms(offsets, 0)
        denominator = frozenset({(0, 0), (2, 0)}) | terms(offsets, 1)
        roots = []
        for a, b in probes:
            first = multiply(f, terms(a, 0)) ^ terms(b, 0)
            roots.append((first | terms(a, 1), terms(a, 0) | terms(b, 1)))
        states = list(dict.fromkeys(roots))
        index = {state: i for i, state in enumerate(states)}
        self.roots = [index[state] for state in roots]
        self.transitions = []
        cursor = 0
        while cursor < len(states):
            x, z = states[cursor]
            nx, nz = multiply(x, denominator), multiply(z, denominator)
            successors = []
            for i in range(2):
                for j in range(2):
                    child = (section(nx, i, j), section(nz, i, j))
                    if child not in index:
                        index[child] = len(states)
                        states.append(child)
                    successors.append(index[child])
            self.transitions.append(successors)
            cursor += 1
        self.initial = [sum(t == 0 for t, site in (x | z)) for x, z in states]

    def dyadic(self, max_n):
        counts = self.initial
        for n in range(max_n+1):
            yield tuple(counts[j] for j in self.roots)
            counts = [sum(counts[j] for j in row) for row in self.transitions]


def fidelity_bounds(weights, n):
    """Enclose (1+sum_i exp(-W_i (n ln(2)/2^n)^2))/4."""
    with localcontext() as ctx:
        ctx.prec = 48
        ctx.Emin = -999999999
        ctx.Emax = 999999999
        # ln and exp are correctly rounded to nearest by Python Decimal.
        # Adjacent representable decimals enclose each transcendental value.
        log_two = Decimal(2).ln()
        lower_log, upper_log = log_two.next_minus(), log_two.next_plus()
        def gamma(log_bound, rounding):
            ctx.rounding = rounding
            factor = log_bound * n / Decimal(1 << n)
            return factor * factor
        gamma_lo = gamma(lower_log, ROUND_FLOOR)
        gamma_hi = gamma(upper_log, ROUND_CEILING)
        ctx.rounding = ROUND_CEILING
        exponent_hi = [Decimal(w)*gamma_hi for w in weights]
        ctx.rounding = ROUND_FLOOR
        exponent_lo = [Decimal(w)*gamma_lo for w in weights]
        eta_lo = [w.copy_negate().exp().next_minus() for w in exponent_hi]
        eta_hi = [w.copy_negate().exp().next_plus() for w in exponent_lo]
        ctx.rounding = ROUND_FLOOR
        lo = (1+sum(eta_lo))/4
        ctx.rounding = ROUND_CEILING
        hi = (1+sum(eta_hi))/4
        return lo, hi


def rows(max_n):
    h = Graph((-2, -1, 1, 2), BARE+ENCODED)
    hs = Graph((-2, -1, 0, 1, 2), BARE)
    for n, (single_and_triple, single_hs) in enumerate(zip(h.dyadic(max_n), hs.dyadic(max_n))):
        yield n, single_and_triple[:3], single_hs, single_and_triple[3:]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--max-n', type=int, default=278,
                    help='scan t=T=2^n from n=0 to this exponent (default 278)')
    ap.add_argument('--csv', help='write all integer weights and interval endpoints; use - for stdout')
    opt = ap.parse_args()
    if opt.max_n < 0:
        ap.error('--max-n must be nonnegative')
    csv_stream = None
    if opt.csv:
        csv_stream = sys.stdout if opt.csv=='-' else open(opt.csv, 'w', newline='')
        fields = ['n','t','W_U_H_1_X','W_U_H_1_Z','W_U_H_1_Y','W_U_HS_1_X','W_U_HS_1_Z',
                  'W_U_HS_1_Y','W_U_H_3_P','W_U_H_3_Q','W_U_H_3_R']
        for label in ('U_H_1','U_HS_1','U_H_3'):
            fields.extend((label+'_F_lo', label+'_F_hi'))
        writer = csv.writer(csv_stream)
        writer.writerow(fields)
    threshold = Decimal('0.5')
    first = None
    for n, wh, whs, wt in rows(opt.max_n):
        bounds = [fidelity_bounds(w, n) for w in (wh,whs,wt)]
        if csv_stream:
            writer.writerow([n,1<<n,*wh,*whs,*wt]+[v for interval in bounds for v in interval])
        signs = []
        for lo, hi in bounds:
            if hi < threshold:
                signs.append(False)
            elif lo > threshold:
                signs.append(True)
            else:
                raise ArithmeticError('F=1/2 threshold not resolved by decimal enclosures')
        if signs == [False, True, True] and first is None:
            first = n
        if n in (1, 277, 278):
            print('n=%d'%n, *[str(low)[:18] for low,hi in bounds], file=sys.stderr)
    if csv_stream not in (None,sys.stdout):
        csv_stream.close()
    print('First U_H_1<1/2<U_HS_1 and U_H_3>1/2 at dyadic anchor:',first, file=sys.stderr)


if __name__ == '__main__':
    main()
