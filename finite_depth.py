"""Reproduce the two finite-depth panels using only Python 3.10+ standard libraries.

Each column of weights is an integer. Follow a complete ideal period by
one depolarizing layer. F fidelities are the midpoint of outward-rounded
decimal bounds, rounded for display. Run: python3 finite_depth.py OUTPUT_DIR
"""
from collections import deque
import csv
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from pathlib import Path
import sys

SINGLE = [(1, 0), (0, 1), (1, 1)]      # X, Z, Y at site 0
TRIPLE = [(1, 2), (0, 5), (1, 7)]      # X0 Z1, Z0 Z2, their product
WEIGHT_NAMES = [g + '_' + p for g, axes in [('U_H_1','XZY'), ('U_HS_1','XZY'), ('U_H_3','PQR')] for p in axes]

def canonical_column(name):
    series, suffix, axis = name.partition('_')
    legacy = {'B1': 'U_H_1', 'C1': 'U_HS_1', 'B3': 'U_H_3'}
    return legacy.get(series, series) + suffix + axis

def multiply_gate(x, rule):
    # Polynomial g = u^2 f, so the representation follows the left cone edge.
    y = x ^ (x << 1) ^ (x << 3) ^ (x << 4)
    if rule in ('U_H', 'B'):
        return y
    if rule in ('U_HS', 'C'):
        return y ^ (x << 2)
    raise ValueError(f'Unknown circuit: {rule!r}')

def period(a, b, rule):
    return multiply_gate(a, rule) ^ (b << 2), a << 2

def direct(max_depth):
    probes = [('U_H', a, b) for a, b in SINGLE] + [('U_HS', a, b) for a, b in SINGLE] + [('U_H', a, b) for a, b in TRIPLE]
    counts = [0] * len(probes)
    for t in range(1, max_depth + 1):
        for i, (rule, a, b) in enumerate(probes):
            a, b = period(a, b, rule)
            probes[i] = (rule, a, b)
            counts[i] += (a | b).bit_count()
        yield t, tuple(counts)

def spatial_section(a, parity):
    a >>= parity
    result = 0
    i = 0
    while a:
        result |= (a & 1) << i
        a >>= 2
        i += 1
    return result

def successors(numerator, rule):
    # For D=1+g*y+u^4*y^2, a binary section of N/D has
    # numerator the corresponding section of N*D, since D^2=D(u^2,y^2).
    low, high = numerator
    rows = [low, high ^ multiply_gate(low, rule),
            (low << 4) ^ multiply_gate(high, rule), high << 4]
    return [(spatial_section(rows[t], i), spatial_section(rows[t+2], i))
            for t in range(2) for i in range(2)]

def dyadic_counts(rule, probes, max_n):
    # Start at period one so the 2^n selected rows are exactly 1,...,2^n.
    triples = []
    for a, b in probes:
        a, b = period(a, b, rule)
        x = (a, b << 2)
        z = (b, multiply_gate(b, rule) ^ (a << 2))
        triples.append([x, z, (x[0] ^ z[0], x[1] ^ z[1])])
    seeds = [s for triple in triples for s in triple]
    pending = deque(dict.fromkeys(seeds))
    graph = {}
    while pending:
        s = pending.popleft()
        if s not in graph:
            graph[s] = successors(s, rule)
            pending.extend(y for y in graph[s] if y not in graph)
    # One row: D(u,0)=1 so the numerator alone supplies the coefficients.
    h = {s:s[0].bit_count() for s in graph}
    for n in range(max_n+1):
        totals = [sum(h[s] for s in triple) for triple in triples]
        assert all(v % 2 == 0 for v in totals)
        yield tuple(v//2 for v in totals)    # |a union b|=(|a|+|b|+|a+b|)/2
        h = {s:sum(h[v] for v in children) for s, children in graph.items()}

def fidelity_bounds(n, divisor, counts):
    # Decimal.ln and exp are correctly rounded in ROUND_HALF_EVEN. Widen
    # endpoint transcendental evaluations by one ulp and direct the arithmetic.
    with localcontext() as ctx:
        ctx.prec = 58
        ctx.rounding = ROUND_HALF_EVEN
        log2 = D(2).ln()
        lo_log, hi_log = log2.next_minus(), log2.next_plus()
        scale = D(divisor * (1 << (2*n)))
        ctx.rounding = ROUND_FLOOR
        x = lo_log * n
        lo_g = x * x / scale
        ctx.rounding = ROUND_CEILING
        x = hi_log * n
        hi_g = x * x / scale
        lows, highs = [], []
        for w in counts:
            ctx.rounding = ROUND_CEILING
            hi_exposure = hi_g * w
            ctx.rounding = ROUND_FLOOR
            lo_exposure = lo_g * w
            ctx.rounding = ROUND_HALF_EVEN
            lows.append(hi_exposure.copy_negate().exp().next_minus())
            highs.append(lo_exposure.copy_negate().exp().next_plus())
        ctx.rounding = ROUND_FLOOR
        lo = (D(1) + sum(lows)) / 4
        ctx.rounding = ROUND_CEILING
        hi = (D(1) + sum(highs)) / 4
        return lo, hi

def data_row(index, n, divisor, counts):
    bands = [fidelity_bounds(n, divisor, counts[i:i+3]) for i in (0,3,6)]
    mid = [format((a+b)/2, '.12f') for a,b in bands]
    return [index, *mid, *counts], bands

def certifies_split(bands):
    return bands[0][1] <= D('0.5') and min(bands[1][0], bands[2][0]) > D('0.5')

def write_panels(directory):
    directory.mkdir(parents=True, exist_ok=True)
    small = dict(direct(127))
    with (directory/'moderate.csv').open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['t','U_H_1','U_HS_1','U_H_3',*WEIGHT_NAMES])
        visible = []
        for t in range(64,128):
            row,bands = data_row(t,6,32,small[t])
            writer.writerow(row)
            if t == 76:
                assert bands[0][0] > D('0.5')  # U_H_1 is above threshold at all earlier depths.
            if t == 83:
                assert bands[1][1] < D('0.5')  # U_HS_1 is below threshold at all later depths.
            if certifies_split(bands):
                visible.append(t)
    assert visible == list(range(77,83))

    all_h = dyadic_counts('U_H', SINGLE+TRIPLE,320)
    all_hs = dyadic_counts('U_HS', SINGLE,320)
    with (directory/'dyadic.csv').open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['n','U_H_1','U_HS_1','U_H_3',*WEIGHT_NAMES])
        first = None
        for n,(h,hs) in enumerate(zip(all_h,all_hs)):
            if n == 0:
                continue
            counts = h[:3]+hs+h[3:]
            if 1 << n in small:
                assert small[1 << n] == counts
            row,bands = data_row(n,n,1,counts)
            writer.writerow(row)
            if n < 278:
                assert bands[1][1] < D('0.5')
            if first is None and certifies_split(bands):
                first = n
    assert first == 278

if __name__ == '__main__':
    write_panels(Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd())
