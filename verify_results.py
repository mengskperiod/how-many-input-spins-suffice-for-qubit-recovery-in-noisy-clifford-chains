"""Independently check published integer counts and the finite threshold certificates."""
import csv
import subprocess
import tempfile
from decimal import Decimal as D, localcontext, ROUND_CEILING, ROUND_FLOOR
from pathlib import Path

import finite_depth as main_counts
import verify_dyadic

BASE = Path(__file__).resolve().parent

def read_csv(name):
    with (BASE/name).open(newline='') as src:
        reader = csv.DictReader(src)
        reader.fieldnames = [main_counts.canonical_column(name) for name in reader.fieldnames]
        return list(reader)

def endpoint_bounds(weights, gamma):
    # Both gamma values used here are terminating decimals.
    with localcontext() as ctx:
        ctx.prec = 58
        endpoints = [(-gamma * w).exp() for w in weights]
        lo = [x.next_minus() for x in endpoints]
        hi = [x.next_plus() for x in endpoints]
        ctx.rounding = ROUND_FLOOR
        lower = (1 + sum(lo))/4
        ctx.rounding = ROUND_CEILING
        return lower, (1 + sum(hi))/4

def run():
    direct = dict(main_counts.direct(127))
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'check-gates'
        subprocess.run(['c++','-O2','-std=c++17',str(BASE/'verify_gates.cpp'),'-o',str(exe)],check=True)
        result = subprocess.run([str(exe),'127'],check=True,capture_output=True,text=True)
        gate_rows = list(csv.reader(result.stdout.splitlines()))[1:]
    assert len(gate_rows)==127
    for record in gate_rows:
        t,*weights = map(int,record)
        assert direct[t] == tuple(weights)

    for item in read_csv('moderate.csv'):
        assert tuple(int(item[key]) for key in main_counts.WEIGHT_NAMES)==direct[int(item['t'])]
    w=direct[80]
    low_h=endpoint_bounds(w[:3],D('0.000122'))
    high_hs=endpoint_bounds(w[3:6],D('0.000139'))
    high_triple=endpoint_bounds(w[6:],D('0.000139'))
    assert low_h[1]<D('0.5')<min(high_hs[0],high_triple[0])

    csv_rows = read_csv('dyadic.csv')
    assert len(csv_rows)==320
    for n,h,hs,triple in verify_dyadic.rows(320):
        if n==0:
            continue
        item=csv_rows[n-1]
        assert int(item['n'])==n
        assert h+hs+triple==tuple(int(item[key]) for key in main_counts.WEIGHT_NAMES)
        bounds=[verify_dyadic.fidelity_bounds(group,n) for group in (h,hs,triple)]
        if n<278:
            assert bounds[1][1]<D('0.5')
        if n==278:
            assert bounds[0][1]<D('0.5')<min(bounds[1][0],bounds[2][0])
        for group,(lo,hi) in zip(('U_H_1','U_HS_1','U_H_3'),bounds):
            assert lo-D('0.0000000000005') <= D(item[group]) <= hi+D('0.0000000000005')
    print('Passed 127 direct gate depths, 320 dyadic depths, and the fixed-depth noise interval.')

if __name__ == '__main__':
    run()
