#!/usr/bin/env python3.12
# -*- coding: utf-8 -*-
"""Corte 25 (exploratorio): autopsia exacta del contraejemplo (A,B) en p=2.

Reproduce:
  - igualdad de R_M(n) para A y B;
  - Z_J en p=2 para n=3,5,7;
  - familias de modos que aportan el término t^2;
  - SNF y rango F2 de las submatrices de soporte;
  - momentos M0=R_M, V=sum e*[t^e], W=sum e^2*[t^e].

Python 3.12 -B, stdlib only, int exacto.
"""
from __future__ import annotations

import collections
import importlib.util
import itertools
import sys
from pathlib import Path

LIB = Path('/Users/marlene/archivo-frio/nota_torsion_resonante_corte24/lib/torsion_resonante_corte23.py')
spec = importlib.util.spec_from_file_location('c23', LIB)
c23 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c23)

D = 7
A = [[0, 0, 1, 1, 0, 1], [1, 0, 1, 1, 0, 1], [0, 1, 0, 1, 0, 0],
     [0, 1, 0, 0, 1, 0], [1, 0, 0, 1, 1, 1], [1, 0, 0, 0, 1, 0]]
B = [[1, 0, 1, 0, 1, 1], [0, 1, 0, 1, 1, 0], [0, 1, 0, 1, 1, 1],
     [0, 0, 1, 0, 1, 0], [1, 0, 1, 0, 0, 0], [1, 1, 0, 0, 0, 0]]


def curve(terms, upto=60):
    return tuple(int(c23.eval_terms(terms, n)) for n in range(1, upto + 1))


def moments(z):
    m0 = sum(v for e, v in z.items() if e > 0)
    v1 = sum(e * v for e, v in z.items() if e > 0)
    v2 = sum(e * e * v for e, v in z.items() if e > 0)
    return m0, v1, v2


def f2_rank(rows):
    rows = [[x % 2 for x in r] for r in rows]
    m = len(rows)
    n = len(rows[0]) if m else 0
    rank = 0
    for c in range(n):
        piv = next((i for i in range(rank, m) if rows[i][c]), None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        for i in range(m):
            if i != rank and rows[i][c]:
                rows[i] = [(rows[i][j] ^ rows[rank][j]) for j in range(n)]
        rank += 1
    return rank


def t2_families(M, n, p=2):
    sets = c23.sets_of_matrix(M, D)
    fam = collections.Counter()
    examples = {}
    for q in itertools.product(range(n), repeat=D):
        Z = tuple(c for c in range(D) if q[c] == 0)
        if not Z:
            continue
        active = tuple(j for j, S in enumerate(sets)
                       if sum(q[c] for c in S) % n != 0)
        rows = [[1 if c in sets[j] else 0 for c in Z] for j in active]
        rows = [r for r in rows if any(r)]
        if not rows:
            continue
        rank = c23.bareiss_rank(rows)
        vals = tuple(int(v) for v in c23.snf_valuations_p(rows, p, 10))
        exps = tuple([1] * (rank - len(vals)) + [1 + v for v in vals])
        if any(e >= 2 for e in exps):
            key = (Z, active, exps, vals)
            fam[key] += 1
            examples.setdefault(key, rows)
    return fam, examples


def main():
    print('== 1. Igualdad de R_M(n) ==')
    ta = c23.RMFormula(A, D).symbolic()
    tb = c23.RMFormula(B, D).symbolic()
    print('periodo A/B:', c23.terms_period(ta), c23.terms_period(tb))
    print('grado A/B:', max(e for e, _ in ta), max(e for e, _ in tb))
    print('R_M(2..8) A:', [int(c23.eval_terms(ta, n)) for n in range(2, 9)])
    print('R_M(2..8) B:', [int(c23.eval_terms(tb, n)) for n in range(2, 9)])
    print('curva R_M(1..60) igual:', curve(ta) == curve(tb))

    print('\n== 2. Z_J y momentos (p=2) ==')
    for n in (3, 5, 7):
        za, _ = c23.fast_profile(A, n, 2, 1)
        zb, _ = c23.fast_profile(B, n, 2, 1)
        print('n=%d  A=%s  M0,V,W=%s  | B=%s  M0,V,W=%s'
              % (n, c23.fmt_dict(za), moments(za), c23.fmt_dict(zb), moments(zb)))
        print('     [t^2](A)=%d (n-1)^2=%d ; [t^2](B)=%d (n-1)^3=%d'
              % (za.get(2, 0), (n - 1) ** 2, zb.get(2, 0), (n - 1) ** 3))

    print('\n== 3. Familias de modos que producen t^2 ==')
    for label, M in [('A', A), ('B', B)]:
        for n in (3, 5, 7):
            fam, ex = t2_families(M, n)
            total = sum(mult * sum(1 for e in k[2] if e >= 2)
                        for k, mult in fam.items())
            print('%s n=%d total_t2=%d' % (label, n, total))
            for key, mult in sorted(fam.items(),
                                    key=lambda kv: (len(kv[0][0]), kv[0][0], kv[0][1])):
                Z, active, exps, vals = key
                rows = ex[key]
                snf = c23.snf_invariants([r[:] for r in rows])
                print('  Z=%s |Z|=%d active=%s exps=%s vals=%s mult=%d snf=%s'
                      % (Z, len(Z), active, exps, vals, mult, snf))

    print('\n== 4. Submatrices testigo: SNF vs rango F2 ==')
    witness = [
        ('A_tri_pendant_4x4', [[0, 1, 1, 0], [1, 0, 1, 0], [1, 0, 0, 1], [0, 0, 1, 1]]),
        ('B_triangle_3x3', [[1, 0, 1], [0, 1, 1], [1, 1, 0]]),
    ]
    for name, M in witness:
        r2 = f2_rank(M)
        snf = c23.snf_invariants([r[:] for r in M])
        print('%s: square=%d, rank_F2=%d, nullity_F2=%d, SNF=%s, det=%d'
              % (name, len(M), r2, len(M) - r2, snf, c23.det_bareiss(M)))

    print('\n== 5. Diferencia de momentos (A - B) ==')
    for n in (3, 5, 7):
        za, _ = c23.fast_profile(A, n, 2, 1)
        zb, _ = c23.fast_profile(B, n, 2, 1)
        da = moments(za); db = moments(zb)
        print('n=%d delta(M0,V,W)=%s' % (n, tuple(da[i] - db[i] for i in range(3))))


if __name__ == '__main__':
    main()
