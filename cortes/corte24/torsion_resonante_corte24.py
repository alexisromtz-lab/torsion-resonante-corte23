#!/usr/bin/env python3.12
# -*- coding: utf-8 -*-
"""Corte 24: falsación de R_M completa => Z_J en 6x6 (contraejemplo exacto),
gemelos genéricos 6x6 con igual R_M/Z_J y distinta geometría/SNF, y frontera 9x9 det=8.

Python 3.12 -B, stdlib only, int exacto, cero float.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import os
import random
import sys
import time
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import torsion_resonante_corte23 as c23  # noqa: E402

D = 7  # m=6 => d=m+1
MBASE = 6

# Contraejemplo exacto (A, B) en 6x6: mismo R_M(n) para todo n, distinto Z_J 2-primario.
CE_A = [[0, 0, 1, 1, 0, 1], [1, 0, 1, 1, 0, 1], [0, 1, 0, 1, 0, 0],
        [0, 1, 0, 0, 1, 0], [1, 0, 0, 1, 1, 1], [1, 0, 0, 0, 1, 0]]
CE_B = [[1, 0, 1, 0, 1, 1], [0, 1, 0, 1, 1, 0], [0, 1, 0, 1, 1, 1],
        [0, 0, 1, 0, 1, 0], [1, 0, 1, 0, 0, 0], [1, 1, 0, 0, 0, 0]]

# Siete pares gemelos no isomorfos en 6x6 con igual R_M completa y Z_J en la rejilla sellada.
TWINS = [
    ([[1, 0, 1, 0, 1, 1], [1, 1, 1, 1, 1, 1], [1, 1, 1, 1, 0, 0], [0, 0, 0, 1, 1, 0], [1, 1, 0, 1, 0, 0], [1, 1, 1, 0, 0, 0]],
     [[1, 0, 0, 0, 1, 1], [0, 0, 0, 1, 0, 1], [1, 1, 1, 1, 1, 0], [0, 0, 0, 0, 0, 1], [1, 0, 1, 1, 0, 1], [0, 1, 0, 1, 1, 1]]),
    ([[0, 0, 1, 0, 0, 1], [1, 1, 1, 1, 1, 1], [0, 1, 1, 0, 0, 1], [1, 0, 1, 0, 1, 0], [1, 0, 0, 1, 1, 0], [0, 0, 1, 0, 1, 0]],
     [[0, 1, 1, 0, 0, 1], [1, 0, 1, 0, 1, 0], [1, 0, 1, 1, 1, 1], [1, 1, 1, 0, 1, 1], [1, 0, 1, 1, 0, 1], [0, 0, 0, 0, 0, 1]]),
    ([[1, 1, 1, 1, 0, 0], [1, 1, 0, 0, 0, 0], [0, 1, 0, 1, 1, 0], [0, 1, 1, 0, 1, 1], [1, 1, 1, 1, 1, 1], [0, 1, 0, 0, 1, 0]],
     [[0, 1, 1, 1, 1, 0], [1, 0, 1, 1, 0, 1], [0, 1, 0, 0, 1, 0], [1, 1, 1, 1, 1, 1], [0, 0, 0, 1, 0, 1], [1, 1, 1, 0, 1, 1]]),
    ([[0, 0, 1, 1, 1, 0], [0, 0, 0, 0, 1, 0], [0, 1, 0, 0, 1, 1], [0, 0, 1, 0, 1, 0], [0, 1, 0, 0, 0, 1], [1, 1, 0, 1, 0, 0]],
     [[0, 0, 1, 0, 1, 0], [1, 0, 1, 0, 1, 0], [1, 1, 1, 0, 0, 1], [0, 1, 1, 1, 1, 0], [0, 0, 0, 0, 1, 0], [1, 1, 1, 1, 1, 0]]),
    ([[1, 1, 0, 0, 0, 1], [1, 1, 0, 1, 1, 1], [0, 0, 0, 1, 0, 1], [0, 1, 1, 0, 1, 0], [1, 1, 1, 0, 1, 0], [0, 0, 0, 0, 0, 0]],
     [[1, 0, 0, 1, 1, 1], [0, 1, 1, 0, 1, 1], [1, 0, 0, 0, 1, 1], [0, 1, 1, 0, 1, 1], [0, 1, 0, 1, 0, 1], [0, 1, 1, 0, 0, 0]]),
    ([[0, 0, 1, 1, 1, 1], [0, 1, 1, 1, 1, 1], [1, 0, 1, 0, 0, 1], [0, 0, 0, 0, 1, 1], [0, 1, 0, 0, 1, 0], [1, 0, 0, 0, 1, 0]],
     [[1, 0, 1, 0, 0, 0], [0, 1, 0, 1, 0, 1], [0, 0, 0, 1, 0, 0], [0, 1, 1, 1, 1, 0], [1, 0, 0, 0, 0, 1], [1, 0, 0, 0, 1, 0]]),
    ([[0, 0, 1, 0, 1, 1], [0, 1, 0, 0, 0, 1], [1, 1, 0, 0, 1, 1], [1, 1, 1, 1, 1, 1], [0, 1, 0, 1, 0, 0], [1, 0, 1, 1, 1, 1]],
     [[1, 0, 0, 1, 0, 1], [1, 0, 1, 1, 1, 1], [1, 1, 0, 1, 0, 1], [0, 1, 1, 0, 1, 0], [1, 0, 0, 0, 1, 1], [0, 1, 1, 1, 1, 1]]),
]

GRID_TWINS = ([(p, 2) for p in (3, 5, 7, 11, 13, 97)] +
              [(p, 3) for p in (2, 5, 7)] +
              [(3, 4), (5, 4), (7, 4)] +
              [(2, 5), (3, 5), (7, 5)])


def sha_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def curve(terms, upto=360):
    return tuple(c23.eval_terms(terms, n) for n in range(1, upto + 1))


def mass(z):
    return sum(v for e, v in z.items() if e > 0)


def fmt(d):
    return "{" + ", ".join("%d: %d" % (k, d[k]) for k in sorted(d)) + "}"


def main() -> int:
    t0 = time.time()
    script = Path(__file__).resolve()
    script_sha = sha_file(script)
    lib_sha = sha_file(HERE / "lib" / "torsion_resonante_corte23.py")
    lines = [
        "CORTE 24 - FALSACION DE R_M COMPLETA => Z_J EN 6x6: CONTRAEJEMPLO EXACTO,",
        "GEMELOS GENERICOS 6x6 Y FRONTERA 9x9 det=8",
        "script_sha256=%s" % script_sha,
        "lib_corte23_sha256=%s" % lib_sha,
        "python=%s" % sys.version.split()[0],
        "",
    ]
    receipt = {
        "schema": "CORTE24/1",
        "fecha": "2026-12-22",
        "script": "torsion_resonante_corte24.py",
        "script_sha256": script_sha,
        "lib_corte23_sha256": lib_sha,
        "python": sys.version,
        "veredictos": {},
        "all_checks_passed": False,
    }
    v = receipt["veredictos"]
    ok = True

    # ------------------------------------------------------------------
    lines.append("== 1. CONTRAEJEMPLO 6x6 A R_M COMPLETA => Z_J ==")
    ta = c23.RMFormula(CE_A, D).symbolic()
    tb = c23.RMFormula(CE_B, D).symbolic()
    La, Lb = c23.terms_period(ta), c23.terms_period(tb)
    degA = max(e for e, _ in ta)
    degB = max(e for e, _ in tb)
    ok &= (La == Lb == 1 and degA == degB == 6)
    valsA = [c23.eval_terms(ta, n) for n in range(2, 9)]
    valsB = [c23.eval_terms(tb, n) for n in range(2, 9)]
    ok &= (valsA == valsB)
    ok &= (curve(ta) == curve(tb))
    lines.append("  R_M(A) y R_M(B): periodo=%d/%d, grado=%d/%d, terminos=%d/%d"
                 % (La, Lb, degA, degB, len(ta), len(tb)))
    lines.append("  R_M(2..8) = %s (iguales en A y B; polinomios de grado 6 en n)" % valsA)
    for n in (2, 3):
        ok &= (c23.eval_terms(ta, n) == c23.direct_rank_sum_Q(CE_A, n, D))
        ok &= (c23.eval_terms(tb, n) == c23.direct_rank_sum_Q(CE_B, n, D))
    ok &= (c23.geom_sig(CE_A) == c23.geom_sig(CE_B))
    invA = {"ones": sum(map(sum, CE_A)), "det": c23.det_bareiss(CE_A),
            "rank": c23.bareiss_rank(CE_A), "beta": c23.beta_support(CE_A, D)}
    invB = {"ones": sum(map(sum, CE_B)), "det": c23.det_bareiss(CE_B),
            "rank": c23.bareiss_rank(CE_B), "beta": c23.beta_support(CE_B, D)}
    ok &= (invA == invB)
    lines.append("  invariantes basicos iguales: ones=%d det=%d rank=%d beta=%d; geom_sig=%s"
                 % (invA["ones"], invA["det"], invA["rank"], invA["beta"], str(c23.geom_sig(CE_A))))
    za3, _ = c23.fast_profile(CE_A, 3, 2, 1)
    zb3, _ = c23.fast_profile(CE_B, 3, 2, 1)
    ok &= (za3 == {0: 10206, 1: 4384, 2: 4} and zb3 == {0: 10206, 1: 4380, 2: 8})
    ok &= (za3 != zb3)
    ok &= (mass(za3) == mass(zb3) == c23.eval_terms(ta, 3) == 4388)
    zmA = c23.matroid_predict(D, 3, c23.sets_of_matrix(CE_A, D), 2, 1, 10)
    zmB = c23.matroid_predict(D, 3, c23.sets_of_matrix(CE_B, D), 2, 1, 10)
    ok &= (zmA == za3 and zmB == zb3)
    lines.append("  p=2 n=3: Z_J(A)=%s ; Z_J(B)=%s ; masa=%d=R_M(3); matroid_predict coincide en A y B"
                 % (fmt(za3), fmt(zb3), mass(za3)))
    pat = []
    for n in (3, 5, 7):
        aa, _ = c23.fast_profile(CE_A, n, 2, 1)
        bb, _ = c23.fast_profile(CE_B, n, 2, 1)
        ok &= (aa.get(2, 0) == (n - 1) ** 2 and bb.get(2, 0) == (n - 1) ** 3)
        ok &= (mass(aa) == mass(bb) == c23.eval_terms(ta, n))
        pat.append({"n": n, "A_t2": aa.get(2, 0), "B_t2": bb.get(2, 0),
                    "A_t1": aa.get(1, 0), "B_t1": bb.get(1, 0)})
    lines.append("  p=2 n=3,5,7: [t^2]Z_J(A)=(n-1)^2 vs [t^2]Z_J(B)=(n-1)^3; [t^1] compensa para masa=R_M(n)")
    ce_mism = []
    for p in (3, 5, 7):
        for n in (2, 3, 4, 5):
            if n % p == 0:
                continue
            aa, _ = c23.fast_profile(CE_A, n, p, 1)
            bb, _ = c23.fast_profile(CE_B, n, p, 1)
            if aa != bb:
                ce_mism.append((p, n))
    ok &= (ce_mism == [])
    lines.append("  rejilla impar p in {3,5,7}, n<=5 (p no divide n): 0 diferencias; discrepancia solo 2-primaria")
    v["CONTRAEJEMPLO_RM_NO_IMPLICA_ZJ"] = {
        "A": CE_A, "B": CE_B,
        "periodos": [La, Lb], "grados": [degA, degB],
        "R_2_8": valsA,
        "ZJ_p2_n3_A": {str(k): v for k, v in za3.items()},
        "ZJ_p2_n3_B": {str(k): v for k, v in zb3.items()},
        "patron_p2": pat, "mismatches_impares": ce_mism,
        "invariantes_basicos": invA,
    }

    # ------------------------------------------------------------------
    lines.append("")
    lines.append("== 2. GEMELOS GENERICOS 6x6: R_M COMPLETA IGUAL, Z_J IGUAL, GEOMETRIA DISTINTA ==")
    prof_cache = {}

    def prof(M, p, n, s=1):
        key = (tuple(map(tuple, M)), p, n, s)
        if key not in prof_cache:
            prof_cache[key] = c23.fast_profile(M, n, p, s)[0]
        return prof_cache[key]

    twin_rows = []
    for idx, (A, B) in enumerate(TWINS):
        ta_i = c23.RMFormula(A, D).symbolic()
        tb_i = c23.RMFormula(B, D).symbolic()
        Li, Lj = c23.terms_period(ta_i), c23.terms_period(tb_i)
        di, dj = max(e for e, _ in ta_i), max(e for e, _ in tb_i)
        ok &= (curve(ta_i) == curve(tb_i))
        ok &= (c23.geom_sig(A) != c23.geom_sig(B))
        ok &= (c23.beta_support(A, D) != c23.beta_support(B, D))
        ok &= (c23.mode_snf_dist(A, 2, D) != c23.mode_snf_dist(B, 2, D))
        mism = []
        for p, n in GRID_TWINS:
            zA, zB = prof(A, p, n), prof(B, p, n)
            if zA != zB:
                mism.append((p, n))
            if (p, n) in ((2, 3), (3, 2)):
                ok &= (mass(zA) == c23.eval_terms(ta_i, n))
                ok &= (mass(zB) == c23.eval_terms(tb_i, n))
        ok &= (not mism)
        twin_rows.append({"idx": idx, "periodos": [Li, Lj], "grados": [di, dj],
                          "geomA": c23.geom_sig(A), "geomB": c23.geom_sig(B),
                          "beta": [c23.beta_support(A, D), c23.beta_support(B, D)],
                          "mism": mism})
        lines.append("  par %d: periodos=%d/%d grados=%d/%d geomA=%s geomB=%s beta=%s mismatches=%s"
                     % (idx, Li, Lj, di, dj, c23.geom_sig(A)[1], c23.geom_sig(B)[1],
                        twin_rows[-1]["beta"], mism))
    lines.append("  %d/%d pares: R_M completa igual, Z_J igual en rejilla sellada, geom/beta/SNF-por-modo distintos"
                 % (len(TWINS), len(TWINS)))
    # muestreo fijo semilla 11: reproduce los 7 pares
    rng = random.Random(11)
    groups = defaultdict(list)
    for _ in range(200):
        M = [[rng.randint(0, 1) for _ in range(MBASE)] for _ in range(MBASE)]
        fp = (c23.direct_rank_sum_Q(M, 2, D), c23.direct_rank_sum_Q(M, 3, D))
        groups[fp].append(M)
    found_pairs = 0
    found_set = set()
    wanted = {tuple(sorted((tuple(map(tuple, A)), tuple(map(tuple, B)))))
              for A, B in TWINS}
    for ms in groups.values():
        if len(ms) < 2:
            continue
        sigs = [curve(c23.RMFormula(M, D).symbolic()) for M in ms]
        for i in range(len(ms)):
            for j in range(i + 1, len(ms)):
                if sigs[i] == sigs[j]:
                    found_pairs += 1
                    found_set.add(tuple(sorted((tuple(map(tuple, ms[i])),
                                               tuple(map(tuple, ms[j]))))))
    ok &= (found_pairs == len(TWINS) and found_set == wanted)
    lines.append("  muestra fija seed=11, 200 matrices 6x6: pares con R_M completa igual=%d" % found_pairs)
    v["GEMELOS_6X6"] = {
        "pares": len(TWINS),
        "rejilla": [[p, n] for p, n in GRID_TWINS],
        "detalle": twin_rows,
        "muestra_seed11_pares_RM_igual": found_pairs,
    }

    # ------------------------------------------------------------------
    lines.append("")
    lines.append("== 3. FRONTERA 9x9 det=8: VECINDAD LOCAL DE K9 ==")
    K9 = c23.K_matrix(9)
    cells = [(i, j) for i in range(9) for j in range(9)]
    hits = 0
    for k in (1, 2):
        for subset in itertools.combinations(cells, k):
            M = [row[:] for row in K9]
            for i, j in subset:
                M[i][j] ^= 1
            if abs(c23.det_bareiss(M)) == 8:
                hits += 1
    ok &= (hits == 0)
    lines.append("  K9 R_M(2)=%d; flips de 1-2 entradas con det=8: %d"
                 % (c23.direct_rank_sum_Q(K9, 2, 10), hits))
    lines.append("  la comparacion K9 vs otra 9x9 det=8 con igual R_M queda abierta (requiere construccion dirigida)")
    v["FRONTERA_9X9_DET8"] = {"K9_R2": c23.direct_rank_sum_Q(K9, 2, 10),
                              "vecinos_1_2_flips_det8": hits, "abierta": True}

    # ------------------------------------------------------------------
    receipt["veredictos"] = v
    receipt["all_checks_passed"] = bool(ok)
    receipt["tiempo_total_s"] = round(time.time() - t0, 2)
    lines.append("")
    lines.append("ALL_CHECKS_PASSED" if ok else "FAILED_CHECKS")
    (HERE / "salida_corte24.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (HERE / "recibo_corte24.json").write_text(
        json.dumps(receipt, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\n".join(lines))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
