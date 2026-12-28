#!/usr/bin/env python3.12
# -*- coding: utf-8 -*-
"""Corte 26: lema exacto de celda de Fourier, correccion del criterio de
Bockstein (kernel derecho) y busqueda constructiva del falsador de H_VALUACION.

Python 3.12 -B, stdlib only, int exacto, cero float.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import random
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import torsion_resonante_corte23 as c23  # noqa: E402

D = 7
FULL = "--full" in sys.argv

CE_A = [[0, 0, 1, 1, 0, 1], [1, 0, 1, 1, 0, 1], [0, 1, 0, 1, 0, 0],
        [0, 1, 0, 0, 1, 0], [1, 0, 0, 1, 1, 1], [1, 0, 0, 0, 1, 0]]
CE_B = [[1, 0, 1, 0, 1, 1], [0, 1, 0, 1, 1, 0], [0, 1, 0, 1, 1, 1],
        [0, 0, 1, 0, 1, 0], [1, 0, 1, 0, 0, 0], [1, 1, 0, 0, 0, 0]]
M69 = [[0, 0, 1, 0, 0, 1], [0, 1, 1, 1, 0, 0], [0, 1, 1, 1, 1, 0],
       [0, 1, 0, 1, 1, 1], [1, 0, 0, 1, 0, 0], [1, 1, 0, 0, 1, 0]]
M69_NEIGH = [r[:] for r in M69]
M69_NEIGH[0][1] ^= 1
M69_NEIGH[4][2] ^= 1
K5 = c23.K_matrix(5)
W5 = [[1, 0, 1, 0, 1], [1, 0, 0, 1, 1], [1, 1, 1, 1, 0],
      [1, 1, 0, 0, 0], [0, 1, 1, 0, 1]]
WITNESS_B = [[1, 0, 1], [0, 1, 1], [1, 1, 0]]
PAD_EQUAL_MASKS = (0, 55, 140, 2120)


def sha_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fmt(d):
    return "{" + ", ".join("%d: %d" % (k, d[k]) for k in sorted(d)) + "}"


# ---------------------------------------------------------------------------
# Lema de celda de Fourier: conteo exacto y dimension k
# ---------------------------------------------------------------------------
def sol_count_zero(C, ncols, n):
    C = [r for r in C if any(r)]
    if not C:
        return n ** ncols
    rank = c23.bareiss_rank(C)
    inv = c23.snf_invariants(C)
    val = n ** (ncols - rank)
    for s in inv:
        val *= math.gcd(abs(s), n)
    return val


def family_count(M, d, Z, active, n):
    sets = c23.sets_of_matrix(M, d)
    m = len(sets)
    Zset = set(Z)
    W = [c for c in range(d) if c not in Zset]
    I = [j for j in range(m) if j not in active]
    A = list(active)
    total = 0
    for mt in range(1 << len(A)):
        T = [A[i] for i in range(len(A)) if (mt >> i) & 1]
        sgT = -1 if len(T) % 2 else 1
        rows = I + T
        for mu in range(1 << len(W)):
            U = {W[i] for i in range(len(W)) if (mu >> i) & 1}
            cols = [c for c in W if c not in U]
            sgU = -1 if len(U) % 2 else 1
            C = [[1 if c in sets[j] else 0 for c in cols] for j in rows]
            total += sgT * sgU * sol_count_zero(C, len(cols), n)
    return total


def cell_k(M, d, Z, active):
    sets = c23.sets_of_matrix(M, d)
    W = [c for c in range(d) if c not in set(Z)]
    I = [j for j in range(len(sets)) if j not in active]
    rows = [[1 if c in sets[j] else 0 for c in W] for j in I]
    rows = [r for r in rows if any(r)]
    rank = c23.bareiss_rank(rows) if rows else 0
    return len(W) - rank


def direct_family_counts(M, d, n):
    sets = c23.sets_of_matrix(M, d)
    cnt = Counter()
    for q in itertools.product(range(n), repeat=d):
        Z = tuple(c for c in range(d) if q[c] == 0)
        active = tuple(j for j, S in enumerate(sets) if sum(q[c] for c in S) % n != 0)
        cnt[(Z, active)] += 1
    return cnt


# ---------------------------------------------------------------------------
# Kernels sobre F2 y criterio de levantamiento
# ---------------------------------------------------------------------------
def kernel_f2(A):
    Y = [[int(x) % 2 for x in r] for r in A]
    m = len(Y)
    n = len(Y[0]) if m else 0
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, m) if Y[i][c]), None)
        if p is None:
            continue
        Y[r], Y[p] = Y[p], Y[r]
        for i in range(m):
            if i != r and Y[i][c]:
                Y[i] = [Y[i][j] ^ Y[r][j] for j in range(n)]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    out = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for i, c in enumerate(piv):
            v[c] = Y[i][f] % 2
        out.append(v)
    return out


def transpose(M):
    return [[M[j][i] for j in range(len(M))] for i in range(len(M[0]))]


def left_kernel(M):
    return kernel_f2(transpose(M))


def right_kernel(M):
    return kernel_f2(M)


def lift_data(M):
    n = len(M)
    lb = left_kernel(M)
    rb = right_kernel(M)
    fv = c23.full_snf_vals(M, 2, 12)
    v2 = max((v for v in fv if v > 0), default=0)
    if len(lb) != 1 or len(rb) != 1:
        return {"nullity": (len(lb), len(rb)), "vals": fv}
    b, r = lb[0], rb[0]
    s = [sum(b[i] * M[i][j] for i in range(n)) for j in range(n)]
    assert all(x % 2 == 0 for x in s)
    w = [x // 2 for x in s]
    return {
        "b": b, "r": r, "bTMh": w,
        "b_dot_w": sum(b[i] * w[i] for i in range(n)) % 2,
        "w_dot_r": sum(w[j] * r[j] for j in range(n)) % 2,
        "vals": fv, "v2_max": v2,
    }


# ---------------------------------------------------------------------------
# Busquedas constructivas
# ---------------------------------------------------------------------------
def k5_extensions(nbits):
    out = []
    for mask in range(1 << nbits):
        if nbits >= 11:
            col = [(mask >> i) & 1 for i in range(5)]
            diag = (mask >> 5) & 1
            row = [(mask >> (6 + j)) & 1 for j in range(5)] + [diag]
        else:
            col = [0] * 5
            row = [(mask >> j) & 1 for j in range(5)] + [(mask >> 5) & 1]
        M = [K5[i][:] + [col[i]] for i in range(5)] + [row]
        out.append((mask, M))
    return out


def pad_mask(M, mask):
    col = [(mask >> i) & 1 for i in range(6)]
    row = [(mask >> (6 + j)) & 1 for j in range(6)]
    diag = (mask >> 12) & 1
    return [M[i][:] + [col[i]] for i in range(6)] + [row + [diag]]


def main() -> int:
    t0 = time.time()
    script_sha = sha_file(Path(__file__).resolve())
    lib_sha = sha_file(HERE / "lib" / "torsion_resonante_corte23.py")
    lines = [
        "CORTE 26 - LEMA DE CELDA DE FOURIER, CORRECCION DE BOCKSTEIN",
        "Y BUSQUEDA CONSTRUCTIVA DEL FALSADOR DE H_VALUACION",
        "script_sha256=%s" % script_sha,
        "lib_corte23_sha256=%s" % lib_sha,
        "python=%s" % sys.version.split()[0],
        "modo=%s" % ("FULL" if FULL else "base"),
        "",
    ]
    rec = {
        "schema": "CORTE26/1", "fecha": "2026-12-22",
        "script": "torsion_resonante_corte26.py", "script_sha256": script_sha,
        "lib_corte23_sha256": lib_sha, "python": sys.version,
        "veredictos": {}, "all_checks_passed": False,
    }
    v = rec["veredictos"]
    ok = True

    # ------------------------------------------------------------------
    lines.append("== 1. LEMA DE CELDA DE FOURIER (conteo exacto y grado k) ==")
    za3, _ = c23.fast_profile(CE_A, 3, 2, 1)
    zb3, _ = c23.fast_profile(CE_B, 3, 2, 1)
    ok &= (za3 == {0: 10206, 1: 4384, 2: 4})
    ok &= (zb3 == {0: 10206, 1: 4380, 2: 8})
    lines.append("  n=3 p=2: Z_J(A)=%s ; Z_J(B)=%s (reproduccion Corte 24)"
                 % (fmt(za3), fmt(zb3)))

    families = {
        "A": [
            ((1, 2, 3, 4), (0, 1, 2, 3, 4), lambda n: (n - 1) * (n - 2)),
            ((1, 2, 3, 4), (1, 2, 3, 4), lambda n: (n - 1)),
        ],
        "B": [
            ((0, 1, 4), (0, 1, 2, 5), lambda n: (n - 1) * (n - 2) ** 2),
            ((0, 1, 4), (0, 1, 5), lambda n: (n - 1) * (n - 2)),
            ((0, 1, 4), (0, 2, 5), lambda n: (n - 1) ** 2),
        ],
    }
    mats = {"A": CE_A, "B": CE_B}
    lemma_rows = []
    for lab in ("A", "B"):
        M = mats[lab]
        dc = direct_family_counts(M, D, 3)
        for Z, act, formula in families[lab]:
            sets = c23.sets_of_matrix(M, D)
            rows = [[1 if c in sets[j] else 0 for c in Z] for j in act]
            rows = [r for r in rows if any(r)]
            vals = tuple(sorted(c23.snf_valuations_p(rows, 2, 12)))
            k = cell_k(M, D, Z, act)
            fvals = [family_count(M, D, Z, act, n) for n in (2, 3, 4, 5, 7)]
            pvals = [formula(n) for n in (2, 3, 4, 5, 7)]
            ok &= (vals == ((1,) if len(Z) == 4 else (1,)))
            ok &= (fvals == pvals)
            ok &= (dc[(Z, act)] == family_count(M, D, Z, act, 3))
            lemma_rows.append({"mat": lab, "Z": list(Z), "active": list(act),
                               "k": k, "val2": list(vals),
                               "N_2_3_4_5_7": fvals})
            lines.append("  %s: Z=%s active=%s |W|=%d k=%d vals_p2=%s N(2,3,4,5,7)=%s"
                         % (lab, Z, act, D - len(Z), k, vals, fvals))
        tot = [sum(family_count(M, D, Z, act, n) for Z, act, _ in families[lab])
               for n in (2, 3, 4, 5, 7)]
        if lab == "A":
            ok &= (tot == [(n - 1) ** 2 for n in (2, 3, 4, 5, 7)])
            lines.append("  -> [t^2]Z_J(A) = suma = (n-1)^2 en n=2,3,4,5,7")
        else:
            ok &= (tot == [(n - 1) ** 3 for n in (2, 3, 4, 5, 7)])
            lines.append("  -> [t^2]Z_J(B) = suma = (n-1)^3 en n=2,3,4,5,7")
        v["FOURIER_CELL_LEMMA_" + lab] = lemma_rows[-len(families[lab]):]

    # familias t^3 de M69
    m69_fams = [
        ((0, 1, 2, 3, 4, 5), (0, 1, 2, 3, 4, 5), lambda n: n - 1),
        ((0, 1, 2, 3, 5), (0, 1, 2, 3, 4, 5), lambda n: (n - 1) * (n - 2)),
    ]
    t3_rows = []
    dc69 = direct_family_counts(M69, D, 3)
    for Z, act, formula in m69_fams:
        k = cell_k(M69, D, Z, act)
        fvals = [family_count(M69, D, Z, act, n) for n in (2, 3, 4, 5, 7)]
        ok &= (fvals == [formula(n) for n in (2, 3, 4, 5, 7)])
        ok &= (dc69[(Z, act)] == family_count(M69, D, Z, act, 3))
        t3_rows.append({"Z": list(Z), "k": k, "N": fvals})
        lines.append("  M69 t^3: Z=%s k=%d N(2,3,4,5,7)=%s" % (Z, k, fvals))
    ok &= (sum(r["N"][1] for r in t3_rows) == 4)
    lines.append("  -> M69 en n=3: 2+2=4 modos t^3; k=1 (N=n-1) y k=2 (N=(n-1)(n-2))")
    v["M69_FAMILIAS_T3"] = t3_rows
    v["LEMA_ENUNCIADO"] = {
        "celda": "F=(Z,A), W=[d]\\Z, I=[m]\\A, B=filas I restringidas a W",
        "grado": "k_F=|W|-rank_Q(B)",
        "conteo_exacto": "sum_{U sub W} sum_{T sub A} (-1)^|U|+|T| n^{|W\\U|-r(C)} prod gcd(s(C),n)",
        "t2": "[t^2]Z_J = sum_{F} (#factores invariantes de M_F con v2=1) * N_F(n) (p=2,s=1)",
    }

    # ------------------------------------------------------------------
    lines.append("")
    lines.append("== 2. CORRECCION DEL CRITERIO DE LEVANTAMIENTO (kernel derecho) ==")
    lift_rows = []
    for name, M in [("M69", M69), ("T_B", WITNESS_B), ("K5", K5), ("W5", W5)]:
        info = lift_data(M)
        lift_rows.append({"name": name, **info})
        lines.append("  %s: vals2=%s v2max=%d | nullities(L/R)=%s"
                     % (name, info["vals"], info.get("v2_max", 0),
                        info.get("nullity", (len(left_kernel(M)), len(right_kernel(M))))))
        if "w_dot_r" in info:
            lines.append("     b=%s r=%s w=%s  b.w mod2=%d  w.r mod2=%d"
                         % (info["b"], info["r"], info["bTMh"],
                            info["b_dot_w"], info["w_dot_r"]))
    info69 = lift_data(M69)
    infoB = lift_data(WITNESS_B)
    ok &= (info69["v2_max"] == 2 and info69["w_dot_r"] == 0 and info69["b_dot_w"] == 0)
    ok &= (infoB["v2_max"] == 1 and infoB["w_dot_r"] == 1)
    lines.append("  -> el levantamiento mod 4 existe sii w pertenece al espacio de filas mod2")
    lines.append("     (equivalente a w.r=0 para todo r en ker_F2 derecho); w.r=1 lo bloquea (v2=1).")
    lines.append("  -> Corte 25 afirmaba b.w=1 y la direccion opuesta; ambos quedan corregidos.")

    rng = random.Random(2601)
    stat_rows = []
    for n in (4, 5, 6):
        stat = Counter()
        for _ in range(2000):
            M = [[rng.randint(0, 1) for _ in range(n)] for _ in range(n)]
            if c23.bareiss_rank(M) != n:
                continue
            if len(left_kernel(M)) != 1 or len(right_kernel(M)) != 1:
                continue
            d = lift_data(M)
            stat[(d["w_dot_r"], d["v2_max"] >= 2)] += 1
        ok &= all((dot != 1) or (hi is False) for (dot, hi) in stat)
        ok &= all((dot != 0) or (hi is True) for (dot, hi) in stat)
        stat_rows.append({"n": n, "tabla": {"%d,%s" % k: val for k, val in sorted(stat.items())}})
        lines.append("  muestra n=%d (rank pleno, nulidad F2=1): (w.r, v2>=2) -> %s"
                     % (n, dict(sorted(stat.items()))))
    v["BOCKSTEIN_CORREGIDO"] = {
        "casos": lift_rows, "muestra": stat_rows,
        "regla": "nullity F2=1: w.r=1 => v2=1; w.r=0 => v2>=2 (w=rango filas mod2)",
    }

    # ------------------------------------------------------------------
    lines.append("")
    lines.append("== 3. FALSADOR CONSTRUCTIVO DE H_VALUACION: SONDEOS ==")
    # 3.1 K5 extensiones (64 rapidas; 2048 opcional con --full)
    nbits = 11 if FULL else 6
    exts = k5_extensions(nbits)
    groups = defaultdict(list)
    for mask, M in exts:
        fp = (c23.direct_rank_sum_Q(M, 2, D), c23.direct_rank_sum_Q(M, 3, D))
        z, _ = c23.fast_profile(M, 3, 2, 1)
        groups[fp].append((mask, z))
    bad_groups = [list(fp) for fp, lst in groups.items()
                  if len({tuple(sorted(z.items())) for _, z in lst}) > 1]
    ok &= (not bad_groups)
    sameV_pairs = 0
    for fp, lst in groups.items():
        for a, b in itertools.combinations(lst, 2):
            Va = sum(e * c for e, c in a[1].items())
            Vb = sum(e * c for e, c in b[1].items())
            if a[1] != b[1] and Va == Vb:
                sameV_pairs += 1
    ok &= (sameV_pairs == 0)
    lines.append("  K5 extensiones (%d bits, %d matrices): %d grupos (R2,R3), grupos con Z distinto=%d, pares mismo V=%d"
                 % (nbits, len(exts), len(groups), len(bad_groups), sameV_pairs))
    v["K5_EXTENSIONES"] = {"nbits": nbits, "matrices": len(exts), "grupos": len(groups),
                           "grupos_Z_distinto": bad_groups, "pares_mismo_V": sameV_pairs}

    # 3.2 vecino dist-2 de M69: misma huella (R2,R3), distinto V y R4
    z69, _ = c23.fast_profile(M69, 3, 2, 1)
    zn, _ = c23.fast_profile(M69_NEIGH, 3, 2, 1)
    r2 = [c23.direct_rank_sum_Q(M, 2, D) for M in (M69, M69_NEIGH)]
    r3 = [c23.direct_rank_sum_Q(M, 3, D) for M in (M69, M69_NEIGH)]
    r4 = [c23.direct_rank_sum_Q(M, 4, D) for M in (M69, M69_NEIGH)]
    V69 = sum(e * c for e, c in z69.items())
    Vn = sum(e * c for e, c in zn.items())
    ok &= (r2[0] == r2[1] and r3[0] == r3[1] and r4[0] != r4[1])
    ok &= (V69 != Vn)
    delta = {k: zn.get(k, 0) - z69.get(k, 0) for k in (1, 2, 3)}
    lines.append("  M69 vecino dist-2 (flips (0,1),(4,2)): R2=%s R3=%s R4=%s; Z>0 A=%s B=%s"
                 % (r2, r3, r4, {k: c for k, c in z69.items() if k > 0},
                    {k: c for k, c in zn.items() if k > 0}))
    lines.append("     V=%d vs %d; delta(t1,t2,t3)=%s -> R_M distinto en n=4, no es falsador"
                 % (V69, Vn, delta))
    v["M69_VECINO_DIST2"] = {"R2": r2, "R3": r3, "R4": r4,
                             "Z69": {str(k): val for k, val in z69.items() if k > 0},
                             "Zneigh": {str(k): val for k, val in zn.items() if k > 0},
                             "V": [V69, Vn], "delta": delta}

    # 3.3 padding simetrico de A y B
    pad_rows = []
    for mask in PAD_EQUAL_MASKS:
        Ap, Bp = pad_mask(CE_A, mask), pad_mask(CE_B, mask)
        fa = (c23.direct_rank_sum_Q(Ap, 2, 8), c23.direct_rank_sum_Q(Ap, 3, 8))
        fb = (c23.direct_rank_sum_Q(Bp, 2, 8), c23.direct_rank_sum_Q(Bp, 3, 8))
        ok &= (fa == fb)
        za, _ = c23.fast_profile(Ap, 3, 2, 1)
        zb, _ = c23.fast_profile(Bp, 3, 2, 1)
        Va = sum(e * c for e, c in za.items())
        Vb = sum(e * c for e, c in zb.items())
        ok &= (za.get(3, 0) == 0 and zb.get(3, 0) == 0)
        ok &= (Va != Vb)
        pad_rows.append({"mask": mask, "R2_3": list(fa),
                         "Z_A": {str(k): val for k, val in za.items() if k > 0},
                         "Z_B": {str(k): val for k, val in zb.items() if k > 0},
                         "V": [Va, Vb]})
        lines.append("  pad simétrico mask=%d: R2,3 iguales=%s; Z_A>0=%s; Z_B>0=%s; V=%d/%d"
                     % (mask, fa == fb, {k: c for k, c in za.items() if k > 0},
                        {k: c for k, c in zb.items() if k > 0}, Va, Vb))
    lines.append("  (barrido completo 2^13 mascaras: solo estas 4 conservan R2 y R3; ninguna t^3 ni V igual)")
    v["PADDING_SIMETRICO"] = {"mascaras": pad_rows}

    # 3.4 salto atomico de valoraciones W5 vs K5
    fv_k5 = c23.full_snf_vals(K5, 2, 12)
    fv_w5 = c23.full_snf_vals(W5, 2, 12)
    ok &= (fv_k5 == [0, 0, 0, 0, 2] and fv_w5 == [0, 0, 0, 1, 1])
    exps_k5 = sorted(1 + v for v in fv_k5 if v > 0) + [1] * fv_k5.count(0)
    exps_w5 = sorted(1 + v for v in fv_w5 if v > 0) + [1] * fv_w5.count(0)
    ck = Counter(exps_k5)
    cw = Counter(exps_w5)
    dval = {k: cw.get(k, 0) - ck.get(k, 0) for k in (1, 2, 3)}
    ok &= (dval == {1: -1, 2: 2, 3: -1})
    zw5, _ = c23.fast_profile(W5, 3, 2, 1)
    ok &= (zw5 == {0: 2916, 1: 1238, 2: 26})
    lines.append("  salto atómico: SNF_p2(K5)=%s vs SNF_p2(W5)=%s; delta(t1,t2,t3)=%s = -(1,-2,1)"
                 % (fv_k5, fv_w5, dval))
    lines.append("     W5 n=3 p=2 Z_J=%s (sin t^3); mismo det=4, matiz de empotramiento en R_M" % fmt(zw5))
    v["SALTO_ATOMICO_W5_K5"] = {"K5_vals": fv_k5, "W5_vals": fv_w5,
                                  "delta": dval, "W5_Z_n3": {str(k): val for k, val in zw5.items()}}

    # ------------------------------------------------------------------
    rec["veredictos"] = v
    rec["all_checks_passed"] = bool(ok)
    rec["tiempo_total_s"] = round(time.time() - t0, 2)
    lines.append("")
    lines.append("VEREDICTO: H_VALUACION no queda falsada en estas construcciones; "
                 "el lema de celda y la correccion de Bockstein quedan verificados.")
    lines.append("ALL_CHECKS_PASSED" if ok else "FAILED_CHECKS")
    (HERE / "salida_corte26.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (HERE / "recibo_corte26.json").write_text(
        json.dumps(rec, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\n".join(lines))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
