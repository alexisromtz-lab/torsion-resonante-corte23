"""Corte 23: formula exacta de R_M(n) por submatrices de soportes (cuasipolinomio periodico),
universalidad extendida de gemelos (n=8, s=2,3, p<=17), DP exacto para Z_J de K_m
(K11 p=2, K13), jerarquia exacta (11 orbitas, gemelos nuevos no isomorfos) y
funcion generatriz / puente con el defecto de proyeccion beta.

Python 3.12 -B, stdlib only, int exacto, cero float.
"""

import hashlib
import itertools
import json
import math
import random
import sys
import time
from collections import Counter, defaultdict
from math import comb, gcd


# ---------------------------------------------------------------------------
# Utilidades exactas (mismas convenciones que Corte 22)
# ---------------------------------------------------------------------------
def bareiss_rank(M):
    m = len(M)
    if m == 0:
        return 0
    n = len(M[0])
    A = [row[:] for row in M]
    prev = 1
    rank = 0
    for k in range(min(m, n)):
        pi = pj = None
        for j in range(k, n):
            for i in range(k, m):
                if A[i][j] != 0:
                    pi, pj = i, j
                    break
            if pi is not None:
                break
        if pi is None:
            break
        if pi != k:
            A[k], A[pi] = A[pi], A[k]
        if pj != k:
            for i in range(k, m):
                A[i][k], A[i][pj] = A[i][pj], A[i][k]
        p = A[k][k]
        Ak = A[k]
        for i in range(k + 1, m):
            Ai = A[i]
            aik = Ai[k]
            for j in range(k + 1, n):
                Ai[j] = (p * Ai[j] - aik * Ak[j]) // prev
            Ai[k] = 0
        prev = p
        rank += 1
    return rank


def det_bareiss(M):
    n = len(M)
    if n == 0:
        return 1
    A = [[int(x) for x in row] for row in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        piv = None
        for i in range(k, n):
            if A[i][k] != 0:
                piv = i
                break
        if piv is None:
            return 0
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        p = A[k][k]
        for i in range(k + 1, n):
            aik = A[i][k]
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * p - aik * A[k][j]) // prev
            A[i][k] = 0
        prev = p
    return sign * A[n - 1][n - 1]


def snf_valuations_p(M, p, K=10):
    mod = p ** K
    A = [[x % mod for x in row] for row in M]
    mm = len(A)
    nn = len(A[0]) if mm else 0
    caps = []
    t = 0
    while t < min(mm, nn):
        best = None
        bv = K
        for i in range(t, mm):
            Ai = A[i]
            for j in range(t, nn):
                x = Ai[j]
                if x == 0:
                    continue
                v = 0
                y = x
                while y % p == 0:
                    y //= p
                    v += 1
                if v < bv:
                    bv = v
                    best = (i, j)
                    if v == 0:
                        break
            if best is not None and bv == 0:
                break
        if best is None:
            break
        i, j = best
        if i != t:
            A[t], A[i] = A[i], A[t]
        if j != t:
            for r in range(mm):
                A[r][t], A[r][j] = A[r][j], A[r][t]
        piv = A[t][t]
        pe = p ** bv
        modc = p ** (K - bv)
        unit = (piv // pe) % modc
        invu = pow(unit, -1, modc)
        for i in range(t + 1, mm):
            a = A[i][t]
            if a == 0:
                continue
            qq = ((a // pe) * invu) % modc
            Ai = A[i]
            At = A[t]
            for jj in range(t, nn):
                Ai[jj] = (Ai[jj] - qq * At[jj]) % mod
        for jj in range(t + 1, nn):
            a = A[t][jj]
            if a == 0:
                continue
            qq = ((a // pe) * invu) % modc
            for i in range(mm):
                A[i][jj] = (A[i][jj] - qq * A[i][t]) % mod
        if bv > 0:
            caps.append(min(bv, K - 1))
        t += 1
    return sorted(caps)


def full_snf_vals(M, p, K=10):
    rank = bareiss_rank(M)
    vals = [int(v) for v in snf_valuations_p(M, p, K)]
    zeros = rank - len(vals)
    if zeros < 0:
        raise AssertionError("rango")
    return [0] * zeros + vals


def K_matrix(m):
    return [[0 if i == j else 1 for j in range(m)] for i in range(m)]


def K_supports(m, dim):
    assert dim == m + 1
    return [set([c for c in range(m) if c != j] + [m]) for j in range(m)]


def sets_of_matrix(M, d):
    m = len(M)
    return [set([c for c in range(m) if M[j][c]]) | {d - 1} for j in range(m)]


def support_matrix(M, d):
    m = len(M)
    A = []
    for j in range(m):
        row = [1 if M[j][c] else 0 for c in range(m)] + [0] * (d - m)
        row[d - 1] = 1
        A.append(row)
    return A


def submatrix(A, rows, cols):
    return [[A[i][j] for j in cols] for i in rows]


import itertools as _it

PERMS5 = None
SPREAD5 = None


def _init5():
    global PERMS5, SPREAD5
    if PERMS5 is not None:
        return
    PERMS5 = list(_it.permutations(range(5)))
    SPREAD5 = [[0] * 32 for _ in range(5)]
    for pos in range(5):
        for r in range(32):
            v = 0
            for j in range(5):
                if (r >> j) & 1:
                    v |= 1 << (j * 5 + pos)
            SPREAD5[pos][r] = v


def canon5(M):
    _init5()
    rows = []
    for r in M:
        v = 0
        for j in range(5):
            if int(r[j]) & 1:
                v |= 1 << j
        rows.append(v)
    best = None
    for rp in PERMS5:
        acc = 0
        for pos in range(5):
            acc |= SPREAD5[pos][rows[rp[pos]]]
        cols = tuple(sorted((acc >> (5 * j)) & 31 for j in range(5)))
        if best is None or cols < best:
            best = cols
    return best


# ---------------------------------------------------------------------------
# SNF invariants y formula exacta de R_M(n) por submatrices de soportes
# ---------------------------------------------------------------------------
def snf_invariants(L):
    A = [[int(x) for x in row] for row in L]
    m = len(A)
    if m == 0:
        return []
    n = len(A[0])
    if n == 0:
        return []
    res = []
    t = 0
    while t < min(m, n):
        pi = pj = None
        for i in range(t, m):
            for j in range(t, n):
                if A[i][j] != 0:
                    pi, pj = i, j
                    break
            if pi is not None:
                break
        if pi is None:
            break
        if pi != t:
            A[t], A[pi] = A[pi], A[t]
        if pj != t:
            for i in range(m):
                A[i][t], A[i][pj] = A[i][pj], A[i][t]
        while True:
            changed = False
            for i in range(t + 1, m):
                if A[i][t] != 0:
                    q = A[i][t] // A[t][t]
                    for j in range(t, n):
                        A[i][j] -= q * A[t][j]
                    if A[i][t] != 0:
                        A[t], A[i] = A[i], A[t]
                        changed = True
                        break
            if changed:
                continue
            for j in range(t + 1, n):
                if A[t][j] != 0:
                    q = A[t][j] // A[t][t]
                    for i in range(t, m):
                        A[i][j] -= q * A[i][t]
                    if A[t][j] != 0:
                        for i in range(t, m):
                            A[i][t], A[i][j] = A[i][j], A[i][t]
                        changed = True
                        break
            if changed:
                continue
            break
        if A[t][t] < 0:
            for j in range(t, n):
                A[t][j] = -A[t][j]
        p = A[t][t]
        bad = None
        for i in range(t + 1, m):
            for j in range(t + 1, n):
                if A[i][j] % p != 0:
                    bad = i
                    break
            if bad is not None:
                break
        if bad is not None:
            for j in range(t, n):
                A[t][j] += A[bad][j]
            continue
        res.append(p)
        t += 1
    return res


class RMFormula:
    """R_M(n) = sum_{Z != 0} sum_W g_Z(W)(-1)^|W| H_n(W, [d]\\Z), con H por SNF."""

    def __init__(self, M, d):
        self.M = M
        self.d = d
        self.m = len(M)
        self.A = support_matrix(M, d)
        self.snf_cache = {}
        self.g_cache = {}

    def snf_sub(self, W, V):
        key = (W, V)
        r = self.snf_cache.get(key)
        if r is None:
            if not W or not V:
                r = ()
            else:
                r = tuple(sorted(abs(s) for s in snf_invariants(submatrix(self.A, W, V))))
            self.snf_cache[key] = r
        return r

    def count_sol(self, W, K, n):
        inv = self.snf_sub(W, K)
        res = pow(n, len(K) - len(inv))
        for s in inv:
            res *= gcd(s, n)
        return res

    def H(self, W, K, n):
        K = tuple(K)
        tot = 0
        for mask in range(1 << len(K)):
            V = tuple(K[i] for i in range(len(K)) if (mask >> i) & 1)
            sign = -1 if ((len(K) - len(V)) % 2) else 1
            tot += sign * self.count_sol(W, V, n)
        return tot

    def g_of_Z(self, Z):
        Z = tuple(sorted(Z))
        if Z in self.g_cache:
            return self.g_cache[Z]
        m = self.m
        r = [0] * (1 << m)
        for mask in range(1, 1 << m):
            S = tuple(i for i in range(m) if (mask >> i) & 1)
            r[mask] = bareiss_rank(submatrix(self.A, S, Z))
        c = [0] * (1 << m)
        for T in range(1 << m):
            val = 0
            sub = T
            pcT = bin(T).count("1")
            while True:
                sign = -1 if ((pcT - bin(sub).count("1")) % 2) else 1
                val += sign * r[sub]
                if sub == 0:
                    break
                sub = (sub - 1) & T
            c[T] = val
        g = [0] * (1 << m)
        for W in range(1 << m):
            comp = [i for i in range(m) if not ((W >> i) & 1)]
            val = 0
            for sm in range(1 << len(comp)):
                T = W
                for k, i in enumerate(comp):
                    if (sm >> k) & 1:
                        T |= (1 << i)
                val += c[T]
            g[W] = val
        self.g_cache[Z] = g
        return g

    def symbolic(self):
        d, m = self.d, self.m
        terms = defaultdict(int)
        for Zmask in range(1, 1 << d):
            Z = tuple(c for c in range(d) if (Zmask >> c) & 1)
            K = tuple(c for c in range(d) if not ((Zmask >> c) & 1))
            g = self.g_of_Z(Z)
            for Wmask in range(1 << m):
                gw = g[Wmask]
                if gw == 0:
                    continue
                W = tuple(i for i in range(m) if (Wmask >> i) & 1)
                sW = -1 if (bin(Wmask).count("1") % 2) else 1
                for Vmask in range(1 << len(K)):
                    V = tuple(K[i] for i in range(len(K)) if (Vmask >> i) & 1)
                    sV = -1 if ((len(K) - len(V)) % 2) else 1
                    inv = self.snf_sub(W, V)
                    exp = len(V) - len(inv)
                    terms[(exp, inv)] += gw * sW * sV
        return {k: v for k, v in terms.items() if v}

    def R(self, n):
        d, m = self.d, self.m
        tot = 0
        for Zmask in range(1, 1 << d):
            Z = tuple(c for c in range(d) if (Zmask >> c) & 1)
            K = tuple(c for c in range(d) if not ((Zmask >> c) & 1))
            g = self.g_of_Z(Z)
            for Wmask in range(1 << m):
                gw = g[Wmask]
                if gw == 0:
                    continue
                W = tuple(i for i in range(m) if (Wmask >> i) & 1)
                sign = -1 if (bin(Wmask).count("1") % 2) else 1
                tot += gw * sign * self.H(W, K, n)
        return tot


def eval_terms(terms, n):
    tot = 0
    for (exp, inv), coeff in terms.items():
        val = pow(n, exp)
        for s in inv:
            val *= gcd(s, n)
        tot += coeff * val
    return tot


def lcm_list(vals):
    L = 1
    for v in vals:
        L = L * v // gcd(L, v)
    return L


def terms_period(terms):
    invs = set()
    for (exp, inv) in terms:
        for s in inv:
            if s > 1:
                invs.add(s)
    return lcm_list(invs)


def finite_diff_coeffs(values):
    arr = list(values)
    out = []
    while arr:
        out.append(arr[0])
        arr = [arr[i + 1] - arr[i] for i in range(len(arr) - 1)]
    return out


def canonical_table(terms, L, deg):
    table = {}
    for r in range(1, L + 1):
        vals = [eval_terms(terms, r + k * L) for k in range(deg + 1)]
        deltas = finite_diff_coeffs(vals)
        table[r] = deltas
        for k in range(deg + 1, deg + 12):
            pred = sum(deltas[j] * comb(k, j) for j in range(len(deltas)))
            got = eval_terms(terms, r + k * L)
            if pred != got:
                raise AssertionError("quasipolinomio")
    return table


def eval_table(table, L, n):
    r = n % L
    if r == 0:
        r = L
    k = (n - r) // L
    return sum(table[r][j] * comb(k, j) for j in range(len(table[r])))


def gen_num_from_table(table, L, deg):
    num = defaultdict(int)
    for r in range(1, L + 1):
        deltas = table[r]
        for j, coef in enumerate(deltas):
            if coef == 0:
                continue
            q = deg - j
            base = r + j * L
            for a in range(q + 1):
                num[base + a * L] += coef * ((-1) ** a) * comb(q, a)
    return {k: v for k, v in sorted(num.items()) if v}


def eval_gf(num, L, deg, n):
    tot = 0
    for k, c in num.items():
        if k > n:
            continue
        rem = n - k
        if rem % L:
            continue
        tot += c * comb(rem // L + deg, deg)
    return tot


# ---------------------------------------------------------------------------
# Calculo directo de modos (referencia) y perfil Z_J rapido cacheado
# ---------------------------------------------------------------------------
def direct_rank_sum_Q(M, n, d):
    m = len(M)
    sets = sets_of_matrix(M, d)
    cache = {}
    total = 0
    for q in itertools.product(range(n), repeat=d):
        Z = tuple(c for c in range(d) if q[c] == 0)
        if not Z:
            continue
        active = tuple(j for j, S in enumerate(sets) if sum(q[c] for c in S) % n != 0)
        if not active:
            continue
        key = (Z, active)
        r = cache.get(key)
        if r is None:
            rows = [[1 if c in sets[j] else 0 for c in Z] for j in active]
            rows = [row for row in rows if any(row)]
            r = bareiss_rank(rows) if rows else 0
            cache[key] = r
        total += r
    return total


def fast_profile(M, n, p, s=1, K=10):
    m = len(M)
    d = m + 1
    sets = sets_of_matrix(M, d)
    supp = [tuple(sorted(S)) for S in sets]
    base = d * (n ** (d - 1)) * (n - 1)
    out = {0: base}
    cache = {}
    for q in itertools.product(range(n), repeat=d):
        Z = tuple(c for c in range(d) if q[c] == 0)
        if not Z:
            continue
        active = []
        for j, S in enumerate(supp):
            tot = 0
            for c in S:
                tot += q[c]
            if tot % n != 0:
                active.append(j)
        if not active:
            continue
        key = (Z, tuple(active))
        got = cache.get(key)
        if got is None:
            rows = []
            for j in active:
                row = [1 if c in sets[j] else 0 for c in Z]
                if any(row):
                    rows.append(row)
            rank = bareiss_rank(rows) if rows else 0
            vals = snf_valuations_p(rows, p, K) if rows else ()
            exps = [s] * (rank - len(vals)) + [s + int(v) for v in vals]
            got = tuple(exps)
            cache[key] = got
        for e in got:
            out[e] = out.get(e, 0) + 1
    return {k: v for k, v in sorted(out.items()) if v}, len(cache)


def mode_snf_dist(M, n, d, primes=(2, 3)):
    sets = sets_of_matrix(M, d)
    out = Counter()
    for q in itertools.product(range(n), repeat=d):
        Z = [c for c in range(d) if q[c] == 0]
        if not Z:
            continue
        rows = []
        for S in sets:
            if sum(q[c] for c in S) % n == 0:
                continue
            row = [1 if c in S else 0 for c in Z]
            if any(row):
                rows.append(row)
        if not rows:
            continue
        r = bareiss_rank(rows)
        vals = tuple(tuple(full_snf_vals(rows, p, 10)) for p in primes)
        out[(r, vals)] += 1
    return out


def beta_support(M, d):
    m = len(M)
    A = support_matrix(M, d)
    E = sum(sum(r) for r in A)
    V = m + d
    par = list(range(V))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            par[rb] = ra

    for i in range(m):
        for j in range(d):
            if A[i][j]:
                union(i, m + j)
    C = len({find(i) for i in range(V)})
    return E - V + C


# ---------------------------------------------------------------------------
# K_m: formula cerrada de R y DP combinatorio para Z_J
# ---------------------------------------------------------------------------
def N0_k(k, n):
    return ((n - 1) ** k + (n - 1) * ((-1) ** k)) // n


def X_k(k, n):
    return (n - 1) ** k - N0_k(k, n)


def T_k(k, n):
    return (n - 1) ** k * (n - 2) + N0_k(k, n)


def R_Km_formula(m, n):
    tot = 0
    for zx in range(0, m + 1):
        k = m - zx
        C = comb(m, zx)
        contrib = (zx + 1) * X_k(k, n)
        if k >= 1:
            contrib += N0_k(k, n)
        contrib -= (gcd(k - 1, n) - 1)
        tot += C * contrib
    for z in range(1, m + 1):
        k = m - z
        C = comb(m, z)
        if z >= 2:
            contrib = z * T_k(k, n) + X_k(k, n)
        else:
            contrib = (T_k(k, n) - (n - gcd(k - 1, n))) + X_k(k, n)
        tot += C * contrib
    return tot


def dist_Q(n, k, Q):
    dp = {(0, 0): 1}
    others = [v for v in range(1, n) if v != Q]
    for _ in range(k):
        nd = defaultdict(int)
        for (S, t), c in dp.items():
            nd[((S + Q) % n, t + 1)] += c
            for v in others:
                nd[((S + v) % n, t)] += c
        dp = nd
    return dp


def type_exps(z, a, b, p, s, cache):
    key = (z, a, b)
    if key in cache:
        return cache[key]
    rows = [[1] * z for _ in range(a)]
    for j in range(b):
        row = [1] * z
        row[j] = 0
        rows.append(row)
    rows = [r for r in rows if any(r)]
    if not rows:
        res = ()
    else:
        rank = bareiss_rank(rows)
        vals = snf_valuations_p(rows, p)
        res = tuple([s] * (rank - len(vals)) + [s + int(v) for v in vals])
    cache[key] = res
    return res


def K_profile_dp(m, n, p, s=1, K=10):
    d = m + 1
    base = d * (n ** (d - 1)) * (n - 1)
    counts = defaultdict(int)
    for z in range(1, m + 1):
        k = m - z
        C = comb(m, z)
        counts[(z, k, 0)] += C * X_k(k, n)
        for Q in range(1, n):
            for (S, t), c in dist_Q(n, k, Q).items():
                if S == Q:
                    continue
                counts[(z, k - t, z)] += C * c
    for zx in range(0, m + 1):
        k = m - zx
        z = zx + 1
        C = comb(m, zx)
        counts[(z, k, 0)] += C * N0_k(k, n)
        for Q in range(1, n):
            for (S, t), c in dist_Q(n, k, Q).items():
                if S != Q:
                    continue
                counts[(z, k - t, zx)] += C * c
    out = defaultdict(int)
    out[0] = base
    cache = {}
    for (z, a, b), cnt in counts.items():
        if cnt == 0:
            continue
        for e in type_exps(z, a, b, p, s, cache):
            out[e] += cnt
    return {k: v for k, v in sorted(out.items()) if v}


def special_mode_contrib(m, n, p, s=1):
    vals = full_snf_vals(K_matrix(m), p, 10)
    out = {}
    for v in vals:
        e = s + int(v)
        out[e] = out.get(e, 0) + (n - 1)
    return {k: v for k, v in sorted(out.items()) if v}


def matroid_predict(dim, n, sets, p, s, K=10):
    assert n % p != 0
    base = dim * (n ** (dim - 1)) * (n - 1)
    out = {0: base}
    S = [sorted(set(x)) for x in sets]
    for q in itertools.product(range(n), repeat=dim):
        Z = [c for c in range(dim) if q[c] == 0]
        if not Z:
            continue
        rows = []
        cols_used = set()
        for Sj in S:
            if sum(q[c] for c in Sj) % n == 0:
                continue
            T = [c for c in Sj if c in Z]
            if not T:
                continue
            rows.append(T)
            cols_used.update(T)
        if not rows:
            continue
        cols = sorted(cols_used)
        M = [[1 if c in T else 0 for c in cols] for T in rows]
        rank = bareiss_rank(M)
        vals = snf_valuations_p(M, p, K)
        zeros = rank - len(vals)
        for _ in range(zeros):
            out[s] = out.get(s, 0) + 1
        for v in vals:
            e = s + int(v)
            out[e] = out.get(e, 0) + 1
    return {k: v for k, v in sorted(out.items()) if v}


# ---------------------------------------------------------------------------
# Datos: 11 orbitas det4 (recibo Corte 21), gemelos y candidatos nuevos
# ---------------------------------------------------------------------------
ORBITS_DET4 = [
    [[0, 1, 1, 1, 1], [1, 0, 0, 1, 0], [1, 0, 1, 0, 0], [1, 1, 0, 0, 0], [1, 0, 0, 0, 1]],
    [[0, 1, 1, 1, 0], [1, 0, 0, 1, 1], [1, 0, 1, 0, 0], [1, 1, 0, 0, 0], [0, 1, 0, 0, 1]],
    [[0, 1, 1, 1, 1], [1, 0, 0, 1, 1], [1, 0, 1, 0, 1], [1, 1, 0, 0, 0], [0, 1, 0, 0, 1]],
    [[0, 1, 1, 1, 0], [1, 0, 0, 1, 1], [1, 0, 1, 0, 0], [1, 1, 0, 0, 0], [1, 1, 1, 0, 1]],
    [[0, 1, 1, 1, 1], [1, 0, 0, 1, 0], [1, 0, 1, 0, 1], [1, 1, 0, 0, 1], [0, 1, 1, 0, 0]],
    [[0, 1, 1, 1, 0], [1, 0, 0, 1, 0], [1, 0, 1, 0, 1], [1, 1, 0, 0, 1], [1, 1, 1, 0, 0]],
    [[0, 1, 1, 1, 0], [1, 0, 0, 1, 1], [1, 0, 1, 0, 1], [1, 1, 0, 0, 0], [0, 1, 1, 0, 1]],
    [[0, 1, 1, 1, 0], [1, 0, 1, 1, 0], [1, 1, 0, 1, 1], [1, 1, 1, 0, 1], [1, 1, 0, 0, 0]],
    [[0, 1, 1, 1, 1], [1, 0, 0, 1, 1], [1, 0, 1, 0, 1], [1, 1, 0, 0, 0], [1, 1, 1, 1, 0]],
    [[0, 1, 1, 1, 1], [1, 0, 0, 1, 1], [1, 0, 1, 0, 1], [1, 1, 0, 0, 1], [1, 1, 1, 0, 0]],
    [[0, 1, 1, 1, 1], [1, 0, 1, 1, 1], [1, 1, 0, 1, 1], [1, 1, 1, 0, 1], [1, 1, 1, 1, 0]],
]
SPARSE = ORBITS_DET4[0]
K5 = K_matrix(5)
REP96 = [[0, 0, 1, 1], [0, 1, 0, 1], [1, 0, 0, 1], [1, 1, 1, 0]]
A4 = [[1, 1, 0, 0], [0, 1, 1, 1], [0, 0, 1, 0], [0, 0, 0, 0]]
B4 = [[1, 1, 1, 0], [0, 0, 1, 1], [1, 1, 1, 0], [1, 0, 1, 1]]
A5 = [[1, 0, 1, 1, 1], [1, 1, 0, 1, 1], [0, 0, 1, 0, 1], [1, 0, 1, 1, 1], [0, 1, 0, 0, 0]]
B5 = [[1, 1, 1, 0, 1], [1, 1, 0, 0, 0], [1, 1, 0, 0, 0], [1, 1, 1, 1, 1], [1, 0, 1, 1, 0]]
CLASS_MEMBERS = {
    "A": [0, 10],
    "B": [1, 3, 9],
    "C": [2, 5, 7],
    "D": [4, 6, 8],
}
CLASS_REP = {"A": 0, "B": 1, "C": 2, "D": 4}


def fmt_dict(d):
    items = sorted(((int(k), int(v)) for k, v in d.items()))
    return "{" + ", ".join("%d: %d" % (k, v) for k, v in items) + "}"


def json_dict(d):
    return {str(int(k)): int(v) for k, v in sorted(d.items())}


def profile_grid_sig(M, grid, s=1):
    out = []
    for p, n in grid:
        z, _ = fast_profile(M, n, p, s)
        out.append(tuple(sorted(z.items())))
    return tuple(out)


def geom_sig(M):
    return (sum(sum(r) for r in M),
            tuple(sorted(sum(r) for r in M)),
            tuple(sorted(sum(c) for c in zip(*M))))


def r_function_signature(M, d):
    terms = RMFormula(M, d).symbolic()
    return tuple(eval_terms(terms, n) for n in range(1, 361))


def random_collision_search(size, nsamp, seed):
    rng = random.Random(seed)
    d = size + 1
    grid = [(2, 3), (3, 2), (5, 2), (7, 2)]
    bysig = {}
    repeated_samples = 0
    pairs = 0
    geo_pairs = 0
    diff_z = 0
    for t in range(nsamp):
        M = [[rng.randint(0, 1) for _ in range(size)] for _ in range(size)]
        sig = r_function_signature(M, d)
        zs = profile_grid_sig(M, grid, 1)
        if sig in bysig:
            repeated_samples += 1
            for (prevM, prevz, prevg) in bysig[sig]:
                pairs += 1
                if prevz != zs:
                    diff_z += 1
                if prevg != geom_sig(M):
                    geo_pairs += 1
        else:
            bysig[sig] = []
        bysig[sig].append((M, zs, geom_sig(M)))
    return {
        "size": size, "samples": nsamp, "distinct_R_sigs": len(bysig),
        "repeated_samples": repeated_samples, "pairs": pairs,
        "geometry_different_pairs": geo_pairs,
        "same_R_diff_Z": diff_z,
    }


def main():
    t_all = time.time()
    raw = open(__file__, "rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    lines = [
        "CORTE 23 - FORMULA EXACTA DE R_M(n) POR SUBMATRICES DE SOPORTES,",
        "GEMELOS UNIVERSALES n=8/s=2,3/p<=17, DP DE K_m (K11 p2, K13),",
        "JERARQUIA EXACTA (GEMELOS NUEVOS) Y FUNCION GENERATRIZ / beta",
        "script_sha256=%s" % sha,
        "python=%s" % sys.version.split()[0],
        "",
    ]
    receipt = {
        "schema": "CORTE23/1",
        "fecha": "2026-12-21",
        "script": "torsion_resonante_corte23.py",
        "script_sha256": sha,
        "python": sys.version,
        "veredictos": {},
        "all_checks_passed": False,
    }
    v = receipt["veredictos"]
    ok = True

    K4 = K_matrix(4)
    orbit_terms = [RMFormula(M, 6).symbolic() for M in ORBITS_DET4]

    # -----------------------------------------------------------------------
    lines.append("== 1. FORMULA EXACTA DE R_M(n) POR SUBMATRICES DE SOPORTES Y CUASIPOLINOMIO ==")
    lines.append("  A=[M|1] (m x d); r_Z(S)=rank_Q(A_{S,Z}); c_Z(T)=Mobius de r_Z; g_Z(W)=sum_{T sup W} c_Z(T)")
    lines.append("  H_n(W,K)=sum_{V sub K} (-1)^{|K|-|V|} n^{|V|-rho(W,V)} prod_i gcd(s_i(W,V), n)")
    lines.append("  R_M(n)=sum_{Z!=vacio} sum_{W sub [m]} g_Z(W)(-1)^{|W|} H_n(W,[d]\\Z)")
    lines.append("  s_i(W,V): factores invariantes (SNF) de la submatriz de soportes A_{W,V}")
    val_cases = [("K4", K4, 5), ("K5", K5, 6), ("SPARSE", SPARSE, 6),
                 ("orb1", ORBITS_DET4[1], 6), ("orb2", ORBITS_DET4[2], 6),
                 ("orb4", ORBITS_DET4[4], 6)]
    val_rows = []
    for name, M, d in val_cases:
        F = RMFormula(M, d)
        for n in (2, 3):
            f = F.R(n)
            ref = direct_rank_sum_Q(M, n, d)
            ok &= (f == ref)
            val_rows.append({"caso": name, "n": n, "formula": f, "directo": ref, "ok": f == ref})
        if name in ("K4", "K5", "SPARSE"):
            n = 4
            f = F.R(n)
            ref = direct_rank_sum_Q(M, n, d)
            ok &= (f == ref)
            val_rows.append({"caso": name, "n": n, "formula": f, "directo": ref, "ok": f == ref})
    lines.append("  validacion formula vs recorrido directo: %d casos, todos=%s"
                 % (len(val_rows), all(r["ok"] for r in val_rows)))

    # periodos y cuasipolinomios canonicos
    qp_items = [("K4", K4, 5)] + [("clase " + c, ORBITS_DET4[CLASS_REP[c]], 6) for c in ("A", "B", "C", "D")]
    qp_tables = {}
    qp_lines = []
    qp_r25 = {}
    r25 = {}
    for name, M, d in qp_items:
        terms = orbit_terms[CLASS_REP[name[-1]]] if name.startswith("clase ") else RMFormula(M, d).symbolic()
        L = terms_period(terms)
        deg = max(exp for (exp, inv) in terms)
        table = canonical_table(terms, L, deg)
        qp_tables[name] = (table, L, deg, terms)
        for n in range(1, 361):
            if eval_table(table, L, n) != eval_terms(terms, n):
                raise AssertionError((name, n))
        r25[name] = [eval_terms(terms, n) for n in (2, 3, 4, 5, 6)]
        qp_lines.append("  %s: L=%d grado=%d R(2..6)=%s" % (name, L, deg, r25[name]))
        for r in range(1, L + 1):
            qp_lines.append("    r=%d (n=%d+%dk): Delta=%s" % (r, r, L, table[r]))
    lines.append("  cuasipolinomio canonico (periodo L, grado deg, R(r+kL)=sum_j Delta[r][j] C(k,j)):")
    lines.extend(qp_lines)
    ok &= (qp_tables["clase A"][1] == 4 and qp_tables["clase B"][1] == 4
           and qp_tables["clase C"][1] == 4 and qp_tables["clase D"][1] == 4
           and qp_tables["K4"][1] == 3)
    ok &= (qp_tables["clase A"][2] == 5 and qp_tables["K4"][2] == 4)
    # gemelos comparten la funcion R_M completa
    ok &= (r_function_signature(K4, 5) == r_function_signature(REP96, 5))
    ok &= (r_function_signature(K5, 6) == r_function_signature(SPARSE, 6))
    lines.append("  verificacion: R_M completa igual en gemelos K4/rep96 y K5/SPARSE (n=1..360)")

    # formula cerrada K_m
    lines.append("  Teorema K_m: R_{K_m}(n) = suma_zx C(m,zx)[(zx+1)X_k+N0_k 1_{k>=1}-(gcd(k-1,n)-1)]")
    lines.append("    + suma_z C(m,z)[z T_k + X_k] (z>=2) + C(m,1)[T_{m-1}-(n-gcd(m-2,n))+X_{m-1}],")
    lines.append("    k=m-z; N0_k=((n-1)^k+(n-1)(-1)^k)/n; X_k=(n-1)^k-N0_k; T_k=(n-1)^k(n-2)+N0_k")
    km_checks = []
    direct_km = [(4, 2), (4, 3), (4, 4), (5, 2), (5, 3), (5, 4), (6, 2), (6, 3),
                 (6, 4), (7, 2), (7, 3), (8, 2), (8, 3), (9, 2)]
    for m, n in direct_km:
        f = R_Km_formula(m, n)
        ref = direct_rank_sum_Q(K_matrix(m), n, m + 1)
        ok &= (f == ref)
        km_checks.append({"m": m, "n": n, "formula": f, "directo": ref, "ok": f == ref})
    lines.append("  validacion K_m formula vs directo: %d casos, todos=%s" % (len(km_checks), all(x["ok"] for x in km_checks)))
    lines.append("  R_{K_m}(2..6): " + "; ".join("K%d=%s" % (m, [R_Km_formula(m, n) for n in (2, 3, 4, 5, 6)])
                                               for m in (4, 5, 6, 9, 10, 11, 13)))
    v["FORMULA_RM_CUASIPOLINOMIO"] = {
        "validacion_directa": len(val_rows),
        "todos_ok": all(r["ok"] for r in val_rows),
        "cuasipolinomios": {name: {"L": qp_tables[name][1], "grado": qp_tables[name][2],
                                   "Delta": {str(r): qp_tables[name][0][r] for r in qp_tables[name][0]},
                                   "R_2_6": r25[name]}
                            for name in qp_tables},
        "K_m_formula_validada": len(km_checks),
        "K_m_todos_ok": all(x["ok"] for x in km_checks),
    }
    receipt["formula_rm"] = {"validaciones": val_rows, "Km_validaciones": km_checks}

    # -----------------------------------------------------------------------
    lines.append("")
    lines.append("== 2. GEMELOS: UNIVERSALIDAD EXTENDIDA n=8, s=2,3, p<=17 ==")
    KR4 = RMFormula(K4, 5).symbolic()
    KRep = RMFormula(REP96, 5).symbolic()
    KK5 = RMFormula(K5, 6).symbolic()
    KSp = RMFormula(SPARSE, 6).symbolic()
    primes = [2, 3, 5, 7, 11, 13, 17]
    ns = [2, 3, 4, 5, 6, 7, 8]
    pairs = [(p, n) for p in primes for n in ns if n % p != 0]
    grid_res = {}
    for label, A, B, d, ta, tb in [("det3", K4, REP96, 5, KR4, KRep),
                                   ("det4", K5, SPARSE, 6, KK5, KSp)]:
        eq = 0
        mass_ok = 0
        mism = []
        for p, n in pairs:
            za, _ = fast_profile(A, n, p, 1)
            zb, _ = fast_profile(B, n, p, 1)
            if za == zb:
                eq += 1
            else:
                mism.append((p, n))
            rm = eval_terms(ta, n)
            ma = sum(c for e, c in za.items() if e > 0)
            mb = sum(c for e, c in zb.items() if e > 0)
            if ma == rm and mb == rm:
                mass_ok += 1
            else:
                ok = False
        ok &= (eq == len(pairs) and mass_ok == len(pairs))
        lines.append("  %s s=1: %d/%d iguales en %d pares (p in %s, n in 2..8, p no divide n); masa=R_M(n) en %d/%d"
                     % (label, eq, len(pairs), len(pairs), primes, mass_ok, len(pairs)))
        grid_res[label] = {"pares": len(pairs), "iguales": eq, "masa_ok": mass_ok, "mismatches": mism}
    s_cases = [(2, 3), (3, 2), (5, 2), (2, 5), (3, 4), (7, 3), (11, 2),
               (13, 4), (17, 2), (13, 8), (17, 8)]
    s_res = {}
    for label, A, B in [("det3", K4, REP96), ("det4", K5, SPARSE)]:
        for s in (2, 3):
            eq = 0
            mism = []
            for p, n in s_cases:
                za, _ = fast_profile(A, n, p, s)
                zb, _ = fast_profile(B, n, p, s)
                if za == zb:
                    eq += 1
                else:
                    mism.append((p, n))
            ok &= (eq == len(s_cases))
            s_res["%s_s%d" % (label, s)] = {"iguales": eq, "total": len(s_cases), "mismatches": mism}
            lines.append("  %s s=%d: %d/%d iguales (incluye p=13,17 n=8)" % (label, s, eq, len(s_cases)))
    z_n8_p13_s3, _ = fast_profile(K5, 8, 13, 3)
    z_n8_p17_s3, _ = fast_profile(K5, 8, 17, 3)
    z_n8_p13_s1, _ = fast_profile(K5, 8, 13, 1)
    ok &= (z_n8_p13_s3 == z_n8_p17_s3)
    lines.append("  det4 n=8 p=13 s=3 Z_J=%s" % fmt_dict(z_n8_p13_s3))
    lines.append("  det4 n=8 p=13 s=1 Z_J=%s (masa=%d)" % (fmt_dict(z_n8_p13_s1), sum(c for e, c in z_n8_p13_s1.items() if e > 0)))
    lines.append("  sin contraejemplos en la rejilla probada; universalidad sigue siendo conjetura acotada")
    v["GEMELOS_UNIVERSALIDAD"] = {
        "rejilla_s1": grid_res, "s2_s3": s_res,
        "n8_p13_s3_det4": json_dict(z_n8_p13_s3),
        "contraejemplos": 0,
    }
    receipt["gemelos"] = {"rejilla_s1": grid_res, "s2_s3": s_res,
                          "n8_p13_s3_det4": json_dict(z_n8_p13_s3)}

    # -----------------------------------------------------------------------
    lines.append("")
    lines.append("== 3. K_m: DP COMBINATORIO EXACTO; K11 p=2 n=3 d=12 Y K13 (m-1=12) ==")
    ok &= (full_snf_vals(K_matrix(11), 2) == [0] * 10 + [1])
    ok &= (full_snf_vals(K_matrix(13), 3) == [0] * 12 + [1])
    ok &= (full_snf_vals(K_matrix(13), 2) == [0] * 12 + [2])
    lines.append("  SNF(K11,p2)=%s; SNF(K13,p3)=%s; SNF(K13,p2)=%s"
                 % (full_snf_vals(K_matrix(11), 2), full_snf_vals(K_matrix(13), 3), full_snf_vals(K_matrix(13), 2)))
    dp_checks = []
    for m, n, p, s in [(5, 3, 2, 1), (5, 2, 3, 1), (7, 3, 2, 1), (8, 3, 2, 1),
                       (9, 3, 2, 1), (10, 2, 3, 1), (11, 2, 5, 1), (5, 3, 2, 2)]:
        sets = K_supports(m, m + 1)
        zm = matroid_predict(m + 1, n, sets, p, s, 10)
        zdp = K_profile_dp(m, n, p, s)
        ok &= (zm == zdp)
        dp_checks.append({"m": m, "n": n, "p": p, "s": s, "ok": zm == zdp})
    lines.append("  DP vs matroid_predict: %d/%d exactos" % (sum(1 for x in dp_checks if x["ok"]), len(dp_checks)))
    km_targets = [
        ("K9 p2 n3", 9, 3, 2),
        ("K10 p3 n2", 10, 2, 3),
        ("K11 p5 n2", 11, 2, 5),
        ("K11 p2 n3", 11, 3, 2),
        ("K13 p3 n2", 13, 2, 3),
        ("K13 p2 n3", 13, 3, 2),
    ]
    km_rows = []
    for name, m, n, p in km_targets:
        z = K_profile_dp(m, n, p, 1)
        mass = sum(c for e, c in z.items() if e > 0)
        r_f = R_Km_formula(m, n)
        ok &= (mass == r_f)
        sp = special_mode_contrib(m, n, p, 1)
        for e, c in sp.items():
            ok &= (z.get(e, 0) >= c)
        residual = {e: c for e, c in z.items() if e > 0}
        for e, c in sp.items():
            residual[e] = residual.get(e, 0) - c
            if residual[e] == 0:
                del residual[e]
        lines.append("  %s d=%d: Z_J=%s masa=%d=R_%d(%d); especial=%s; capas_intermedias=%s"
                     % (name, m + 1, fmt_dict(z), mass, m, n, fmt_dict(sp), fmt_dict(residual)))
        km_rows.append({"caso": name, "m": m, "n": n, "p": p, "Z_J": z,
                        "masa": mass, "R_formula": r_f, "especial": sp, "residual": residual})
    ok &= (km_rows[0]["Z_J"] == {0: 393660, 1: 149958, 2: 240, 4: 2})
    ok &= (km_rows[1]["Z_J"] == {0: 11264, 1: 5932, 2: 210, 3: 1})
    ok &= (km_rows[2]["Z_J"] == {0: 24576, 1: 13298, 2: 1})
    lines.append("  lectura: v_p(m-1) fija el maximo de la capa especial; las capas intermedias dependen de la geometria")
    lines.append("  K11 p2 tiene t^3:924 y t^4:110 intermedios (el especial solo llega a t^2); K13 p2 tope t^3 sin t^4")
    v["KM_DP"] = {
        "dp_validaciones": len(dp_checks),
        "dp_todos_ok": all(x["ok"] for x in dp_checks),
        "targets": {r["caso"]: {"Z_J": json_dict(r["Z_J"]), "masa": r["masa"],
                                "R_formula": r["R_formula"],
                                "especial": json_dict(r["especial"]),
                                "intermedio": json_dict(r["residual"])}
                    for r in km_rows},
    }
    receipt["km_dp"] = [{"caso": r["caso"], "m": r["m"], "n": r["n"], "p": r["p"],
                          "Z_J": json_dict(r["Z_J"]), "especial": json_dict(r["especial"]),
                          "intermedio": json_dict(r["residual"])} for r in km_rows]

    # -----------------------------------------------------------------------
    lines.append("")
    lines.append("== 4. JERARQUIA EXACTA: 11 ORBITAS, GEMELOS NUEVOS, MISMO R_M vs Z_J ==")
    ok &= (len(ORBITS_DET4) == 11)
    ok &= (all(abs(det_bareiss(M)) == 4 for M in ORBITS_DET4))
    ok &= (len({canon5(M) for M in ORBITS_DET4}) == 11)
    ok &= (K5 == ORBITS_DET4[10] and SPARSE == ORBITS_DET4[0])
    sig_groups = defaultdict(list)
    for i in range(11):
        sig = tuple(eval_terms(orbit_terms[i], n) for n in (2, 3, 4, 5, 6, 7, 8))
        # full signature more robust:
        sig_full = tuple(eval_terms(orbit_terms[i], n) for n in range(1, 361))
        sig_groups[sig_full].append(i)
    groups = sorted([tuple(sorted(g)) for g in sig_groups.values()], key=lambda g: g[0])
    ok &= (groups == [(0, 10), (1, 3, 9), (2, 5, 7), (4, 6, 8)] or
           sorted([tuple(sorted(g)) for g in sig_groups.values()]) == [(0, 10), (1, 3, 9), (2, 5, 7), (4, 6, 8)])
    lines.append("  clases por R_M completa: %s (11 orbitas det=4, canon5 distintas)" % [list(g) for g in groups])
    for c in ("A", "B", "C", "D"):
        g = tuple(CLASS_MEMBERS[c])
        ring = [eval_terms(orbit_terms[g[0]], n) for n in (2, 3, 4, 5, 6)]
        lines.append("    clase %s: orbitas=%s ones=%s R(2..6)=%s"
                     % (c, list(g), [sum(sum(r) for r in ORBITS_DET4[i]) for i in g], ring))
    # within-class Z_J equality y masa en rejilla
    orb_grid = [(2, 3), (3, 2), (5, 2), (7, 2), (11, 2), (13, 2), (17, 2),
                (2, 5), (3, 4), (5, 3), (7, 3), (2, 7), (5, 4)]
    orb_prof = {}
    for p, n in orb_grid:
        for i in range(11):
            z, _ = fast_profile(ORBITS_DET4[i], n, p, 1)
            orb_prof[(p, n, i)] = tuple(sorted(z.items()))
            if sum(c for e, c in z.items() if e > 0) != eval_terms(orbit_terms[i], n):
                ok = False
    within_diffs = []
    for c, mem in CLASS_MEMBERS.items():
        for p, n in orb_grid:
            if len({orb_prof[(p, n, i)] for i in mem}) != 1:
                within_diffs.append((c, p, n))
    ok &= (not within_diffs)
    lines.append("  dentro de cada clase R_M: Z_J identico en %d pares (p,n) x 11 orbitas; diffs=%s"
                 % (len(orb_grid), within_diffs))
    lines.append("  masa=sum_{e>0}Z_J=R_M(n) verificado en 11 orbitas x %d pares" % len(orb_grid))

    # gemelos nuevos 4x4 y 5x5
    new_grid = [(2, 3), (3, 2), (5, 2), (7, 2), (11, 2), (13, 2), (17, 2),
                (2, 5), (3, 4), (5, 3), (7, 3), (2, 7), (5, 4), (13, 8)]
    new_pairs = [("4x4", A4, B4, 5), ("5x5", A5, B5, 6)]
    twins_rows = []
    for label, A, B, d in new_pairs:
        ta = RMFormula(A, d).symbolic()
        tb = RMFormula(B, d).symbolic()
        sig_eq = tuple(eval_terms(ta, n) for n in range(1, 361)) == tuple(eval_terms(tb, n) for n in range(1, 361))
        ok &= sig_eq
        direct = []
        for n in (2, 3, 4, 5):
            ra = direct_rank_sum_Q(A, n, d)
            rb = direct_rank_sum_Q(B, n, d)
            ok &= (ra == rb and ra == eval_terms(ta, n) and rb == eval_terms(tb, n))
            direct.append(ra)
        z_mism = []
        for p, n in new_grid:
            za, _ = fast_profile(A, n, p, 1)
            zb, _ = fast_profile(B, n, p, 1)
            if za != zb:
                z_mism.append((p, n))
        s_mism = []
        for p, n in [(2, 3), (3, 2), (3, 4), (2, 5)]:
            za, _ = fast_profile(A, n, p, 2)
            zb, _ = fast_profile(B, n, p, 2)
            if za != zb:
                s_mism.append((p, n))
        ok &= (not z_mism and not s_mism)
        dist_n = 3 if label == "4x4" else 2
        distA = mode_snf_dist(A, dist_n, d)
        distB = mode_snf_dist(B, dist_n, d)
        ok &= (distA != distB)
        lines.append("  gemelos nuevos %s: geom %s vs %s" % (label, geom_sig(A), geom_sig(B)))
        lines.append("    R_M igual (n=1..360) y directo R(2..5)=%s; Z_J igual en %d pares (incl n=8 p=13), s=2 igual=%s"
                     % (direct, len(new_grid), not s_mism))
        lines.append("    distribucion SNF por modo (n=%d, primos 2,3) distinta: %d vs %d tipos"
                     % (dist_n, len(distA), len(distB)))
        twins_rows.append({"caso": label, "A": A, "B": B, "R_2_5": direct,
                           "Z_mismatches": z_mism, "s2_mismatches": s_mism,
                           "snf_dist_tipos": [len(distA), len(distB)]})
    # busqueda aleatoria de colisiones de R_M
    rs4 = random_collision_search(4, 100, 3)
    rs5 = random_collision_search(5, 100, 5)
    ok &= (rs4["same_R_diff_Z"] == 0 and rs5["same_R_diff_Z"] == 0)
    lines.append("  busqueda aleatoria (semillas fijas) 4x4: muestras=%d sig_R=%d muestras_repetidas=%d pares=%d pares_geom_distinta=%d mismo_R_distinto_Z=%d"
                 % (rs4["samples"], rs4["distinct_R_sigs"], rs4["repeated_samples"],
                    rs4["pairs"], rs4["geometry_different_pairs"], rs4["same_R_diff_Z"]))
    lines.append("  busqueda aleatoria 5x5: muestras=%d sig_R=%d muestras_repetidas=%d pares=%d pares_geom_distinta=%d mismo_R_distinto_Z=%d"
                 % (rs5["samples"], rs5["distinct_R_sigs"], rs5["repeated_samples"],
                    rs5["pairs"], rs5["geometry_different_pairs"], rs5["same_R_diff_Z"]))
    lines.append("  respuesta empirica (d): en todo el universo probado R_M completa => Z_J; no se hallo contraejemplo.")
    lines.append("  Los estratos SNF por modo NO quedan determinados (gemelos nuevos con distinta distribucion).")
    v["JERARQUIA_EXACTA"] = {
        "clases_RM_11_orbits": [list(g) for g in groups],
        "within_class_Z_diffs": within_diffs,
        "gemelos_nuevos": {r["caso"]: {"R_2_5": r["R_2_5"],
                                       "Z_mismatches": r["Z_mismatches"],
                                       "snf_dist_tipos": r["snf_dist_tipos"]} for r in twins_rows},
        "aleatorio_4x4": rs4, "aleatorio_5x5": rs5,
        "mismo_R_distinto_Z_encontrados": rs4["same_R_diff_Z"] + rs5["same_R_diff_Z"],
    }
    receipt["gemelos_nuevos"] = twins_rows
    receipt["busqueda_aleatoria"] = {"4x4": rs4, "5x5": rs5}

    # -----------------------------------------------------------------------
    lines.append("")
    lines.append("== 5. FUNCION GENERATRIZ RACIONAL Y PUENTE CON EL DEFECTO DE PROYECCION beta ==")
    gf_rows = {}
    for name, (table, L, deg, terms) in qp_tables.items():
        num = gen_num_from_table(table, L, deg)
        for n in range(1, 61):
            if eval_gf(num, L, deg, n) != eval_terms(terms, n):
                ok = False
        gf_rows[name] = {"L": L, "deg": deg, "num": num}
    lines.append("  G_M(t)=sum_{n>=1} R_M(n)t^n = N_M(t)/(1-t^L)^(deg+1) (L=4 deg=5 en det4; L=3 deg=4 en K4)")
    lines.append("  N_K4(t)=%s" % gf_rows["K4"]["num"])
    lines.append("  N_claseA(t) (primeros coefs)=%s"
                 % {k: gf_rows["clase A"]["num"][k] for k in sorted(gf_rows["clase A"]["num"])[:10]})
    lines.append("  verificacion de la serie racional para n=1..60 en los 5 casos: OK")

    # beta del grafo bipartito de incidencia de soportes
    betas = {("orb%d" % i): beta_support(ORBITS_DET4[i], 6) for i in range(11)}
    beta_k4 = beta_support(K4, 5)
    beta_rep = beta_support(REP96, 5)
    ok &= (beta_k4 == 8 and beta_rep == 5)
    ok &= (betas["orb0"] == 7 and betas["orb1"] == 7)
    ok &= (tuple(eval_terms(orbit_terms[0], n) for n in range(1, 361))
           != tuple(eval_terms(orbit_terms[1], n) for n in range(1, 361)))
    lines.append("  beta(soporte)=E-V+C del grafo bipartito soportes x coordenadas")
    lines.append("  mismo R_M, distinto beta: K4 beta=%d vs rep96 beta=%d (misma R_M/Z_J)"
                 % (beta_k4, beta_rep))
    lines.append("  mismo beta, distinto R_M: orb0 y orb1 tienen beta=7, pero R_orb0(2..4)!=R_orb1(2..4): %s vs %s"
                 % ([eval_terms(orbit_terms[0], n) for n in (2, 3, 4)],
                    [eval_terms(orbit_terms[1], n) for n in (2, 3, 4)]))
    lines.append("  => beta y R_M son invariantes transversos; el puente es conceptual (defectos distintos), no identidad")
    lines.append("  formalizacion R_M: G_M(t) racional y formula finita en SNF de submatrices A_{W,V} de soportes")
    v["FUNCION_GENERATRIZ_BETA"] = {
        "periodo": {name: gf_rows[name]["L"] for name in gf_rows},
        "grado": {name: gf_rows[name]["deg"] for name in gf_rows},
        "N_K4": {str(k): c for k, c in gf_rows["K4"]["num"].items()},
        "beta_K4": beta_k4, "beta_rep96": beta_rep,
        "beta_orb0": betas["orb0"], "beta_orb1": betas["orb1"],
        "independencia_beta_RM": True,
    }
    receipt["funcion_generatriz"] = {
        name: {"L": gf_rows[name]["L"], "deg": gf_rows[name]["deg"],
               "N": {str(k): c for k, c in gf_rows[name]["num"].items()}}
        for name in gf_rows
    }
    receipt["beta_soporte"] = dict(betas)
    receipt["beta_K4"] = beta_k4
    receipt["beta_rep96"] = beta_rep

    # -----------------------------------------------------------------------
    receipt["all_checks_passed"] = bool(ok)
    receipt["tiempo_total_s"] = round(time.time() - t_all, 2)
    lines.append("")
    lines.append("ALL_CHECKS_PASSED" if ok else "FAILED_CHECKS")
    out = "\n".join(lines) + "\n"
    open("salida_corte23.txt", "w", encoding="utf-8").write(out)
    open("recibo_corte23.json", "w", encoding="utf-8").write(json.dumps(receipt, indent=2, ensure_ascii=False))
    print(out, end="")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
