#!/usr/bin/env python3
"""Compact standalone verifier for the twelve examples (4 flat 5-tori, 8 flat 6-tori).
Usage: python -I -B check.py [--data PATH]   (Python 3.10+ stdlib only; no writes.)
"""
from __future__ import annotations

import argparse
from collections import Counter, deque
import itertools
import json
import math
from pathlib import Path

R5_MODELS = ("L2", "L3", "L4", "F")
R5_DIAG = (7, 21, 3, 13, 84)
R5_M = [[R5_DIAG[i] if i == j else 0 for j in range(5)] for i in range(5)]
R5_BASES = {
    "L2": [[1, 1, 1, 1, 1], [4, 0, 4, 0, 0], [2, 2, -2, -2, 0], [0, 0, 4, -4, 0], [3, -1, -5, -1, 1]],
    "L3": [[1, 1, 1, 1, 1], [4, 0, -4, 0, 0], [2, -2, 2, -2, 0], [0, 0, 4, 4, 0], [2, 2, 6, -2, 0]],
    "L4": [[1, 1, 1, 1, 1], [4, 0, 4, 0, 0], [2, -2, -2, 2, 0], [0, 0, 4, 4, 0], [1, 1, -7, 1, -1]],
    "F":  [[2, -2, -1, -1, 0], [1, 1, -4, 0, -1], [1, 1, -2, 2, 1], [0, 0, 4, 4, 0], [4, 0, 7, -1, 0]],
}
R5_B1_PRODS = {"L2": [40, 24, -40, 56], "L3": [16, -48, 64, 48], "L4": [40, -8, 64, -64], "F": [-16, -48, -64, 48]}
R5_REPS = {
    "L2": ((2, 2, -2, -2, 0), (1, 1, 5, -3, 1), 104), "L3": ((2, -2, 2, -2, 0), (1, 1, 5, -3, -1), 80),
    "L4": ((2, -2, -2, 2, 0), (1, 1, 5, -3, -1), 136), "F": ((1, 1, -2, 2, 1), (2, 2, 8, 0, 0), 8),
}
R6_MODELS = ("xyx", "xyy", "zyx", "zyy", "xzx", "xzz", "yzx", "yzz")
R6_B, R6_2H = ((4, 1, 2), (1, 9, 4), (2, 4, 9)), ((2, -1), (-1, 2))
R6_M_DBL = [[a * b for a in ar for b in br] for ar in R6_B for br in R6_2H]
VEC = {"0": (0, 0), "x": (1, 0), "y": (0, 1), "z": (-1, -1), "-x": (-1, 0)}
R6_V = {"xyx": "y", "xyy": "-x", "zyx": "0", "zyy": "z", "xzx": "y", "xzz": "0", "yzx": "-x", "yzz": "z"}
R6_QV = {"xyx": 18, "xyy": 15, "zyx": 14, "zyy": 15, "xzx": 15, "xzz": 14, "yzx": 15, "yzz": 18}
R6_INNER = {
    "xyx": (2, 0, 2), "xyy": (2, 6, 11), "zyx": (5, 9, 2), "zyy": (5, 3, 11),
    "xzx": (8, 0, 5), "xzz": (8, 6, 2), "yzx": (1, 9, 5), "yzz": (1, 3, 2),
}

def req(ok: bool, msg: str) -> None:
    if not ok:
        raise AssertionError(msg)

def int_mat(obj, nr: int, nc: int, tag: str) -> list[list[int]]:
    req(isinstance(obj, list) and len(obj) == nr, f"{tag}: expected {nr} rows")
    for r in obj:
        req(isinstance(r, list) and len(r) == nc and all(type(x) is int for x in r), f"{tag}: expected {nc} ints")
    return obj

def matmul(a, b):
    return [[sum(a[i][t] * b[t][j] for t in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]

def gram(basis, metric):
    return matmul(matmul(basis, metric), [list(c) for c in zip(*basis)])

def ip(u, v, metric) -> int:
    return sum(ui * sum(metric[i][j] * vj for j, vj in enumerate(v) if vj) for i, ui in enumerate(u) if ui)

def det(mat) -> int:
    n, a, sign, prev = len(mat), [list(r) for r in mat], 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            sw = next((r for r in range(k + 1, n) if a[r][k] != 0), None)
            if sw is None:
                return 0
            a[k], a[sw], sign = a[sw], a[k], -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * piv - a[i][k] * a[k][j]) // prev
            a[i][k] = 0
        prev = piv
    return sign * a[n - 1][n - 1]

def minors(mat) -> list[int]:
    return [det([r[:k] for r in mat[:k]]) for k in range(1, len(mat) + 1)]

def row_hnf(rows):
    m, nr, nc, pr = [list(r) for r in rows], len(rows), len(rows[0]), 0
    for c in range(nc):
        if pr >= nr:
            break
        while (nz := [r for r in range(pr, nr) if m[r][c] != 0]):
            br = min(nz, key=lambda r: abs(m[r][c]))
            m[pr], m[br] = m[br], m[pr]
            if m[pr][c] < 0:
                m[pr] = [-x for x in m[pr]]
            piv, ch = m[pr][c], False
            for r in range(pr + 1, nr):
                if m[r][c] != 0:
                    q = m[r][c] // piv
                    m[r] = [m[r][j] - q * m[pr][j] for j in range(nc)]
                    ch = True
            if not ch:
                break
        if m[pr][c] != 0:
            piv = m[pr][c]
            for r in range(pr):
                if m[r][c] != 0:
                    q = m[r][c] // piv
                    m[r] = [m[r][j] - q * m[pr][j] for j in range(nc)]
            pr += 1
    return [r for r in m if any(r)]

def connected_gram(g) -> bool:
    seen, q = {0}, deque([0])
    while q:
        i = q.popleft()
        for j, val in enumerate(g[i]):
            if j not in seen and val != 0:
                seen.add(j)
                q.append(j)
    return len(seen) == len(g)

def ab5(v) -> tuple[int, int]:
    x, y, r, s, z = v
    return x * x + 3 * y * y + 12 * z * z, 3 * r * r + 13 * s * s

def in_r5(name: str, v) -> bool:
    x, y, r, s, z = v
    if name == "F":
        h, rem = divmod(r - s, 4)
        return rem == 0 and (z - h) % 2 == 0 and (x - h + 2 * s + 2 * z) % 8 == (y - h - 2 * s + 2 * z) % 8 == 0
    idx = {"L2": 1, "L3": 2, "L4": 3}[name]
    return len({c % 4 for c in v[:4]}) == 1 and (z - x) % 2 == 0 and (2 * (x + v[idx]) - sum(v[:4]) - 4 * (x - z)) % 16 == 0

def r5_hnf(name: str):
    b = [[int(i == j) for j in range(5)] for i in range(5)]
    if name == "F":
        congs = [([0, 0, 1, -1, 0], 4), ([0, 0, -1, 1, 4], 8), ([4, 0, -1, 9, 8], 32), ([0, 4, -1, -7, 8], 32)]
    else:
        t = [-3, -1, -1, -1, 4]
        t[{"L2": 1, "L3": 2, "L4": 3}[name]] = 1
        congs = [([1, -1, 0, 0, 0], 4), ([1, 0, -1, 0, 0], 4), ([1, 0, 0, -1, 0], 4), ([1, 0, 0, 0, -1], 2), (t, 16)]
    for coeffs, mod in congs:
        rv = [sum(b[i][j] * coeffs[j] for j in range(5)) % mod for i in range(5)]
        aug = [[rv[i]] + [int(i == j) for j in range(5)] for i in range(5)] + [[mod] + [0] * 5]
        b = row_hnf(matmul([r[1:] for r in row_hnf(aug) if r[0] == 0], b))
    return b

def check_r5_bijections() -> tuple[int, int, int]:
    # Section 6 lists the periods of the tests for membership and sign choices.
    # Energy preservation over the entire lattice follows from the formulas in Section 4.2.
    def phi(i: int, j: int, v):
        u = list(v)
        if v[0] % 2 == 0:
            u[i - 1], u[j - 1] = -u[i - 1], -u[j - 1]
        elif (v[j - 1] - v[i - 1]) % 8 == 4:
            u[4] = -u[4]
        return tuple(u)
    n_ij = 0
    for i, j in itertools.permutations((2, 3, 4), 2):
        for x in range(16):
            g = range(x % 4, 16, 4)
            for y, r, s, z in itertools.product(g, g, g, range(x % 2, 4, 2)):
                v = (x, y, r, s, z)
                if in_r5(f"L{i}", v):
                    w = phi(i, j, v)
                    req(in_r5(f"L{j}", w) and phi(j, i, w) == v and ab5(w) == ab5(v), f"Section 4.2 (rank-five bijections) L{i}->L{j} failed at {v}")
                    n_ij += 1
    n_l3 = n_f = 0
    for a, k, h, b, z in itertools.product(range(8), range(4), range(8), range(8), range(8)):
        if (k - h) % 2 or (a - b - k) % 4 or (z - (b - h - k)) % 4:
            continue
        v = (a + 3 * k, a - k, b + 4 * h, b, z)
        req(in_r5("L3", v), "L3 param mismatch")
        if h % 2 == 0:
            bp, X, Y, Z = -b - (3 * h) // 2, 2 * a, -2 * z, -k
            rec = (X // 2, -Z, h, -bp - (3 * h) // 2, -Y // 2)
        else:
            bp, X, Y = b, a - 3 * z, a + z
            sg = [s for s in (1, -1) if (2 * s * k - (h + 2 * b - Y)) % 8 == 0]
            req(len(sg) == 1, "L3->F odd-h sign not unique")
            Z, zr = sg[0] * k, (Y - X) // 4
            ar = Y - zr
            tau = [t for t in (1, -1) if (t * Z - (ar - bp)) % 4 == 0]
            req(len(tau) == 1, "F->L3 odd-h inverse sign not unique")
            rec = (ar, tau[0] * Z, h, bp, zr)
        w = (X, Y, bp + 4 * h, bp, Z)
        req(in_r5("F", w) and ab5(w) == ab5(v) and rec == (a, k, h, b, z), f"L3->F failed at {(a,k,h,b,z)}")
        n_l3 += 1
    for X, Y, h, bp, Z in itertools.product(range(16), range(16), range(8), range(8), range(4)):
        if (Z - h) % 2 or (X - (h - 2 * bp - 2 * Z)) % 8 or (Y - (h + 2 * bp - 2 * Z)) % 8:
            continue
        w = (X, Y, bp + 4 * h, bp, Z)
        if h % 2 == 0:
            req(X % 2 == 0 and Y % 2 == 0, "F even-h parity failed")
            b, a, z, k = -bp - (3 * h) // 2, X // 2, -Y // 2, -Z
            fwd = (2 * a, -2 * z, h, -b - (3 * h) // 2, -k)
        else:
            b, z = bp, (Y - X) // 4
            a = Y - z
            tau = [t for t in (1, -1) if (t * Z - (a - b)) % 4 == 0]
            req(len(tau) == 1, "F->L3 sign not unique")
            k = tau[0] * Z
            sg = [s for s in (1, -1) if (2 * s * k - (h + 2 * b - Y)) % 8 == 0]
            req(len(sg) == 1, "L3->F return sign not unique")
            fwd = (a - 3 * z, a + z, h, b, sg[0] * k)
        v = (a + 3 * k, a - k, b + 4 * h, b, z)
        req(in_r5("L3", v) and ab5(v) == ab5(w) and fwd == (X, Y, h, bp, Z), f"F->L3 failed at {w}")
        n_f += 1
    req((n_ij, n_l3, n_f) == (3072, 512, 512), "Unexpected period-box counts")
    return n_ij, n_l3, n_f

def r6_gens(name: str):
    a_k, b_k, c_k = name
    d_k = "z" if b_k == "y" else "y"
    return ((*VEC[a_k], 0, 0, *VEC[b_k]), (*VEC["y"], *VEC["x"], 0, 0), (*VEC[c_k], -VEC[d_k][0], -VEC[d_k][1], *VEC[d_k]))

def r6_span(name: str) -> set[tuple[int, ...]]:
    p, u, r = ([c & 1 for c in g] for g in r6_gens(name))
    out = {tuple((e * p[i] + f * u[i] + g * r[i]) & 1 for i in range(6)) for e, f, g in itertools.product((0, 1), repeat=3)}
    req(len(out) == 8, f"{name}: binary span size != 8")
    return out

def check_r6_lifts() -> int:
    # Linearity of S in Aut(H) and S^T H S = H extend the checked coset lifts w -> Sw to all integral lifts w + 2Y.
    syms = []
    for ix, iy in itertools.permutations((VEC["x"], VEC["y"], VEC["z"]), 2):
        s = [[ix[0], iy[0]], [ix[1], iy[1]]]
        req(abs(det(s)) == 1 and matmul(matmul([list(c) for c in zip(*s)], R6_2H), s) == [list(r) for r in R6_2H], "S3 sym invalid")
        syms.append(s)
    req(len({tuple(x & 1 for r in s for x in r) for s in syms}) == 6, "S3 mod 2 != GL2(F2)")
    by_ker = {}
    for name in R6_MODELS:
        km = {}
        for w in r6_span(name) - {(0,) * 6}:
            ks = [t for t in itertools.product((0, 1), repeat=3) if any(t)
                  and (t[0] * w[0] ^ t[1] * w[2] ^ t[2] * w[4]) == 0 and (t[0] * w[1] ^ t[1] * w[3] ^ t[2] * w[5]) == 0]
            req(len(ks) == 1 and ks[0] not in km, f"{name}: kernel error on {w}")
            km[ks[0]] = w
        req(len(km) == 7, f"{name}: missing kernels")
        by_ker[name] = km
    apply_s = lambda s, v: [val for j in range(3) for val in (s[0][0] * v[2 * j] + s[0][1] * v[2 * j + 1], s[1][0] * v[2 * j] + s[1][1] * v[2 * j + 1])]
    matches = 0
    for m1, m2 in itertools.product(R6_MODELS, repeat=2):
        sp2 = r6_span(m2)
        for ker, w1 in by_ker[m1].items():
            w2 = by_ker[m2][ker]
            ms = [s for s in syms if tuple(x & 1 for x in apply_s(s, w1)) == w2]
            req(len(ms) == 1, f"{m1}->{m2} ker {ker}: no unique S3 lift")
            sw1 = apply_s(ms[0], w1)
            req(tuple(x & 1 for x in sw1) in sp2 and ip(sw1, sw1, R6_M_DBL) == ip(w1, w1, R6_M_DBL), "lift failed")
            matches += 1
    return matches

def unique_fields(pairs):
    result = dict(pairs)
    req(len(result) == len(pairs), "Duplicate JSON field")
    return result


def check_types(obj):
    if isinstance(obj, dict):
        for v in obj.values():
            check_types(v)
    elif isinstance(obj, list):
        for v in obj:
            check_types(v)
    else:
        req(type(obj) in (str, int), "Expected strings and exact integers only")


def check_aux(name, rec, basis, hnf, g):
    n = len(basis)
    req(rec["basis_hnf"] == hnf, f"{name}: HNF mismatch")
    u = int_mat(rec["hnf_to_basis"], n, n, name)
    v = int_mat(rec["basis_to_hnf"], n, n, name)
    req(matmul(u, hnf) == basis and matmul(v, basis) == hnf, f"{name}: basis changes")
    req(rec["det_basis_signed"] == det(basis) and rec[f"index_in_Z{n}"] == abs(det(basis)), f"{name}: index")
    req(rec["gram_entry_gcd"] == math.gcd(*itertools.chain(*g)), f"{name}: Gram content")
    req(rec["signature"] == [n, 0], f"{name}: signature")


def verify_all(data_path: Path) -> None:
    data = json.loads(data_path.read_text(encoding="utf-8"), object_pairs_hook=unique_fields)
    check_types(data)
    req(data.get("schema") == "isospectral-flat-tori-5-6-v1", f"Bad schema: {data.get('schema')}")
    r5, r6 = data["rank5"], data["rank6"]
    req(data["conventions"]["basis_orientation"] == "rows", "Basis orientation")
    req(data["conventions"]["gram_formula"] == "G = R @ M @ R^T", "Gram convention")
    req(r5["dim"] == 5 and r5["coord_order"] == list("xyrsz"), "rank5 coordinates")
    req(r5["metric_raw_diag"] == list(R5_DIAG), "rank5 ambient metric")
    req(r6["dim"] == 6 and r6["coord_order"] == "s1 t1 s2 t2 s3 t3".split(), "rank6 coordinates")
    req(r6["matrix_flatten"] == "column-major: X = [[s1, s2, s3], [t1, t2, t3]]", "rank6 flattening")
    req(r6["B"] == list(map(list, R6_B)) and r6["H_doubled"] == list(map(list, R6_2H)), "rank6 factors")
    req(r6["H_raw_text"] == [["1", "-1/2"], ["-1/2", "1"]], "rank6 H")
    req(r6["metric_doubled"] == R6_M_DBL, "rank6 ambient metric")
    req(r5.get("gram_scale") == "raw" and r5.get("gram_scale_factor") == 1, "rank5 scale must be raw/1")
    req(r6.get("gram_scale") == "doubled" and r6.get("gram_scale_factor") == 2, "rank6 scale must be doubled/2")
    req(set(r5["models"]) == set(R5_MODELS), f"rank5 model set mismatch: {sorted(r5['models'])}")
    req(set(r6["models"]) == set(R6_MODELS), f"rank6 model set mismatch: {sorted(r6['models'])}")

    for name in R5_MODELS:
        hnf = r5_hnf(name)
        diag = [hnf[i][i] for i in range(5)]
        req(math.prod(diag) == 512 and all(in_r5(name, row) for row in hnf), f"{name}: HNF invalid")
        req([pt for pt in itertools.product(*(range(d) for d in diag)) if in_r5(name, pt)] == [(0,) * 5], f"{name}: HNF != def")
        rec = r5["models"][name]
        req(rec.get("gram_scale") == "raw" and rec.get("gram_scale_factor") == 1, f"{name}: wrong gram scale")
        basis = int_mat(rec.get("basis"), 5, 5, f"rank5.{name}.basis")
        req(basis == R5_BASES[name] and all(in_r5(name, row) for row in basis) and abs(det(basis)) == 512, f"rank5.{name}: basis error")
        g = gram(basis, R5_M)
        req(int_mat(rec.get("gram"), 5, 5, f"rank5.{name}.gram") == g, f"rank5.{name}: Gram mismatch")
        check_aux(name, rec, basis, hnf, g)
        req(all(x > 0 for x in minors(g)) and rec.get("det_gram_raw") == det(g), f"{name}: Gram PD/det error")
        req(g[0][1:] == R5_B1_PRODS[name] and max(g[i][i] for i in range(5)) < 288 and connected_gram(g), f"{name}: short-basis error")
    n_ij, n_l3, n_f = check_r5_bijections()
    bounds5 = [math.isqrt(304 // c) for c in R5_DIAG]
    found5 = {m: [] for m in R5_MODELS}
    for v in itertools.product(*(range(-b, b + 1) for b in bounds5)):
        if 0 < (q := ip(v, v, R5_M)) <= 304:
            for m in R5_MODELS:
                if in_r5(m, v):
                    found5[m].append((q, v))
    hists5 = {m: Counter(q for q, _ in found5[m]) for m in R5_MODELS}
    req(all(hists5[m] == hists5["L2"] and Counter(ab5(v) for _, v in found5[m]) == Counter(ab5(v) for _, v in found5["L2"]) for m in R5_MODELS), "rank5 shell mismatch")
    req(hists5["L2"][128] == 2 and sorted(hists5["L2"])[:2] == [128, 160], "rank5 mu/nu failed")
    req(hists5["L2"] == {128: 2, 160: 2, 176: 2, 208: 2, 256: 6, 272: 8, 288: 2, 304: 2}, "rank5 shell counts")
    for m in ("L3", "F"):
        early = [next(v for t, v in found5[m] if t == q) for q in (128, 160, 176, 208, 288)]
        products = [abs(ip(u, v, R5_M)) for u, v in itertools.combinations(early, 2)]
        req(products == [16, 48, 80, 48, 32, 48, 96, 128, 0, 48], f"{m}: early products")
    ips5 = {}
    for m in R5_MODELS:
        s176, s304 = [v for q, v in found5[m] if q == 176], [v for q, v in found5[m] if q == 304]
        u_e, v_e, ip_e = R5_REPS[m]
        rep = r5["models"][m]["paper_representatives"]
        req(len(s176) == len(s304) == 2 and u_e in s176 and v_e in s304 and abs(ip(u_e, v_e, R5_M)) == ip_e, f"{m}: Sections 4.3-4.4 (shells, separation) mismatch")
        req(rep["u_176"] == list(u_e) and rep["v_304"] == list(v_e) and rep["abs_inner_raw"] == ip_e, f"{m}: data rep mismatch")
        ips5[m] = ip_e
    req(len(set(ips5.values())) == 4, "rank5 products not distinct")

    req(minors([[4 * R6_B[i][j] - 13 * int(i == j) for j in range(3)] for i in range(3)]) == [3, 53, 3], "4B-13I minors != [3,53,3]")
    for name in R6_MODELS:
        sp = r6_span(name)
        hnf = row_hnf([[2 * int(i == j) for j in range(6)] for i in range(6)] + [list(g) for g in r6_gens(name)])
        diag = [hnf[i][i] for i in range(6)]
        req(math.prod(diag) == 8 and all(tuple(x & 1 for x in r) in sp for r in hnf), f"{name}: HNF invalid")
        req([pt for pt in itertools.product(*(range(d) for d in diag)) if tuple(x & 1 for x in pt) in sp] == [(0,) * 6], f"{name}: HNF != def")
        rec = r6["models"][name]
        req(rec.get("gram_scale") == "doubled" and rec.get("gram_scale_factor") == 2, f"{name}: wrong gram scale")
        p, u, r = r6_gens(name)
        req(rec["a_b_c"] == list(name) and rec["d"] == ("z" if name[1] == "y" else "y"), f"{name}: label")
        req(rec["generators_PUR"] == dict(zip("PUR", map(list, (p, u, r)))), f"{name}: generators")
        req(rec["v_for_V"] == R6_V[name] and rec["q_V"] == R6_QV[name], f"{name}: V")
        exp_b = [list(p), list(u), list(r), [2, 0, 0, 0, 0, 0], [0, 2, 0, 0, 0, 0], [*VEC[R6_V[name]], *VEC[name[1]], *VEC["x"]]]
        basis = int_mat(rec.get("basis"), 6, 6, f"rank6.{name}.basis")
        req(basis == exp_b and all(tuple(x & 1 for x in row) in sp for row in basis) and abs(det(basis)) == 8, f"rank6.{name}: basis error")
        g = gram(basis, R6_M_DBL)
        req(int_mat(rec.get("gram"), 6, 6, f"rank6.{name}.gram") == g, f"rank6.{name}: Gram mismatch")
        check_aux(name, rec, basis, hnf, g)
        req(all(x > 0 for x in minors(g)) and rec.get("det_gram_doubled") == det(g) and rec.get("det_gram_raw") == det(g) // 64, f"{name}: det/PD error")
        req(g[5][5] == 2 * R6_QV[name] and max(g[i][i] for i in range(6)) < 46 and connected_gram(g), f"{name}: short-basis error")
    n_lifts = check_r6_lifts()
    by_mod2: dict[tuple[int, ...], list[str]] = {}
    for m in R6_MODELS:
        for w in r6_span(m):
            by_mod2.setdefault(w, []).append(m)
    found6, hn = {m: [] for m in R6_MODELS}, (lambda s, t: s * s - s * t + t * t)
    # 4B-13I > 0 implies 0 < q <= 22 => sum h(c_j) <= 6 => |s_j|, |t_j| <= 2 (since 3*3^2 > 4*6).
    for v in itertools.product(range(-2, 3), repeat=6):
        if any(v) and hn(v[0], v[1]) + hn(v[2], v[3]) + hn(v[4], v[5]) <= 6 and (owners := by_mod2.get(tuple(x & 1 for x in v))):
            if (q2 := ip(v, v, R6_M_DBL)) <= 44:
                for m in owners:
                    found6[m].append((q2 // 2, v))
    hists6 = {m: Counter(q for q, _ in found6[m]) for m in R6_MODELS}
    req(all(hists6[m] == hists6["xyx"] for m in R6_MODELS) and sorted(hists6["xyx"])[:3] == [11, 12, 13] and hists6["xyx"][11] == 2, "rank6 shells failed")
    ips6 = {}
    for m in R6_MODELS:
        s11, s12, s13 = ([v for q, v in found6[m] if q == t] for t in (11, 12, 13))
        p, u, r = r6_gens(m)
        got = (abs(ip(p, u, R6_M_DBL)), abs(ip(p, r, R6_M_DBL)), abs(ip(u, r, R6_M_DBL)))
        req(len(s11) == len(s12) == len(s13) == 2 and p in s11 and u in s12 and r in s13 and got == R6_INNER[m], f"{m}: Section 5.3 (lines, separation) mismatch")
        ips6[m] = got
    req(len(set(ips6.values())) == 8, "rank6 triples not distinct")
    for i, j in itertools.combinations(range(3), 2):
        req(len({(v[i], v[j]) for v in ips6.values()}) == 8, "rank6 projected pairs")
    print("Flat tori check: PASS")
    print(f"Rank 5   index 512   Gram determinant {r5['models']['L2']['det_gram_raw']}")
    print(f"  Bijection checks: {n_ij} between L_i, {n_l3} to F, {n_f} from F")
    print("  Shell counts through 304:", *[f"{q}={n}" for q, n in sorted(hists5["L2"].items())])
    print("  Absolute inner products:", *[f"{k}={v}" for k, v in ips5.items()])
    print("  Connected bases below 288: 4/4")
    sample = r6["models"]["xyx"]
    print(f"Rank 6   index 8   Gram determinant {sample['det_gram_raw']} (doubled matrix {sample['det_gram_doubled']})")
    print(f"  Kernel matches: {n_lifts}   Leading minors of 4B-13I: 3, 53, 3")
    print("  Shell counts through 22:", *[f"{q}={n}" for q, n in sorted(hists6["xyx"].items())])
    print("  Absolute doubled inner products (PU, PR, UR)")
    for start in (0, 4):
        print("   ", *[f"{m}={ips6[m]}" for m in R6_MODELS[start:start+4]])
    print("  Connected bases below 23: 8/8")


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify the flat-torus examples (bases in Sections 4.5 and 5.4) and finite data.")
    ap.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data.json")
    verify_all(ap.parse_args().data)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
