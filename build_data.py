#!/usr/bin/env python3
"""Deterministic generator for the portable lattice data (paper.tex, bases in Sections 4.5 and 5.4).

Python 3.10+ standard library only. Prints one summary line to stdout.
Sources: paper.tex (bases in Sections 4.5 and 5.4).
"""

from __future__ import annotations

from fractions import Fraction
import json
import math
from pathlib import Path
import argparse

R5_MODELS = ("L2", "L3", "L4", "F")
R5_DIAG = (7, 21, 3, 13, 84)
R5_M = [[R5_DIAG[i] if i == j else 0 for j in range(5)] for i in range(5)]
R5_PAPER_BASES = {
    "L2": [[1, 1, 1, 1, 1], [4, 0, 4, 0, 0], [2, 2, -2, -2, 0], [0, 0, 4, -4, 0], [3, -1, -5, -1, 1]],
    "L3": [[1, 1, 1, 1, 1], [4, 0, -4, 0, 0], [2, -2, 2, -2, 0], [0, 0, 4, 4, 0], [2, 2, 6, -2, 0]],
    "L4": [[1, 1, 1, 1, 1], [4, 0, 4, 0, 0], [2, -2, -2, 2, 0], [0, 0, 4, 4, 0], [1, 1, -7, 1, -1]],
    "F":  [[2, -2, -1, -1, 0], [1, 1, -4, 0, -1], [1, 1, -2, 2, 1], [0, 0, 4, 4, 0], [4, 0, 7, -1, 0]],
}
R5_REPS = {
    "L2": {"u_176": [2, 2, -2, -2, 0], "v_304": [1, 1, 5, -3, 1], "abs_inner_raw": 104},
    "L3": {"u_176": [2, -2, 2, -2, 0], "v_304": [1, 1, 5, -3, -1], "abs_inner_raw": 80},
    "L4": {"u_176": [2, -2, -2, 2, 0], "v_304": [1, 1, 5, -3, -1], "abs_inner_raw": 136},
    "F":  {"u_176": [1, 1, -2, 2, 1], "v_304": [2, 2, 8, 0, 0], "abs_inner_raw": 8},
}

R6_B = ((4, 1, 2), (1, 9, 4), (2, 4, 9))
R6_2H = ((2, -1), (-1, 2))
R6_M_DBL = [[av * bv for av in ar for bv in br] for ar in R6_B for br in R6_2H]
VEC = {"0": (0, 0), "x": (1, 0), "y": (0, 1), "z": (-1, -1), "-x": (-1, 0)}
R6_MODELS = ("xyx", "xyy", "zyx", "zyy", "xzx", "xzz", "yzx", "yzz")
R6_V = {"xyx": "y", "xyy": "-x", "zyx": "0", "zyy": "z", "xzx": "y", "xzz": "0", "yzx": "-x", "yzz": "z"}
R6_QV = {"xyx": 18, "xyy": 15, "zyx": 14, "zyy": 15, "xzx": 15, "xzz": 14, "yzx": 15, "yzz": 18}


def matmul(a, b):
    return [[sum(a[i][t] * b[t][j] for t in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]


def transpose(a):
    return [[a[i][j] for i in range(len(a))] for j in range(len(a[0]))]


def gram(basis, metric):
    return matmul(matmul(basis, metric), transpose(basis))


def det(mat):
    n = len(mat)
    a = [list(r) for r in mat]
    sign, prev = 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            sw = next((r for r in range(k + 1, n) if a[r][k] != 0), None)
            if sw is None:
                return 0
            a[k], a[sw] = a[sw], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * piv - a[i][k] * a[k][j]) // prev
            a[i][k] = 0
        prev = piv
    return sign * a[n - 1][n - 1]


def inv_int_frac(mat):
    n = len(mat)
    aug = [[Fraction(mat[i][j]) for j in range(n)] + [Fraction(i == j) for j in range(n)] for i in range(n)]
    for c in range(n):
        sw = next(r for r in range(c, n) if aug[r][c] != 0)
        aug[c], aug[sw] = aug[sw], aug[c]
        pv = aug[c][c]
        aug[c] = [x / pv for x in aug[c]]
        for r in range(n):
            if r != c and aug[r][c] != 0:
                f = aug[r][c]
                aug[r] = [aug[r][j] - f * aug[c][j] for j in range(2 * n)]
    return [row[n:] for row in aug]


def unimodular_pair(b_from, b_to):
    n = len(b_from)
    fi, ti = inv_int_frac(b_from), inv_int_frac(b_to)
    u = [[sum(Fraction(b_to[i][k]) * fi[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    v = [[sum(Fraction(b_from[i][k]) * ti[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    assert all(x.denominator == 1 for row in u + v for x in row)
    ui = [[x.numerator for x in row] for row in u]
    vi = [[x.numerator for x in row] for row in v]
    assert abs(det(ui)) == 1 and matmul(ui, b_from) == b_to and matmul(vi, b_to) == b_from
    return ui, vi


def row_hnf(rows):
    m = [list(r) for r in rows]
    nr, nc, pr = len(m), len(m[0]), 0
    for c in range(nc):
        if pr >= nr:
            break
        while True:
            nz = [r for r in range(pr, nr) if m[r][c] != 0]
            if not nz:
                break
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


def intersect_cong(basis, coeffs, mod):
    n = len(basis)
    rv = [sum(basis[i][j] * coeffs[j] for j in range(n)) % mod for i in range(n)]
    aug = [[rv[i]] + [int(i == j) for j in range(n)] for i in range(n)] + [[mod] + [0] * n]
    u = [r[1:] for r in row_hnf(aug) if r[0] == 0]
    return row_hnf(matmul(u, basis))


def r5_hnf(name):
    b = [[int(i == j) for j in range(5)] for i in range(5)]
    if name == "F":
        congs = [([0, 0, 1, -1, 0], 4), ([0, 0, -1, 1, 4], 8), ([4, 0, -1, 9, 8], 32), ([0, 4, -1, -7, 8], 32)]
    else:
        idx = {"L2": 1, "L3": 2, "L4": 3}[name]
        t = [-3, -1, -1, -1, 4]
        t[idx] = 1
        congs = [([1, -1, 0, 0, 0], 4), ([1, 0, -1, 0, 0], 4), ([1, 0, 0, -1, 0], 4), ([1, 0, 0, 0, -1], 2), (t, 16)]
    for coeffs, mod in congs:
        b = intersect_cong(b, coeffs, mod)
    return b


def r6_gens(name):
    a_k, b_k, c_k = name
    d_k = "z" if b_k == "y" else "y"
    a, b, c, d = VEC[a_k], VEC[b_k], VEC[c_k], VEC[d_k]
    p = [*a, 0, 0, *b]
    u = [*VEC["y"], *VEC["x"], 0, 0]
    r = [*c, -d[0], -d[1], *d]
    return p, u, r


def r6_paper_basis(name):
    p, u, r = r6_gens(name)
    v = [*VEC[R6_V[name]], *VEC[name[1]], *VEC["x"]]
    return [p, u, r, [2, 0, 0, 0, 0, 0], [0, 2, 0, 0, 0, 0], v]


def r6_hnf(name):
    return row_hnf([[2 * int(i == j) for j in range(6)] for i in range(6)] + list(r6_gens(name)))


def mgcd(mat):
    return math.gcd(*(abs(x) for row in mat for x in row))


def build_data():
    r5 = {}
    for name in R5_MODELS:
        basis = R5_PAPER_BASES[name]
        hnf = r5_hnf(name)
        u_hb, u_bh = unimodular_pair(hnf, basis)
        g = gram(basis, R5_M)
        r5[name] = {
            "basis": basis, "basis_hnf": hnf,
            "hnf_to_basis": u_hb, "basis_to_hnf": u_bh,
            "index_in_Z5": 512, "det_basis_signed": det(basis),
            "gram_scale": "raw", "gram_scale_factor": 1, "gram_entry_gcd": mgcd(g),
            "gram": g, "det_gram_raw": det(g), "signature": [5, 0],
            "paper_representatives": R5_REPS[name],
        }
    r6 = {}
    for name in R6_MODELS:
        p, u, r = r6_gens(name)
        basis = r6_paper_basis(name)
        hnf = r6_hnf(name)
        u_hb, u_bh = unimodular_pair(hnf, basis)
        g = gram(basis, R6_M_DBL)
        assert g[5][5] == 2 * R6_QV[name]
        r6[name] = {
            "a_b_c": list(name), "d": "z" if name[1] == "y" else "y",
            "v_for_V": R6_V[name], "q_V": R6_QV[name],
            "generators_PUR": {"P": p, "U": u, "R": r},
            "basis": basis, "basis_hnf": hnf,
            "hnf_to_basis": u_hb, "basis_to_hnf": u_bh,
            "index_in_Z6": 8, "det_basis_signed": det(basis),
            "gram_scale": "doubled", "gram_scale_factor": 2, "gram_entry_gcd": mgcd(g),
            "gram": g, "det_gram_doubled": det(g), "det_gram_raw": det(g) // 64, "signature": [6, 0],
        }
    return {
        "schema": "isospectral-flat-tori-5-6-v1",
        "source": "paper.tex (bases in Sections 4.5 and 5.4)",
        "conventions": {
            "basis_orientation": "rows",
            "gram_formula": "G = R @ M @ R^T",
            "frequency_vs_period": "Displayed lattices Lambda are Euclidean frequency lattices. Period lattices are duals Lambda^* with Gram G_raw^{-1}. Positive-Laplacian eigenvalues are 4*pi^2*||v||^2 with multiplicity.",
        },
        "rank5": {
            "dim": 5, "coord_order": ["x", "y", "r", "s", "z"],
            "metric_raw_diag": list(R5_DIAG), "gram_scale": "raw", "gram_scale_factor": 1,
            "models": r5,
        },
        "rank6": {
            "dim": 6, "coord_order": ["s1", "t1", "s2", "t2", "s3", "t3"],
            "matrix_flatten": "column-major: X = [[s1, s2, s3], [t1, t2, t3]]",
            "B": [list(row) for row in R6_B], "H_raw_text": [["1", "-1/2"], ["-1/2", "1"]],
            "H_doubled": [list(row) for row in R6_2H], "metric_doubled": R6_M_DBL,
            "gram_scale": "doubled", "gram_scale_factor": 2, "models": r6,
        },
    }


def main(argv=None):
    if not __debug__:
        raise SystemExit("Use Python without -O to run the generator's internal checks.")
    ap = argparse.ArgumentParser(description="Reconstruct the 12 frequency lattices.")
    ap.add_argument("output", nargs="?", type=Path, help="write this file instead of data.json")
    ap.add_argument("--check", action="store_true", help="compare existing data without writing")
    args = ap.parse_args(argv)
    out = args.output or Path(__file__).resolve().with_name("data.json")
    payload = (json.dumps(build_data(), indent=2) + "\n").encode("utf-8")
    if args.check:
        if out.read_bytes() != payload:
            raise SystemExit(f"Regenerated data differ from {out.name}")
        print(f"Exact data match for all 12 lattices in {out.name}")
    else:
        out.write_bytes(payload)
        print(f"Wrote 12 frequency lattices to {out.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
