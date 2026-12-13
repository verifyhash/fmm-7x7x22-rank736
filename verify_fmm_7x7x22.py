#!/usr/bin/env python3
"""Exhaustive exact check of the matrix multiplication schemes in tensors/.

File format: first line "n m p r"; then r lines "U | V | W", each part a list of "row,col,coef"
(0-based, exact rationals).  Scheme: for A (n x m), B (m x p), C = A.B (n x p),
  M_t = (sum U_t[i][j] A[i][j]) * (sum V_t[j][k] B[j][k]),   C[i][k] = sum_t W_t[i][k] M_t.
The check expands sum_t U_t (x) V_t (x) W_t exactly and compares every one of the (n*m)*(m*p)*(n*p)
coefficients with the matrix multiplication tensor (all Brent equations).  Then a fail-closed
mutation test: schemes with one coefficient changed, one coefficient removed, or one product
removed must all be rejected.  Standard library only.
"""
import os, sys
from fractions import Fraction

EXPECTED = {"mm_7x7x22_rank736.txt": (7, 7, 22, 736, 738)}  # n, m, p, rank, catalogue rank


def parse(path):
    with open(path) as f:
        lines = f.read().split("\n")
    n, m, p, r = (int(x) for x in lines[0].split())
    terms = []
    for line in lines[1:]:
        if not line.strip():
            continue
        parts = line.split("|")
        if len(parts) != 3:
            raise ValueError("bad line")
        term = []
        for part, (rows, cols) in zip(parts, ((n, m), (m, p), (n, p))):
            d = {}
            for tok in part.split():
                a, b, x = tok.split(",")
                a, b, x = int(a), int(b), (Fraction(x) if "/" in x else int(x))
                if not (0 <= a < rows and 0 <= b < cols) or (a, b) in d or x == 0:
                    raise ValueError("bad entry")
                d[(a, b)] = x
            term.append(d)
        terms.append(term)
    if len(terms) != r:
        raise ValueError("rank line does not match number of products")
    return n, m, p, terms


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def is_matmul(n, m, p, terms):
    """True iff sum_t U_t (x) V_t (x) W_t equals the <n,m,p> matrix multiplication tensor exactly.

    Exact integer arithmetic: each of the three factor families is multiplied by the least common
    multiple of its denominators, and the expanded sum is compared with that multiple of the target."""
    scale = [1, 1, 1]
    for t in terms:
        for q in range(3):
            for x in t[q].values():
                d = Fraction(x).denominator
                scale[q] = scale[q] * d // _gcd(scale[q], d)
    unit = scale[0] * scale[1] * scale[2]
    acc = {}
    get = acc.get
    for t in terms:
        U, V, W = [[(k, int(Fraction(x) * scale[q])) for k, x in t[q].items()] for q in range(3)]
        for ka, xa in U:
            for kb, xb in V:
                xab = xa * xb
                for kc, xc in W:
                    key = (ka, kb, kc)
                    acc[key] = get(key, 0) + xab * xc
    seen = 0
    for ((i, j), (j2, k), (i2, k2)), val in acc.items():
        want = unit if (j == j2 and i == i2 and k == k2) else 0
        if val != want:
            return False
        seen += 1 if want else 0
    return seen == n * m * p  # every required unit coefficient is present


def mutants(terms):
    """Deterministic family of slightly damaged schemes; each must be rejected."""
    r = len(terms)
    for idx in sorted({0, r - 1}):
        for part in range(3):
            key = sorted(terms[idx][part])[0]
            for mode in ("bump", "drop"):
                t2 = [[dict(d) for d in t] for t in terms]
                if mode == "bump":
                    t2[idx][part][key] += 1
                else:
                    del t2[idx][part][key]
                yield "%s term %d part %d" % (mode, idx, part), t2
        yield "remove term %d" % idx, terms[:idx] + terms[idx + 1:]


def main():
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tensors")
    files = sorted(os.listdir(here))
    if files != sorted(EXPECTED):
        print("[VERIFY FAIL] unexpected file list", files)
        return 1
    for name in files:
        n, m, p, r, cat = EXPECTED[name]
        n2, m2, p2, terms = parse(os.path.join(here, name))
        if (n2, m2, p2, len(terms)) != (n, m, p, r) or not r < cat:
            print("[VERIFY FAIL] header mismatch in", name)
            return 1
        if not is_matmul(n, m, p, terms):
            print("[VERIFY FAIL] not a matrix multiplication scheme:", name)
            return 1
        killed = total = 0
        for label, bad in mutants(terms):
            total += 1
            if is_matmul(n, m, p, bad):
                print("[VERIFY FAIL] mutant accepted:", name, label)
                return 1
            killed += 1
        ints = all(isinstance(x, int) for t in terms for d in t for x in d.values())
        print("OK <%d,%d,%d> rank %d (catalogue %d), all %d Brent equations hold, %d/%d mutants rejected, %s coefficients"
              % (n, m, p, r, cat, (n * m) * (m * p) * (n * p), killed, total, "integer" if ints else "rational"))
    print("[VERIFY PASS]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
