#!/usr/bin/env python3
"""Independent reviewer's checker (no python-flint, no Arb).

Route:
  * rates read as exact integers / Fractions;
  * stationary law by Fraction Gaussian elimination, cross-checked by the cofactor
    (Markov chain tree) formula;
  * characteristic polynomial by Faddeev-LeVerrier in exact integers;
  * eigenvalue location by EXACT root counting in rectangles: argument principle with
    Cauchy indices computed from Sturm (Euclid) chains over Q.  No floating point enters
    any certified statement; mpmath is used only to GUESS where to put the rectangles;
  * logarithms enclosed by exact rational series (atanh series with explicit remainder).
Usage: python3 check.py /path/to/witness.json
"""
import json, sys
from fractions import Fraction as F
from math import floor, ceil
import mpmath as mp

# ----------------------------------------------------------------- polynomials over Q
def trim(p):
    while p and p[-1] == 0: p.pop()
    return p
def padd(a, b):
    m = max(len(a), len(b)); return trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(m)])
def pscale(a, c): return trim([x * c for x in a])
def pshift(a): return ([F(0)] + list(a)) if a else []
def prem(a, b):
    a = list(a)
    while len(a) >= len(b):
        q = a[-1] / b[-1]; s = len(a) - len(b)
        for i in range(len(b)): a[i + s] -= q * b[i]
        a.pop(); trim(a)
    return a
def peval(a, t):
    r = F(0)
    for c in reversed(a): r = r * t + c
    return r
def chain(A, B):
    ch = [list(A)]
    if not B: return ch
    ch.append(list(B))
    while True:
        r = prem(ch[-2], ch[-1])
        if not r: return ch
        ch.append([-x for x in r])
def variations(ch, t):
    s = [v for v in (peval(p, t) for p in ch) if v != 0]
    return sum(1 for i in range(len(s) - 1) if (s[i] > 0) != (s[i + 1] > 0))

def on_segment(f, p, d):
    """Re and Im parts of f(p + d t) as polynomials in t (p, d Gaussian rationals as pairs)."""
    A, B = [], []
    for c in reversed(f):
        nA = padd(padd(pscale(A, p[0]), pscale(B, -p[1])), padd(pshift(pscale(A, d[0])), pshift(pscale(B, -d[1]))))
        nB = padd(padd(pscale(A, p[1]), pscale(B, p[0])), padd(pshift(pscale(A, d[1])), pshift(pscale(B, d[0]))))
        A, B = padd(nA, [F(c)]), nB
    return A, B

def count_rect(f, x0, x1, y0, y1):
    """Exact number of roots (with multiplicity) of f strictly inside [x0,x1]x[y0,y1].
    Asserts that no root lies on the boundary and no corner has Re f = 0."""
    x0, x1, y0, y1 = map(F, (x0, x1, y0, y1)); assert x0 < x1 and y0 < y1
    corners = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]        # counter-clockwise
    tot = 0
    for k in range(4):
        p = corners[k]; q = corners[(k + 1) % 4]; d = (q[0] - p[0], q[1] - p[1])
        A, B = on_segment(f, p, d)
        assert A and peval(A, F(0)) != 0 and peval(A, F(1)) != 0, "Re f vanishes at a corner"
        ch = chain(A, B)
        g = ch[-1] if B else [F(1)]
        assert len(g) == 1, "possible root on the boundary (non-constant gcd)"
        tot += variations(ch, F(0)) - variations(ch, F(1))     # Cauchy index of B/A on [0,1]
    assert tot % 2 == 0
    return -tot // 2

def selftest():
    # (x^2-2x+2)(x+3)(x^2+4x+13): roots 1+-i, -3, -2+-3i ; plus a double root test
    def mul(a, b):
        r = [F(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b): r[i + j] += x * y
        return r
    f = mul(mul([F(2), F(-2), F(1)], [F(3), F(1)]), [F(13), F(4), F(1)])
    assert count_rect(f, -10, 10, -10, 10) == 5
    assert count_rect(f, F(1, 2), 2, F(1, 2), 2) == 1
    assert count_rect(f, F(1, 2), 2, F(-3, 2), 2) == 2
    assert count_rect(f, F(-7, 2), F(-5, 2), F(-1, 3), F(1, 2)) == 1
    assert count_rect(f, F(-5, 2), F(1, 2), F(-7, 2), F(7, 2)) == 2
    assert count_rect(f, F(3, 2), 5, -9, 9) == 0
    g = mul(f, [F(2), F(-2), F(1)])                              # 1+-i double
    assert count_rect(g, F(1, 2), 2, F(1, 2), 2) == 2

# ----------------------------------------------------------------- exact logarithm bounds
def atanh_bounds(z, K=80):
    """z Fraction, |z| <= 1/3 -> (lo, hi) with lo <= atanh z <= hi."""
    if z < 0:
        lo, hi = atanh_bounds(-z, K); return -hi, -lo
    assert z <= F(1, 3)
    s = F(0); zp = z; z2 = z * z
    for k in range(K):
        s += zp / (2 * k + 1); zp *= z2
    return s, s + zp / ((2 * K + 1) * (1 - z2))
LN2 = tuple(2 * b for b in atanh_bounds(F(1, 3)))
def ln_bounds(x, bits=320):
    x = F(x); assert x > 0
    k = 0
    while x > F(4, 3): x /= 2; k += 1
    while x < F(2, 3): x *= 2; k -= 1
    z = (x - 1) / (x + 1); S = 1 << bits
    zl = F(floor(z * S), S); zh = F(ceil(z * S), S)
    lo = 2 * atanh_bounds(zl)[0]; hi = 2 * atanh_bounds(zh)[1]
    if k >= 0: lo += k * LN2[0]; hi += k * LN2[1]
    else: lo += k * LN2[1]; hi += k * LN2[0]
    assert lo <= hi
    return lo, hi

def dec(x, nd=30): return mp.nstr(mp.mpf(x.numerator) / mp.mpf(x.denominator), nd)

# ----------------------------------------------------------------- main
def main(path):
    selftest()
    mp.mp.dps = 90
    d = json.load(open(path)); n = d['n']
    print("== 1. input / support ==")
    assert type(n) is int and 2 <= n <= 11
    k = [[F(0)] * n for _ in range(n)]
    for e in d['edges']:
        assert len(e) == 4
        i, j, a, b = e
        assert all(type(v) is int for v in e), "non-integer entry"
        assert 1 <= i <= n and 1 <= j <= n and i != j and a > 0 and b > 0
        assert k[i-1][j-1] == 0 and k[j-1][i-1] == 0, "duplicate link"
        k[i-1][j-1] = F(a); k[j-1][i-1] = F(b)
    assert set(d.keys()) == {'n', 'edges'}
    assert all((k[i][j] > 0) == (k[j][i] > 0) for i in range(n) for j in range(n)), "one-way link"
    assert all(k[i][j] >= 0 for i in range(n) for j in range(n)) and all(k[i][i] == 0 for i in range(n))
    # strong connectivity of the DIRECTED graph, from every start (no symmetry shortcut)
    for s in range(n):
        seen = {s}; st = [s]
        while st:
            u = st.pop()
            for v in range(n):
                if k[u][v] > 0 and v not in seen: seen.add(v); st.append(v)
        assert len(seen) == n, "not irreducible"
    nl = len(d['edges'])
    print(f"states n = {n} (<= 11), two-way links = {nl}, independent cycles = {nl - n + 1}")
    print("two-way support: OK; irreducible (reachability from each of the n states): OK")
    print("rate range:", min(v for r in k for v in r if v > 0), "..", max(v for r in k for v in r))

    Q = [[k[i][j] if i != j else -sum(k[i]) for j in range(n)] for i in range(n)]   # rows sum to 0
    assert all(sum(r) == 0 for r in Q)

    print("== 2. stationary law (pi Q = 0, exact) ==")
    # Gaussian elimination on M x = e, M = Q^T with last equation replaced by sum = 1
    M = [[Q[j][i] for j in range(n)] + [F(0)] for i in range(n)]
    M[n-1] = [F(1)] * n + [F(1)]
    for c in range(n):
        pv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[pv] = M[pv], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                fct = M[r][c]; M[r] = [x - fct * y for x, y in zip(M[r], M[c])]
    pi = [M[i][n] for i in range(n)]
    assert sum(pi) == 1 and all(p > 0 for p in pi)
    assert all(sum(pi[i] * Q[i][j] for i in range(n)) == 0 for j in range(n))      # row vector: pi Q = 0
    # cross-check: pi_i proportional to the principal cofactor of Q (det by fraction elimination)
    def det(Mx):
        Mx = [r[:] for r in Mx]; m = len(Mx); dt = F(1)
        for c in range(m):
            pv = next((r for r in range(c, m) if Mx[r][c] != 0), None)
            if pv is None: return F(0)
            if pv != c: Mx[c], Mx[pv] = Mx[pv], Mx[c]; dt = -dt
            dt *= Mx[c][c]
            for r in range(c + 1, m):
                fct = Mx[r][c] / Mx[c][c]
                if fct: Mx[r] = [x - fct * y for x, y in zip(Mx[r], Mx[c])]
        return dt
    cof = [det([[Q[a][b] for b in range(n) if b != i] for a in range(n) if a != i]) for i in range(n)]
    assert all(c * cof[0] > 0 for c in cof) and [c / sum(cof) for c in cof] == pi
    print("pi > 0, sum = 1, pi Q = 0 exactly; cofactor formula agrees: OK")
    print("pi ~", [mp.nstr(mp.mpf(p.numerator) / p.denominator, 6) for p in pi])
    print("is the column convention also stationary (Q pi^T = 0)?", all(sum(Q[i][j] * pi[j] for j in range(n)) == 0 for i in range(n)), "(expected False; spectrum is the same either way)")

    print("== 3. dissipation sigma (statement formula, natural log, ordered pairs) ==")
    slo = shi = F(0); s2lo = s2hi = F(0); terms = 0
    detailed_balance = True
    for i in range(n):
        for j in range(n):
            if i != j and k[i][j] > 0:
                Jf = pi[i] * k[i][j]; Jb = pi[j] * k[j][i]
                if Jf != Jb: detailed_balance = False
                lo, hi = ln_bounds(Jf / Jb)
                slo += Jf * lo; shi += Jf * hi; terms += 1           # Jf > 0
                if i < j:                                             # equivalent unordered form
                    net = Jf - Jb
                    s2lo += min(net * lo, net * hi); s2hi += max(net * lo, net * hi)
    assert terms == 2 * nl and not detailed_balance
    assert s2lo <= shi and slo <= s2hi                                # the two forms overlap
    assert slo > 0
    print(f"ordered pairs summed: {terms}")
    print("sigma in [", dec(slo, 40), ",", dec(shi, 40), "]  width", dec(shi - slo, 3))
    smp = sum(mp.mpf((pi[i]*k[i][j]).numerator)/(pi[i]*k[i][j]).denominator *
              mp.log(mp.mpf((pi[i]*k[i][j]/(pi[j]*k[j][i])).numerator)/(pi[i]*k[i][j]/(pi[j]*k[j][i])).denominator)
              for i in range(n) for j in range(n) if i != j and k[i][j] > 0)
    assert slo <= F(int(mp.floor(smp * 10**60)) + 1, 10**60) and F(int(mp.floor(smp * 10**60)), 10**60) <= shi
    print("mpmath (90 digits, not rigorous) sigma =", mp.nstr(smp, 40))

    print("== 4. spectrum ==")
    # Faddeev-LeVerrier: p(x) = det(xI - Q) = x^n + c1 x^(n-1) + ... + cn   (exact)
    Mk = [[F(int(i == j)) for j in range(n)] for i in range(n)]; cs = [F(1)]
    for m in range(1, n + 1):
        AM = [[sum(Q[i][l] * Mk[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        c = -sum(AM[i][i] for i in range(n)) / m; cs.append(c)
        Mk = [[AM[i][j] + (c if i == j else 0) for j in range(n)] for i in range(n)]
    assert all(Mk[i][j] == 0 for i in range(n) for j in range(n))          # Cayley-Hamilton check
    p = list(reversed(cs))                                                    # low -> high
    assert all(c.denominator == 1 for c in p)
    assert p[0] == 0 and p[1] != 0, "0 is not a simple eigenvalue"
    f = p[1:]                                                                 # non-zero eigenvalues, degree n-1
    print("char. polynomial exact (Cayley-Hamilton verified); 0 is a simple root; deg of rest =", len(f) - 1)
    # numerical guess of the roots: eigenvalues of the matrix (not of the polynomial)
    ev = mp.eig(mp.matrix([[mp.mpf(int(x)) for x in r] for r in Q]), left=False, right=False)
    ev = sorted(ev, key=lambda z: -z.real)
    nz = [z for z in ev if abs(z) > 1]
    assert len(nz) == n - 1
    fmp = lambda z: sum(mp.mpf(int(c)) * z**i for i, c in enumerate(f))
    print("mpmath eigenvalues of Q (guess, 90 digits), residual |f(z)|/|f'(z)| :")
    for z in nz:
        dfz = sum(i * mp.mpf(int(c)) * z**(i-1) for i, c in enumerate(f) if i)
        print("   ", mp.nstr(z.real, 22), mp.nstr(z.imag, 22), "  ", mp.nstr(abs(fmp(z)/dfz), 3))
    top = nz[0] if nz[0].imag > 0 else nz[1]
    g0, w0 = -top.real, top.imag
    third = nz[2].real
    # exact bound on all roots: Gershgorin => |lambda| <= 2 max exit rate
    Bnd = 2 * max(-Q[i][i] for i in range(n)) + 1
    assert count_rect(f, -Bnd, 1, -Bnd, Bnd) == n - 1
    print(f"exact count in [-{Bnd},1]x[-{Bnd},{Bnd}] = {n-1} = degree: every non-zero eigenvalue is inside")
    eps = F(1, 10**40)
    Fr = lambda x: F(int(mp.floor(x * 10**45)), 10**45)
    g_lo, g_hi = Fr(g0) - eps, Fr(g0) + eps
    w_lo, w_hi = Fr(w0) - eps, Fr(w0) + eps
    assert count_rect(f, -g_hi, -g_lo, w_lo, w_hi) == 1
    assert w_lo > 0 and g_lo > 0
    print("exact count in the 2e-40 box around the top root = 1 (simple, non-real, gamma > 0):")
    print("   gamma in", dec(g_lo, 42), "+ [0, 2e-40]")
    print("   omega in", dec(w_lo, 42), "+ [0, 2e-40]")
    # dominance: strip to the right of c contains exactly 2 roots (= the pair, by conjugation)
    gap0 = Fr(-g0 - third)                      # guessed gap  ( = -gamma - Re(third) ), from mpmath
    assert gap0 > F(1, 10**20), "no separated dominant pair (guess)"
    c = -g_hi - gap0 / 2
    assert count_rect(f, c, 1, -Bnd, Bnd) == 2
    print(f"exact count of roots with Re > -gamma - {dec(gap0 / 2, 12)} : 2  -> the pair is alone there; every other non-zero eigenvalue has a strictly smaller real part")
    # locate the gap exactly
    c_in = -Fr(g0) - gap0 + F(1, 10**30); c_out = -Fr(g0) - gap0 - F(1, 10**30)
    n_in = count_rect(f, c_in, 1, -Bnd, Bnd); n_out = count_rect(f, c_out, 1, -Bnd, Bnd)
    assert n_in == 2 and n_out > 2
    print(f"certified spectral gap to the next eigenvalue(s): Re(next) = -gamma - {dec(gap0, 20)} (+-1e-29); "
          f"{n_out - 2} eigenvalue(s) sit there")
    print("relative gap (gap/gamma) =", dec(gap0 / g_lo, 6))

    print("== 5. omega >= gamma and R ==")
    assert w_lo > g_hi
    print("omega - gamma >=", dec(w_lo - g_hi, 20), "  omega/gamma in [", dec(w_lo / g_hi, 20), ",", dec(w_hi / g_lo, 20), "]")
    R_hi = shi * g_hi / (w_lo * w_lo); R_lo = slo * g_lo / (w_hi * w_hi)
    print("R = sigma*gamma/omega^2 in [", dec(R_lo, 35), ",", dec(R_hi, 35), "]")
    assert R_hi < 1
    print("1 - R >=", dec(1 - R_hi, 12))
    # what R would be under other readings (information only)
    print("-- other readings (information) --")
    print("   if sigma were (wrongly) halved: R/2 =", dec(R_hi / 2, 8))
    print("   R with log base 2 :", dec(R_hi / LN2[0], 8), "  log base 10 :", mp.nstr(mp.mpf(R_hi.numerator)/R_hi.denominator/mp.log(10), 8))
    print("   R using |lambda|^2 instead of omega^2 :", dec(shi * g_hi / (w_lo * w_lo + g_lo * g_lo), 8))
    print("RESULT: all conditions of the statement hold and R < 1 (exact rational arithmetic, no Arb)")

if __name__ == '__main__':
    main(sys.argv[1])
