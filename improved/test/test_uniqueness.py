"""The paper's own uniqueness argument for Proposition B.1 (page 67), in exact rational arithmetic, added at the second check
(the build's checks of uniqueness were on grids only).
1. At symmetry, the numerator of g (B.8) is a polynomial of degree six in a with Bernstein signs (+,+,+,+,-,-,-): one interior root.
2. -d_x g holding aggregates fixed, on K = [a^2 + v a(1-a)]/4, (a,v,x) in [0,1]^3: 160 numerator Bernstein coefficients of degree
   (7,3,4), all > 0 (no asymmetric equilibrium).
3. -Dg along unilateral deviations, on (B.13), (m,v,x) in [0,1]^3: 845 coefficients of degree (12,4,12), all > 0 (strict concavity).
Each denominator factor is shown to keep one sign on its box by its own Bernstein coefficients. Degrees, counts and signs are the
paper's (page 67). Parameters are read from inputs/params.tsv. Usage: python3 test/test_uniqueness.py <inputs folder>"""
import itertools, os, sys
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "code"))
from model import read_params  # noqa: E402
P = read_params(os.path.join(sys.argv[1], "params.tsv"))
N, w, c, kap, beta = P["N"], P["w"], P["c"], P["kappa"], P["beta"]
thW, thO, e, oW, oF, oX = P["thetaW"], P["thetaO"], P["e"], P["omegaW"], P["omegaF"], P["omegaX"]
p1 = ((1 - thW) * oW + (1 - thO) * (oF + oX)) / thO
B = (oF + oX + p1) / beta
x, a, K, m, v = sp.symbols('x a K m v')
z = 1 - w * (1 - a) - c * a
d = 1 - thW * w * (1 - a) - c * a
Dl = d * (1 - K) - (1 - thW) * e * (1 - c * a)
Y = B * (thO * (1 - K) + e * (thW - thO)) / Dl
p = B * (d - thO * z) / Dl
J = (1 - w + (w - c) * x) * Y - kap / 2 * p * x**2
D = lambda f: sp.diff(f, x) + sp.diff(f, a) / N + kap * x / N * sp.diff(f, K)
g = (1 + beta) * D(J) / (J + oF) - (1 - thO) * D(p) / p

def bern_coeffs(poly, gens):
    P = sp.Poly(sp.expand(poly), *gens)
    degs = [P.degree(gg) for gg in gens]
    C = {mon: co for mon, co in P.terms()}
    out = []
    for idx in itertools.product(*[range(dd + 1) for dd in degs]):
        s = 0
        for jdx in itertools.product(*[range(i + 1) for i in idx]):
            co = C.get(jdx, 0)
            if co == 0:
                continue
            f = 1
            for i, j, dd in zip(idx, jdx, degs):
                f *= sp.binomial(i, j) / sp.binomial(dd, j)
            s += f * co
        out.append(s)
    return degs, out

def signs(lst):
    return set(sp.sign(t) for t in lst)

def certify(expr, gens, subs, label):
    ex = sp.together(sp.expand(expr.subs(subs), deep=False))
    num, den = sp.fraction(sp.factor(sp.together(ex)))
    num, den = sp.expand(num), den
    # denominator factors: each must keep one sign on the box
    den_sign = 1
    for fac, mult in sp.factor_list(den)[1]:
        if mult % 2 == 0:
            continue
        dg, bc = bern_coeffs(fac, [gg for gg in gens if fac.has(gg)] or gens)
        sg = signs(bc)
        if sg == {1}:
            pass
        elif sg == {-1}:
            den_sign = -den_sign
        else:
            print(label, 'DENOMINATOR FACTOR NOT CERTIFIED', fac); return None
    den_sign *= sp.sign(sp.factor_list(den)[0])
    gs = [gg for gg in gens if num.has(gg)]
    degs, bc = bern_coeffs(num * den_sign, gs)
    return gs, degs, bc

ok = True
# 1. symmetric numerator
gs_ = g.subs({x: a, K: kap * a**2 / 2})
res = certify(gs_, [a], {}, 'sym')
gs, degs, bc = res
sgn = tuple('+' if t > 0 else '-' if t < 0 else '0' for t in bc)
print('symmetric numerator of g: degree', degs, 'Bernstein signs', sgn)
ok &= sgn == ('+', '+', '+', '+', '-', '-', '-') and degs == [6]
# 2. -d_x g holding aggregates fixed
dxg = -sp.diff(g, x)
res = certify(dxg, [a, v, x], {K: kap * (a**2 + v * a * (1 - a)) / 2}, 'dxg')
if res is None: ok = False
else:
    gs, degs, bc = res
    print('-d_x g: generators', gs, 'degree', degs, 'count', len(bc), 'all > 0:', all(t > 0 for t in bc), 'min', float(min(bc)))
    ok &= all(t > 0 for t in bc) and degs == [7, 3, 4] and len(bc) == 160
# 3. -Dg along unilateral deviations
Dg = -D(g)
res = certify(Dg, [m, v, x], {a: (x + (N - 1) * m) / N, K: kap * (x**2 + (N - 1) * (m**2 + v * m * (1 - m))) / (2 * N)}, 'Dg')
if res is None: ok = False
else:
    gs, degs, bc = res
    print('-Dg: generators', gs, 'degree', degs, 'count', len(bc), 'all > 0:', all(t > 0 for t in bc), 'min', float(min(bc)))
    ok &= all(t > 0 for t in bc) and degs == [12, 4, 12] and len(bc) == 845
print('Uniqueness argument of page 67:', 'HOLDS' if ok else 'FAILS')
sys.exit(0 if ok else 1)
