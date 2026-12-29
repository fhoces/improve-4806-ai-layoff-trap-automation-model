"""The solved general equilibrium example of Appendix B (Falk and Tsoukalas, "The AI Layoff Trap", arXiv 2603.20617v4).

Every equation is written from the paper's printed text (Appendix B.1 to B.4, pages 63 to 67). No result of the
paper is used here. `variant` switches on a planted error for the tests (default "none").
"""
import csv
import sympy as sp
import mpmath as mp

mp.mp.dps = 40          # frozen: 40 digits
TOL = mp.mpf("1e-30")   # frozen: findroot tolerance
BRACKET = (mp.mpf("0.001"), mp.mpf("0.999"))  # frozen

VARIANTS = ("none", "P1_demand_loss", "P2_N_own_full", "P3_N_own_zero", "P4_aggregation", "P5_demand_weight",
            "P6_omegaF_over_N", "P7_no_endowment_income")  # P6 and P7 added at the second check: both land inside the 4% band


def read_params(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return {r["name"]: sp.Rational(r["value"]) for r in rows}


class Example:
    def __init__(self, P, variant="none"):
        if variant not in VARIANTS:
            raise ValueError(variant)
        self.P, self.variant = P, variant
        N, kap = P["N"], P["kappa"]
        thW = P["thetaO"] if variant == "P5_demand_weight" else P["thetaW"]
        thO, w, c, e, beta = P["thetaO"], P["w"], P["c"], P["e"], P["beta"]
        # (B.4): terminal price of X and aggregate current owner spending, at R = 1
        R = 1
        self.p1 = ((1 - P["thetaW"]) * P["omegaW"] + (1 - thO) * (P["omegaF"] + P["omegaX"])) / thO
        self.B = (P["omegaF"] + P["omegaX"] + self.p1) / (beta * R)

        a, K, Y, p = sp.symbols("a K Y p", real=True)
        # worker income IW = w H + e p, H = (1 - a) Y  (page 64)
        IW = (w * Y if variant == "P1_demand_loss" else w * (1 - a) * Y) + (0 if variant == "P7_no_endowment_income" else e * p)
        # (B.5) current goods clearing for M and X
        eqs = [sp.Eq(Y, thW * IW + thO * self.B + c * a * Y),
               sp.Eq(p * (1 - K), (1 - thW) * IW + (1 - thO) * self.B)]
        sol = sp.solve(eqs, [Y, p], dict=True)[0]
        self.Yexpr, self.pexpr = sp.simplify(sol[Y]), sp.simplify(sol[p])
        self.a, self.K = a, K

        # firm i's own choice x, rivals' common choice m; aggregates from (B.1)
        x, mm = sp.symbols("x m", real=True)
        if variant == "P2_N_own_full":      # firm acts as if it moved the mean one for one
            a_i, K_i = x, kap * x**2 / 2
        elif variant == "P3_N_own_zero":    # firm ignores its effect on the aggregates
            a_i, K_i = mm, kap * mm**2 / 2
        elif variant == "P4_aggregation":   # installation summed without the 1/N of k_i
            a_i, K_i = (x + (N - 1) * mm) / N, kap * (x**2 + (N - 1) * mm**2) / 2
        else:
            a_i, K_i = (x + (N - 1) * mm) / N, kap * (x**2 + (N - 1) * mm**2) / (2 * N)
        Yi = self.Yexpr.subs({a: a_i, K: K_i})
        pi = self.pexpr.subs({a: a_i, K: K_i})
        # (B.7): J = N pi_i, owner utility at R = 1
        J = (1 - w + (w - c) * x) * Yi - kap / 2 * pi * x**2
        oF = P["omegaF"] / N if variant == "P6_omegaF_over_N" else P["omegaF"]
        u = ((1 + beta) * sp.log((J + oF) / (1 + beta)) + beta * sp.log(beta)
             - (1 - thO) * (sp.log(pi) + beta * sp.log(self.p1)))
        self.x, self.m, self.u = x, mm, u
        # Nash: own first-order condition at the symmetric point x = m
        self.g_sym = sp.diff(u, x).subs(x, mm)
        # Coordinated: utility at the symmetric profile x = m = a
        self.u_coop = u.subs(x, mm)
        self.g_coop = sp.diff(self.u_coop, mm)
        self._f_nash = sp.lambdify(mm, self.g_sym, "mpmath")
        self._f_coop = sp.lambdify(mm, self.g_coop, "mpmath")
        self._u_dev = sp.lambdify((x, mm), u, "mpmath")
        self._u_coop = sp.lambdify(mm, self.u_coop, "mpmath")
        self._Y = sp.lambdify((a, K), self.Yexpr, "mpmath")
        self._p = sp.lambdify((a, K), self.pexpr, "mpmath")

    # ---- solutions
    @staticmethod
    def _root(f):
        lo, hi = BRACKET
        if mp.sign(f(lo)) == mp.sign(f(hi)):
            return None   # no interior root on the bracket
        return mp.findroot(f, (lo, hi), solver="anderson", tol=TOL)

    def nash(self):
        return self._root(self._f_nash)

    def coop(self):
        return self._root(self._f_coop)

    def K_sym(self, a):
        N, kap = self.P["N"], self.P["kappa"]
        if self.variant == "P4_aggregation":
            return mp.mpf(kap) * a**2 / 2 * int(N)
        return mp.mpf(kap) * a**2 / 2

    # ---- the allocation at a symmetric profile, with the side quantities of Table B.1
    def allocation(self, a):
        P = {k: mp.mpf(sp.Rational(v).p) / sp.Rational(v).q for k, v in self.P.items()}
        p1 = mp.mpf(self.p1.p) / self.p1.q
        K = self.K_sym(a)
        Y, p = self._Y(a, K), self._p(a, K)
        z = 1 - P["w"] * (1 - a) - P["c"] * a
        Pi = z * Y - p * K                       # sum of pi_i at symmetry, (B.1)
        IW = P["w"] * (1 - a) * Y + P["e"] * p
        H = (1 - a) * Y
        thW, thO, beta = P["thetaW"], P["thetaO"], P["beta"]

        def cd_utility(m0, m1, theta, pt0, pt1):
            # (B.2) from quantities: C_M = theta m, C_X = (1 - theta) m / p
            def C(mt, pt):
                CM, CX = theta * mt, (1 - theta) * mt / pt
                return (CM / theta) ** theta * (CX / (1 - theta)) ** (1 - theta)
            return mp.log(C(m0, pt0)) + beta * mp.log(C(m1, pt1))

        # operating owners: per-capita current income J = Pi, terminal omegaF, R = 1, (B.3)
        def owner_u(J):
            m0 = (J + P["omegaF"]) / (1 + beta)
            return cd_utility(m0, beta * m0, thO, p, p1)
        u_owner = owner_u(Pi)
        u_owner_B7 = ((1 + beta) * mp.log((Pi + P["omegaF"]) / (1 + beta)) + beta * mp.log(beta)
                      - (1 - thO) * (mp.log(p) + beta * mp.log(p1)))
        u_worker = cd_utility(IW, P["omegaW"], thW, p, p1) - P["chi"] * H
        WX = (1 - P["e"]) * p + P["omegaX"] + p1
        u_outside = cd_utility(WX / (1 + beta), beta * WX / (1 + beta), thO, p, p1)
        # closed form (B.6), cross-check of the linear solve
        d = 1 - thW * P["w"] * (1 - a) - P["c"] * a
        Delta = d * (1 - K) - (1 - thW) * P["e"] * (1 - P["c"] * a)
        Y_B6 = self.B * (thO * (1 - K) + P["e"] * (thW - thO)) / Delta
        p_B6 = self.B * (d - thO * z) / Delta
        return dict(a=a, K=K, Y=Y, p=p, Pi=Pi, IW=IW, H=H, u_owner=u_owner, u_owner_B7=u_owner_B7,
                    u_worker=u_worker, u_outside=u_outside, Delta=Delta, Y_B6=Y_B6, p_B6=p_B6,
                    owner_u=owner_u, WX=WX, cd_utility=cd_utility, p1=p1, Pi_identity=self.B - (1 - P["e"]) * p)

    def best_response_grid(self, m, n=20001):
        xs = [mp.mpf(i) / (n - 1) for i in range(n)]
        vals = [self._u_dev(xv, m) for xv in xs]
        i = max(range(n), key=lambda j: vals[j])
        return xs[i]

    def coop_grid(self, n=20001):
        xs = [mp.mpf(i) / (n - 1) for i in range(n)]
        vals = [self._u_coop(xv) for xv in xs]
        i = max(range(n), key=lambda j: vals[j])
        return xs[i]

    def nash_sign_changes(self, n=2001):
        xs = [mp.mpf(i) / (n - 1) for i in range(1, n - 1)]
        s = [mp.sign(self._f_nash(xv)) for xv in xs]
        return sum(1 for i in range(1, len(s)) if s[i] != s[i - 1])
