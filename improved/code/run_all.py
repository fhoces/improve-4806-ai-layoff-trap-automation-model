"""Run everything: python3 code/run_all.py <inputs folder> [--paper-text <text of the paper>] [--out <out folder>]

1. Solves the general equilibrium example of Appendix B (Nash and coordinated automation, Table B.1 quantities).
2. Draws Figure 1 from Proposition 1 with the caption's values, and the page 11 ratio.
3. Runs the checks in test/ (printed targets live there only) and the planted-error tests.
"""
import argparse
import csv
import os
import re
import subprocess
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from model import Example, read_params  # noqa: E402


def check_params_in_text(P, text_path):
    raw = open(text_path, "rb").read().replace(b"\x00", b"").decode("utf-8", "replace")
    i = raw.find("Choose N =")
    if i < 0:
        sys.exit("STOP: the sentence of (B.11) was not found in the paper text")
    sent = raw[i:i + 400]
    names = {"N": "N", "w": "w", "c": "c", "kappa": "κ", "Ybar": "¯Y", "beta": "β", "chi": "χ", "thetaW": "θW",
             "thetaO": "θO", "e": "e", "omegaW": "ωW", "omegaF": "ωF", "omegaX": "ωX"}
    bad = []
    for k, sym in names.items():
        mt = re.search(r"(?<![A-Za-zθω¯])" + re.escape(sym) + r"\s*=\s*([0-9.]+)", sent)
        if not mt or sp.Rational(mt.group(1).rstrip(".")) != P[k]:
            bad.append(k)
    return bad


def fmt(v, d=30):
    return mp.nstr(v, d, min_fixed=-50, max_fixed=50) if not isinstance(v, str) else v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs")
    ap.add_argument("--paper-text", default=None)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "out"))
    ap.add_argument("--skip-tests", action="store_true")
    args = ap.parse_args()
    for f in ("params.tsv", "figure1.tsv"):
        if not os.path.exists(os.path.join(args.inputs, f)):
            sys.exit(f"STOP: input missing: {f} in {args.inputs}")
    os.makedirs(args.out, exist_ok=True)
    P = read_params(os.path.join(args.inputs, "params.tsv"))
    res = []
    if args.paper_text:
        bad = check_params_in_text(P, args.paper_text)
        res.append(("params_match_paper_text", "yes" if not bad else "no: " + ",".join(bad)))

    ex = Example(P)
    aNE, aCO = ex.nash(), ex.coop()
    res += [("aNE", aNE), ("aCO", aCO)]
    NE, CO = ex.allocation(aNE), ex.allocation(aCO)
    Z = ex.allocation(mp.mpf(0))
    res += [("p1", mp.mpf(ex.p1.p) / ex.p1.q), ("B", mp.mpf(ex.B.p) / ex.B.q)]
    for tag, A in (("NE", NE), ("CO", CO)):
        for k in ("Y", "Pi", "p", "u_owner", "u_worker", "u_outside"):
            res.append((f"{k}_{tag}", A[k]))
    # internal cross-checks (not targets)
    xchk = max(abs(A[k1] - A[k2]) for A in (NE, CO, Z) for k1, k2 in
               (("Y", "Y_B6"), ("p", "p_B6"), ("u_owner", "u_owner_B7"), ("Pi", "Pi_identity")))
    res.append(("max_gap_linear_solve_vs_B6_and_identities", xchk))
    # compensation (page 68)
    L = CO["Pi"] - NE["Pi"]
    beta = mp.mpf(1) * P["beta"]
    owner_gain = CO["owner_u"](CO["Pi"] - L) - NE["u_owner"]
    WXc = CO["WX"] + L
    out_gain = CO["cd_utility"](WXc / (1 + beta), beta * WXc / (1 + beta), mp.mpf(P["thetaO"].p) / P["thetaO"].q,
                                CO["p"], CO["p1"]) - NE["u_outside"]
    res += [("transfer_L", L), ("owner_gain_after_transfer", owner_gain), ("outside_owner_gain_after_transfer", out_gain),
            ("worker_gain", CO["u_worker"] - NE["u_worker"])]
    Ybar = mp.mpf(P["Ybar"].p) / P["Ybar"].q
    res += [("capacity_share_NE", NE["Y"] / Ybar), ("capacity_share_CO", CO["Y"] / Ybar), ("capacity_share_a0", Z["Y"] / Ybar)]
    # coordinated rate also maximizes joint profits and minimizes p along K = kappa a^2 / 2
    Pi_f = lambda v: ex.allocation(v)["Pi"]
    p_f = lambda v: ex.allocation(v)["p"]
    a_maxPi = mp.findroot(lambda v: mp.diff(Pi_f, v), aCO, tol=mp.mpf("1e-25"))
    a_minp = mp.findroot(lambda v: mp.diff(p_f, v), aCO, tol=mp.mpf("1e-25"))
    res += [("argmax_joint_profit", a_maxPi), ("argmin_p", a_minp)]
    # regime checks at the two points (page 66): Delta > 0, Y < Ybar, IW < omegaW, owner wealth positive
    ok = all(A["Delta"] > 0 and A["Y"] < Ybar and A["IW"] < P["omegaW"] and A["Pi"] + P["omegaF"] > 0 for A in (NE, CO))
    res.append(("regime_R1_bW0_valid_at_both_points", "yes" if ok else "no"))
    # global checks
    if not args.skip_tests:
        res.append(("best_response_grid_at_aNE", ex.best_response_grid(aNE)))
        res.append(("coop_grid_argmax", ex.coop_grid()))
        res.append(("nash_foc_sign_changes", str(ex.nash_sign_changes())))

    # Figure 1 and page 11
    import figure1
    ratio = figure1.run(os.path.join(args.inputs, "figure1.tsv"), args.out)
    res.append(("page11_ratio_aNE_over_aCO", ratio))

    with open(os.path.join(args.out, "results.tsv"), "w") as f:
        f.write("name\tvalue\n")
        for k, v in res:
            f.write(f"{k}\t{fmt(v)}\n")
    print(f"aNE = {mp.nstr(aNE, 12)}   aCO = {mp.nstr(aCO, 12)}")
    print(f"wrote {os.path.join(args.out, 'results.tsv')}")

    if not args.skip_tests:
        root = os.path.dirname(HERE)
        for t in ("check_targets.py", "test_planted.py", "test_match.py", "test_figure1.py", "test_uniqueness.py"):
            extra = ["--out", args.out] if t in ("check_targets.py", "test_planted.py") else []
            targs = [] if t == "test_match.py" else [args.inputs]
            r = subprocess.run([sys.executable, os.path.join(root, "test", t)] + targs + extra)
            if r.returncode != 0:
                sys.exit(f"STOP: {t} failed")


if __name__ == "__main__":
    main()
