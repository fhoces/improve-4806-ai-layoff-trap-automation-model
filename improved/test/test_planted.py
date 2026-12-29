"""Planted errors: each variant of the model must fail the check of aNE or aCO; the unchanged model must pass.
Usage: python3 test/test_planted.py <inputs folder> --out <out folder>   (writes out/planted.txt; exit 1 if a planted error passes)"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "code"))
from match import match  # noqa: E402
from model import Example, read_params, VARIANTS  # noqa: E402

import mpmath as mp  # noqa: E402

DESCR = {
    "none": "unchanged model (known-good item: must pass)",
    "P1_demand_loss": "wrong demand-loss term: worker income ignores displacement, IW = wY + ep",
    "P2_N_own_full": "N wrong in the competitive FOC: the firm moves the mean one for one (da/dx = 1)",
    "P3_N_own_zero": "N wrong in the competitive FOC: the firm ignores its effect on the aggregates (da/dx = 0)",
    "P4_aggregation": "wrong aggregation: K = sum kappa a_i^2 / 2, the 1/N dropped",
    "P5_demand_weight": "wrong demand weight: worker spending share thetaO in place of thetaW in (B.5)",
    "P6_omegaF_over_N": "per-capita terminal endowment of operating owners read as omegaF/N (inside the band; added at the second check)",
    "P7_no_endowment_income": "worker income without the endowment term e p (inside the band; added at the second check)",
}


def all_roots(f, n=999):
    """Every root of f on (0.001, 0.999), found in each cell of an n-cell grid where f changes sign.
    Stronger than the frozen bracket: a planted error passes if ANY root matches."""
    xs = [mp.mpf("0.001") + (mp.mpf("0.998") * i) / n for i in range(n + 1)]
    out = []
    fv = []
    for x in xs:
        try:
            v = f(x)
            fv.append(mp.re(v) if abs(mp.im(v)) < 1e-30 else None)
        except Exception:  # noqa: BLE001
            fv.append(None)
    for i in range(n):
        if fv[i] is None or fv[i + 1] is None or mp.sign(fv[i]) == mp.sign(fv[i + 1]):
            continue
        try:
            r = mp.findroot(f, (xs[i], xs[i + 1]), solver="anderson", tol=mp.mpf("1e-30"))
            if abs(f(r)) < 1e-20:
                out.append(mp.re(r))
        except Exception:  # noqa: BLE001
            pass
    return out


def best(roots, printed, dec):
    """The root closest to the target, with the match verdict (None when there is no root)."""
    if not roots:
        return None, match(None, printed, dec)
    r = min(roots, key=lambda z: abs(z - mp.mpf(printed)))
    return r, match(r, printed, dec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    P = read_params(os.path.join(a.inputs, "params.tsv"))
    with open(os.path.join(HERE, "targets.tsv"), newline="") as f:
        T = {r["name"]: r for r in csv.DictReader(f, delimiter="\t") if r["role"] == "main"}
    lines, bad = [], False
    for v in VARIANTS:
        ex = Example(P, v)
        ne_roots, co_roots = all_roots(ex._f_nash), all_roots(ex._f_coop)
        ne, r1 = best(ne_roots, T["aNE"]["printed"], int(T["aNE"]["decimals"]))
        co, r2 = best(co_roots, T["aCO"]["printed"], int(T["aCO"]["decimals"]))
        passed = r1[0] and r2[0]
        expect = v == "none"
        ok = passed == expect
        bad |= not ok
        s = lambda z: "none" if z is None else mp.nstr(z, 10)
        lines.append(f"{'OK' if ok else 'PROBLEM'}\t{v}\troots of Nash FOC {len(ne_roots)}, of coordinated FOC {len(co_roots)}\taNE {s(ne)} ({r1[1]})\taCO {s(co)} ({r2[1]})\t"
                     f"{'passes' if passed else 'fails'} the main check\t{DESCR[v]}")
    with open(os.path.join(a.out, "planted.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
