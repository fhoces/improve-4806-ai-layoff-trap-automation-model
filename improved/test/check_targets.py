"""Compare out/results.tsv with the printed targets (test/targets.tsv) and run the internal checks. Writes out/checks.txt.
Usage: python3 test/check_targets.py <inputs folder> --out <out folder>"""
import argparse
import csv
import os
import sys

import mpmath as mp

mp.mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from match import match  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    with open(os.path.join(a.out, "results.tsv"), newline="") as f:
        R = {r["name"]: r["value"] for r in csv.DictReader(f, delimiter="\t")}
    lines, main_ok = [], True
    with open(os.path.join(HERE, "targets.tsv"), newline="") as f:
        for t in csv.DictReader(f, delimiter="\t"):
            ok, note = match(R.get(t["name"]), t["printed"], int(t["decimals"]))
            ours = mp.nstr(mp.mpf(R[t["name"]]), 12) if t["name"] in R else "none"
            lines.append(f"{'PASS' if ok else 'FAIL'}\t{t['role']}\t{t['name']}\tours {ours}\tprinted {t['printed']}\t{note}\t{t['place_in_paper']}")
            if t["role"] == "main" and not ok:
                main_ok = False
    aCO = mp.mpf(R["aCO"])
    aNE = mp.mpf(R["aNE"])
    # aCO is the root of the printed cubic (B.12)
    with open(os.path.join(HERE, "cubic.tsv"), newline="") as f:
        coef = [int(v) for v in next(csv.DictReader(f, delimiter="\t"))["coefficients"].split()]
    roots = [r for r in mp.polyroots(coef, maxsteps=200, extraprec=60) if abs(mp.im(r)) < 1e-30 and 0 < mp.re(r) < 1]
    cr = mp.re(roots[0])
    ok = abs(cr - aCO) < mp.mpf("1e-20")
    lines.append(f"{'PASS' if ok else 'FAIL'}\tside\taCO equals the root of cubic (B.12)\tours {mp.nstr(aCO, 15)}\tcubic root {mp.nstr(cr, 15)}\tgap < 1e-20\t(B.12), page 67")
    internal = [
        ("argmax of joint profits equals aCO (page 67)", abs(mp.mpf(R["argmax_joint_profit"]) - aCO) < mp.mpf("1e-15"), R["argmax_joint_profit"]),
        ("argmin of p along K = kappa a^2/2 equals aCO (page 67)", abs(mp.mpf(R["argmin_p"]) - aCO) < mp.mpf("1e-15"), R["argmin_p"]),
        ("linear solve of (B.5) equals closed form (B.6); (B.7) equals utility from (B.2)-(B.3); Pi = B - (1-e)p",
         mp.mpf(R["max_gap_linear_solve_vs_B6_and_identities"]) < mp.mpf("1e-25"), R["max_gap_linear_solve_vs_B6_and_identities"]),
        ("regime R = 1, bW = 0 valid at both points", R["regime_R1_bW0_valid_at_both_points"] == "yes", R["regime_R1_bW0_valid_at_both_points"]),
    ]
    if "best_response_grid_at_aNE" in R:
        internal += [
            ("best response to aNE on a 20001-point grid within 1e-4 of aNE", abs(mp.mpf(R["best_response_grid_at_aNE"]) - aNE) < 1e-4, R["best_response_grid_at_aNE"]),
            ("maximum of coordinated utility on a 20001-point grid within 1e-4 of aCO", abs(mp.mpf(R["coop_grid_argmax"]) - aCO) < 1e-4, R["coop_grid_argmax"]),
            ("symmetric Nash first-order condition changes sign once on (0, 1)", R["nash_foc_sign_changes"] == "1", R["nash_foc_sign_changes"]),
        ]
    if "params_match_paper_text" in R:
        internal.append(("parameters in params.tsv equal those of (B.11) in the paper text", R["params_match_paper_text"] == "yes", R["params_match_paper_text"]))
    for name, ok, v in internal:
        lines.append(f"{'PASS' if ok else 'FAIL'}\tinternal\t{name}\t{mp.nstr(mp.mpf(v), 15) if v.replace('.', '').replace('-', '').replace('e', '').isdigit() else v}")
    with open(os.path.join(a.out, "checks.txt"), "w") as f:
        f.write("result\trole\tcheck\tours\tprinted\tnote\tplace\n" + "\n".join(lines) + "\n")
    print("\n".join(lines))
    print("MAIN NUMBERS:", "MATCH" if main_ok else "MISS")
    # added at the second check: the run now stops on any FAIL (a side miss keeps the level but must not pass unseen)
    n_fail = sum(1 for ln in lines if ln.startswith("FAIL"))
    if n_fail:
        print(f"{n_fail} check(s) FAILED")
        sys.exit(1)


if __name__ == "__main__":
    main()
