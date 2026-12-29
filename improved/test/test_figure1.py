"""Figure 1 (page 12) against Proposition 1 (pages 9 and 10), added at the second check.
1. The wedge of each panel equals Proposition 1's case formulas (parts (iii) and (iv)), with s and l built here from the
   caption's definitions (s = w - c, l = lambda (1 - eta) w), independently of the mapping in code/figure1.py.
2. Landmarks read off the paper's figure (band alone, no rounding test: a target read off a figure): the dashed line
   N = N* meets N = 1 at s = 0.5 in (a), l = 0.4 in (b), eta = 0.6 in (c), and reaches eta = 0 at N = 2.5 in (c).
Usage: python3 test/test_figure1.py <inputs folder>   (exit 1 on any failure)"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "code"))
import figure1  # noqa: E402

LANDMARKS = [("a", 0.5, 1.0), ("b", 0.4, 1.0), ("c", 0.6, 1.0), ("c", 0.0, 2.5)]  # (panel, y, N* read off page 12)


def caption_s_l(r, key, Y):
    f = lambda k: float(r[k])
    w = f("w")
    if key == "a":
        return Y, f("lambda") * (1 - f("eta")) * w + 0 * Y
    if key == "b":
        return (w - f("c")) + 0 * Y, Y
    return (w - f("c")) + 0 * Y, f("lambda") * (1 - Y) * w


def wedge_prop1(N, s, l, k):
    out = np.zeros_like(s)
    active = s > l / N                                   # N > N*
    iii = active & (l < s) & (s < k + l / N)
    iii_b = active & (s >= k + l / N) & (s > l) & (s < k + l)
    iv = active & (s <= l)
    out[iii] = (l * (1 - 1 / N) / k)[iii]
    out[iii_b] = (1 - (s - l) / k)[iii_b]
    out[iv] = np.minimum((s - l / N) / k, 1.0)[iv]
    return out


def main():
    spec = figure1.read_spec(os.path.join(sys.argv[1], "figure1.tsv"))
    Ns, ys = np.linspace(1.0, 7.0, 121), np.linspace(0.0, 1.0, 101)
    NN, YY = np.meshgrid(Ns, ys)
    bad = False
    for key in ("a", "b", "c"):
        s, l, k, wedge, _ = figure1.panel(spec[key], key, NN, YY)
        s2, l2 = caption_s_l(spec[key], key, YY)
        gap = float(np.max(np.abs(wedge - wedge_prop1(NN, s2, l2, float(spec[key]["k"])))))
        ok = gap < 1e-12
        bad |= not ok
        print(f"{'PASS' if ok else 'FAIL'}\tpanel ({key}) wedge equals Proposition 1 cases\tmax gap {gap:.3g}")
    for key, y, target in LANDMARKS:
        s, l, k, _, _ = figure1.panel(spec[key], key, np.array([[1.0]]), np.array([[y]]))
        nstar = float(l[0, 0] / s[0, 0])
        ok = abs(nstar - target) <= 0.04 * target
        bad |= not ok
        print(f"{'PASS' if ok else 'FAIL'}\tpanel ({key}) N* at y = {y}\tours {nstar:.4g}\tread off page 12 {target}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
