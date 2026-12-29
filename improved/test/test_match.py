"""The match rule itself, added at the second check: each half of the rule must be able to fail.
Two natural misreadings of the model land inside the 4 percent band, so the rounding test is what rejects them
(see the variants P6 and P7 in test/test_planted.py). Usage: python3 test/test_match.py   (exit 1 on any failure)"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from match import match  # noqa: E402

CASES = [  # (ours, printed, decimals, must pass, why)
    ("0.5027804119", "0.502780412", 9, True, "rounds to the printed digits, inside the band"),
    ("0.5043361691", "0.502780412", 9, False, "inside the band, wrong digits (omegaF read as omegaF/N, variant P6)"),
    ("0.4912087116", "0.502780412", 9, False, "inside the band, wrong digits (worker income without e p, variant P7)"),
    ("1.6", "2", 0, False, "rounds to the printed 2, outside the band"),
    ("-0.502780412", "0.502780412", 9, False, "wrong sign"),
]
bad = False
for ours, printed, dec, want, why in CASES:
    got = match(ours, printed, dec)[0]
    ok = got == want
    bad |= not ok
    print(f"{'PASS' if ok else 'FAIL'}\tmatch({ours}, {printed}) = {got}, expected {want}\t{why}")
sys.exit(1 if bad else 0)
