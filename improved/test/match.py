"""The frozen match rule: within 4 percent in levels and the same direction, AND rounds to the printed digits."""
from decimal import Decimal, ROUND_HALF_UP

import mpmath as mp


def match(ours, printed, decimals):
    """ours: mpmath number or str; printed: str as printed; decimals: int. Returns (passed, note)."""
    if ours is None:
        return False, "no value (no interior root)"
    o = mp.mpf(ours)
    t = mp.mpf(printed)
    band = abs(o - t) <= mp.mpf("0.04") * abs(t) and (mp.sign(o) == mp.sign(t) or t == 0)
    od = Decimal(mp.nstr(o, 35, min_fixed=-50, max_fixed=50))
    rounded = od.quantize(Decimal(1).scaleb(-decimals), rounding=ROUND_HALF_UP)
    digits = rounded == Decimal(printed).quantize(Decimal(1).scaleb(-decimals))
    note = f"band {'ok' if band else 'MISS'}, rounds to {rounded} {'ok' if digits else 'MISS'}"
    return bool(band and digits), note
