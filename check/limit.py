"""Why 공식의 달력 ends: shape of Earth's orbit and the longest month over the years."""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT))
import korean_lunar_far as K
o = {}
for year in (2020, 100000, 200000, 300000, 400000, 500000, 600000, 612405):
    h, k = K._secular((year - 2000) / 100)[:2]
    i = K._last_moon(K.day_number(year, 1, 20)); t = [K.new_moon(i + n) for n in range(-120, 121)]
    o[str(year)] = dict(eccentricity=round(math.hypot(h, k), 4), longest_month_days=round(max(b - a for a, b in zip(t, t[1:])), 3),
                        delta_t_days=round(K.delta_t((year - 2000) * 365.2425) / 86400))
json.dump(o, open(ROOT / 'build' / 'limit.json', 'w')); print(o)
