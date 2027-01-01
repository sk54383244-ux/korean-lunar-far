"""The README's figures on what our choices change: end year, near-midnight months, first match.

    python3 check/uncertainty.py          about a minute, standard library only
Eccentricities of La2004 (Laskar et al. 2004), every 1,000 years from 592,000 to 614,000 after J2000, are from IMCCE's
table https://ssp.imcce.fr/insola/earth/online/earth/La2004/INSOLP.LA2004.BTL.ASC
"""
import json, math, pathlib, sys
from multiprocessing import Pool
ROOT = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT))
import korean_lunar_far as K
LA04 = (.03453262, .03533594, .03617818, .03709549, .03787097, .03876033, .03959325, .04043600, .04125537, .04208230, .04290921, .04369869,
        .04444798, .04527096, .04597916, .04670019, .04742563, .04809609, .04875340, .04936359, .04999706, .05054180, .05106931)
secular, delta_t = K._secular, K.delta_t


def la04(T):
    h, k, *rest = secular(T); i = math.floor(T / 10) - 592
    if not 0 <= i < len(LA04) - 1: return (h, k, *rest)
    u = T / 10 - math.floor(T / 10); s = (LA04[i] * (1 - u) + LA04[i + 1] * u) / math.hypot(h, k)
    return (h * s, k * s, *rest)


def long_months(job):
    """(first new-moon interval over 30 civil days, first month of 31 calendar days) starting in years a..b"""
    a, b, scale, newer = job; K._secular = la04 if newer else secular; K.delta_t = lambda t: delta_t(t) * scale
    i = K._last_moon(K.day_number(a, 1, 1)); over = odd = None; p = None
    while True:
        t = K.new_moon(i); c = t - K.delta_t(t) / 86400; d = math.floor(c + .875); i += 1
        if p:
            over = over or (c - p[0] > 30 and K.gregorian(p[1])); odd = odd or (d - p[1] > 30 and K.gregorian(p[1]))
        p = c, d
        if d >= K.day_number(b, 1, 1): return over, odd


def first_match(scale):
    K.delta_t = lambda t: delta_t(t) * scale
    return K.Formula().matches(3, 18, 4, 5, 2000, 9000)[0]


if __name__ == '__main__':
    o = {}
    with Pool() as p:
        for name, scale, newer in (('as published', 1, 0), ('La2004 eccentricity', 1, 1), ('Delta T 20% smaller', .8, 0), ('Delta T 20% larger', 1.2, 0)):
            r = p.map(long_months, [(y, y + 1000, scale, newer) for y in range(592000, 614000, 1000)], chunksize=1)
            o[name] = {n: next((x[i] for x in r if x[i]), None) for i, n in enumerate(('first_over_30_days', 'first_31_day_month'))}
        o['first_match'] = dict(zip(('10% smaller', 'as published', '10% larger'), p.map(first_match, (.9, 1, 1.1))))
    for g in ((2074, 8, 22), (2097, 1, 13)):        # Delta T below which the month starts a day later
        t = K.new_moon(K._last_moon(K.day_number(*g))); o['%d-%02d-%02d' % g] = dict(delta_t_used=round(delta_t(t)), next_day_if_below=round((t + .875 - K.day_number(*g) - 1) * 86400))
    (ROOT / 'build').mkdir(exist_ok=True); json.dump(o, open(ROOT / 'build' / 'uncertainty.json', 'w'), indent=1); print(json.dumps(o, indent=1))
