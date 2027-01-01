"""Compare lunar dates day by day with a calendar built from NASA JPL DE441 positions.

    python3 check/compare.py        (after de441_truth.py; uses build/*.txt of run_all.sh if present)

The reference applies the same Korean rule, UTC+9 and Delta T to DE441's Moon and Sun, so
the table measures the sky part only. The reference is ours; NASA publishes no lunar calendar.
"""
import json, pathlib, sys
from multiprocessing import Pool
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT), str(ROOT / 'check')]
import korean_lunar_far as K, old_formula as old
BUILD = ROOT / 'build'
Y0, Y1 = 1900, 17180
LO, HI = K.day_number(Y0, 1, 31), K.day_number(Y1, 1, 1)
ERAS = [(2000, 2100), (2100, 3000), (3000, 5000), (5000, 8000), (8000, 10000), (10000, 13000), (13000, 17180)]


def rows(a, b): return [m for y in range(a, b) for m in K._sui(y)]
def seconds_off(job):        # our time minus DE441's for every event in a stretch
    f, a, x = job; g = getattr(K, f); return [(g(a + i) - v) * 86400 for i, v in enumerate(x)]
def part(a): return rows(a, min(a + 200, Y1 + 3))


def table(months):
    """month*100 + day for every day, +5000 in a leap month; 0 where nothing is given"""
    o = np.zeros(HI - LO, np.int32)
    for s, e, _, m, leap in months:
        a, b = max(s, LO), min(e, HI)
        if a < b: o[a - LO:b - LO] = m * 100 + 5000 * leap + np.arange(a - s + 1, b - s + 1)
    return o


def patched(moon, term, dt=None):
    keep = K.moon_day, K.term_day, K.delta_t
    K.moon_day, K.term_day = moon, term
    if dt: K.delta_t = dt
    K._sui.cache_clear()
    try: return rows(Y0, Y1 + 3)
    finally:
        K.moon_day, K.term_day, K.delta_t = keep; K._sui.cache_clear()


def text(name):
    p = BUILD / name
    if not p.exists(): return None
    r = [tuple(map(int, l.split())) for l in open(p) if l.strip()]; s = [x[0] for x in r] + [r[-1][0] + 29]
    return table((s[i], s[i + 1], 0, x[1], x[2]) for i, x in enumerate(r))


def share(a, b):
    f = lambda p, q: round(100 * float((a[p - LO:q - LO] == b[p - LO:q - LO]).mean()), 3)
    return {**{'%d-%d' % (p, q - 1): f(K.day_number(p, 1, 1), K.day_number(q, 1, 1)) for p, q in ERAS},
            '2000-9999': f(K.day_number(2000, 1, 1), K.day_number(10000, 1, 1)), '2000-17179': f(K.day_number(2000, 1, 1), HI)}


if __name__ == '__main__':
    d = np.load(BUILD / 'truth.npz')
    moon, term = dict(zip(d['km'].tolist(), d['m'].tolist())), dict(zip(d['jz'].tolist(), d['z'].tolist()))
    with Pool() as p: ours = sum(p.map(part, range(Y0, Y1 + 3, 200), chunksize=1), [])
    nasa = lambda dt=None: patched(lambda k: K.korean_day(moon[k]), lambda j: K.korean_day(term[j]), dt)
    ref = nasa(); T = table(ref)
    k = np.arange(-1300, 189000); md = old.day(old.N(k)); j = np.arange(-1210, 182300); td = old.day(old.Z(j, 79.3 + 30.436849 * j))
    start, info = K._cycle(); ends = start[1:] + [K.CYCLE_START + K.CYCLE_DAYS]
    cyc = [(a + w * K.CYCLE_DAYS, b + w * K.CYCLE_DAYS, 0, m, l) for w in range(2) for a, b, (_, m, l) in zip(start, ends, info)]
    cals = {'formula': table(ours), 'earlier_formula': table(patched(lambda i: int(md[i + 1300]), lambda i: int(td[i + 1210]))), 'cycle': table(cyc),
            'icu_dangi': text('icu.txt'), 'icu4x_shipped': text('icu4x.txt'), 'rust_astronomical': text('astro.txt')}
    cals = {n: a for n, a in cals.items() if a is not None}
    out = {'same_day_percent': {n: share(a, T) for n, a in cals.items()}}
    out['months_in_reference'] = len(ref); out['months_different'] = len(set(ref) - set(ours))
    base = K.delta_t
    out['delta_t_changes_reference'] = {n: share(table(nasa(f)), T) for n, f in
        (('10% smaller', lambda t: base(t) * .9), ('10% larger', lambda t: base(t) * 1.1))}
    flat = table(nasa(lambda t: 0.))
    out['if_reference_ignores_delta_t'] = {n: share(cals[n], flat) for n in ('cycle', 'icu_dangi', 'icu4x_shipped', 'rust_astronomical') if n in cals}
    i = [(y, K.day_number(y, 4, 5) - LO) for y in range(2000, Y1)]
    hits = {n: [y for y, x in i if a[x] == 318] for n, a in {'nasa_reference': T, **cals}.items()}; t = set(hits['nasa_reference'])
    out['example_pair_matches'] = {n: dict(count=len(h), first=h[:3], before_10000=sum(y < 10000 for y in h), shared_with_nasa=len(t & set(h))) for n, h in hits.items()}
    out['timing_seconds'] = {}      # every new moon and term of 1900..17179
    for f, i0, v in (('new_moon', d['km'][0], d['m']), ('solar_term', d['jz'][0], d['z'])):
        a, b = np.searchsorted(v, [K.day_number(Y0, 1, 1), K.day_number(Y1, 1, 1)])
        with Pool() as p: x = np.concatenate(p.map(seconds_off, [(f, int(i0 + s), v[s:min(s + 2000, b)]) for s in range(a, b, 2000)], chunksize=1))
        w = int(abs(x).argmax()); out['timing_seconds'][f] = dict(rms=round(float((x ** 2).mean() ** .5), 1), largest=round(float(abs(x).max()), 1), in_year=K.gregorian(int(v[a + w]))[0], count=len(x))
    json.dump(out, open(BUILD / 'compare.json', 'w'), indent=1, ensure_ascii=False); print(json.dumps(out, indent=1, ensure_ascii=False))
