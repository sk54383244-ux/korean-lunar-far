"""Walk every month of 공식의 달력: month lengths, seams between years, leap rule, matches.

    python3 check/scan_structure.py 1900 300900 [processes]
"""
import collections, json, pathlib, sys
from multiprocessing import Pool
ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import korean_lunar_far as K
BUILD = ROOT / 'build'; BUILD.mkdir(exist_ok=True)
PAIR = (3, 18, 4, 5)


def block(a):
    """1,000 solstice years starting at a."""
    lengths, bad, prev, first = collections.Counter(), [], None, None
    for y in range(a, a + 1000):
        try:
            s = K._sui(y)
        except ArithmeticError as e:            # not 12 or 13 months, or no leap month found
            bad.append(str(e)); prev = None; continue
        if prev is not None and s[0][0] != prev: bad.append('seam before %d' % y)
        bad += ['gap in %d' % y for p, q in zip(s, s[1:]) if p[1] != q[0]]
        lengths.update(m[1] - m[0] for m in s)
        first = s[0][0] if first is None else first; prev = s[-1][1]
    for f in (K._sui, K.moon_day, K.term_day): f.cache_clear()
    odd = next(((m[2], '%d-%02d-%02d' % K.gregorian(m[0]), m[1] - m[0]) for y in (range(a, a + 1000) if set(lengths) - {29, 30} else ()) for m in K._sui(y) if m[1] - m[0] not in (29, 30)), None)
    hits = K.Formula().matches(*PAIR, a, a + 999) if a <= K.LAST else []
    return a, lengths, bad, first, prev, hits, odd


if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else None) as p:
        r = p.map(block, range(lo, hi, 1000), chunksize=2)
    lengths = sum((x[1] for x in r), collections.Counter()); bad = sum((x[2] for x in r), [])
    bad += ['seam before %d' % y[0] for x, y in zip(r, r[1:]) if x[4] != y[3]]
    odd = next((x[6] for x in r if x[6]), None)
    hits = sum((x[5] for x in r), []); runs = []
    for y in hits:
        if runs and y - runs[-1][1] < 2000: runs[-1][1] = y; runs[-1][2] += 1
        else: runs.append([y, y, 1])
    o = dict(years=[lo, hi - 1], months=sum(lengths.values()), lengths={str(k): v for k, v in sorted(lengths.items())},
             errors=len(bad), examples=bad[:5], first_odd_month=odd, match_count=len(hits), match_runs=runs, matches=hits)
    json.dump(o, open(BUILD / ('scan_%d.json' % lo), 'w'))
    print({k: v for k, v in o.items() if k != 'matches'})
