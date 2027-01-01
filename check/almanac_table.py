"""Every day 1900-01-31..2050-12-31 against the table in the korean_lunar_calendar package (MIT)."""
import json, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parent.parent; sys.path.insert(0, str(ROOT))
import korean_lunar_far as K
from korean_lunar_calendar import KoreanLunarCalendar
BUILD = ROOT / 'build'; BUILD.mkdir(exist_ok=True)
t, f, c, n, bad, cyc = KoreanLunarCalendar(), K.Formula(), K.Cycle(), 0, 0, 0
for i in range(K.day_number(1900, 1, 31), K.day_number(2050, 12, 31) + 1):
    g = K.gregorian(i); t.setSolarDate(*g); want = (t.lunarYear, t.lunarMonth, t.lunarDay, bool(t.isIntercalation))
    n += 1; bad += f.lunar(*g) != want
    if g[0] >= 2000: cyc += c.lunar(*g) != want
o = dict(days=n, formula_different=bad, cycle_different_from_2000=cyc, months_taken_from_table=len(K._ALMANAC))
json.dump(o, open(BUILD / 'almanac.json', 'w')); print(o)
