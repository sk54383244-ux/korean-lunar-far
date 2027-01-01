"""How far apart two precession theories are: our fit to Vondrak et al. against Berger (1978)."""
import json, math, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parent.parent; sys.path[:0] = [str(ROOT), str(ROOT / 'fit')]
import korean_lunar_far as K
from berger_precession import longitude
o = {}
for year in (17000, 50000, 100000, 202000, 300000, 400000, 500000, 600000):
    T = (year - 2000) / 100; o[str(year)] = round(abs(K._secular(T)[3] - (longitude(T) - longitude(0))), 1)
json.dump(o, open(ROOT / 'build' / 'precession.json', 'w')); print('degrees apart', o)
