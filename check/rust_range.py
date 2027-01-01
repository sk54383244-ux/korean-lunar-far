"""Where calendrical_calculations' astronomical Korean months stop being 29 or 30 days."""
import json, pathlib, subprocess, sys
BUILD = pathlib.Path(__file__).resolve().parent.parent / 'build'
for a in range(1900, 200000, 2000):
    r = subprocess.run([sys.argv[1], 'astro', str(a), str(a + 2001)], capture_output=True, text=True)
    d = [int(l.split()[0]) for l in r.stdout.splitlines()]
    x = next((2000 + p / 365.2425 for p, q in zip(d, d[1:]) if q - p not in (29, 30)), None)
    if x or r.returncode: break
o = dict(first_odd_month_year=int(x or a)); json.dump(o, open(BUILD / 'rust_range.json', 'w')); print(o)
