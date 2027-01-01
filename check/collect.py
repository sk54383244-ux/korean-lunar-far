"""Gather the results of run_all.sh into results/results.json."""
import json, pathlib
R = pathlib.Path(__file__).resolve().parent.parent; B = R / 'build'; L = lambda n: json.load(open(B / n))
o = dict(almanac=L('almanac.json'), compare=L('compare.json'), icu_range=[L('icu_range_%d.json' % i) for i in range(4)], rust_range=L('rust_range.json'), precession_degrees_apart=L('precession.json'),
         scan=[{k: v for k, v in L('scan_%d.json' % a).items() if k != 'matches'} for a in (1900, 300900)], limit=L('limit.json'), uncertainty=L('uncertainty.json'))
(R / 'results').mkdir(exist_ok=True)
json.dump(o, open(R / 'results' / 'results.json', 'w'), indent=1, ensure_ascii=False)
m = L('scan_1900.json')['matches'] + L('scan_300900.json')['matches']; open(R / 'results' / 'matches_3-18_4-5.txt', 'w').write('\n'.join(map(str, m)) + '\n'); print('results written')
