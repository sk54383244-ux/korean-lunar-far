import io, pathlib, sys, unittest
from contextlib import redirect_stderr, redirect_stdout
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import korean_lunar_far as K

F, C = K.Formula(), K.Cycle()


class Days(unittest.TestCase):
    def test_round_trip_and_leap_days(self):
        for n in (-36524, -1, 0, 59, 60, 10 ** 8, 10 ** 30):
            self.assertEqual(K.day_number(*K.gregorian(n)), n)
        self.assertEqual(K.day_number(2000, 3, 1), 60)
        self.assertFalse(K.valid_solar(2100, 2, 29)); self.assertTrue(K.valid_solar(2400, 2, 29))


class Formula(unittest.TestCase):
    def test_published_new_years(self):
        for g in ((2020, 1, 25), (2021, 2, 12), (2022, 2, 1), (2023, 1, 22), (2024, 2, 10), (2025, 1, 29), (2026, 2, 17), (2027, 2, 7)):
            self.assertEqual(F.lunar(*g), (g[0], 1, 1, False)); self.assertEqual(F.solar(g[0], 1, 1), g)

    def test_korea_differs_from_china_in_2012(self):
        # Korea had a leap month 3 in 2012, China a leap month 4
        self.assertIn((3, True), [m[:2] for m in F.months(2012)])

    def test_leap_month_11_in_2033(self):
        self.assertIn((11, True), [m[:2] for m in F.months(2033)])

    def test_far_years_hold_together(self):
        for y in (8024, 60583, 73673, 100000, 203052, 299900, 612380):
            a = [m for z in range(y, y + 20) for m in F.months(z)]
            for (_, _, g, n), (_, _, h, _) in zip(a, a[1:]):
                self.assertIn(n, (29, 30)); self.assertEqual(K.day_number(*g) + n, K.day_number(*h))

    def test_back_and_forth(self):
        for n in range(K.day_number(1900, 1, 1), K.day_number(612404, 12, 31), 2234577):
            g = K.gregorian(n); y, m, d, leap = F.lunar(*g); self.assertEqual(F.solar(y, m, d, leap), g)

    def test_edges(self):
        F.lunar(1900, 1, 1); F.lunar(612404, 12, 31)
        for bad in ((1899, 12, 31), (612405, 1, 1), (2027, 2, 30)):
            self.assertRaises(ValueError, F.lunar, *bad)
        self.assertRaises(ValueError, F.solar, 2027, 1, 31)

    def test_lunar_years_outside_the_range_are_refused(self):
        for y in (-5000, 1000, 1443, 1898, 612500, 900000):
            self.assertRaises(ValueError, F.solar, y, 1, 1); self.assertRaises(ValueError, F.months, y)
        self.assertEqual(F.solar(1899, 12, 1), (1900, 1, 1))
        ly, lm, d, leap = F.lunar(612404, 12, 31); self.assertEqual(F.solar(ly, lm, d, leap), (612404, 12, 31))
        self.assertRaises(ValueError, F.solar, ly, lm, d + 1, leap)

    def test_earth_rotation(self):
        at = lambda y, m, d: K.delta_t(K.day_number(y, m, d))
        for (y, want) in ((1900, -2.79), (1920, 21.20), (1950, 29.07)): self.assertAlmostEqual(at(y, 1, 1), want, delta=.02)    # Espenak and Meeus
        for (y, want) in ((1972, 42.184), (1999, 64.184), (2017, 69.184), (2026, 69.184)): self.assertAlmostEqual(at(y, 1, 1), want)    # measured
        self.assertEqual(K.gregorian(K.korean_day(7305.125810185185)), (2020, 1, 2))      # 2 s after midnight in Korea

    def test_quick_search_equals_slow_search(self):
        for q in ((3, 18, 4, 5), (1, 1, 2, 10), (8, 15, 9, 15)):
            slow = [y for y in range(7900, 8500) if F.lunar(y, *q[2:])[1:] == (q[0], q[1], False)]
            self.assertEqual(F.matches(*q, 7900, 8499), slow)

    def test_quick_search_in_far_years(self):
        # the quick search once dropped real matches from year 525896 on
        for q, leap in (((3, 18, 4, 5), False), ((8, 15, 9, 15), False), ((6, 1, 7, 25), True)):
            for a, b in ((525800, 526100), (610000, 610400), (611000, 611200)):
                slow = [y for y in range(a, b) if F.lunar(y, *q[2:])[1:] == (q[0], q[1], leap)]
                self.assertEqual(F.matches(*q, a, b - 1, leap), slow)
        self.assertIn(525896, F.matches(3, 18, 4, 5, 525896, 525896))


class Cycle(unittest.TestCase):
    def test_repeats(self):
        for g in ((2000, 1, 1), (2027, 2, 7), (10399, 12, 31)):
            for q in (1, 10 ** 50, -1, -10 ** 50):
                y, *rest = C.lunar(*g)
                self.assertEqual(C.lunar(g[0] + 8400 * q, *g[1:]), (y + 8400 * q, *rest))

    def test_phases_are_the_real_matches(self):
        self.assertEqual(C.phases(3, 18, 4, 5), [2000 + p for p in K.PHASES])

    def test_nth(self):
        self.assertEqual(C.nth(57), C.nth(1) + 8400)
        self.assertEqual(C.matches(3, 18, 4, 5, 2000, 30000), [C.nth(i) for i in range(1, 1000) if C.nth(i) <= 30000])

    def test_nth_leap_month(self):
        for q in ((6, 1, 7, 25), (3, 18, 5, 8), (11, 15, 1, 3)):
            want = C.matches(*q, 2000, 30000, leap=True); self.assertTrue(want)
            self.assertEqual(want, [C.nth(i, *q, leap=True) for i in range(1, len(want) + 1)])
            self.assertGreater(C.nth(len(want) + 1, *q, leap=True), 30000)
            self.assertEqual(C.lunar(want[0], *q[2:])[1:], (q[0], q[1], True))
        self.assertEqual(C.matches(3, 18, 4, 5, 2000, 10399, leap=True), [])     # must not fall back on the ordinary month
        self.assertRaises(ValueError, C.nth, 1, leap=True)

    def test_year_lists(self):
        for y in (2000, 2027, 10399, 10400, 8400 * 10 ** 20 + 2027, 1999, 0, -999999):
            m = C.months(y); self.assertIn(len(m), (12, 13)); self.assertEqual(m[0][:2], (1, False))
            self.assertEqual(C.lunar(*m[3][2]), (y, *m[3][:1], 1, m[3][1])); self.assertEqual(C.solar(y, 1, 1), m[0][2])

    def test_no_seam_going_backwards(self):
        a = [m for y in range(1990, 2003) for m in C.months(y)]
        for (_, _, g, n), (_, _, h, _) in zip(a, a[1:]):
            self.assertEqual(K.day_number(*g) + n, K.day_number(*h))

    def test_googol(self):
        self.assertEqual(C.solar(10 ** 100, 1, 1), (10 ** 100, 1, 28))


class CommandLine(unittest.TestCase):
    def run_it(self, *a):
        o = io.StringIO()
        with redirect_stdout(o): K.main(list(a))
        return o.getvalue()

    def test_commands(self):
        self.assertIn('음력 2027년 1월 1일', self.run_it('today', '2027-02-07'))
        self.assertIn('2027-02-07 (일)', self.run_it('solar', '2027', '1', '1'))
        self.assertIn('윤11월', self.run_it('year', '2033'))
        self.assertIn('8024', self.run_it('match', '3', '18', '4', '5', '--to', '8100'))
        self.assertIn('지피티력', self.run_it('today', '2027-02-07', '--cycle'))
        self.assertIn('16424', self.run_it('nth', '57'))
        self.assertIn('%d년' % C.nth(2, 6, 1, 7, 25, leap=True), self.run_it('nth', '2', '6', '1', '7', '25', '--leap'))
        self.assertIn('이론', self.run_it('today', '400000-01-01'))
        self.assertIn('거꾸로', self.run_it('today', '--cycle', '--', '-5000-01-01'))
        self.assertIn('거꾸로', self.run_it('today', '-5000-01-01', '--cycle'))
        self.assertIn('자료', self.run_it('today', '20000-01-01'))
        self.assertIn('실제 달', self.run_it('today', '12000-01-01', '--cycle'))
        self.assertIn('그 안에서만', self.run_it('match', '3', '18', '4', '5', '--start', '612300', '--to', '700000'))

    def test_bad_input(self):
        for a in (('today', '2027-02-30'), ('today', 'hello'), ('solar', '2027', '13', '1'), ('nth', '0'), ('nth', '1', '1', '1', '7', '1'), ('match', '13', '40', '4', '5')):
            with self.assertRaises(SystemExit), redirect_stderr(io.StringIO()): K.main(list(a))


if __name__ == '__main__':
    unittest.main()
