#!/usr/bin/env python3
"""Two far-reaching Korean lunisolar calendars in one file, standard library only.

공식의 달력 (formula): new moons and solar terms from a formula fitted to NASA JPL DE441,
                     Korean time, current Korean leap-month rule, years 1900..612404.
지피티력   (cycle):   an 8,400-year repeating rule for any year, past or future. It is not the real Moon.

  python3 korean_lunar_far.py today 2027-02-07
  python3 korean_lunar_far.py solar 2027 1 1          lunar -> solar (add --leap for a leap month)
  python3 korean_lunar_far.py year 2033               months of one lunar year
  python3 korean_lunar_far.py match 3 18 4 5 --to 10000
  python3 korean_lunar_far.py nth 57                  지피티력 only (nth 1 6 1 7 25 --leap for a leap month)
  add --cycle to use 지피티력 with the first four commands
"""
import argparse, bisect, functools, math, re, sys

# BEGIN COEFFICIENTS (written by fit/update_program.py)
# Eccentricity/perihelion series of Berger (1978): amplitude, rate (deg/century), phase (deg)
BERGER = (
    (0.01860798, 0.116866806, 28.620089), (0.01627522, 0.204058083, 193.788772),
    (-0.0130066, 0.496035083, 308.307024), (0.00988829, 0.4783485, 320.199637),
    (-0.003367, 0.467964806, 279.376984), (0.00333077, 0.144418861, 87.195),
    (-0.002354, 0.506418778, 349.129677), (0.00140015, 0.728243278, 128.443387),
    (0.001007, 0.176643583, 154.14388), (0.000857, 0.450278222, 291.269597),
    (0.0006499, 0.085143917, 114.860583), (0.000599, 0.460661917, 332.092251),
    (0.000378, 0.513721667, 296.414411), (-0.000337, 0.171970917, 145.76991),
    (0.000276, 0.524105361, 337.237063), (0.000182, 0.484043528, 152.092288),
    (-0.000174, 0.171833361, 126.839891), (-0.000124, 0.511595583, 210.667199),
    (1.25e-05, 0.01855175, 72.108838),
)
# General precession in longitude, fitted to Vondrak et al. (2011, 2012), degrees
PREC_CONST, PREC_RATE = -9.4257210485566, 1440.5530334097
PREC_TAPER = (0.05397754284, -0.1576285185, -0.006374112556, 0.007925764726, -0.0004383965973, -0.0002290337484)
PREC_WAVES = (
    (0.291977, 0.3873634063, -0.3102321698), (0.888438528, 0.5386434872, 3.814861429),
    (0.038453972, -80.50540069, 12.64036358), (1.784179944, -0.1629486714, -0.1497844733),
    (1.245231556, -1.133259177, -2.596866572), (0.671450083, -0.2965478546, 0.4384813856),
    (1.549504917, 0.09106475769, 0.07031544751), (0.087191278, 10.44203729, -0.6427277475),
    (1.185592333, -0.0462097407, 1.133417057), (1.756109667, 0.05809590478, 0.1072005857),
    (0.906125111, -0.9285010415, -2.998734177), (0.849984556, -2.033425455, 5.748692764),
    (0.86036825, 1.915462391, -9.222805709), (1.213006833, -6.285468652, -21.00774572),
    (1.317762111, 0.1369259652, 0.203359278), (1.2176795, 7.528875652, 22.19696417),
)
# Sun: mean-longitude corrections (deg), then h/k corrections
SUN_A = (-0.0055055947545, 0.000113150593613, 0.00694444444444, -0.0147752424861, -0.0116767915036, 0.000971240960779, 0.00771810308284)
SUN_H = (-0.000127020611989, -0.000493970221872, -1.29384152627e-05, 7.80123387387e-05)
SUN_K = (-0.000592831322867, 9.24354135366e-05, 0.000170327093249, 7.54051089524e-05)
SUN_MOON = (0.00179482840873, 1.38866478232e-05, 4.71109636878e-05, -0.000115228863062)
# rate (deg/century), sin, cos (deg)
SUN_WAVES = (
    (2.444077, -0.004475344, -0.00082659), (3.900147, 0.001905633, 0.001586723),
    (32964.467284, -0.000766411, -0.001850626), (19.527501, -0.000485406, -0.001749296),
    (45036.884858, 0.001469505, -0.000442243), (36001.452314, 9.5713e-05, -0.001399896),
    (22518.442229, 0.000196812, 0.001327852), (35997.175368, 0.001038281, -0.000774271),
    (65928.936951, -0.000520405, 0.000550925), (3034.651669, -0.000633436, -0.000258901),
    (9038.020189, -0.000588528, 0.000290317), (33718.145556, 0.000493081, 0.000281888),
    (2280.771791, 0.000168477, -0.000455698), (29929.997766, -0.000395025, 0.000143623),
    (31556.456779, -0.000217046, -0.000349178), (20.638002, -0.000390703, 8.7839e-05),
    (35996.098405, -0.000376206, 0.000123246), (18.690908, 0.000323644, -0.000157718),
    (36002.539204, -2.8609e-05, 0.00034957), (5.39539, -0.000134464, -0.000208164),
    (151.319762, -0.000128172, -0.000174624), (149.933226, -0.000208303, -6.366e-06),
    (67555.320701, 7.5951e-05, 0.000166184), (3033.502572, 6.7518e-05, -0.000150471),
    (4561.549206, -0.00015418, -5.6843e-05), (4444.037369, 0.000148531, -2.0912e-05),
    (62894.269529, -5.9306e-05, 0.000137457), (31437.371478, -4.5644e-05, 0.000131972),
    (148.752285, -0.000136609, -2.6899e-05), (17.885586, -0.000135686, 2.2269e-05),
    (35995.01417, 0.000122289, -1.1986e-05), (14578.299514, 0.000117899, 9.728e-06),
    (34777.244784, -7.4729e-05, -8.9001e-05), (36003.622412, -4.713e-06, -0.000109079),
    (4442.435269, 6.1784e-05, -8.2962e-05), (21.600461, 8.0574e-05, -3.4751e-05),
    (9036.850365, 1.3069e-05, 8.6482e-05), (9038.935935, -5.4454e-05, -6.654e-05),
    (3035.554513, -6.1288e-05, 6.0115e-05), (1221.489146, -5.2867e-05, 5.7725e-05),
    (16859.073888, 2.0065e-05, -7.3107e-05), (119.111142, -6.1698e-05, 3.2811e-05),
    (31555.273421, -6.2773e-05, 2.0126e-05), (3032.661059, -4.5559e-05, 4.6333e-05),
    (4445.131198, 4.9823e-05, -3.9866e-05), (893.656472, -3.3369e-05, 5.1634e-05),
    (90073.775762, -4.8338e-05, 3.2612e-05), (12297.525259, 5.667e-06, 5.7124e-05),
    (38.480583, 5.132e-05, -1.7547e-05), (26895.293911, -3.6181e-05, 3.6861e-05),
    (75799.925037, -2.7264e-05, 4.0557e-05), (35960.18499, -4.4815e-05, 1.5632e-05),
    (98893.401492, -4.4006e-05, -1.2397e-05), (29156.599087, -4.259e-05, -6.792e-06),
    (68963.637644, -4.044e-06, -4.2383e-05), (54074.900334, -2.9251e-05, 2.5197e-05),
    (152.770853, 5.869e-06, -3.625e-05), (50577.220039, 2.6288e-05, -2.4164e-05),
    (4593.74285, 2.9608e-05, -3.951e-06), (81035.923294, 2.7995e-05, -1.0076e-05),
)
# New moon: mean time (days), anomaly (deg), latitude argument (deg)
MOON_P = (7.888102974839e-05, 9.967286763917e-06, 2.954861111111, 0.2149305555556, 0.05491108759444, -0.05297466354436, 0.009951675101515, -0.01032433019806, 0.001803762619759, -0.0003884345404268)
MOON_M = (201.5543937912, 1.800059586884e-05, 2.58, -15.0, 3.375247881023, -0.2263179385901, -0.00588973271163, 0.2650846015949, -0.1170509830806, -0.03065207209009)
MOON_F = (160.7121830039, -8.043475308082e-05, 3.06, 2.76, -0.465680165324, 0.3259667306883, -0.01500330296323, -0.01403884258538, 0.02281949873721, 0.007209737824732)
MOON_AM = (-0.001821196344098, -0.0003757659396173, -6.060682323086e-07, -3.246413516775e-05, 3.441396620935e-06, 1.267018364742e-06, -0.004030114595481, 0.0002723365281669)
MOON_BM = (-0.007029632494872, 0.001568389922364, -0.000220300006919, 0.0003772927859832, 3.276816302153e-06, -0.0003214333369504, -0.0001485519824114, 0.000378602737221)
# (sun anomaly, moon anomaly, 2F multiples), days
MOON_MAIN = (
    (0, 1, 0, -0.407201493), (1, 0, 0, 0.17932768), (0, 2, 0, 0.016076605),
    (0, 0, 1, 0.010390584), (-1, 1, 0, 0.007387849), (1, 1, 0, -0.005133903),
    (2, 0, 0, 0.00208378), (0, 1, -1, -0.001113223), (0, 1, 1, -0.000572246),
    (1, 2, 0, 0.000554116), (0, 3, 0, -0.000422884), (1, 0, 1, 0.000419026),
    (-1, 0, 1, -0.000387568), (-1, 2, 0, -0.000240534), (2, 1, 0, -6.7131e-05),
    (0, 2, -1, 3.74e-05), (3, 0, 0, 3.5801e-05), (1, 1, 1, -3.3142e-05),
    (0, 2, 1, 3.2122e-05), (-1, 1, 1, 2.9829e-05), (1, 1, -1, 2.979e-05),
    (1, 3, 0, -2.2134e-05), (-1, 1, -1, -2.1674e-05), (2, 2, 0, 1.6476e-05),
    (0, 4, 0, 1.5794e-05), (2, 0, 1, 1.3563e-05), (-1, 3, 0, 1.1593e-05),
    (0, 0, 2, 1.1567e-05),
)
# multiple of moon anomaly, rate (deg/lunation), sin, cos (days)
MOON_WAVES = (
    (0, 29.10704458, 0.000142742, -0.000345359), (1, -25.92433514, 0.000308969, 6.0743e-05),
    (0, 26.65187892, -5.1028e-05, -0.000170466), (0, 1.56376255, -0.000133345, -9.7131e-05),
    (1, 3.29011036, -0.000133883, -9.2355e-05), (1, -54.92405621, -0.000150414, 1.0208e-05),
    (0, 36.41247175, 0.000132142, -1.8842e-05), (0, 0.0157834, -7.8427e-05, -0.000102872),
    (0, 18.20624141, 9.71e-06, 0.000127877), (0, 0.00289105, -7.0022e-05, -0.000106712),
    (1, -25.80265634, -1.3231e-05, 0.000107399), (1, -25.8013418, 7.6314e-05, 7.6679e-05),
    (2, -51.61953653, 7.9627e-05, 4.3698e-05), (0, 29.10924941, -7.98e-06, 7.1803e-05),
    (2, -51.74133837, -3.7014e-05, -6.0671e-05), (0, 53.30376813, -5.37e-05, 3.7473e-05),
    (0, 7.30726142, -5.8069e-05, 2.4407e-05), (1, -25.81975954, 3.118e-05, -5.0042e-05),
    (0, 2.45354297, -5.3502e-05, -1.8014e-05), (0, 27.2612319, 4.1085e-05, 3.0012e-05),
    (0, 0.10732933, -4.9976e-05, -7.753e-06), (0, 1.84401887, 1.6518e-05, -4.3819e-05),
    (1, -27.38071843, 3.6425e-05, -8.437e-06), (0, 24.19849268, -3.5056e-05, 9.439e-06),
    (0, 25.51350247, -1.5065e-05, -3.1829e-05), (1, -54.92591491, 1.2665e-05, 3.0716e-05),
    (2, -51.62087436, 2.7203e-05, 1.8528e-05), (2, -22.5284138, 7.595e-06, -3.0219e-05),
    (1, -25.83295518, -1.2722e-05, -2.6775e-05), (1, -0.00287188, -2.274e-06, -2.8662e-05),
    (1, 0.00287189, 2.254e-06, -2.8623e-05), (2, -51.74272169, -1.845e-06, -2.4599e-05),
    (1, -25.80439754, 2.2914e-05, 2.752e-06), (0, 0.0177438, 2.2578e-05, 2.512e-06),
    (0, 1.56486313, 5.74e-06, -2.1108e-05), (1, -25.93816685, -9.499e-06, 1.8512e-05),
    (1, -25.92198622, -1.149e-06, 1.9132e-05), (1, -25.70934124, 1.828e-05, -1.346e-06),
    (1, 3.29222144, 8.172e-06, 1.6406e-05), (1, -53.30376807, 1.4553e-05, 1.0233e-05),
    (0, 3.68801803, -1.4212e-05, -5.777e-06), (0, 54.61871005, 3.248e-06, 1.46e-05),
    (0, 0.01676932, -1.3657e-05, 3.718e-06), (0, 2.45266385, 4.014e-06, -1.3522e-05),
    (0, 50.85021567, -7.806e-06, 1.0807e-05), (1, -54.61872117, 2.935e-06, -1.2319e-05),
    (0, 25.41723091, -5.25e-06, 1.1511e-05), (1, -25.69514436, 1.0997e-05, 4.566e-06),
    (0, 59.7773212, -2.538e-06, -1.1051e-05), (1, -22.22413869, -7.257e-06, 7.96e-06),
    (0, 11.78660676, 1.0492e-05, 1.302e-06), (0, 28.11752277, -5.85e-06, -8.632e-06),
    (0, 1.56243139, -1.885e-06, -9.547e-06), (2, -51.75495582, 4.731e-06, -7.543e-06),
    (0, 3.59295522, 7.033e-06, -3.85e-06), (1, -58.21071595, -7.896e-06, 6.98e-07),
    (1, -50.85021537, -4.536e-06, -6.249e-06), (2, -80.73940525, -7.41e-06, -1.021e-06),
    (1, -27.3793992, 5.561e-06, 3.262e-06), (1, -0.30335608, 4.651e-06, -3.111e-06),
    (1, -1.61843079, -8.7e-08, -3.745e-06), (0, 0.12133494, -1.837e-06, 3.005e-06),
)
# END COEFFICIENTS

# Range of 공식의 달력 in Gregorian years. In January 612405 the first month of 31 days
# begins, because Earth's orbit is then so stretched, and 29- and 30-day months no longer suffice.
# TRUSTED is where the precession model we follow (Vondrak et al., +-200,000 years) ends.
FIRST, LAST, TRUSTED = 1900, 612404, 200000
MONTH = 29.530588853
sin, cos, rad, floor = math.sin, math.cos, math.radians, math.floor


# ---------------------------------------------------------------- Gregorian day numbers
def day_number(y, m, d):
    """Days since 2000-01-01 (proleptic Gregorian, any integer year)."""
    a = (14 - m) // 12
    y, m = y + 4800 - a, m + 12 * a - 3
    return d + (153 * m + 2) // 5 + 365 * y + y // 4 - y // 100 + y // 400 - 32045 - 2451545


def gregorian(n):
    a = n + 2451545 + 32044
    b = (4 * a + 3) // 146097
    c = a - 146097 * b // 4
    d = (4 * c + 3) // 1461
    e = c - 1461 * d // 4
    m = (5 * e + 2) // 153
    return 100 * b + d - 4800 + m // 10, m + 3 - 12 * (m // 10), e - (153 * m + 2) // 5 + 1


def valid_solar(y, m, d):
    return 1 <= m <= 12 and 1 <= d <= 31 and gregorian(day_number(y, m, d)) == (y, m, d)


# ---------------------------------------------------------------- slow changes of the orbit
def _berger(T):
    h = k = 0.0
    for a, r, p in BERGER:
        x = rad(r * (T + .5) + p)
        h += a * sin(x); k += a * cos(x)
    return h, k


_PAIRS = []
for _i, (_a, _r, _p) in enumerate(BERGER):
    for _b, _s, _q in BERGER[:_i]:
        if abs(_a * _b) > 1e-9:
            _w, _f = rad(_r - _s), rad(_p - _q)
            _PAIRS.append((2 * _a * _b / _w, _w, _w * .5 + _f, sin(_w * .5 + _f)))
_E0 = math.hypot(*_berger(0)) ** 2
_LIN = sum(a * a for a, _, _ in BERGER) - _E0


@functools.lru_cache(None)
def _node(i):
    """(h, k, integral of e^2 - e0^2, precession) at 5*i centuries after 2000."""
    T = 5.0 * i
    h, k = _berger(T)
    integral = _LIN * T + sum(c * (sin(w * T + f) - s0) for c, w, f, s0 in _PAIRS)
    x, g = T / 100, math.exp(-(T / 300) ** 2)
    p = PREC_CONST + PREC_RATE * T / 1000 + g * sum(c * x ** (n + 2) for n, c in enumerate(PREC_TAPER))
    for r, s, c in PREC_WAVES:
        p += s * sin(rad(r * T)) + c * cos(rad(r * T))
    return h, k, 1000 * integral, p


def _secular(T):
    i = floor(T / 5); u = T / 5 - i
    w = (-u * (u - 1) * (u - 2) / 6, (u + 1) * (u - 1) * (u - 2) / 2,
         -(u + 1) * u * (u - 2) / 2, (u + 1) * u * (u - 1) / 6)
    n = [_node(i + j) for j in (-1, 0, 1, 2)]
    h, k, integral, p = (sum(a * b[c] for a, b in zip(w, n)) for c in range(4))
    x, g = T / 100, math.exp(-(T / 300) ** 2)
    h += g * (SUN_H[0] + x * (SUN_H[1] + x * (SUN_H[2] + x * SUN_H[3])))
    k += g * (SUN_K[0] + x * (SUN_K[1] + x * (SUN_K[2] + x * SUN_K[3])))
    return h, k, integral, p, x, g


def _poly(c, T, x, integral, g):
    o = 0.0
    for a in reversed(c[4:]):
        o = o * x + a
    return c[0] + c[1] * T + c[2] * x * x + c[3] * integral + g * o * x * x


# ---------------------------------------------------------------- Sun and Moon
def sun_longitude(t):
    """Apparent longitude in degrees, t = days of uniform time from J2000."""
    T = t / 36525
    h, k, integral, p, x, g = _secular(T)
    fix = SUN_A[0] + SUN_A[1] * T + SUN_A[2] * integral + g * x * x * (
        SUN_A[3] + x * (SUN_A[4] + x * (SUN_A[5] + x * SUN_A[6])))
    mean = 280.466457 + 35999.3728565 * T
    e = math.hypot(h, k); m = rad((mean + fix) % 360) - math.atan2(h, k) + math.pi
    o = mean + p + fix + math.degrees(
        (2 * e - e ** 3 / 4) * sin(m) + 1.25 * e * e * sin(2 * m) + 13 / 12 * e ** 3 * sin(3 * m))
    D = 297.850192 + 445267.111403 * T - .0018819 * T * T
    A = 134.963396 + 477198.867505 * T + .0087414 * T * T
    for c, a in zip(SUN_MOON, (D, D - mean + 180, D + A, D - A)):
        o += c * sin(rad(a % 360))
    for r, s, c in SUN_WAVES:
        a = rad(r * T); o += s * sin(a) + c * cos(a)
    node = rad(((450160.398036 + T * (-6962890.5431 + T * (7.4722 + T * (.007702 - .00005939 * T)))) / 3600) % 360)
    L = rad((mean + p) % 360)
    return o + (-(17.2064 + .0174666 * T * g) * sin(node) + .2075 * sin(2 * node) - 1.3171 * sin(2 * L)
                - .2276 * sin(2 * (rad(D % 360) + L)) + .1476 * sin(m)) / 3600


def _moon_args(k):
    T = (5.09765 + MONTH * k) / 36525
    h, kk, integral, _, x, g = _secular(T)
    return T, h, kk, integral, x, g, 5.09765 + MONTH * k + _poly(MOON_P, T, x, integral, g)


_E1 = None


def new_moon(k):
    """Time of new moon k (k = 0 is January 2000), days of uniform time from J2000."""
    global _E1
    T, h, kk, integral, x, g, t = _moon_args(k)
    if _E1 is None:
        q = _secular(0.0); _E1 = math.hypot(q[0], q[1])
    E = math.hypot(h, kk) / _E1
    M = rad((100.466457 + 35999.3728565 * t / 36525) % 360) - math.atan2(h, kk)
    a = (385.81693528 * k + _poly(MOON_M, T, x, integral, g)) % 360
    A = rad(a)
    F = rad((390.67050284 * k + _poly(MOON_F, T, x, integral, g)) % 360)
    o = t
    am, bm = MOON_AM, MOON_BM
    o += (g * sum(c * x ** (n + 1) for n, c in enumerate(am[:6])) + am[6] * (E * E - 1) + am[7] * (E ** 4 - 1)) * sin(A)
    o += g * ((bm[0] + x * (bm[1] + x * (bm[2] + x * bm[3]))) * sin(M)
              + (bm[4] + x * (bm[5] + x * (bm[6] + x * bm[7]))) * cos(M))
    for i, j, l, c in MOON_MAIN:
        o += c * E ** abs(i) * sin(i * M + j * A + 2 * l * F)
    for j, r, s, c in MOON_WAVES:
        b = rad((j * a + r * k) % 360); o += s * sin(b) + c * cos(b)
    return o


def solar_term(j):
    """Time when the Sun reaches 30*j degrees (j = 0 is the March equinox of 2000)."""
    t = 79.3 + 30.436849 * j
    for _ in range(3):      # mean Sun first, so that slow drifts cannot add up to a wrong year
        _, _, integral, p, _, _ = _secular(t / 36525)
        t -= (280.466457 + 35999.3728565 * t / 36525 + p + SUN_A[2] * integral - 360 - 30 * j) / .98565
    for _ in range(12):
        d = (sun_longitude(t) - 30 * j + 180) % 360 - 180
        t -= d / .98565
        if abs(d) < 3e-7:
            return t
    raise ArithmeticError('solar term did not converge')


# ---------------------------------------------------------------- Earth's rotation
# First days after a leap second. Civil time is UTC since 1972, and TT-UTC was 42.184 s at its start (IERS).
_UTC_START, _UTC_KNOWN = day_number(1972, 1, 1), day_number(2027, 1, 1)
_LEAPS = [day_number(y, 1, 1) for y in (1973, 1974, 1975, 1976, 1977, 1978, 1979, 1980, 1988, 1990, 1991, 1996, 1999, 2006, 2009, 2017)]
_LEAPS = sorted(_LEAPS + [day_number(y, 7, 1) for y in (1972, 1981, 1982, 1983, 1985, 1992, 1993, 1994, 1997, 2012, 2015)])


def delta_t(t):
    """Seconds civil time is behind uniform time: measured for 1972..2026, otherwise the
    polynomial expressions of Espenak and Meeus (eclipse.gsfc.nasa.gov/SEcat5/deltatpoly.html)."""
    if _UTC_START <= t + .5 < _UTC_KNOWN:
        return 42.184 + bisect.bisect_right(_LEAPS, t + .5)
    y = 2000 + t / 365.2425
    u = y - 2000
    if y >= 2050:
        return -20 + 32 * ((y - 1820) / 100) ** 2 - (.5628 * (2150 - y) if y < 2150 else 0)
    if y >= 2005:
        return 62.92 + .32217 * u + .005589 * u * u
    if y >= 1961:
        u = y - 1975
        return 45.45 + u * (1.067 - u * (1 / 260 + u / 718))
    if y >= 1941:
        u = y - 1950
        return 29.07 + u * (.407 - u * (1 / 233 - u / 2547))
    if y >= 1920:
        u = y - 1920
        return 21.20 + u * (.84493 + u * (-.0761 + u * .0020936))
    u = y - 1900
    return -2.79 + u * (1.494119 + u * (-.0598939 + u * (.0061966 - u * .000197)))


def korean_day(t):
    """Korean civil day (UTC+9) that contains the instant t."""
    return floor(t + .875 - delta_t(t) / 86400)


moon_day = functools.lru_cache(200000)(lambda k: korean_day(new_moon(k)))
term_day = functools.lru_cache(200000)(lambda j: korean_day(solar_term(j)))

# Korean almanac months of 1903..1911 that start one day before the computed new moon
_ALMANAC = {-35136: -35137, -35047: -35048, -34752: -34753, -34574: -34575, -33777: -33778, -33482: -33483, -32980: -32981, -32153: -32154}


def _month_start(k):
    n = moon_day(k)
    return _ALMANAC.get(n, n)


def _last_moon(n):
    """Index of the last new moon on or before civil day n."""
    k = floor((n - 5) / MONTH)
    for _ in range(3):      # the far Moon runs late by many days
        k += floor((n - _moon_args(k)[6] + delta_t(n) / 86400) / MONTH)
    while _month_start(k) > n: k -= 1
    while _month_start(k + 1) <= n: k += 1
    return k


@functools.lru_cache(20000)
def _sui(y):
    """Months from the one holding winter solstice y-1 up to the one holding solstice y.
    y counts winter solstices, 2000 being the one in December 2000."""
    j = 12 * (y - 1 - 2000) + 9
    a, b = _last_moon(term_day(j)), _last_moon(term_day(j + 12))
    if b - a not in (12, 13):
        raise ArithmeticError('bad year %d' % y)
    terms = {term_day(j + i) for i in range(12)} if b - a == 13 else ()
    out, number, leap_used = [], 10, b - a == 12
    for k in range(a, b):
        s, e = _month_start(k), _month_start(k + 1)
        leap = not leap_used and not any(d in terms for d in range(s, e))
        if leap: leap_used = True
        else: number += 1
        m = (number - 1) % 12 + 1
        out.append((s, e, y - 1 if number <= 12 else y, m, leap))
    if not leap_used:
        raise ArithmeticError('no leap month in %d' % y)
    return tuple(out)


class Formula:
    """공식의 달력"""
    first, last = FIRST, LAST

    def lunar(self, y, m, d):
        """Gregorian date -> (lunar year, month, day, is leap)."""
        if not (valid_solar(y, m, d) and FIRST <= y <= LAST):
            raise ValueError('없는 날짜이거나 %d~%d년 밖이에요' % (FIRST, LAST))
        n = day_number(y, m, d)
        s = 2000 + round((n + delta_t(n) / 86400 - 170) / 365.2422)
        while _sui(s)[0][0] > n: s -= 1
        while _sui(s)[-1][1] <= n: s += 1
        for a, b, ly, lm, leap in _sui(s):
            if a <= n < b:
                return ly, lm, n - a + 1, leap

    def months(self, y):
        """Months of lunar year y: (number, is leap, first Gregorian date, length).
        Only months that start in the supported Gregorian years FIRST..LAST are listed."""
        # lunar year numbers run up to about 40 ahead of Gregorian ones in the far future
        out = [(m, leap, gregorian(a), b - a) for s in (y, y + 1)
               for a, b, ly, m, leap in _sui(s) if ly == y] if FIRST - 1 <= y <= LAST + 50 else []
        out = [x for x in out if FIRST <= x[2][0] <= LAST]
        if not out:
            raise ValueError('공식의 달력은 양력 %d~%d년만 계산해요' % (FIRST, LAST))
        return out

    def solar(self, y, m, d, leap=False):
        for mm, lp, g, length in self.months(y):
            if (mm, lp) == (m, leap) and 1 <= d <= length:
                g = gregorian(day_number(*g) + d - 1)
                if self.last is None or g[0] <= self.last: return g
        raise ValueError('그런 음력 날짜가 없어요 (그해에 없는 윤달이나 30일이거나, 계산 범위 밖이에요)')

    def matches(self, lm, ld, sm, sd, start=2000, end=10000, leap=False):
        """Gregorian years start..end in which lunar lm/ld falls on sm/sd."""
        out = []
        for y in range(max(start, FIRST), min(end, LAST) + 1):
            if not valid_solar(y, sm, sd): continue
            n = day_number(y, sm, sd)
            q = 0.0     # quick tests first; delta_t needs uniform time, and n is a civil day
            for _ in range(3): q = delta_t(n + q) / 86400
            t = n - .875 + q
            k = floor((t - ld - 4.6) / MONTH)
            for _ in range(2): k += floor((t - ld + 1.5 - _moon_args(k)[6]) / MONTH + .5)
            if abs(t - ld + 1.5 - _moon_args(k)[6]) > 1.9: continue
            if abs((sun_longitude(t) - 30 * (lm - 2) + 180) % 360 - 180) > 70: continue
            r = self.lunar(y, sm, sd)
            if r[1:] == (lm, ld, leap): out.append(y)
        return out


# ---------------------------------------------------------------- 지피티력
# 103,894 months of the cycle: one bit for the length (1 = 30 days), one for leap months.
CYCLE_DAYS, CYCLE_YEARS, CYCLE_START = 21 * 146097, 8400, -24
CYCLE_BITS = (
    'c-rk+zi*pKdKL*5EZI0$q+w$nEJaSWGLUW9IDjN@gQY|YCc!HL30PC2iiK?8wo<)D8p)Ia6K*!5Zux1cAcDw+Wn6iM)LD>(h(320'
    'U@dsN`vda+n4jM_Go<V!)fIwi{+MrO-uHdp=XqxSVfQbGo#xbK`RHKf&E412-P-&~If^dtcboG!%cVi95nYy}TIr;9@oMkgWWU_l'
    'y*TVVnf&lz?#V)9_j0CNn>$%JuWt`q{pm*K{BURU#mb=bWcpF%sJHk2?)6N!K0ho+2j$A?(}i!<i1pI2b#b`&9-bVvm*5A#?LL_6'
    '7vVGdLGgTJ`vyjD)Jg*waqpzlpMG39#}Pl=KZU7Pjt<JTxxvB_PVE>*kD8^AI5k{Lbg+a!=zcl(x(H96#kKs)*Bd)9-!HoGgPr5r'
    '4{z?mld9+NgUMh11J?qhcVI2kZ*gizJs7c9`nZf!n_h+2OT!LL?V8rog&#cl`suSqyZi-=4r{6Z@Mqc$Sm2Z2eDm|eC)17UdB0Pi'
    '8qU0}!+g(s<?7jBVRQLkalSlai{|?QUYDylU);*0HjIu7gdO;}dpX-(gAtG0dmNn70Do}*bOXQ8@6_gT2eu(Ny-qdim)9|xPhh9c'
    '#EA7d*h+XE^%ok;rKhl!tFzr6Eb#b%gVQWsb(+(UAIv?)FAO?sQ}BcO_MdUY+7yiVV&&(%Fyit&gns{W=2WhQM})0xuUtjF#VY(@'
    '@BQQl$eYp-gY{tUI}8racgSm@#a@-wT5!bZTCAl9Y0)ooqP6#ikxsPP)8?Yw9hh24B-+OIUop{O^fIjFkDO>%5S+)er@R(Sv?3=O'
    '?@r?dB^peP*8;n9Q#^<H?!t)6lxQoMH`U4oCmKc;MyIvV)SxgR(ReNE5v49A8n1<m=KkA_MI0S}@C*_ScLNLKhhP8h7uW$vwBv(L'
    '?I9)_j1FmBIotUDBhHsbJSb5#>r<F$lzkYSMHu}HE(|C&9vu^ng43wr5AF^zIKv7i7bF^#nkbAOMicj5jR=Kt!f6ci{fZOq3mS0~'
    'gVUdhsxV@6QY0Ft!u$y*8mBJ&KqOkE6OGowumOn%X&kL#qO~c}q8dCIM*K%iw8{mhF0X}xb2iwKiN+&d(^|@yXkC?PRFVuElQ81i'
    '(iQIx1qVjQ5r2ol!TG{kUf^0dIP3e@3>zYKBLN##NL@^{y<Z{GsK^O6PB0UpFt`l=ig|-Y4r}=%!Ul{EBl237OBDLz5wE2Mqc3uz'
    ';ad8z7EH8<!<jQG3@XECo46Z2Sm4F0AKu@&ID}ohg6RNkd`Cr&g;9K4{~q@K5DTN+Xw!VDBpdq}O$g3evs~TB1%8de;n6wK5Yy+W'
    '$lpMs5d!}dT~|&wzQ0k4R^vpY5hE-$C=5>H8HNo^G#YUrFnys~Ic7}9;K1mQm*)hg<A_I1nP`_f(dGwY#Q7V-^!-cRS{RWMZ9$~2'
    'z;qaqAdrLesB+%qL=&m2`;)-*<q}}JTnhx}9Rvqb_mC6q35~A%({T@QQLcp&ZRwrapAgdt1-P3GvE#j;gu-Y`*cdD{suz7O!{0%F'
    '!qMlcKVhQbh^_ivk!TU8Ze;YQ8%{KU5bjSuLU4*)7*K|9Avn7*IxMh-{pk+&r?Y+w`qSZ`B&K&?PyZ+GJ*V*^&iCJCe<B2aXcWfR'
    '5F8ktPz?K1i{}f4LH&seV{PhMVtPwrx+wB;l}im0O%(Yu1!w813#ltHU8JtW^g#=PWnnt^rvpY{iRrpOA*L@4yOd}f92}9l64P5f'
    '-Jgg&92xydmfEsPT}-s5Tni=|V){aL*TD3az;sG9ER6H!wk8kl6$Kj-(_w1dO^7@|f9e2L5wLOp6p7IBfk-s!t&ffVgw*Q!8za$X'
    'MWPu*sJ;i7E{G72hdG!#CKr_94APNZEVcQ;Gb9hNYe=o0zrXWevM|cCumd<XO5+ITTfW#3{RtMh+5Qn0RE%EI0<k~Mi_|??IA%;o'
    'YGq-14WlXhQ$(e9xU-J054b}E3KXfxfsRmcs+774(}7xHq6tht!x0Tkj|QA*RB9U2vB(9cpDaWobtR?~wUU_5h4I0_bVUVMC8i?^'
    'nAECBscT?*cTHmY^$e%(q{8$T5}_m6p9s?xYzRz8jBLvOgdGn??9DT5018lH^mTuN5wCG~s6R0sF%oTGCR$VVr)S6Q=Uf;Ui0LYI'
    'yI&%vLw{=Zrmib*nLKc!wYT5gu`t~#jFW#muRk9~+$DB^JPcs;YRe!GIA4Y7m|U{d>Wt|aP3nFIrc)X>OiafG);Tyxtu&@%>dHjp'
    ')Lk(#UGiStp9s@o{x3P2NzFm2d&s56!P&DhUBCvUZrQ+e(VqmSzr<4G)V&djrZN58=ubz8z_#YN5wKCwngcMsO{q)NN@F@xD=G}t'
    'pCEN>_h5GjHdu4qyjVIkGzW8dTuTRG12o6CJUVHP_jiQm*!%-)jvAzH4KSU_17iAM@mnr6h3Oa^Ss0HA)7w-SP@4kN*GdMamuyUj'
    '5sQKfT9~dhN6p4`3QpI;bQs;x99U{GOkas(`Y?{^gAS*z#&kn-v``grsoe_G7d56gVRWg;SaT4je`HLD!ob~8ngcOi$z{|WB$tO+'
    '7+P~EOqVL=vCtd?f$4ki?_9Iypb?)=M>t}nQdemX81e6ae1mfNCGzxtMocf=P+`oY=GZ>r`SzZ(<{*i=T9c)Aq)P2jYYyV+mo}!0'
    'F2R_7Ib&n`IgThW9p!R&z|qv0-jkR<P?+8hVLBvNbMo4W=~NgR)0wBoF&#!kOh3^)y)@u1@svsp3In65<TCQ~!!V}5kfrvD<?<R}'
    'Ix8}X=?oiMVglO$jHK6y=~6BW6$6+Kh0((XoW%4<lp10>1_#7AV0!HbqEDLnPu*at0kxuV7cUG<-=tE5)IHYT3(_a$y*Mykl-eL('
    'YDH0M=)F)XNbf~-iSG<dZ^kga&s_rK@~ly6CZ-o<hi3X@`$#6HKZ4+_ytC-j(|N68>ISB_-IzXvxj(LHdH<N`6Z3S{CA3`TQbV3z'
    'j$?X9V>%Va&T);MDNfyA4rS`r?!7j;gh<^d)1okd`M;k7`m{!+c0)eWi={r&5$5S4b=R4vi_|sgQ(u;v!Thn*6sBWv1oM}rwl*(('
    'Bn%F82^-V<3kghb8a!Q;8l|qHPt7=en&MKEIB1lb;^~z$ki`4WQd=QO%$SbOl*II>jOpvqHDNm9;2L8(m71VWL`S|d=##+o1%>Id'
    ')D#{02_@!6xJxXP7{4q^3lt=A5eXUc^g)-He~;w-Tgm*-K;9!EgKz^bZofxDCTzo5qtwcj&*vM@Z}zD$r1v7|lb{?h`eWt2Fs56Q'
    '_#MwTNS}(9_ad3UlEeTT>jt+4OxMicEr~_y3LI?ImilI?2}!)d^y!Qwv9=AnN@8l}|Lf$n>Afr{NzB3N8T5&Q6J!2;j^>4s#JlWe'
    's1b=ip(JK!>e;4nbJ%-fH>b7!hsO`F)R6h3_j1a%VM~f^LCDI?mZ9OI_aaK|*^zW}Y)K3|@OzfT>&oV2H%FKPjOk{n?Mup`+#D$*'
    'g`2~{xq{S1n^QaVveZmT{6H0k;pS+{AtkZEm7tr`W;ds1h-?VXPGeuwC+ZRvMV}mQ&Y4+i=;rjNHKq&O&^m2EIs%k~F`eC<P7Nfn'
    '64~hHEUVOgKJ2(eHWvm&b7Sx0zOXr;{N~3u5Bn%uu?;FoOn&+?He7ado{RY!GSZ??8$0Vb;#x_h=WAhePDz_n7^fT@6s<e9LoY=('
    '(kI1j4f=$}DR6OJYSQMEY<b=k*@&#yE{A^AC^hBKi&CQzZxjv!!6_T1W*Vn0Wt>X-BulMpo;K8JbVZ-2)Q(?CI&xKBKd{^!heHpG'
    '<-$N@y}5rbP85hfQK?N=VLD`-^5{@%4}Y(O=~t&sS!$QgQiBC8Hun27qSUsfLobk(Mr7@yj;=Q56UJ$M%Ay>Lnm!>8_Gfgdu|uy*'
    '?FicTsYN-qhY90!PSdBa#9^2$H4F|NR~b0CYLpruU2*DOqcD{?XqVbcJ`7_whffqbO<8Jq7<Ny&IjhyP!J^S6<Y5@^PDgZ!Z`-oe'
    'K$uR-!?521iJ`pd<8-7j?I>Z&j*SS;RLrr7ABHtc0ta7<`5K2|Yg0m)%4D)i?Q)ufqv;c~Wuw&aFif)h274+bBjbl*7UeLFQ#=d<'
    '*}G^^4i<V}a&SnPT9o6+DNGMrnsU%#*rGB{iQRMRDjBKID3IOvD4K>ab(NZ1n9jUyDq)HwhRw!vA~9ST(ZT8i=>bJ?87U~on|mZo'
    'WvK~vZ;=>TYLrZ?mf0xJooU21?gS)E+Xm%$Nu*$C3ez1!n0B-<J#YzAq8w(a8Nzf!3sZ@M%<c`!VR=9vVJb-sbqN-x!?-Y&9uTto'
    'nAy0LG#ewP9F_;9NDQ+3&4U%x3({<qouDH~OoH841c?zi2y^erQv1tcS5c1FE)s*n)Sw))6A+1^`C@uL7bIq2`1*!0{fRq)rW~r&'
    '6y=C}Kn96XltT+sCNbX`?B4SAlV`OUoP@7mF;cg3+|wQqQ4aKgFtWhzW0wLfU%#t;eMTz26tJMqYVq_J7K?IV0ZR=EV>NbGi^w|N'
    'T{hS~F-#^giV;WEi~i`dS|5qQBeeAw<ym6)>a4b;Js{6n?LZ@|AYGc>$4JbiO=8TmT1mQqa+qGY>#VkoT|yqAeV7%<YLJ*I<pFh2'
    'NYm~R@F0o#Z?YMnOOy>96u3<|h}R<M5(A&r)&=FjQd?dUo!}LTIYQQ-4&=26?S+@Q6BPMmquu$ZE|VDHg)_3sHci(IbSD@Z_is$!'
    '<k0p_Ouc|4#(V#!IbFq0;P%3mZ_+dF-%N{6V3L^28QV9Z`!~WjfdpE<_cU?7X_eZSbN#p%E_{==ywP*0k@W~V!M&4da!-%tvD1=p'
    '*ZIy0;EFzW!r(M^`8>8PI{_Pt;#!2+36j1E_riMo*hwO**$Fn|zKLSQ=CPA#(+Lt2w<v{g@+Rq<p!mFscLJA1xg@U=7#5{M)+;{W'
    'WW9j%jaih2m@|D75T61EdGy$^Q%6~p>*6XwMTMJoKp-pc!1DYPE)4dMWhbyK%1+(5N?=%&)Cq<oEK0luQxw<3Al&v<0vge{9`=ZC'
    '?HIRUL?;+1MqFVzJ7Xa0OrvUc0urAr&AAgC$`jK^s_|>_$sF6VC?&@><!pW4=GdDaj;(x?BPC}cIKZ)^HOgm_vx*V(Rf3+r9tOdw'
    '0#>if^gN4q0&4t+KvXV8C*Y$RyAzxfvMO7Tkk#r0m#$8*Ivd#>TU-y5a@OM5gYstE;@J01jvXzFHXS87w)9N~t)9iPhlZS`1iF8k'
    ';MlKXa<&PbK=~$;V@o-USlwgNB{_D7oFnGgv;&f3lK=u7yr)h@Z&W8(o*O*VouH@1r{$n~IQF}-IX2(KTzO~8S&L(92i@k_yM}|_'
    '(w%_AeNGPgOxNbvP6u6c>{`M>AE-`{<k)=|$G#@qmN!R)+j3KRi+4LO*g-$8o3`FJgFkU6D5HZeg5&H2Y-|#;ibL?4a4#@Dcjes~'
    'nVxJET6bq6&9N7?t*37<E(oJgyDd#gRNNf9Xt*sdjvaSfR)pJPT)h3sc3WiQC)RE>e$@%+KIA^TEhuMC*c<672OT)}svuo>cjgjA'
    '1P4dnH_;qh+&4MjSXAkGtlbv2!kA-sqy(gJTW*VN(?%zt`;aefq7tc2AR2$&a$BtXkfovHJ|rZ6*>YRD2FGqx{cekKHaQiOfF{Sr'
    'tH*+4zjH`H2#5fiqy#iNK@T*6dEZ2yO-i?A^MF)FB!~)KJ>C^=OT;RJZY4Gnoj_g#Q0aMj-<E(SK~y+BJ8M%{WqGwrOF%KAPEWoD'
    'pxhQq0+!SPPs2EyRO#6;CE&hswQJwL2GFR)u6BK?JHhoh5)cbRHGWA{DBRs99q@GA5)eo1!HB98;CyLn$_#Ab>8!r4`_0eylms-W'
    '4`0{CR`EzlK;r^1cP>Fxgan+ij*K)>5fV^SA8gI01Qh8R_px`ikFCwXNhtw)Bms}K1T@V+-S}a|GF}lY<LNYjEZ$t87d?D&NiQn+'
    'qCqdj_bU2(2l{(u{XKfo|J%TS8`vE9U}7RWF)@*XzYP3MY{6d+{_^5q`~d$$|Kb~I@uqqsV|*}C(7)jE3i<<jBX2$^D?Z4IH>???'
    'CiK+kje_~0yz!v4_@?}T{$tKS{bkGt$tUOH585){$Qx5i$2NsN@GjNd6g4HeRQ2cF{fz5D=6Gpylk@Qhd6$}aP{Fl!=k8}iyN^G!'
    ')}D<&$hp+45j^)&;}5bnC1dPXV)w0lO6-1oscCOUyEfVSAT{>x;~QDurX-3i<63Ikm(k(fFN~eh=}@9so1BeTb1t^jw7L5^Up1#p'
    '*vQ3a;N5-aCVMm5nfnRY*or;Kn`ntJrzT<#%8ret=}?$c!QC%}ur%#jsv580TWX@3y<zqOj1x~1ON}R50!ve7m=myJRdYVH`{_@^'
    '(k;g(r$=IGZX}j^t2ys`P;O!bZ1}@G5=-5^S%#zF1MSS%)$DDA&fU+sc0cPwGV6nQf3m7MQDoT(2W)&o%e)nq+STj|^CwnwK7^&2'
    'P=5+%bbb^&@MCFVEOt-`^=2nKNQbagLGkD!D};7Gk<sxmCwj9pqsPb6@d)siFQ2U4cUALeV5!B7(yl}cR&zL`<C*8i6IYni-Y{p!'
    '=}*pT4i{MvOH)BCEyUKI8tXx$u{7h#=mfyTci&mfiQYWAn#X5G-rc`F0nUttrFmbNRa^7!e&&-2aO!qSs}S1#oJ-E8<Gnc(dXSeH'
    'c^_mKS-}BuUeHbjt2x-8K7$!~&4ffXr(6WsTg~YS--8Oq&oe&d?vx+SP0o!3ZTUtf&W!RdJaO)R*5_Jy32^4q=t5y^UYbzYpH6_s'
    'V@Bzq$_%#5Y{*P-R&yq3CS*fcnhNcHV(tE=j@*4e0ggjlIzEG32()t{W;7bKKhYY@`*=ylMS#a+M!8Ye;CKYsX-;KB)tmtBTUdiz'
    'f!$AR^7uL@;hXpga2#L~_E^?uCL|t|8k>S;Tm(4h3$xdpx+MWlU}?OXouK`h(rY9$vij5iC1~Hm=r4q<!F13}*ot9k#s%7G9|0b1'
    '4dy=I8q9=>ENo5{{+F!5tx%DTG!v|R%7s+sXIg_9-|jolb5dr@%(=`dXUhy?X)0t5CJ1oYoXSspk~NqQNv{L}&V4dykEb%7DV~`K'
    'X}o+0OVh6156an8oa?27a<&k%27}e?b-&ZzJ`&%3zbzUBm~>EjCEV|=Si{N%HC`dK``KHixOb`Ex(~})=h~eB<AsgFSSN|2Q@ju='
    'vTTU_hkJA0(MQ~erd~N4JbQ40w)1S<+pw||A-^n6!4l+ue8(o|QrMZ>?f#bWbEovmj?#GPu^%)Vw7n^wod_LS#{IIC*Zt0o!;CC+'
    '2$~6g^1l^&P(F11BNeRXY^cbBXXB$)hS#x4P2A@Chea3D@!ijjMSz_RD+t>8(Djc@(6Mm>jI%c<tigO}_s7?G<NIZamYFzBDU5TH'
    'Xx06A=Q){BH77iSe4OWwbZk;SIqNr4vY`to!Lx^3NUtFI57LFve%b9*hSjhNz7)@e{IYZ$_r2BZJV{K&t9g9s<-Hf+^bE%DBVNDE'
    'dG?V0biXV&vYNdqo)2lfjJKK#vEJ+j?L-$(@Z7}i2fKLKFWYjYco?+D1DNcs0VX^4fpPZsep%tx8ZQ@;URjs)8t)`A=L2mo`A?fu'
    '^7>_AcOjU0x!_^>)+o^Sp5vu`<lig3Zh4t2@2lp#kE|uCIp_1stg|dHUGQF|OWm5RrGw`#Ub^7j({RHo_%vQ_9F3PA|A413j{lk-'
    'X$fcJ;F=rd)H?l*^w@ME?0!4F!g!H656#9S|G{bw^U_?%sZCUK#z%nt2RsEIXnTdPQ+nlnHipwgavs;FgRJoXl`eQwJRdqNPw0_s'
    '{Ny8VL^N%#EN@IJ<>HZP^MiN^rOf@!n!^+v4-JoPniYvD1{ahGE~qfhg3_)9W#Yr+TnoyNv!Ik~LFxD~S=WMct_8&(sz_LTCgBB{'
    '4;{U=g=DV$4?w?KE&')
# Years 2000 + 8400*q + PHASES[r] in which lunar 3/18 falls on April 5 (the example pair)
PHASES = (
    6024, 6081, 6396, 6453, 6472, 6491, 6673, 6692, 6749, 6768, 6825, 6844, 6863, 6882, 6931, 6977, 6996,
    7045, 7064, 7083, 7197, 7216, 7235, 7254, 7273, 7292, 7303, 7349, 7368, 7379, 7398, 7417, 7436, 7455,
    7474, 7493, 7523, 7569, 7588, 7664, 7740, 7751, 7770, 7808, 7827, 7846, 7865, 7884, 7941, 7960, 8017,
    8044, 8063, 8090, 8109, 8174)


@functools.lru_cache(None)
def _cycle():
    import base64, zlib
    raw = zlib.decompress(base64.b85decode(CYCLE_BITS)); size = len(raw) // 2
    length, leap = (int.from_bytes(raw[i * size:(i + 1) * size], 'big') for i in (0, 1))
    n = 103894
    length, leap = format(length, '0%db' % n), format(leap, '0%db' % n)
    start, info, day, number = [], [], CYCLE_START, 10
    for a, b in zip(length, leap):
        number += b == '0'
        start.append(day)
        info.append((1999 + (number - 1) // 12, (number - 1) % 12 + 1, b == '1'))
        day += 29 + (a == '1')
    assert day - CYCLE_START == CYCLE_DAYS and number == 10 + 12 * CYCLE_YEARS
    return start, info


class Cycle:
    """지피티력: repeats every 8,400 years in both directions, so any year works, however large.
    It was made from the real Moon of 2000..9999; before 2000 it is only the rule run backwards."""
    first = last = None

    def _month(self, n):
        start, info = _cycle()
        q, r = divmod(n - CYCLE_START, CYCLE_DAYS)
        i = bisect.bisect_right(start, r + CYCLE_START) - 1
        return q, i, r + CYCLE_START - start[i] + 1, info[i]

    def lunar(self, y, m, d):
        if not valid_solar(y, m, d):
            raise ValueError('없는 날짜예요')
        q, _, day, (ly, lm, leap) = self._month(day_number(y, m, d))
        return ly + CYCLE_YEARS * q, lm, day, leap

    def months(self, y):
        start, info = _cycle(); q = (y - 2000) // CYCLE_YEARS; base = y - CYCLE_YEARS * q; out = []
        n = day_number(base, 1, 1)
        i = self._month(n)[1] - 2
        for i in range(max(i, 0), i + 18):
            w, j = divmod(i, len(start)); ly, m, leap = info[j]
            if ly + CYCLE_YEARS * w == base:
                a = start[j] + CYCLE_DAYS * w
                b = start[j + 1] + CYCLE_DAYS * w if j + 1 < len(start) else CYCLE_START + CYCLE_DAYS * (w + 1)
                out.append((m, leap, gregorian(a + CYCLE_DAYS * q), b - a))
        return out

    solar = Formula.solar

    def phases(self, lm, ld, sm, sd, leap=False):
        return [y for y in range(2000, 10400) if valid_solar(y, sm, sd)
                and self.lunar(y, sm, sd)[1:] == (lm, ld, leap)]

    def matches(self, lm, ld, sm, sd, start=2000, end=10000, leap=False):
        p = self.phases(lm, ld, sm, sd, leap)
        return [y + CYCLE_YEARS * q for q in range((start - 2000) // CYCLE_YEARS, (end - 2000) // CYCLE_YEARS + 1)
                for y in p if start <= y + CYCLE_YEARS * q <= end]

    def nth(self, n, lm=3, ld=18, sm=4, sd=5, leap=False):
        """Year of the n-th match from 2000 on, without searching year by year. leap=True counts leap months only."""
        if n < 1: raise ValueError('몇 번째인지는 1부터 넣어 주세요')
        p = [2000 + x for x in PHASES] if (lm, ld, sm, sd, bool(leap)) == (3, 18, 4, 5, False) else self.phases(lm, ld, sm, sd, bool(leap))
        if not p: raise ValueError('지피티력에서는 이 두 날짜가 한 번도 겹치지 않아요')
        q, r = divmod(n - 1, len(p))
        return p[r] + CYCLE_YEARS * q


WEEKDAYS = '토일월화수목금'      # 2000-01-01 was a Saturday


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    s = a.add_subparsers(dest='cmd', required=True)
    c = s.add_parser('today', help='Gregorian date -> lunar date'); c.add_argument('date', help='YYYY-MM-DD')
    c = s.add_parser('solar', help='lunar date -> Gregorian date')
    for n in 'ymd': c.add_argument(n, type=int)
    c.add_argument('--leap', action='store_true')
    c = s.add_parser('year', help='months of a lunar year'); c.add_argument('y', type=int)
    c = s.add_parser('match', help='years in which a lunar and a Gregorian date coincide')
    for n in ('lm', 'ld', 'sm', 'sd'): c.add_argument(n, type=int)
    c.add_argument('--start', type=int, default=2000); c.add_argument('--to', type=int, default=10000)
    c.add_argument('--leap', action='store_true')
    for p in s.choices.values(): p.add_argument('--cycle', action='store_true', help='use 지피티력')
    c = s.add_parser('nth', help='지피티력: year of the n-th match'); c.add_argument('n', type=int)
    c.add_argument('pair', type=int, nargs='*', default=[3, 18, 4, 5]); c.add_argument('--leap', action='store_true')
    argv = list(sys.argv[1:] if argv is None else argv)
    bce = [x for x in argv if re.fullmatch(r'-\d+-\d+-\d+', x)]      # a date before year 0 is not an option
    if bce and '--' not in argv: argv = [x for x in argv if x not in bce] + ['--'] + bce
    o = a.parse_args(argv)
    if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
    cal = Cycle() if o.cmd == 'nth' or o.cycle else Formula()
    name = cal.__class__.__doc__.split(':')[0].strip()
    show = lambda y, m, d: '%d-%02d-%02d (%s)' % (y, m, d, WEEKDAYS[day_number(y, m, d) % 7])
    def note(y):
        if o.cmd == 'nth': return
        if o.cycle:
            if y < 2000: print('  (2000년 전은 규칙을 거꾸로 이은 값이라 실제 음력과 달라요)')
            if y >= 10000: print('  (10000년부터는 실제 달과 거의 안 맞아요. 반복하는 규칙이에요)')
        elif y > TRUSTED: print('  (%d년 뒤는 이론끼리 크게 달라요. 공식이 이어 가는 달력이에요)' % TRUSTED)
        elif y > 17189: print('  (비교할 NASA 자료가 17189년에서 끝나요. 공식이 이어 가는 달력이에요)')
        elif y >= 3000: print('  (지구가 얼마나 느려질지 몰라서 실제와 하루 이상 다를 수 있어요)')
    def check_pair(lm, ld, sm, sd):
        if not (1 <= lm <= 12 and 1 <= ld <= 30 and valid_solar(2000, sm, sd)):
            raise ValueError('음력은 1~12월 1~30일, 양력은 실제로 있는 날짜를 넣어 주세요')
    try:
        if o.cmd == 'today':
            if not re.fullmatch(r'-?\d+-\d{1,2}-\d{1,2}', o.date): raise ValueError('날짜는 2027-02-07처럼 넣어 주세요')
            y, m, d = map(int, o.date.rsplit('-', 2)); r = cal.lunar(y, m, d)
            print('[%s] 양력 %s = 음력 %d년 %s%d월 %d일' % (name, show(y, m, d), r[0], '윤' * r[3], r[1], r[2])); note(y)
        elif o.cmd == 'solar':
            print('[%s] 음력 %d년 %s%d월 %d일 = 양력 %s' % (name, o.y, '윤' * o.leap, o.m, o.d, show(*cal.solar(o.y, o.m, o.d, o.leap)))); note(o.y)
        elif o.cmd == 'year':
            months = cal.months(o.y); print('[%s] 음력 %d년' % (name, o.y))
            for m, leap, g, n in months: print('  %s%d월  %s  %d일' % ('윤' * leap, m, show(*g), n))
            note(o.y)
        elif o.cmd == 'match':
            check_pair(o.lm, o.ld, o.sm, o.sd)
            if not o.cycle and (o.start < FIRST or o.to > LAST):
                print('  (공식의 달력은 %d~%d년이라 그 안에서만 찾았어요)' % (FIRST, LAST)); o.to = min(o.to, LAST)
            r = cal.matches(o.lm, o.ld, o.sm, o.sd, o.start, o.to, o.leap)
            print('[%s] %d번: %s' % (name, len(r), ', '.join(map(str, r)))); note(o.start if o.cycle else o.to)
        else:
            if len(o.pair) != 4: raise ValueError('두 날짜는 숫자 네 개로 넣어 주세요')
            check_pair(*o.pair)
            print('[%s] %d번째: %d년' % (name, o.n, cal.nth(o.n, *o.pair, leap=o.leap)))
    except (ValueError, ArithmeticError) as e:
        a.exit(2, 'error: %s\n' % e)


if __name__ == '__main__':
    main()
