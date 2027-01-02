# A Korean lunisolar calendar for 610,000 years

**지피티력 연구소** (GPT Calendar Lab)

[한국어](README.md)

One Python file, nothing to install, two calendars.

| Calendar | What it is | Range |
|---|---|---|
| **공식의 달력** (the formula calendar) | Computes the Moon and Sun with a formula fitted to NASA JPL's ephemeris DE441. | years 1900 to 612,404 |
| **지피티력** (the GPT cycle) | A rule that repeats every 8,400 years. **It is not the real Moon.** | any year, past or future |

## Use

Python 3.9 or later.

```
python3 korean_lunar_far.py today 2027-02-07          # Gregorian to lunar
python3 korean_lunar_far.py solar 2027 1 1            # lunar to Gregorian (--leap for a leap month)
python3 korean_lunar_far.py year 2033                 # all months of a lunar year
python3 korean_lunar_far.py match 3 18 4 5 --to 10000 # years in which two dates coincide
python3 korean_lunar_far.py nth 57                    # 지피티력: the 57th such year
python3 korean_lunar_far.py nth 1 6 1 7 25 --leap     # 지피티력: first year with leap 6/1 on July 25
```

Add `--cycle` to the first four to use 지피티력. Output is in Korean: 양력 is the Gregorian date, 음력 the lunar date, 윤 a leap month.

### Calendar app

[app/index.html](app/index.html) is a calendar page built on the same formula, in Korean. Download it and open it in a browser. Tap the big moon seven times to show 지피티력.

## Accuracy

**1900 to 2050:** all 55,122 days agree with a published Korean lunar table. Eight months of 1903 to 1911 come out one day off in the computation, so their table values are built in. Korean almanacs of the time seem to have followed the Chinese ones for the first day of a month, according to [this paper](https://koreascience.kr/article/JAKO201706163145174.pdf), which lists exactly the same eight dates. Everything else agrees by computation alone.

**Two months between 2051 and 2100 may be one day off.** Their new moons fall right next to midnight in Korea, so the day depends on the correction for Earth's rotation (Delta T). Lunar 2096-12-01 is January 13, 2097 in this program, but January 14 if Delta T is then below about 190 s. Our expression gives 196 s, while [Espenak's newer prediction](https://eclipsewise.com/help/deltat.html) is 127 s for 2100, so the 14th is more likely. The paper above also puts this new moon at 00:00:08 on January 14 and says it is too close to midnight to settle. Lunar 2074-07-01 is given as August 22, but is August 23 if Delta T is below about 95 s.

**2000 to 17,179:** we applied the Korean rules to DE441's Moon and Sun to get a reference calendar, then compared day by day. The figures are the percentage of days with the same lunar month, day and leap status. The formula was fitted to this same DE441, so 99.997% means that it follows the data closely, not that the far future will really be so. 지피티력 does not compute the Moon; it is a repeating rule.

| Years | Formula | 지피티력 (repeating rule) | Rust astronomical¹ | ICU² | ICU4X³ |
|---|---|---|---|---|---|
| 2000-2099 | 100.000 | 100.000 | 100.000 | 99.671 | 100.000 |
| 2100-2999 | 100.000 | 99.918 | 100.000 | 96.493 | 65.346 |
| 3000-4999 | 99.996 | 98.950 | 99.923 | 83.794 | 60.210 |
| 5000-7999 | 99.995 | 95.838 | 99.136 | 44.396 | 30.137 |
| 8000-9999 | 100.000 | 90.527 | 96.877 | 6.588 | 2.156 |
| 10,000-12,999 | 100.000 | 0.165 | 89.123 | 0.132 | 0.000 |
| 13,000-17,179 | 99.996 | 0.000 | 68.086 | 0.000 | 0.000 |
| **All** | **99.997** | 50.520 | 88.470 | 27.086 | 18.706 |

¹ The astronomical functions of `calendrical_calculations` 0.2.4. ² The `dangi` calendar of ICU 78.3, as built into Node.js. ³ The Korean calendar that `icu_calendar` 2.4.0 uses by default.

Three things to know when reading this table:

- **The reference is ours.** NASA publishes no lunar calendar.
- **Every column is judged with our correction for Earth's rotation (Delta T).** That hurts programs which use another one. Against a reference that ignores Delta T (0 s), the overall figures are 35.703% for ICU, 32.256% for ICU4X, 21.322% for the Rust astronomical functions and 20.774% for 지피티력.
- **Others are more precise near the present.** Against DE441 our new moons are off by 3.0 s RMS (17.2 s at most) and our major solar terms by 14.0 s RMS (89.0 s at most), over every one of them from 1900 to 17,179. So a new moon right next to midnight can come out a day off. [Yuk Tung Liu's computation](https://ytliu0.github.io/ChineseCalendar/computation.html) states better than 0.2 s for 1800 to 2200.

## Limits, and why

**With the theories we chose, the formula calendar ends in 612,404. Other theories move that year, so read it as "around 610,000".** The reason is that the first month of 31 days comes in January 612,405.

A lunisolar calendar assumes that every month has 29 or 30 days. But Earth's orbit very slowly becomes more stretched and rounder again, and when it is stretched, the time from new moon to new moon varies more.

| Year | Orbit's eccentricity | Longest month around then |
|---|---|---|
| 2020 | 0.0167 | 29.824 days |
| 300,000 | 0.0218 | 29.868 days |
| 600,000 | 0.0354 | 29.950 days |
| 612,405 | 0.0451 | **30.013 days** |

The time between two new moons first exceeds 30 days in 608,833, and the month that starts on January 16, 612,405 is the first that has 31 calendar days because of it. The computation has not failed there. Months of 29 and 30 days can simply no longer follow the Moon. We walked every month before it, and no year has a gap, an overlap or a broken leap-month rule.

Other theories put the first month of 31 days elsewhere. With the newer eccentricity of La2004 (Laskar et al. 2004) it comes in 606,817, and changing Delta T by 20% makes it 610,690 or 612,754.

Still, **a calendar that does not break is not a prediction.** This is how uncertain it gets:

- **Earth's rotation:** nobody knows exactly how it will slow down. Changing the correction by 10% moves about 2% of the days in 3000 to 4999 and about 21% in 8000 to 9999. At 300,000 the correction itself is 3,293 days, so a small error changes the season.
- **After 17,190:** DE441 ends, so there is nothing to compare with. From there on it is the formula's own calendar.
- **After 200,000:** the precession model we follow (Vondrák et al.) was made for ±200,000 years from now. Beyond that our expression is stretched past its range, and theories disagree widely: by 7.0 degrees at year 202,000, 19.6 at 300,000, 93.6 at 400,000 and 280.3 at 600,000. One degree is about one day. The program prints a notice past 3,000, 17,189 and 200,000.

In far years the lunar year number drifts from the Gregorian one. We number lunar years by counting winter solstices, and as days get longer, a Gregorian year becomes longer than a year of seasons. April 5 of Gregorian year 300000 is the 9th day of month 7 of lunar year 300009.

## Is there a longer one?

There are two kinds, so we compared them separately. Both results are as far as we could find. If you know of a longer one, please tell us.

**Korean calendars that compute the Moon and Sun themselves:** the formula calendar reaches furthest, 612,404. Next is ICU. It works without a gap up to 67,683, about one ninth of that, and even its last year that converts in full, 73,503, is less than one eighth. It also agreed best with DE441.

**Korean calendars that repeat a rule:** 지피티력 has no end in either direction. Next is ICU4X at 999,999. From 2000 to 9999, 지피티력 has the same date as the DE441 reference on 95.800% of days and ICU4X on 35.494%.

- 지피티력 was made from a real computation of 2000 to 9999 and then repeats it. From 10,000 on it hardly ever matches the real Moon. Neither does ICU4X.
- Against a reference that ignores Delta T the order is reversed: for 2000 to 9999, ICU4X gets 58.266% and 지피티력 39.419%. 지피티력 has Delta T built in and ICU4X does not use it.
- Before 2000, 지피티력 is only the rule run backwards and differs from the real lunar calendar. Use the formula calendar for 1900 to 1999.

| Program | Range | How we know |
|---|---|---|
| ICU `dangi` 78.3 | first gives a month 13 on December 28, 67,684 and first fails on January 1, 67,685. After that fewer and fewer days convert, almost none from 74,000, and only some again after 100,000 | ran it (every day from 60,000 to 76,999, samples elsewhere) |
| `calendrical_calculations` 0.2.4 | first month that is not 29 or 30 days in 60,611; its documentation suggests about ±10,000 years | ran it |
| ICU4X `icu_calendar` 2.4.0 | ±999,999, repeating average lengths in far years | source and run |
| [寿星天文历](https://github.com/sxwnl/sxwnl) | Gregorian -4712 to 9999, lunar -3000 to 3000 | its README |
| [php-calendar](https://github.com/liujiawm/php-calendar) | -1000 to 3000 | repository description |
| [Yuk Tung Liu](https://ytliu0.github.io/ChineseCalendar/computation.html) | 722 BCE to 2200 CE | its documentation |

We searched the web in Korean, Chinese, Japanese, Vietnamese and English on January 1, 2027.

## Example: lunar 3/18 and April 5

This is just an example pair. In the formula calendar the two first coincide after 2000 in **8024** (this depends on Earth's rotation: 7652 with a Delta T 10% smaller, 8081 with one 10% larger), 39 times up to 9999 and 2,046 times up to 612,404. The 291 years up to 17,179 are exactly those of the DE441 reference. The full list is in [results/matches_3-18_4-5.txt](results/matches_3-18_4-5.txt).

They come in groups: 570 times from 8024 to 26,395, then none until 97,092. The Gregorian calendar slowly slides against the seasons, and the dates meet again once it has gone all the way round.

In 지피티력 they coincide exactly 56 times every 8,400 years, so the n-th year follows without a search:

```
Y(n) = 2000 + 8400 × floor((n-1)/56) + R[(n-1) mod 56]
```

This holds only inside 지피티력. The real Moon has no such repetition.

## The formula

1. Earth's eccentricity and perihelion change slowly with the series of Berger (1978).
2. Precession is fitted to the long-term model of Vondrák et al. (2011, 2012).
3. The Sun is a Kepler ellipse plus 60 small waves. The Moon has 28 main terms plus small waves. Their coefficients are fitted to DE441.
4. The Moon's tidal slowing is fixed from theory. Fitted slow drifts are damped so that they cannot run away in the far future.
5. Delta T is what real clocks used (leap seconds) for 1972 to 2026, and otherwise the [expressions of Espenak and Meeus](https://eclipse.gsfc.nasa.gov/SEcat5/deltatpoly.html). From 2150 it is `-20 + 32u²` seconds, u in centuries since 1820. In 2027 the expression starts 6.5 s above the measured 69.2 s of 2026, but up to 2050 the lunar dates are the same with 69.2 s.
6. Days are Korean civil days (UTC+9). The month with the winter solstice is month 11. When 13 months lie between two solstices, the first month without a major solar term is the leap month.

## Check it yourself

```
python3 -m unittest discover -s tests       # seconds, nothing to install
pip install -r check/requirements.txt
sh check/run_all.sh /path/to/de441.bsp      # recomputes every number on this page
```

The last command needs Node.js, Rust and the [DE441 file](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/) (3.1 GB). Results go to `results/results.json`. To refit the coefficients, run `de441_truth.py`, then `precession.py`, `sun.py`, `moon.py` and `update_program.py` in `fit/`.

## Credits

- **Idea, direction and the name 지피티력:** the owner of this repository
- **The first formula and 지피티력:** ChatGPT (`fit/eternal_lunar.py` is unchanged)
- **The new formula fitted to DE441, the checks, the code and this text:** Claude

Neither NASA nor the Korea Astronomy and Space Science Institute has checked or endorsed this calendar. For rites, legal matters and contracts, use the institute's official data.

## License and sources

The code and text are under the [MIT License](LICENSE). No code from other programs is included. What we used:

| Source | How | Terms |
|---|---|---|
| NASA JPL DE441 | fitting and comparison; the file is not included | data published by JPL |
| Eccentricity and precession series of Berger (1978) | the paper's numbers are built in, checked in CESM's `shr_orb_mod` | figures from a scientific paper |
| Long-term precession of Vondrák et al. (2011, 2012) | fitted to values computed with ERFA | a model from a paper; ERFA is BSD-3 |
| Delta T expressions of Espenak and Meeus | their numbers are built in | published on NASA's eclipse site |
| Leap seconds since 1972 | their dates are built in | data published by IERS |
| `korean_lunar_calendar` 0.4.0 | first days of eight months of 1903 to 1911 are built in; otherwise comparison only | MIT, Copyright (c) 2018-2026 Jinil Lee |
| `fit/eternal_lunar.py` | written by ChatGPT for the owner of this repository | MIT, as this repository |
| ICU, ICU4X, `calendrical_calculations` | downloaded separately and run for the comparison | Unicode-3.0, Apache-2.0 |
