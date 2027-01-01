// First day of every month in two Rust calendars, one line per month: day (from 2000-01-01), month, leap.
//   icu4x_months shipped FROM_DAY TO_DAY     KoreanTraditional, what ICU4X ships
//   icu4x_months astro FROM_YEAR TO_YEAR     the astronomical code in calendrical_calculations
use calendrical_calculations::chinese_based::{month_structure_for_year, Dangi, YearBounds};
use calendrical_calculations::gregorian::fixed_from_gregorian;
use icu_calendar::{cal::KoreanTraditional, types::RataDie, Date};
use std::io::Write;

const EPOCH: i64 = 730120; // 2000-01-01

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (lo, hi): (i64, i64) = (a[2].parse().unwrap(), a[3].parse().unwrap());
    let mut o = std::io::BufWriter::new(std::io::stdout());
    if a[1] == "shipped" {
        let c = KoreanTraditional::new();
        for n in lo..hi {
            let d = Date::from_rata_die(RataDie::new(EPOCH + n), c);
            if d.day_of_month().0 == 1 {
                let m = d.month();
                writeln!(o, "{} {} {}", n, m.number(), m.to_input().is_leap() as u8).unwrap();
            }
        }
    } else {
        for y in lo..hi {
            let b = YearBounds::compute::<Dangi>(fixed_from_gregorian(y as i32, 7, 1));
            let (length, leap) = month_structure_for_year::<Dangi>(b.new_year, b.next_new_year);
            let (mut d, mut m) = (b.new_year.to_i64_date() - EPOCH, 0);
            for i in 0..(12 + leap.is_some() as usize) {
                let l = leap == Some(i as u8 + 1);
                m += !l as i32;
                writeln!(o, "{} {} {}", d, m, l as u8).unwrap();
                d += 29 + length[i] as i64;
            }
        }
    }
}
