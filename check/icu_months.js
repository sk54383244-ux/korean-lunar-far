// First day of every month in ICU's built-in Korean calendar ("dangi"), one line per month.
//   node check/icu_months.js FROM TO        days counted from 2000-01-01
const f = new Intl.DateTimeFormat("en-u-ca-dangi", {timeZone: "UTC", year: "numeric", month: "numeric", day: "numeric"});
const [a, b] = process.argv.slice(2).map(Number), E = Date.UTC(2000, 0, 1), o = [];
if (process.argv[2] === "range") {      // node check/icu_months.js range FROM TO STEP: where conversions fail
  const [from, to, step] = process.argv.slice(3).map(Number), part = step > 1 ? 50000 : 1000, at = y => { const d = new Date(0); d.setUTCFullYear(y, 0, 1); return d.getTime(); };
  const r = {icu: process.versions.icu, from, to, every_days: step, first_month_13: null, first_failure: null, last_whole_year: null, failing_percent: {}};
  for (let y = from, fail = 0, all = 0; y < to; y++) {
    let bad = 0;
    for (let t = at(y), e = at(y + 1); t < e; t += step * 864e5) {
      const m = /^(\d+)(bis)?\/\d+\//.exec(f.format(new Date(t))), day = () => [y, new Date(t).getUTCMonth() + 1, new Date(t).getUTCDate()];
      all++; if (!m) { fail++; bad++; r.first_failure ??= day(); } else if (+m[1] > 12) { bad++; r.first_month_13 ??= day(); }
    }
    if (!bad) r.last_whole_year = y;
    if (y % part === part - 1 || y === to - 1) { if (fail) r.failing_percent[Math.max(from, Math.floor(y / part) * part)] = +(100 * fail / all).toFixed(1); fail = all = 0; }
  }
  console.log(JSON.stringify(r));
} else {
  for (let n = a; n < b; n++) {
    const m = /^(\d+)(bis)?\/(\d+)\//.exec(f.format(new Date(E + n * 864e5)));
    if (!m) o.push(n + " 0 0"); else if (m[3] === "1") o.push(n + " " + m[1] + (m[2] ? " 1" : " 0"));
  }
  console.log(o.join("\n"));
}
