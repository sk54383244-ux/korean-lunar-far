// First day of every month in ICU's built-in Korean calendar ("dangi"), one line per month.
//   node check/icu_months.js FROM TO        days counted from 2000-01-01
const f = new Intl.DateTimeFormat("en-u-ca-dangi", {timeZone: "UTC", year: "numeric", month: "numeric", day: "numeric"});
const [a, b] = process.argv.slice(2).map(Number), E = Date.UTC(2000, 0, 1), o = [];
if (process.argv[2] === "range") {      // first April 5 that ICU cannot convert
  for (let y = 2000; y < 275000; y++) {
    const d = new Date(0); d.setUTCFullYear(y, 3, 5);
    if (!/^\d+(bis)?\/\d+\//.test(f.format(d))) { console.log(JSON.stringify({icu: process.versions.icu, first_failure: y})); break; }
  }
} else {
  for (let n = a; n < b; n++) {
    const m = /^(\d+)(bis)?\/(\d+)\//.exec(f.format(new Date(E + n * 864e5)));
    if (!m) o.push(n + " 0 0"); else if (m[3] === "1") o.push(n + " " + m[1] + (m[2] ? " 1" : " 0"));
  }
  console.log(o.join("\n"));
}
