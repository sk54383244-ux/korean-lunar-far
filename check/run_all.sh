#!/bin/sh
# Rebuild every number in the README. Needs: python3 with check/requirements.txt, node, cargo, de441.bsp (3.1 GB).
#   sh check/run_all.sh /path/to/de441.bsp
set -e
cd "$(dirname "$0")/.."
mkdir -p build
python3 -m unittest discover -s tests
python3 check/almanac_table.py
python3 check/de441_truth.py "$1"
node check/icu_months.js range 2000 60000 10 > build/icu_range_0.json &
node check/icu_months.js range 60000 69000 1 > build/icu_range_1.json &
node check/icu_months.js range 69000 77000 1 > build/icu_range_2.json &
node check/icu_months.js range 77000 275000 90 > build/icu_range_3.json & wait
for i in 0 1 2; do a=$((-36494 + i * 1860164)); node check/icu_months.js $a $((a + 1860164)) > build/icu_$i.txt & done; wait
cat build/icu_0.txt build/icu_1.txt build/icu_2.txt > build/icu.txt
cargo build --release --quiet --manifest-path check/icu4x/Cargo.toml --target-dir build/cargo
X=build/cargo/release/icu4x_months
$X shipped -36494 5544400 > build/icu4x.txt
$X astro 1900 17182 > build/astro.txt
python3 check/rust_range.py $X
python3 check/compare.py > /dev/null
python3 check/precession_check.py
python3 check/scan_structure.py 1900 300900
python3 check/scan_structure.py 300900 612900
python3 check/limit.py
python3 check/uncertainty.py > /dev/null
python3 check/collect.py
