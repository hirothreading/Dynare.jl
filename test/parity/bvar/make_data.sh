#!/bin/bash
# Writes bvar_sample.csv from the bvar_sample.m of Dynare's test suite (its two columns are dy and dx, SOURCE.md), and with_missing.csv, its first
# 60 rows with a missing value of dx in row 40. The numbers are copied as they are typed. Usage: make_data.sh <bvar_sample.m>
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
{ echo "dy,dx"; grep -E '^ *-?[0-9]' "$1" | tr -d ' ;]\r'; } > "$HERE/bvar_sample.csv"
awk -F, 'NR <= 61 { if (NR == 41) print $1 ","; else print }' "$HERE/bvar_sample.csv" > "$HERE/with_missing.csv"
