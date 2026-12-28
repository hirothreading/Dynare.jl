#!/bin/bash
# Writes the data files of this folder from those of ../sw2007 and ../occbin_nkm: the same numbers (text copied as it is)
# with a first column of dates (usmodel_dated.csv: 1947Q3 to 2004Q4; nkm_dated.csv: 1901Y to 2020Y), and nkm_dseries.m
# (a data file in MATLAB's dseries form, from 1949Q1). Deterministic; no value is typed in.
set -eu
cd "$(dirname "$0")"
awk -F, 'NR==1 {print "date," $0; next} {q = 1947*4 + 2 + NR - 2; printf "%dQ%d,%s\n", int(q/4), q%4 + 1, $0}' ../sw2007/usmodel_data.csv > usmodel_dated.csv
awk 'NR==1 {print "period," $0; next} {printf "%dY,%s\n", 1899 + NR, $0}' ../occbin_nkm/nkm_data.csv > nkm_dated.csv
awk -F, 'NR==1 {n = NF; for (i = 1; i <= n; i++) name[i] = $i; next} {for (i = 1; i <= n; i++) v[i] = v[i] $i "\n"}
         END {print "INIT__ = '"'1949Q1'"';"; for (i = 1; i <= n; i++) printf "%s = [\n%s];\n", name[i], v[i]}' ../occbin_nkm/nkm_data.csv > nkm_dseries.m
