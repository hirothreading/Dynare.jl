#!/bin/bash
# Writes ep_options_p4.json: the extended_path options of variants/x*.mod as the MATLAB Dynare 7.2
# preprocessor writes them in its JSON output (the pinned 7.0 preprocessor of Dynare.jl rejects some
# of them: README, "Phase 4 cases"). Works on copies in a temporary folder.
# Usage: ./make_ep_options_p4.sh   (override the preprocessor with DYNARE_REF)
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
DYNARE_REF=${DYNARE_REF:-/Applications/Dynare/7.2-arm64}
TMP=$(mktemp -d)
cp "$HERE"/variants/x*.mod "$TMP/"
cd "$TMP"
for f in x*.mod; do
    "$DYNARE_REF/preprocessor/dynare-preprocessor" "$f" json=parse onlyjson > /dev/null 2>&1 || echo "${f%.mod}: preprocessing failed"
done
python3 -I - "$HERE/ep_options_p4.json" "$DYNARE_REF" <<'PY'
import json, glob, sys, datetime
out = {}
for f in sorted(glob.glob('x*/model/json/modfile.json')):
    n = f.split('/')[0]
    for s in json.load(open(f))['statements']:
        if s['statementName'] == 'extended_path':
            out[n] = s['options']
note = ('extended_path options of variants/x*.mod as the MATLAB Dynare 7.2 preprocessor writes them '
        '(dynare-preprocessor <case>.mod json=parse onlyjson, %s, %s); used where the pinned 7.0 '
        'preprocessor rejects an option' % (sys.argv[2], datetime.date.today().isoformat()))
json.dump({'_comment': note, 'cases': out}, open(sys.argv[1], 'w'), indent=1, sort_keys=True)
PY
echo "wrote $HERE/ep_options_p4.json (temporary folder $TMP)"
