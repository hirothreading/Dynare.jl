import json, sys
# Compare derivative entries by (eq, var/shift names, value), ignoring the numeric column scheme.
def canon(path, top):
    d = json.load(open(path))[top]
    out = {}
    for k, v in d.items():
        if isinstance(v, dict) and "entries" in v:
            out[k] = {tuple(sorted((kk, json.dumps(vv)) for kk, vv in e.items() if kk not in ("col", "row", "indices"))) for e in v["entries"]}
            out[k + " (numeric index scheme)"] = json.dumps({kk: v[kk] for kk in ("nrows", "ncols", "dims") if kk in v})
        else:
            out[k] = json.dumps(v, sort_keys=True)
    return out
a, b = canon(sys.argv[1], sys.argv[3]), canon(sys.argv[2], sys.argv[3])
for k in sorted(set(a) | set(b)):
    s = "same" if a.get(k) == b.get(k) else "DIFFERENT"
    if "index scheme" in k: s += f"   jll={a.get(k)} 7.2={b.get(k)}"
    print(f"  {k}: {s}")
