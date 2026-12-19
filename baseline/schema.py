import json, sys
def walk(x, p, out):
    if isinstance(x, dict):
        for k, v in x.items(): walk(v, p + "." + k, out)
    elif isinstance(x, list):
        out.add(p + "[]")
        for v in x: walk(v, p + "[]", out)
    else:
        out.add(p + ":" + type(x).__name__)
a, b = set(), set()
walk(json.load(open(sys.argv[1])), "", a); walk(json.load(open(sys.argv[2])), "", b)
for s in sorted(a - b): print("  only 7.0 jll:", s)
for s in sorted(b - a): print("  only 7.2    :", s)
