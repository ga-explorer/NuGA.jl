"""Convert a JSON file of cases to TOML, which Julia reads without packages."""
import json, sys, math
def key(k): return k if all(c.isalnum() or c in "_-" for c in k) and k.isascii() and k else json.dumps(k)
def val(v):
    if isinstance(v, bool): return "true" if v else "false"
    if isinstance(v, float): return "nan" if math.isnan(v) else ("inf" if v > 0 else "-inf") if math.isinf(v) else repr(v)
    if isinstance(v, int): return str(v)
    if isinstance(v, str): return json.dumps(v)
    if isinstance(v, list): return "[" + ", ".join(map(val, v)) + "]"
    if isinstance(v, dict): return "{" + ", ".join(f"{key(k)} = {val(x)}" for k, x in v.items() if x is not None) + "}"
    raise TypeError(type(v))
cases = json.load(open(sys.argv[1]))
with open(sys.argv[2], "w") as f:
    for c in cases:
        f.write(f"[[cases]]\nname = {val(c['name'])}\n")
        for part in ("in", "out"):
            f.write(f"[cases.{part}]\n" + "".join(f"{key(k)} = {val(v)}\n" for k, v in c[part].items() if v is not None))
        f.write("\n")
