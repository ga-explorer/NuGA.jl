"""Shared code of the generators: results as flat lists of numbers and TOML output."""
import numpy as np


def flat(x):
    """The numbers of a result. Matrices are stored by columns, multivectors as arrays of all coefficients."""
    if isinstance(x, (bool, np.bool_)):
        return [float(x)]
    if hasattr(x, "terms") and hasattr(x, "algebra"):
        return x.to_array(x.algebra.dimension or 6).tolist()
    if isinstance(x, (tuple, list)):
        return [v for y in x for v in flat(y)]
    if isinstance(x, complex):
        return [x.real, x.imag]
    a = np.asarray(x)
    if np.iscomplexobj(a):
        return [float(v) for z in a.T.ravel() for v in (z.real, z.imag)]
    return [float(v) for v in a.astype(float).T.ravel()]


def literal(v):
    """A number, a string or a list in TOML."""
    if isinstance(v, str):
        return '"' + v.replace("\\", "\\\\").replace('"', '\\"') + '"'
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (list, tuple, np.ndarray)):
        return "[" + ", ".join(literal(x) for x in v) + "]"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return repr(float(v))


def write(path, cases):
    """``cases`` is a list of (inputs, results) dictionaries; a result that is an exception is stored as "error"."""
    with open(path, "w") as out:
        print("# Written from the results of NuGApy 0.6.2 by the generator scripts in this folder. Do not edit.", file=out)
        for i, (inputs, results) in enumerate(cases, 1):
            print(f"\n[case{i}]", file=out)
            for k, v in inputs.items():
                print(f"{k} = {literal(v if isinstance(v, (str, int, float)) else flat(v))}", file=out)
            print(f"[case{i}.results]", file=out)
            for k, v in results.items():
                print(f"{k} = {literal(v if isinstance(v, str) else flat(v))}", file=out)


def run(operations, case, errors=(ValueError, RuntimeError, ArithmeticError, IndexError)):
    """The results of all operations for one case."""
    results = {}
    for name, operation in operations.items():
        try:
            results[name] = operation(case)
        except errors:
            results[name] = "error"
    return results
