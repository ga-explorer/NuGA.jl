# NuGA.Validations: accuracy checks

Written by `docs/make_reference.jl` from the docstrings.

- [`src/validations/runner.jl`](#srcvalidationsrunnerjl)
- [`src/validations/statistics.jl`](#srcvalidationsstatisticsjl)
- [`src/validations/test_spaces.jl`](#srcvalidationstest_spacesjl)

## src/validations/runner.jl

Running suites by name.

### validation_names

    validation_names()

Names of the suites: `"<family>-<object>"` for the families grassmann, euclidean, canonical, sylvester and witt and the objects space,
subspace, bivector and similitude; and `"cross-representation"`, `"robustness"`, `"large-dimensions"`, `"pga"`, `"cga"`, `"algebra"`,
`"linalg"`, `"signals"` and `"symmetry"`.

### run_validations

    run_validations(name = "all"; trials = 20, min_dimensions = 2, max_dimensions = 6, seed = 42, verbose = true, io = stdout)

Run one suite, a list of suites, or all of them, and return a vector of `BenchmarkResult`. With `verbose`, the function prints
one line for each suite and the results that did not pass. See `validation_names` and `failures`.

The references of all suites but `"large-dimensions"` are computed in `BigFloat` arithmetic, so dimensions above 8 are slow.
`"large-dimensions"` is made for `max_dimensions = 256`.

## src/validations/statistics.jl

Checks, the statistics of their errors, and the report.

### DataStatistics

    DataStatistics(values = Float64[])

Collects errors with `push!` and gives their `minimum`, `maximum`, `median` and `outlier_ratio`.

### median

Median of the collected errors.

### outlier_ratio

    outlier_ratio(statistics, threshold = 3.5)

Fraction of the errors whose modified z-score `0.6745 |x − median| / MAD` exceeds the threshold.

### Check

    Check(f, name; tolerance = 1e-10, when = t -> true)

One property to test. `f(rng, t)` draws random data for the subject `t` (a `TestSpace` or a geometric model) and returns the
error, or `true` or `false` for a decision. The check is skipped for the subjects for which `when(t)` is false.

### BenchmarkResult

    BenchmarkResult

Outcome of a `Check` in one space: `suite`, `subject` (the name of the space), `dimensions`, `name`, `statistics`,
`tolerance`, and the text of the first exception in `message`. See `passed`.

### passed

True if every error of the check is at most its tolerance.

### failures

The results that did not pass.

## src/validations/test_spaces.jl

The spaces in which the checks run.

### TestSpace

    TestSpace

A space with its name, its exact metric matrix, and a frame F with `Fᵀ M F = diag(eta)`, which were made without the library.

### test_spaces

    test_spaces(family, n; seed = 42)

The `TestSpace` list of a family (`"grassmann"`, `"euclidean"`, `"canonical"`, `"sylvester"` or `"witt"`) in dimension n.
