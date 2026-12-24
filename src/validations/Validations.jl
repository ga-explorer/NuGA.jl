"""
    NuGA.Validations

Accuracy checks of the whole library with random data, against references that do not use the code under test: the defining
formulas in `BigFloat` arithmetic, and closed formulas of Euclidean and conformal geometry.

```julia
using NuGA.Validations
validation_names()                                       # the suites
results = run_validations("witt-subspace"; trials = 100) # one suite
failures(results)                                        # the checks above their tolerance
run_validations("all"; trials = 5, max_dimensions = 5)
```

From the command line: `julia --project=. bin/validate.jl witt-space --trials 100 --min 2 --max 6`.

A suite runs its checks in a list of spaces for every dimension. A check draws random data and returns an error, which is compared
with the tolerance of the check. An exception counts as an infinite error.
"""
module Validations

using LinearAlgebra
using Logging: with_logger, NullLogger
using Printf: @sprintf
using Random: AbstractRNG, MersenneTwister, randperm, shuffle
using ..NuGA
using ..NuGA: combinations, max_abs, eye
import ..Algebra, ..Geometry, ..LinAlg, ..Signals, ..Symmetry

include("statistics.jl")
include("reference.jl")
include("test_spaces.jl")
include("space_checks.jl")
include("subspace_checks.jl")
include("bivector_checks.jl")
include("similitude_checks.jl")
include("representation_checks.jl")
include("geometry_checks.jl")
include("part_checks.jl")
include("runner.jl")
include("exports.jl")

end # module Validations
