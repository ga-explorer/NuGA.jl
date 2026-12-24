# All tests, or some of them by name: julia --project=. test/runtests.jl interface core_fixtures

using LinearAlgebra
using NuGA
using Random
using TOML
using Test

include("fixtures.jl")

const TEST_FILES = [
    "interface",             # text, operators, types, errors
    "special_cases",         # repeated eigenvalues, degenerate metrics, small spaces
    "examples",              # the scripts in examples/ and the code blocks of the documentation
    "csharp_reference",      # results of NuGA.NET
    "core_fixtures",         # results of NuGApy for random inputs
    "algebra_fixtures",
    "linalg_fixtures",
    "signals_fixtures",
    "geometry_fixtures",
    "symmetry_fixtures",
    "validations",           # checks against BigFloat references
]

@testset "NuGA" begin
    @testset "$name" for name in (isempty(ARGS) ? TEST_FILES : ARGS)
        # Each file has its own module, because some names mean different things in the parts of the library.
        @eval module $(Symbol("Test_", name))
            using LinearAlgebra, NuGA, Random, TOML, Test
            import ..Main: plain, agree, replay, EXPECTED_ERRORS
            include($(joinpath(@__DIR__, name * ".jl")))
        end
    end
end
