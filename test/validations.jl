# A short run of all validation suites. Run bin/validate.jl for more trials and higher dimensions.

using NuGA.Validations

@testset "Validations: $name" for name in validation_names()
    results = run_validations(name; trials = 2, max_dimensions = name == "large-dimensions" ? 16 : 4, verbose = false)
    foreach(println, failures(results))
    @test !isempty(results) && isempty(failures(results))
end
