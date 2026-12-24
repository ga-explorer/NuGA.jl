# Runs the scripts in examples/ and the Julia code blocks of README.md and docs/NuGA_API_Guide.md.
#
# A comment `# → value` after an expression states its result, and is compared with it here. The value is Julia code. Numbers in
# it are rounded, so they are compared with a tolerance of 1e-4.

const ROOT = dirname(@__DIR__)

"Compares a result with the value in the text: numbers approximately, a string with the printed form."
matches(x::Number, y::Number) = isapprox(x, y; atol = 1e-4, rtol = 1e-4) || (isnan(x) && isnan(y))
matches(x::Bool, y::Bool) = x == y
matches(x::Union{AbstractArray,Tuple}, y::Union{AbstractArray,Tuple}) = size_of(x) == size_of(y) && all(splat(matches), zip(x, y))
matches(x::NamedTuple, y::Tuple) = matches(Tuple(x), y)
matches(x::Pair, y::Pair) = matches(first(x), first(y)) && matches(last(x), last(y))
matches(x, y::AbstractString) = string(x) == y
matches(x, y) = isequal(x, y)
size_of(x::AbstractArray) = size(x)
size_of(x::Tuple) = length(x)

"The Julia code blocks of a Markdown file as `(first line, text)`."
function code_blocks(path)
    blocks, start, text = Tuple{Int,String}[], 0, String[]
    for (k, line) in enumerate(readlines(path))
        if start == 0
            startswith(line, "```julia") && (start = k + 1; empty!(text))
        elseif startswith(line, "```")
            push!(blocks, (start, join(text, "\n")))
            start = 0
        else
            push!(text, line)
        end
    end
    return blocks
end

"Evaluates the expressions of a text in a module and checks the results that its comments state. Returns the number of checks."
function run_text(m::Module, text::AbstractString, file::AbstractString, first_line::Integer = 1)
    checks, buffer = 0, ""
    for (k, line) in enumerate(split(text, "\n"))
        buffer = isempty(buffer) ? String(line) : buffer * "\n" * line
        code = Meta.parseall(buffer; filename = file)
        any(a -> a isa Expr && a.head in (:incomplete, :error), code.args) && continue
        value = Base.include_string(m, buffer, "$file:$(first_line + k - 1)")
        buffer = ""
        stated = match(r"^\s*[^#\s].*# → (.*)$", line)
        stated === nothing && continue
        checks += 1
        expected = Base.include_string(m, stated[1])
        ok = matches(value, expected)
        ok || println(stderr, "$file:$(first_line + k - 1): the result is ", value, ", but the text says ", stated[1])
        @test ok
    end
    @test isempty(strip(buffer))
    return checks
end

new_module(name) = Core.eval(@__MODULE__, :(module $(Symbol(name)) end))

@testset "Examples and documentation" begin
    for name in filter(endswith(".jl"), readdir(joinpath(ROOT, "examples")))
        @testset "examples/$name" begin
            path = joinpath(ROOT, "examples", name)
            # The scripts print their results, which is of no use in a test.
            redirect_stdout(devnull) do
                @test run_text(new_module(replace("Example_" * name, "." => "_")), read(path, String), path) > 0
            end
        end
    end
    for name in ("README.md", joinpath("docs", "NuGA_API_Guide.md"))
        @testset "$name" begin
            m = new_module(replace("Text_" * basename(name), "." => "_"))
            @test sum(run_text(m, text, name, line) for (line, text) in code_blocks(joinpath(ROOT, name))) > 0
        end
    end
end
