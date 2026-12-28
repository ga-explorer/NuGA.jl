# Writes docs/reference/*.md, the list of all public names with their docstrings, and docs/NuGA_Math_Guide.html if the
# program `asciidoctor` is installed:
#
#     julia --project=. docs/make_reference.jl

using NuGA

const PARTS = [
    (NuGA, "core", "Core: spaces, blades, bivectors, similitudes"),
    (NuGA.Geometry, "geometry", "NuGA.Geometry: projective, conformal and affine geometry"),
    (NuGA.Outermorphisms, "outermorphisms", "NuGA.Outermorphisms: linear maps between spaces"),
    (NuGA.Forms, "forms", "NuGA.Forms: bilinear, alternating and differential forms"),
    (NuGA.Algebra, "algebra", "NuGA.Algebra: multivectors"),
    (NuGA.LinAlg, "linalg", "NuGA.LinAlg: quaternions, dual quaternions, linear maps"),
    (NuGA.Symmetry, "symmetry", "NuGA.Symmetry: operators that commute with a symmetry group"),
    (NuGA.Signals, "signals", "NuGA.Signals: polar form of vector-valued signals"),
    (NuGA.Calculus, "calculus", "NuGA.Calculus: derivatives, curved surfaces and integrals"),
    (NuGA.Estimation, "estimation", "NuGA.Estimation: fits"),
    (NuGA.Filtering, "filtering", "NuGA.Filtering: Kalman filters"),
    (NuGA.Validations, "validations", "NuGA.Validations: accuracy checks"),
]
const SOURCE = joinpath(pkgdir(NuGA), "src")

"The docstrings of a name, with the module, the file and the line where each is defined."
function docstrings(m::Module, name::Symbol)
    found = []
    for owner in (NuGA, NuGA.Kernels, NuGA.Geometry, NuGA.Outermorphisms, NuGA.Forms, NuGA.Algebra, NuGA.LinAlg, NuGA.Symmetry, NuGA.Signals, NuGA.Calculus, NuGA.Estimation, NuGA.Filtering, NuGA.Validations)
        for (binding, multidoc) in Docs.meta(owner)
            binding isa Docs.Binding || continue
            # A name can be an alias, so compare the objects too.
            same = binding.var === name || (isdefined(binding.mod, binding.var) &&
                                            getfield(binding.mod, binding.var) === getfield(m, name) &&
                                            getfield(m, name) isa Union{Function,Type})
            same && isdefined(binding.mod, binding.var) && getfield(binding.mod, binding.var) === getfield(m, name) || continue
            for signature in multidoc.order
                d = multidoc.docs[signature]
                push!(found, (; owner, path = relpath(d.data[:path], SOURCE), line = d.data[:linenumber], text = join(d.text)))
            end
        end
    end
    own = filter(d -> d.owner === m, found)
    return sort!(isempty(own) ? found : own; by = d -> (d.path, d.line))
end

"Docstring links such as [`rotation`](@ref) become plain code."
plain_links(text) = replace(text, r"\[(`[^`]*`)\]\(@ref[^)]*\)" => s"\1")

"Text of the first comment of a source file, which says what the file contains."
function file_summary(path)
    lines = readlines(joinpath(SOURCE, path))
    k = findfirst(startswith("#"), lines)
    k == 1 || return ""
    stop = something(findfirst(l -> !startswith(l, "# "), lines), length(lines) + 1)
    return join((l[3:end] for l in lines[1:stop-1]), " ")
end

function write_reference(m::Module, file::String, title::String)
    entries = Dict{String,Vector{Any}}()
    others = Symbol[]
    for name in names(m)
        (name === nameof(m) || getfield(m, name) isa Module) && continue
        docs = docstrings(m, name)
        if isempty(docs)
            push!(others, name)
            continue
        end
        push!(get!(entries, docs[1].path, []), (; name, line = docs[1].line, docs))
    end
    open(joinpath(@__DIR__, "reference", file * ".md"), "w") do io
        println(io, "# ", title, "\n\nWritten by `docs/make_reference.jl` from the docstrings.\n")
        for path in sort!(collect(keys(entries)))
            println(io, "- [`src/", path, "`](#", replace("src" * path, r"[^A-Za-z0-9_]" => ""), ")")
        end
        for path in sort!(collect(keys(entries)))
            println(io, "\n## src/", path, "\n\n", file_summary(path))
            shown = Set()
            for e in sort!(entries[path]; by = e -> (e.line, string(e.name)))
                key = [(d.path, d.line) for d in e.docs]
                if key in shown
                    println(io, "\n### ", e.name, "\n\nSame function as above.")
                    continue
                end
                push!(shown, key)
                println(io, "\n### ", e.name, "\n")
                println(io, join((strip(plain_links(d.text), '\n') for d in e.docs), "\n\n"))
            end
        end
        isempty(others) || println(io, "\n## Other names\n")
        for name in others
            println(io, "- `", name, "` = `", getfield(m, name), "`")
        end
    end
    return sum(length, values(entries)) + length(others)
end

mkpath(joinpath(@__DIR__, "reference"))
for (m, file, title) in PARTS
    println(rpad(file, 12), write_reference(m, file, title), " names")
end

if Sys.which("asciidoctor") !== nothing
    run(`asciidoctor $(joinpath(@__DIR__, "NuGA_Math_Guide.adoc"))`)
end
