# The symmetry that a set of markers gives to the error of a measured pose.

"""
    marker_symmetries(markers, kinds = nothing; tolerance = 1e-9)

The orthogonal matrices, also with reflections, that map a set of points to itself.

`markers` is a list of vectors. The matrices leave the origin where it is, so subtract the centre of the points first. `kinds` are labels, and only points
with the same label can change places. `tolerance` is relative to the largest distance from the origin.

If the points do not span the space, the matrices also act on the directions that are orthogonal to all points. There, the result contains the signed
permutations of an orthonormal basis, which have the same invariant matrices as all rotations.
"""
function marker_symmetries(markers::AbstractVector, kinds = nothing; tolerance::Real = 1e-9)
    p = reduce(hcat, [Float64.(x) for x in markers])
    n, count = size(p)
    labels = kinds === nothing ? zeros(Int, count) : collect(kinds)
    length(labels) == count || throw(ArgumentError("each marker needs one label"))
    lengths = [norm(x) for x in eachcol(p)]
    largest = maximum(lengths)
    limit = tolerance * largest
    # Points that span the same space as all points. The ones with the fewest possible images come first.
    images = [[j for j in 1:count if labels[i] == labels[j] && abs(lengths[i] - lengths[j]) <= limit] for i in 1:count]
    chosen, basis = Int[], zeros(n, 0)
    for i in sort(1:count; by = i -> length(images[i]))
        rest = p[:, i] - basis * (basis' * p[:, i])
        if norm(rest) > max(1e-6 * lengths[i], limit)
            push!(chosen, i)
            basis = [basis normalize(rest)]
        end
    end
    turns = signed_permutations(full_svd(basis).U[:, size(basis, 2)+1:end])
    gram, found = p' * p, Matrix{Float64}[]
    function is_symmetry(r)
        moved = r * p
        return all(1:count) do i
            distances = [norm(moved[:, i] - x) for x in eachcol(p)]
            j = argmin(distances)
            distances[j] <= 10 * limit && labels[i] == labels[j]
        end
    end
    function search(targets)
        if length(targets) < length(chosen)
            i = chosen[length(targets)+1]
            for j in images[i]
                all(abs(gram[i, a] - gram[j, b]) <= 2 * limit * largest for (a, b) in zip(chosen, targets)) && search([targets; j])
            end
            return
        end
        r = zeros(n, n)
        if !isempty(chosen)
            # The orthogonal matrix that maps the chosen points to their images.
            f, k = svd(p[:, targets] * pinv(p[:, chosen])), 1:length(chosen)
            r = f.U[:, k] * f.Vt[k, :]
        end
        is_symmetry(r) && append!(found, [r + t for t in turns])
    end
    search(Int[])
    return found
end
"""The signed permutations of the orthonormal columns of a matrix, and zero on the other directions."""
function signed_permutations(across)
    k = size(across, 2)
    k == 0 && return [zeros(size(across, 1), size(across, 1))]
    orders = [Int[]]
    for _ in 1:k
        orders = [[o; i] for o in orders for i in 1:k if !(i in o)]
    end
    return [across[:, o] * Diagonal(collect(signs)) * across' for o in orders for signs in Iterators.product(fill((1.0, -1.0), k)...)]
end

"""
    PoseSymmetry(states::MotorStates, markers, kinds = nothing; tolerance = 1e-9)

The symmetry of the error of a pose that is measured with a set of points.

An isometry that maps the set of points to itself acts on the velocities of the body. If the errors of the points are equal in all directions, then the
information of the measurement commutes with this action. So entries of the covariance are zero, and others are equal, for every size of the errors and
every pose.

For a pose with the error on the body side, `markers` are points of the body in its own coordinates, which a fixed sensor measures. For the world side,
they are fixed points in the coordinates of the world, which a sensor on the body measures. `kinds` are labels. Give points with different variances
different labels.

- `center`: the fixed point of the symmetries: the mean of the markers, or the origin for a group without translations.
- `rotations`: the orthogonal matrices that map the markers to themselves.
- `to_center`: the matrix of the change of coordinates to the velocity of the point `center`.
- `modes`: the [`ModeDecomposition`](@ref) of the coordinates at the centre.
- `pattern`: true for the entries of a covariance at the centre that can be different from zero.

See [`center_covariance`](@ref), [`defect`](@ref) and [`average`](@ref).
"""
struct PoseSymmetry
    states::MotorStates
    center::Vector{Float64}
    rotations::Vector{Matrix{Float64}}
    to_center::Matrix{Float64}
    modes::ModeDecomposition
    pattern::Matrix{Bool}
end
function PoseSymmetry(states::MotorStates, markers::AbstractVector, kinds = nothing; tolerance::Real = 1e-9)
    f, d = states.fields, dimension(states)
    n = size(f.linear, 1)
    all(length(x) == n for x in markers) || throw(ArgumentError("the markers have the wrong dimension"))
    has_linear = any(!iszero, f.linear)
    center = has_linear ? Vector{Float64}(sum(markers) / length(markers)) : zeros(n)
    rotations = marker_symmetries([x - center for x in markers], kinds; tolerance)
    velocity(a) = f.angular[a] * center + f.scale[a] * center
    to_center = has_linear ? [Float64(a == b) + dot(f.linear[:, a], velocity(b)) for a in 1:d, b in 1:d] : eye(d)
    actions = [f.linear' * r * f.linear + [0.5 * dot(f.angular[a], r * f.angular[b] * r') for a in 1:d, b in 1:d] + f.scale * f.scale' for r in rotations]
    modes = ModeDecomposition(FiniteMatrixGroup("symmetry of $(length(markers)) markers", few_generators(actions)))
    generic = 2 .* rand(MersenneTwister(1), d, d) .- 1
    return PoseSymmetry(states, center, rotations, to_center, modes, abs.(average(modes.group, generic + generic')) .> 1e-9)
end
"""The covariance of the coordinates at the centre of the markers."""
center_covariance(s::PoseSymmetry, p) = propagate(covariance(p, dimension(s.states)), s.to_center)
"""
    defect(symmetry::PoseSymmetry, covariance)

The largest entry of a covariance at the centre that does not have the symmetry, relative to its largest entry.
"""
defect(s::PoseSymmetry, p) = defect(s.modes, covariance_matrix(center_covariance(s, p)))
"""
    average(symmetry::PoseSymmetry, covariance)

The nearest covariance at the centre with the symmetry, in the coordinates of the states.
"""
average(s::PoseSymmetry, p) =
    propagate(covariance_from_matrix(average(s.modes.group, covariance_matrix(center_covariance(s, p)))), inv(s.to_center))

"""Some of the matrices of a finite group that generate all of it."""
function few_generators(matrices)
    key(m) = round.(m; digits = 6) .+ 0.0
    one = eye(size(first(matrices), 1))
    result, known = Matrix{Float64}[], Set([key(one)])
    for m in matrices
        key(m) in known && continue
        push!(result, m)
        known, new = Set([key(one)]), [one]
        while !isempty(new)
            products = [g * x for x in new for g in result]
            empty!(new)
            for x in products
                key(x) in known && continue
                push!(known, key(x))
                push!(new, x)
            end
        end
    end
    return isempty(result) ? [one] : result
end
