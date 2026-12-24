# Decoders of conformal blades.
#
# An OPNS blade gives its attitude directly and an IPNS blade gives its normal, the dual of the attitude. These two functions are
# written per kind of blade. The other forms (normal or attitude, in ℝⁿ or in the conformal space) and the functions for a blade of
# unknown kind follow from them, and the loops below define them.

# ------------------------------------------------------------------------------------------- the four kinds

# e_∞ ⌋ X and e_o ⌋ X, both with the opposite sign
contract_ei(g::CGaGeometricSpace, b::Subspace) = vector_left_contraction(b, -ei_vector(g))
contract_eo(g::CGaGeometricSpace, b::Subspace) = vector_left_contraction(b, -eo_vector(g))

check_blade(g::CGaGeometricSpace, b::Subspace) =
    space_dimensions(b) == dimensions(g) + 2 || throw(DimensionMismatch("The blade is not in the space of the model."))

# e_∞ ∧ X = 0: the distance of the unit vector of e_∞ from the span
function is_ei_wedge_zero(g::CGaGeometricSpace, b::Subspace)
    check_blade(g, b)
    (grade(b) == space_dimensions(b) || weight(b) == 0) && return true
    q, e = basis_matrix(b), normalize(ei_vector(g))
    return norm(e - q * (q' * e)) <= tolerances(g).geometric
end

# e_∞ ⌋ X = 0: no vector of the frame has a part along e_o
function is_ei_contraction_zero(g::CGaGeometricSpace, b::Subspace)
    check_blade(g, b)
    weight(b) == 0 && return true
    return norm(to_null_coordinates(g, basis_matrix(b))[2]) <= tolerances(g).geometric * sqrt(null_squared_norms(g)[2])
end

# X² = 0 for a round or tangent: |ρ²| is zero within rounding for the size 1 + |c|² of the blade. The rank of the Gram matrix is not
# enough, because its smallest eigenvalue is about ρ²/(1 + |c|²)², below the rank tolerance for a round far from the origin.
function is_null_blade(g::CGaGeometricSpace, b::Subspace)
    c, squared_radius = decode_round(g, b)
    size, tol = 1 + dot(c, c), tolerances(g)
    return abs(squared_radius) <= size * min(tol.zero * size, tol.geometric)
end

"""
    get_blade_kind(cga, blade)
    get_opns_blade_kind(cga, blade)
    get_ipns_blade_kind(cga, blade)

The [`CGaBladeKind`](@ref) of a blade. The first function accepts both encodings. The other two raise an error for a flat in the other
encoding.
"""
function get_blade_kind(g::CGaGeometricSpace, b::Subspace)
    no_wedge, no_contraction = is_ei_wedge_zero(g, b), is_ei_contraction_zero(g, b)
    no_wedge && no_contraction && return DIRECTION
    no_wedge != no_contraction && return FLAT
    return is_null_blade(g, b) ? TANGENT : ROUND
end
@doc (@doc get_blade_kind)
function get_opns_blade_kind(g::CGaGeometricSpace, b::Subspace)
    k = get_blade_kind(g, b)
    k == FLAT && !is_ei_wedge_zero(g, b) && throw(GeometryError("This blade is an IPNS flat, not an OPNS blade."))
    return k
end
@doc (@doc get_blade_kind)
function get_ipns_blade_kind(g::CGaGeometricSpace, b::Subspace)
    k = get_blade_kind(g, b)
    k == FLAT && !is_ei_contraction_zero(g, b) && throw(GeometryError("This blade is an OPNS flat, not an IPNS blade."))
    return k
end

is_direction(g::CGaGeometricSpace, b::Subspace) = is_ei_wedge_zero(g, b) && is_ei_contraction_zero(g, b)
is_flat(g::CGaGeometricSpace, b::Subspace) = is_ei_wedge_zero(g, b) != is_ei_contraction_zero(g, b)
is_tangent(g::CGaGeometricSpace, b::Subspace) = is_round_or_tangent(g, b) && is_null_blade(g, b)
is_round(g::CGaGeometricSpace, b::Subspace) = is_round_or_tangent(g, b) && !is_null_blade(g, b)

"""
    is_round_or_tangent(cga, blade)

True for a round or a tangent, the blades with a centre.
"""
is_round_or_tangent(g::CGaGeometricSpace, b::Subspace) = !is_ei_wedge_zero(g, b) && !is_ei_contraction_zero(g, b)

"""True for a point or a sphere in either encoding."""
is_point_or_hyper_sphere(g::CGaGeometricSpace, b::Subspace) =
    (grade(b) == 1 && !is_ei_contraction_zero(g, b)) || (grade(b) == dimensions(g) + 1 && !is_ei_wedge_zero(g, b))

"""True for a hyperplane in either encoding."""
is_hyper_plane(g::CGaGeometricSpace, b::Subspace) = is_opns_hyper_plane(g, b) || is_ipns_hyper_plane(g, b)

# The same questions for one encoding. A hyperplane or sphere has grade n + 1 as an OPNS blade and grade 1 as an IPNS blade.
for (E, hyper_grade, own_zero, other_zero) in ((:opns, :(dimensions(g) + 1), :is_ei_wedge_zero, :is_ei_contraction_zero),
                                               (:ipns, :(1), :is_ei_contraction_zero, :is_ei_wedge_zero))
    text = uppercase(string(E))
    name(k) = Symbol(:is_, E, :_, k)
    @eval begin
        @doc $("True for a direction (its form is the same in both encodings).")
        $(name(:direction))(g::CGaGeometricSpace, b::Subspace) = is_direction(g, b)
        @doc $("True for a flat in the $text encoding.")
        $(name(:flat))(g::CGaGeometricSpace, b::Subspace) = $own_zero(g, b) && !$other_zero(g, b)
        @doc $("True for a tangent.")
        $(name(:tangent))(g::CGaGeometricSpace, b::Subspace) = is_tangent(g, b)
        @doc $("True for a round.")
        $(name(:round))(g::CGaGeometricSpace, b::Subspace) = is_round(g, b)
        @doc $("True for a round or a tangent.")
        $(name(:round_or_tangent))(g::CGaGeometricSpace, b::Subspace) = is_round_or_tangent(g, b)
        @doc $("True for a hyperplane in the $text encoding.")
        $(name(:hyper_plane))(g::CGaGeometricSpace, b::Subspace) = grade(b) == $hyper_grade && $(name(:flat))(g, b)
        @doc $("True for a sphere in the $text encoding.")
        $(name(:hyper_sphere))(g::CGaGeometricSpace, b::Subspace) = grade(b) == $hyper_grade && is_round(g, b)
        @doc $("True for a point or a sphere in the $text encoding.")
        $(name(:point_or_hyper_sphere))(g::CGaGeometricSpace, b::Subspace) = grade(b) == $hyper_grade && is_round_or_tangent(g, b)
    end
end

# ------------------------------------------------------------------------------------------- attitudes and normals

negate_if(condition::Bool, a::Subspace) = condition ? -a : a

# Docstrings of the attitude and normal decoders
attitude_text(E, shape, part, model) = "The $part of a $(shape_text(shape)) in the $(uppercase(string(E))) encoding, as a blade of " *
    (model == :vga ? "ℝⁿ." : "the conformal space.")
shape_text(shape) = get(Dict(:hyper_plane => "hyperplane", :hyper_sphere => "sphere", :blade => "blade of any kind"), shape, string(shape))

# OPNS: the attitude E, from E ∧ e_∞, c ∧ E ∧ e_∞ or c ∧ T_c[E]. Moving e_∞ or e_o past E gives the signs.
function opns_attitude(g::CGaGeometricSpace, ::Val{:direction}, b::Subspace)
    a = get_cga_euclidean_part(g, contract_eo(g, b))
    return negate_if(isodd(grade(a)), a)
end
function opns_attitude(g::CGaGeometricSpace, ::Val{:flat}, b::Subspace)
    c = contract_eo(g, contract_ei(g, b))
    return negate_if(isodd(grade(c)), get_cga_euclidean_part(g, c))
end
opns_attitude(g::CGaGeometricSpace, ::Val{:hyper_plane}, b::Subspace) = ga_undual(ipns_normal(g, Val(:hyper_plane), ga_dual(b)))
opns_attitude(g::CGaGeometricSpace, ::Union{Val{:tangent},Val{:round},Val{:hyper_sphere}}, b::Subspace) =
    get_cga_euclidean_part(g, contract_ei(g, b))

# IPNS: the normal, that is, the dual of the attitude
function ipns_normal(g::CGaGeometricSpace, ::Val{:direction}, b::Subspace)
    a = get_cga_euclidean_part(g, contract_eo(g, b))
    return negate_if(isodd(dimensions(g) - grade(a)), a)
end
function ipns_normal(g::CGaGeometricSpace, ::Val{:flat}, b::Subspace)
    a = get_cga_euclidean_part(g, b)
    return negate_if(iseven(dimensions(g) - grade(a)), a)
end
function ipns_normal(g::CGaGeometricSpace, ::Val{:hyper_plane}, b::Subspace)
    normal = vector(g.euclidean, vec(to_null_coordinates(g, to_vector(b))[1]), isodd(dimensions(g)) ? -1.0 : 1.0)
    grade(normal) == 1 || throw(GeometryError("Degenerate hyperplane: its Euclidean normal is zero."))
    return normal
end
ipns_normal(g::CGaGeometricSpace, ::Union{Val{:tangent},Val{:round},Val{:hyper_sphere}}, b::Subspace) =
    get_cga_euclidean_part(g, contract_ei(g, b) * (dimensions(g) & 2 == 0 ? -1.0 : 1.0) * inverse_pseudoscalar_weight(g.space))

const SHAPES = (:direction, :hyper_plane, :flat, :tangent, :hyper_sphere, :round)

# Calls f with the shape for the kind of a blade
function by_kind(f, k::CGaBladeKind)
    k == ROUND && return f(Val(:round))
    k == TANGENT && return f(Val(:tangent))
    k == FLAT && return f(Val(:flat))
    return f(Val(:direction))
end

for shape in SHAPES
    names(E, part) = (Symbol(:decode_, E, :_, shape, :_vga_, part), Symbol(:decode_, E, :_, shape, :_cga_, part))
    (oa, oac), (on, onc) = names(:opns, :attitude), names(:opns, :normal)
    (ia, iac), (in_, inc) = names(:ipns, :attitude), names(:ipns, :normal)
    s = Val(shape)
    @eval begin
        @doc $(attitude_text(:opns, shape, :attitude, :vga)) $oa(g::CGaGeometricSpace, b::Subspace) = opns_attitude(g, $s, b)
        @doc $(attitude_text(:opns, shape, :normal, :vga)) $on(g::CGaGeometricSpace, b::Subspace) = ga_dual($oa(g, b))
        @doc $(attitude_text(:ipns, shape, :normal, :vga)) $in_(g::CGaGeometricSpace, b::Subspace) = ipns_normal(g, $s, b)
        @doc $(attitude_text(:ipns, shape, :attitude, :vga)) $ia(g::CGaGeometricSpace, b::Subspace) = ga_undual($in_(g, b))
        @doc $(attitude_text(:opns, shape, :attitude, :cga)) $oac(g::CGaGeometricSpace, b::Subspace) = euclidean_subspace(g, $oa(g, b))
        @doc $(attitude_text(:opns, shape, :normal, :cga)) $onc(g::CGaGeometricSpace, b::Subspace) = euclidean_subspace(g, $on(g, b))
        @doc $(attitude_text(:ipns, shape, :attitude, :cga)) $iac(g::CGaGeometricSpace, b::Subspace) = euclidean_subspace(g, $ia(g, b))
        @doc $(attitude_text(:ipns, shape, :normal, :cga)) $inc(g::CGaGeometricSpace, b::Subspace) = euclidean_subspace(g, $in_(g, b))
    end
end

"""The attitude in ℝⁿ of an OPNS blade of any kind."""
decode_opns_blade_vga_attitude(g::CGaGeometricSpace, b::Subspace) = by_kind(s -> opns_attitude(g, s, b), get_opns_blade_kind(g, b))
"""The normal in ℝⁿ of an OPNS blade of any kind."""
decode_opns_blade_vga_normal(g::CGaGeometricSpace, b::Subspace) = ga_dual(decode_opns_blade_vga_attitude(g, b))
"""The attitude of an OPNS blade of any kind in the conformal space."""
decode_opns_blade_cga_attitude(g::CGaGeometricSpace, b::Subspace) = euclidean_subspace(g, decode_opns_blade_vga_attitude(g, b))
"""The normal of an OPNS blade of any kind in the conformal space."""
decode_opns_blade_cga_normal(g::CGaGeometricSpace, b::Subspace) = euclidean_subspace(g, decode_opns_blade_vga_normal(g, b))
"""The normal in ℝⁿ of an IPNS blade of any kind."""
decode_ipns_blade_vga_normal(g::CGaGeometricSpace, b::Subspace) = by_kind(s -> ipns_normal(g, s, b), get_ipns_blade_kind(g, b))
"""The attitude in ℝⁿ of an IPNS blade of any kind."""
decode_ipns_blade_vga_attitude(g::CGaGeometricSpace, b::Subspace) = ga_undual(decode_ipns_blade_vga_normal(g, b))
"""The attitude of an IPNS blade of any kind in the conformal space."""
decode_ipns_blade_cga_attitude(g::CGaGeometricSpace, b::Subspace) = euclidean_subspace(g, decode_ipns_blade_vga_attitude(g, b))
"""The normal of an IPNS blade of any kind in the conformal space."""
decode_ipns_blade_cga_normal(g::CGaGeometricSpace, b::Subspace) = euclidean_subspace(g, decode_ipns_blade_vga_normal(g, b))

# ------------------------------------------------------------------------------------------- centres and radii

# Centre and squared radius of a round or tangent. They do not depend on the weight. `ipns` only changes the sign of ρ².
function decode_round(g::CGaGeometricSpace, b::Subspace; ipns::Bool = false, tangent::Bool = false)
    check_blade(g, b)
    grade(b) >= 1 || throw(GeometryError("A scalar has no centre."))
    c, squared_radius = decode_round_frame(to_null_coordinates(g, basis_matrix(b))..., tangent)
    return c, ipns ? -squared_radius : squared_radius
end

# The point v/w of a vector v + w e_o + s e_∞
is_origin_weight_significant(w::Real, v) = isfinite(w) && abs(w) > 64eps() * maximum(abs, v; init = 0.0)
function euclidean_point(g::CGaGeometricSpace, x::Vector{Float64})
    v, w, _ = to_null_coordinates(g, x)
    is_origin_weight_significant(w[1], x) || throw(GeometryError("The blade is a direction and has no centre."))
    return vec(v) / w[1]
end

probe_vector(g::CGaGeometricSpace, ::Nothing) = eo_vector(g)
probe_vector(g::CGaGeometricSpace, p) = sphere_vector(g, euclidean_vector(g, p), 0.0)

"""
    decode_opns_flat_center(cga, blade, probe = origin)
    decode_ipns_flat_center(cga, blade, probe = origin)

The point of a flat that is nearest to a probe point.
"""
decode_opns_flat_center(g::CGaGeometricSpace, b::Subspace, probe = nothing) = euclidean_point(g, project_vector(b, probe_vector(g, probe)))
@doc (@doc decode_opns_flat_center)
decode_ipns_flat_center(g::CGaGeometricSpace, b::Subspace, probe = nothing) = grade(b) == 1 ? decode_ipns_hyper_plane_center(g, b, probe) :
    euclidean_point(g, reject_vector(b, probe_vector(g, probe)))

"""
    decode_opns_hyper_plane_center(cga, blade, probe = origin)
    decode_ipns_hyper_plane_center(cga, blade, probe = origin)

The point of a hyperplane that is nearest to a probe point.
"""
decode_opns_hyper_plane_center(g::CGaGeometricSpace, b::Subspace, probe = nothing) = decode_ipns_hyper_plane_center(g, ga_dual(b), probe)
@doc (@doc decode_opns_hyper_plane_center)
function decode_ipns_hyper_plane_center(g::CGaGeometricSpace, b::Subspace, probe = nothing)
    v, _, s = to_null_coordinates(g, to_vector(b))
    n, δ = vec(v), s[1]
    norm(n) > tolerances(g).zero * max(1.0, abs(δ)) || throw(GeometryError("Degenerate hyperplane: its Euclidean normal is zero."))
    q = probe === nothing ? zeros(dimensions(g)) : euclidean_vector(g, probe)
    return q - (dot(n, q) - δ) / dot(n, n) * n
end

"""The point of a tangent in the OPNS encoding."""
decode_opns_tangent_center(g::CGaGeometricSpace, b::Subspace) = decode_round(g, b; tangent = true)[1]
"""The point of a tangent in the IPNS encoding."""
decode_ipns_tangent_center(g::CGaGeometricSpace, b::Subspace) = decode_round(g, b; tangent = true)[1]
"""The centre of a round in the OPNS encoding."""
decode_opns_round_center(g::CGaGeometricSpace, b::Subspace) = decode_round(g, b)[1]
"""The centre of a round in the IPNS encoding."""
decode_ipns_round_center(g::CGaGeometricSpace, b::Subspace) = decode_round(g, b)[1]
"""The squared radius of a round in the OPNS encoding."""
decode_opns_round_squared_radius(g::CGaGeometricSpace, b::Subspace) = decode_round(g, b)[2]
"""The squared radius of a round in the IPNS encoding."""
decode_ipns_round_squared_radius(g::CGaGeometricSpace, b::Subspace) = decode_round(g, b; ipns = true)[2]
"""The named tuple `(center, squared_radius)` of a round in the OPNS encoding."""
decode_opns_round_center_and_squared_radius(g::CGaGeometricSpace, b::Subspace) =
    NamedTuple{(:center, :squared_radius)}(decode_round(g, b))
"""The named tuple `(center, squared_radius)` of a round in the IPNS encoding."""
decode_ipns_round_center_and_squared_radius(g::CGaGeometricSpace, b::Subspace) =
    NamedTuple{(:center, :squared_radius)}(decode_round(g, b; ipns = true))

# σ = w (c + e_o + ½(|c|² − ρ²) e_∞) as (w, c, ρ²). A squared radius within rounding of zero is zero.
function hyper_sphere_parameters(g::CGaGeometricSpace, b::Subspace)
    x = to_vector(b)
    v, ws, ss = to_null_coordinates(g, x)
    w = ws[1]
    is_origin_weight_significant(w, x) || throw(GeometryError("Degenerate sphere: its e_o coefficient is zero."))
    c = vec(v) / w
    squared_radius = dot(c, c) - 2 * ss[1] / w
    return w, c, abs(squared_radius) <= tolerances(g).zero * max(1.0, dot(c, c)) ? 0.0 : squared_radius
end

"""The centre of a sphere in the IPNS encoding."""
decode_ipns_hyper_sphere_center(g::CGaGeometricSpace, b::Subspace) = hyper_sphere_parameters(g, b)[2]
"""The squared radius of a sphere in the IPNS encoding."""
decode_ipns_hyper_sphere_squared_radius(g::CGaGeometricSpace, b::Subspace) = hyper_sphere_parameters(g, b)[3]
"""The named tuple `(weight, center)` of a sphere in the IPNS encoding."""
decode_ipns_hyper_sphere_weight_and_center(g::CGaGeometricSpace, b::Subspace) = ((w, c, _) = hyper_sphere_parameters(g, b); (weight = abs(w), center = c))
"""The named tuple `(center, squared_radius)` of a sphere in the IPNS encoding."""
decode_ipns_hyper_sphere_center_and_squared_radius(g::CGaGeometricSpace, b::Subspace) =
    ((_, c, r) = hyper_sphere_parameters(g, b); (center = c, squared_radius = r))
for part in (:center, :squared_radius, :weight_and_center, :center_and_squared_radius)
    text = "The $(replace(string(part), '_' => ' ')) of a sphere in the OPNS encoding."
    @eval @doc $text $(Symbol(:decode_opns_hyper_sphere_, part))(g::CGaGeometricSpace, b::Subspace) =
        $(Symbol(:decode_ipns_hyper_sphere_, part))(g, ga_dual(b))
end

# ------------------------------------------------------------------------------------------- weights

"""The weight of a direction: the magnitude of its attitude."""
decode_direction_weight(g::CGaGeometricSpace, b::Subspace) = magnitude(contract_eo(g, b))
"""The weight of a round: the magnitude of its attitude."""
decode_round_weight(g::CGaGeometricSpace, b::Subspace) = magnitude(contract_ei(g, b))
"""The weight of a tangent: the magnitude of its attitude."""
decode_tangent_weight(g::CGaGeometricSpace, b::Subspace) = magnitude(contract_ei(g, b))
"""The weight of a flat in the OPNS encoding."""
decode_opns_flat_weight(g::CGaGeometricSpace, b::Subspace) = magnitude(contract_eo(g, contract_ei(g, b)))
"""The weight of a flat in the IPNS encoding."""
decode_ipns_flat_weight(g::CGaGeometricSpace, b::Subspace) = magnitude(get_cga_euclidean_part(g, b))
"""The weight of a hyperplane in the IPNS encoding: the length of its normal."""
decode_ipns_hyper_plane_weight(g::CGaGeometricSpace, b::Subspace) = norm(to_null_coordinates(g, to_vector(b))[1])
"""The weight of a hyperplane in the OPNS encoding."""
decode_opns_hyper_plane_weight(g::CGaGeometricSpace, b::Subspace) = decode_ipns_hyper_plane_weight(g, ga_dual(b))
"""The weight of a sphere in the IPNS encoding: the size of its e_o coefficient."""
decode_ipns_hyper_sphere_weight(g::CGaGeometricSpace, b::Subspace) = abs(to_null_coordinates(g, to_vector(b))[2][1])
"""The weight of a sphere in the OPNS encoding."""
decode_opns_hyper_sphere_weight(g::CGaGeometricSpace, b::Subspace) = decode_round_weight(g, b)

"""The weight of a flat in either encoding."""
function decode_flat_weight(g::CGaGeometricSpace, b::Subspace)
    is_opns_flat(g, b) && return decode_opns_flat_weight(g, b)
    is_ipns_flat(g, b) && return decode_ipns_flat_weight(g, b)
    throw(ArgumentError("The blade is not a flat."))
end

"""The weight of a blade of any kind in either encoding."""
function decode_blade_weight(g::CGaGeometricSpace, b::Subspace)
    is_direction(g, b) && return decode_direction_weight(g, b)
    return is_flat(g, b) ? decode_flat_weight(g, b) : decode_round_weight(g, b)
end

for E in (:opns, :ipns)
    text = uppercase(string(E))
    name(k, part) = Symbol(:decode_, E, :_, k, :_, part)
    kind_of = Symbol(:get_, E, :_blade_kind)
    @eval begin
        @doc $("The weight of a direction in the $text encoding.") $(name(:direction, :weight))(g::CGaGeometricSpace, b::Subspace) = decode_direction_weight(g, b)
        @doc $("The weight of a tangent in the $text encoding.") $(name(:tangent, :weight))(g::CGaGeometricSpace, b::Subspace) = decode_tangent_weight(g, b)
        @doc $("The weight of a round in the $text encoding.") $(name(:round, :weight))(g::CGaGeometricSpace, b::Subspace) = decode_round_weight(g, b)
        @doc $("The weight of a blade of any kind in the $text encoding.")
        $(name(:blade, :weight))(g::CGaGeometricSpace, b::Subspace) = ($kind_of(g, b); decode_blade_weight(g, b))
        @doc $("The centre of a blade of any kind in the $text encoding, zero for a direction. The probe point is used for flats.")
        function $(name(:blade, :center))(g::CGaGeometricSpace, b::Subspace, probe = nothing)
            k = $kind_of(g, b)
            k == DIRECTION && return zeros(dimensions(g))
            k == FLAT && return $(name(:flat, :center))(g, b, probe)
            return decode_round(g, b; tangent = k == TANGENT)[1]
        end
        @doc $("The squared radius of a blade of any kind in the $text encoding, zero if it is not a round.")
        $(name(:blade, :squared_radius))(g::CGaGeometricSpace, b::Subspace) =
            $kind_of(g, b) == ROUND ? $(name(:round, :squared_radius))(g, b) : 0.0
    end
end

# ------------------------------------------------------------------------------------------- all components at once

"""
    decode_vga_direction(cga, blade)

The components of a Euclidean blade that is embedded in the conformal space, read as a direction.
"""
decode_vga_direction(g::CGaGeometricSpace, b::Subspace) = direction_from_attitude(g, get_cga_euclidean_part(g, b))

"""
    decode_ipns_hyper_sphere(cga, blade)
    decode_opns_hyper_sphere(cga, blade)

The [`CGaBladeComponents`](@ref) of a sphere. A sphere of radius zero, that is, a point, is a tangent.
"""
function decode_ipns_hyper_sphere(g::CGaGeometricSpace, b::Subspace)
    w, c, squared_radius = hyper_sphere_parameters(g, b)
    attitude = pseudoscalar(g.euclidean, -w)
    return squared_radius == 0 ? tangent_from_attitude(g, attitude, c) : round_from_attitude(g, attitude, c, squared_radius)
end
@doc (@doc decode_ipns_hyper_sphere)
decode_opns_hyper_sphere(g::CGaGeometricSpace, b::Subspace) = decode_ipns_hyper_sphere(g, ga_dual(b))

"""The [`CGaBladeComponents`](@ref) of a hyperplane in the IPNS encoding. The centre is the point nearest to the probe point."""
decode_ipns_hyper_plane(g::CGaGeometricSpace, b::Subspace, probe = nothing) =
    flat_from_normal(g, decode_ipns_hyper_plane_vga_normal(g, b), decode_ipns_hyper_plane_center(g, b, probe))
"""The [`CGaBladeComponents`](@ref) of a hyperplane in the OPNS encoding. The centre is the point nearest to the probe point."""
decode_opns_hyper_plane(g::CGaGeometricSpace, b::Subspace, probe = nothing) = decode_ipns_hyper_plane(g, ga_dual(b), probe)

for (E, part) in ((:opns, :attitude), (:ipns, :normal))
    text = uppercase(string(E))
    decode(k) = Symbol(:decode_, E, :_, k)
    from(k) = Symbol(k, :_from_, part)
    get_part(k) = Symbol(:decode_, E, :_, k, :_vga_, part)
    components = "The [`CGaBladeComponents`](@ref) of a"
    @eval begin
        @doc $("$components direction in the $text encoding.")
        $(decode(:direction))(g::CGaGeometricSpace, b::Subspace) = $(from(:direction))(g, $(get_part(:direction))(g, b))
        @doc $("$components flat in the $text encoding. The centre is the point nearest to the probe point (default: the origin).")
        $(decode(:flat))(g::CGaGeometricSpace, b::Subspace, probe = nothing) =
            $(from(:flat))(g, $(get_part(:flat))(g, b), $(Symbol(:decode_, E, :_flat_center))(g, b, probe))
        @doc $("$components tangent in the $text encoding.")
        $(decode(:tangent))(g::CGaGeometricSpace, b::Subspace) =
            $(from(:tangent))(g, $(get_part(:tangent))(g, b), decode_round(g, b; tangent = true)[1])
        @doc $("$components round in the $text encoding.")
        $(decode(:round))(g::CGaGeometricSpace, b::Subspace) =
            $(from(:round))(g, $(get_part(:round))(g, b), decode_round(g, b; ipns = $(E == :ipns))...)
        @doc $("$components blade of any kind in the $text encoding. The probe point is used for flats.")
        function $(decode(:blade))(g::CGaGeometricSpace, b::Subspace, probe = nothing)
            k = $(Symbol(:get_, E, :_blade_kind))(g, b)
            k == DIRECTION && return $(decode(:direction))(g, b)
            k == FLAT && return $(decode(:flat))(g, b, probe)
            return k == TANGENT ? $(decode(:tangent))(g, b) : $(decode(:round))(g, b)
        end
    end
end

# ------------------------------------------------------------------------------------------- comparison, points and conversion

for E in (:opns, :ipns), shape in (:direction, :flat, :tangent, :round, :blade)
    decode = Symbol(:decode_, E, :_, shape)
    text = "True if two $(shape_text(shape))s in the $(uppercase(string(E))) encoding have the same components, see [`is_same_as`](@ref)."
    @eval @doc $(replace(text, "blade of any kinds" => "blades of any kind"))
    $(Symbol(:is_same_, E, :_, shape))(g::CGaGeometricSpace, a::Subspace, b::Subspace; normalize::Bool = false, tolerance::Real = 1e-12) =
        is_same_as($decode(g, a), $decode(g, b); normalize, tolerance)
end

"""
    opns_flat_distance_to_point(cga, blade, p)
    ipns_flat_distance_to_point(cga, blade, p)

The Euclidean distance of a point from a flat.
"""
opns_flat_distance_to_point(g::CGaGeometricSpace, b::Subspace, p) = norm(euclidean_vector(g, p) - decode_opns_flat_center(g, b, p))
@doc (@doc opns_flat_distance_to_point)
ipns_flat_distance_to_point(g::CGaGeometricSpace, b::Subspace, p) = norm(euclidean_vector(g, p) - decode_ipns_flat_center(g, b, p))

"""
    opns_tangent_distance_to_point(cga, blade, p)
    ipns_tangent_distance_to_point(cga, blade, p)

The Euclidean distance of a point from the point of a tangent.
"""
opns_tangent_distance_to_point(g::CGaGeometricSpace, b::Subspace, p) = norm(euclidean_vector(g, p) - decode_opns_tangent_center(g, b))
@doc (@doc opns_tangent_distance_to_point)
ipns_tangent_distance_to_point(g::CGaGeometricSpace, b::Subspace, p) = norm(euclidean_vector(g, p) - decode_ipns_tangent_center(g, b))

"""
    opns_round_distance_to_point(cga, blade, p)
    ipns_round_distance_to_point(cga, blade, p)

The Euclidean distance of a point from a round. An imaginary round counts as its centre.
"""
function opns_round_distance_to_point(g::CGaGeometricSpace, b::Subspace, p)
    c, squared_radius = decode_opns_round_center_and_squared_radius(g, b)
    v = euclidean_vector(g, p) - c
    inside = project_vector(decode_opns_round_vga_attitude(g, b), v)
    return hypot(norm(v - inside), norm(inside) - sqrt(max(squared_radius, 0.0)))
end
@doc (@doc opns_round_distance_to_point)
function ipns_round_distance_to_point(g::CGaGeometricSpace, b::Subspace, p)
    c, squared_radius = decode_ipns_round_center_and_squared_radius(g, b)
    v = euclidean_vector(g, p) - c
    outside = project_vector(decode_ipns_round_vga_normal(g, b), v)
    return hypot(norm(outside), norm(v - outside) - sqrt(max(squared_radius, 0.0)))
end

"""True if a point is on a flat in the OPNS encoding, up to the geometric tolerance."""
opns_flat_contains_point(g::CGaGeometricSpace, b::Subspace, p) = opns_flat_distance_to_point(g, b, p) <= tolerances(g).geometric

"""True if a point is on a round in the OPNS encoding, up to the geometric tolerance."""
opns_round_contains_point(g::CGaGeometricSpace, b::Subspace, p) =
    opns_round_distance_to_point(g, b, p) <= tolerances(g).geometric * max(1.0, sqrt(abs(decode_opns_round_squared_radius(g, b))))

"""True if a point is on a flat in the IPNS encoding: its vector is orthogonal to the blade."""
function ipns_flat_contains_point(g::CGaGeometricSpace, b::Subspace, p)
    x = to_vector(point(g, p))
    return grade(b) == 0 || norm(get_metric_cross_vector(b, x)) <= tolerances(g).geometric * norm(x)
end

"""True if a point is on a round in the IPNS encoding: its vector is orthogonal to the blade."""
ipns_round_contains_point(g::CGaGeometricSpace, b::Subspace, p) = ipns_flat_contains_point(g, b, p)

for E in (:opns, :ipns)
    text = uppercase(string(E))
    decode(k) = Symbol(:decode_, E, :_, k)
    encode(k) = Symbol(E, :_, k)
    attitude(k) = Symbol(:decode_, E, :_, k, :_vga_attitude)
    convert_name(a, b) = Symbol(E, :_, a, :_to_, b)
    @eval begin
        @doc $("Points that span a flat in the $text encoding, see [`get_supporting_simplex_points`](@ref).")
        $(Symbol(:decode_, E, :_flat_simplex_points))(g::CGaGeometricSpace, b::Subspace) = get_supporting_simplex_points($(decode(:flat))(g, b))
        @doc $("Points on a round in the $text encoding that determine it, see [`get_supporting_simplex_points`](@ref).")
        $(Symbol(:decode_, E, :_round_simplex_points))(g::CGaGeometricSpace, b::Subspace) = get_supporting_simplex_points($(decode(:round))(g, b))

        @doc $("The flat through a point with the attitude of a direction, in the $text encoding.")
        $(convert_name(:direction, :flat))(g::CGaGeometricSpace, b::Subspace, center) = $(encode(:flat))(g, center, $(attitude(:direction))(g, b))
        @doc $("The tangent at a point with the attitude of a direction, in the $text encoding.")
        $(convert_name(:direction, :tangent))(g::CGaGeometricSpace, b::Subspace, center) = $(encode(:tangent))(g, center, $(attitude(:direction))(g, b))
        @doc $("The round around a point with the attitude of a direction, in the $text encoding.")
        $(convert_name(:direction, :round))(g::CGaGeometricSpace, b::Subspace, center, squared_radius::Real) =
            $(encode(:round))(g, center, $(attitude(:direction))(g, b), squared_radius)
        @doc $("The tangent with the attitude of a flat at its point nearest to the probe point, in the $text encoding.")
        $(convert_name(:flat, :tangent))(g::CGaGeometricSpace, b::Subspace, probe = nothing) =
            $(encode(:tangent))(g, $(Symbol(:decode_, E, :_flat_center))(g, b, probe), $(attitude(:flat))(g, b))
        @doc $("The round with the attitude of a flat around its point nearest to the probe point, in the $text encoding.")
        $(convert_name(:flat, :round))(g::CGaGeometricSpace, b::Subspace, squared_radius::Real, probe = nothing) =
            $(encode(:round))(g, $(Symbol(:decode_, E, :_flat_center))(g, b, probe), $(attitude(:flat))(g, b), squared_radius)
        @doc $("The flat that contains a tangent, in the $text encoding.")
        $(convert_name(:tangent, :flat))(g::CGaGeometricSpace, b::Subspace) =
            $(encode(:flat))(g, decode_round(g, b; tangent = true)[1], $(attitude(:tangent))(g, b))
        @doc $("The round with the point and attitude of a tangent, in the $text encoding.")
        $(convert_name(:tangent, :round))(g::CGaGeometricSpace, b::Subspace, squared_radius::Real) =
            $(encode(:round))(g, decode_round(g, b; tangent = true)[1], $(attitude(:tangent))(g, b), squared_radius)
        @doc $("The flat that contains a round (its carrier), in the $text encoding.")
        $(convert_name(:round, :flat))(g::CGaGeometricSpace, b::Subspace) = $(encode(:flat))(g, decode_round(g, b)[1], $(attitude(:round))(g, b))
        @doc $("The tangent with the centre and attitude of a round, in the $text encoding.")
        $(convert_name(:round, :tangent))(g::CGaGeometricSpace, b::Subspace) = $(encode(:tangent))(g, decode_round(g, b)[1], $(attitude(:round))(g, b))
    end
    for shape in (:flat, :tangent, :round)
        @eval @doc $("The direction with the attitude of a $shape, in the $text encoding.")
        $(convert_name(shape, :direction))(g::CGaGeometricSpace, b::Subspace) = $(encode(:direction))(g, $(attitude(shape))(g, b))
    end
    for shape in (:direction, :flat, :tangent, :round, :blade)
        @eval @doc $("The $(shape_text(shape)) in the $text encoding divided by its weight.")
        $(Symbol(:normalize_, E, :_, shape))(g::CGaGeometricSpace, b::Subspace) = divide_by_weight(g, b, $(Symbol(:decode_, E, :_, shape, :_weight))(g, b))
    end
end

divide_by_weight(g::CGaGeometricSpace, b::Subspace, w::Real) = abs(w) <= tolerances(g).zero ? b : b / w

for shape in (:direction, :flat, :tangent, :round, :blade)
    @eval @doc $("The $(shape_text(shape)) in either encoding divided by its weight.")
    $(Symbol(:normalize_, shape))(g::CGaGeometricSpace, b::Subspace) = divide_by_weight(g, b, $(Symbol(:decode_, shape, :_weight))(g, b))
end
