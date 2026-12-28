# NuGA.Estimation: fits

Written by `docs/make_reference.jl` from the docstrings.

- [`src/estimation/fitted_objects.jl`](#srcestimationfitted_objectsjl)
- [`src/estimation/least_squares.jl`](#srcestimationleast_squaresjl)
- [`src/estimation/linear_maps.jl`](#srcestimationlinear_mapsjl)
- [`src/estimation/transformations.jl`](#srcestimationtransformationsjl)

## src/estimation/fitted_objects.jl

Flats, rounds and subspaces fitted to data points, with derivatives by the points.

### principal_subspace

    principal_subspace(points, dimension)

The subspace through the origin that is closest to the points, as a named tuple `(subspace, squared_error)`.

The points are the columns of a matrix or a sequence of vectors. If some of them are a `VectorTangent`, the results have rates. An error is
raised if the singular values number `dimension` and `dimension + 1` are equal, where the best subspace is not unique.

### fit_flat

    fit_flat(points, dimension; weights = nothing)

The flat with the smallest sum of squared distances: a line for the dimension 1, a plane for 2.

The result is a named tuple with the `center`, which is the weighted mean of the points, the unit blade `attitude`, and the weighted
`squared_error`. The points are the columns of a matrix or a sequence of vectors. If some of them are a `VectorTangent`, the results have
rates, so the function shows how the flat changes when its points move. An error is raised if the points do not decide the direction of the flat.

# Example

```julia
line = fit_flat([0.0 1.0 2.0; 0.1 0.9 2.0; 0.0 0.1 -0.1], 1)
opns_flat(CanonicalCGaGeometricSpace(3), line.center, line.attitude)
```

### fit_round

    fit_round(points, dimension = n; weights = nothing)

The round with the smallest sum of squared distances to the points.

`dimension` is the dimension of the flat that contains the round: 2 for a circle, 3 for a sphere. The default is the dimension of the space. The
result is a named tuple `(center, attitude, radius, squared_error, is_converged)`. The points are the columns of a matrix or a sequence of vectors. If
some of them are a `VectorTangent`, the results have rates. An error is raised if the points do not decide the round.

## src/estimation/least_squares.jl

The Levenberg-Marquardt method for unknowns that live in a group.

### LeastSquaresResult

    LeastSquaresResult

The best state that `least_squares` found, with the fields `state`, `residuals`, `iterations` and `is_converged`. The root of the sum of the
squared residuals is `fit_error``(result)`.

### fit_error

The root of the sum of the squared residuals of a result.

### least_squares

    least_squares(evaluate, move, start; max_iterations = 100, tolerance = 1e-10, size = 0.0)

Minimise `½ |r(x)|²`.

`evaluate(x, with_rates)` returns the residuals r and, if asked, their Jacobian matrix for small steps d of `move(x, d)` from `d = 0`; otherwise
`nothing`. The method stops when the Jacobian can explain only the fraction `tolerance` of the residuals. `size` is the size of the numbers whose
difference is r. Residuals of `1e-14 · size` count as zero.

## src/estimation/linear_maps.jl

Fits of linear maps, affine maps, homographies and cameras to measured points and lines.

### MapFitResult

    MapFitResult

A fitted map and its uncertainty, from `fit_outermorphism` or `fit_projective_map`.

- `map`: the `Outermorphism` or the `PGaProjectiveMap`. The matrix of a homography or a camera has the norm 1, and the depths of the
  points are positive.
- `covariance`: the covariance of the numbers of the matrix, row by row. It is singular if the matrix has fixed numbers or a fixed norm. It holds NaN if
  the data have no redundancy and no standard deviation was given.
- `residuals`: the differences between the image of each source point and its target, one column for each point.
- `line_residuals`: the distances of the two measured points of each line from the image of the source line, one column for each line.
- `weights`: the weights of the robust loss, first for the points and then for the lines. A wrong measurement has a weight near 0.
- `standard_deviation`: that of a measured number with the weight 1: the given one, or the one that the residuals show.
- `is_converged`, `iterations`

`fit_error``(result)` is the root of the sum of the squared residuals, without weights.

### point_covariance

    point_covariance(result::MapFitResult, x)

The covariance of the image of an exact point, because of the uncertainty of the map.

### subspace_covariance

    subspace_covariance(result::MapFitResult, subspace, covariance = nothing)

The image of a subspace and its covariance as a `Gaussian`, because of the uncertainty of the map and of the subspace.

The result has the coordinates of `SubspaceStates` in the output space, whose metric must be positive definite. `covariance` is the one of the subspace
in the same kind of coordinates in the input space. Without it the subspace is exact. The two errors are independent.

For a homography or a camera, the subspaces belong to Euclidean spaces of homogeneous coordinates: a point x is the vector `[x; 1]`, and a line is the span of
two of them.

### fit_outermorphism

    fit_outermorphism(input_space, source, target, output_space = input_space; weights = nothing, loss = nothing, standard_deviation = nothing,
                      start_count = 200, max_iterations = 100, tolerance = 1e-10)

The linear map that takes the vectors `source` to `target` with the smallest errors, as a `MapFitResult`. The vectors are the columns of
matrices, or lists.

The errors are differences of coordinates in the output space. See `fit_projective_map` for the options.

### fit_projective_map

    fit_projective_map(input_space, output_space = input_space; points = nothing, lines = nothing, weights = nothing, line_weights = nothing,
                       is_affine = false, loss = nothing, standard_deviation = nothing, start_count = 200, max_iterations = 100, tolerance = 1e-10)

The affine map, homography or camera with the smallest errors for measured points and lines, as a `MapFitResult`.

The spaces are two `PGaGeometricSpace`. The map is a homography if they have the same dimension, and a camera if the output space has one
dimension less. With `is_affine` it is an affine map between any two spaces.

- `points` is a pair `source => target` of matrices with one point in each column, or of lists.
- `lines` is a pair of lists, which hold two points `(a, b)` of each line. The measured points of a line need not be the images of the given ones. Lines
  need a plane as the output space.
- The errors are distances in the output space. Without a `loss`, all errors have a normal distribution. A loss of `NuGA.Filtering`, such as
  `StudentTLoss()`, limits the influence of wrong measurements. The fit then starts from `start_count` small sets of the data and takes the best one.
- `standard_deviation` is the one of a measured number with the weight 1. If it is not given, the fit estimates it from the residuals.

# Example

```julia
result = fit_projective_map(PGaGeometricSpace(3), PGaGeometricSpace(2); points = x => image, loss = StudentTLoss())
camera_parameters(result.map).calibration
```

## src/estimation/transformations.jl

Fits of motors, similarities and conformal maps to measured objects.

### TransformationFitResult

    TransformationFitResult

The result of a transformation fit, with the fields

- `transformation`: the versor in the space of the fit
- `residuals`: the errors of the single coordinates, distances or directions, multiplied by the roots of the weights
- `is_converged`: a fit that does not converge returns the best transformation that it found
- `iterations`: the number of steps from the best start

The root of the sum of the squared residuals is `fit_error``(result)`.

### TransformationFit

    TransformationFit(model, group = :rigid; max_iterations = 100, tolerance = 1e-10, start_count = 8, prior = nothing)

Least-squares fits of the transformations of a group in a geometric space.

`model` is a `PGaGeometricSpace` for the groups `:translation`, `:rotation` (about the origin) and `:rigid`, or a conformal space for all
groups, which also include `:similarity` and `:conformal`. The functions are `fit_points`, `fit_points_to_planes`,
`fit_lines`, `fit_planes`, `fit_spheres` and `fit_function`. Points and directions are the columns of matrices or
sequences of vectors. The target j belongs to the source j.

Without a start, the fits of points, spheres, lines and planes start from a closed-form estimate. The fits of points to planes and of a function
choose the best `start_count` rotations of a fixed set, start from each of them and return the best result.

`prior` is what is known about the transformation before the fit: a `Gaussian` of `MotorStates` for the same space and group. Its error
in standard deviations joins the residuals as the last ones, so the weights of the objects should be the inverse variances of their coordinates. The
covariance can have unknown directions but no exact ones.

# Example

```julia
pga = PGaGeometricSpace(3)
fit = TransformationFit(pga)
source = [0.0 1.0 0.0 0.0; 0.0 0.0 1.0 0.0; 0.0 0.0 0.0 1.0]
result = fit_points(fit, source, source .+ [1.0, 2.0, 3.0])
decode_motion(pga, result.transformation).translation
```

### fit_points

    fit_points(fit, source, target; weights = nothing, start = nothing)

Moves points to points. The residuals are the coordinates of the differences.

### fit_points_to_planes

    fit_points_to_planes(fit, points, plane_points, plane_normals; weights = nothing, start = nothing)

Moves points to hyperplanes. The residuals are the signed distances. A plane has any of its points and a normal of any length.

### fit_lines

    fit_lines(fit, source_points, source_directions, target_points, target_directions; weights = nothing, direction_weight = 1.0, start = nothing)

Moves lines to lines. The residuals are the vector from the target line to the moved source point, and the difference of the unit directions times
`√direction_weight`. The directions have an orientation.

### fit_planes

    fit_planes(fit, source_points, source_normals, target_points, target_normals; weights = nothing, normal_weight = 1.0, start = nothing)

Moves hyperplanes to hyperplanes. The residuals are the distance from the moved source point to the target plane, and the difference of the unit
normals times `√normal_weight`. The normals have an orientation.

### fit_spheres

    fit_spheres(fit, source_centers, source_radii, target_centers, target_radii; weights = nothing, start = nothing)

Moves spheres to spheres. The residuals are the differences of the centres and of the radii.

### fit_function

    fit_function(residuals, fit; start = nothing)

Minimises the sum of the squares of the numbers that a function of the versor returns.

The function gets the versor with its rates as a `SimilitudeTangent`. It returns numbers and vectors with rates, or a list of them.
