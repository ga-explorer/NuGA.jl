# Changelog

## 0.6.2

First version of NuGA.jl. It has the capabilities of NuGApy 0.6.2 and of the synchronised NuGA.NET, and takes over their version number.

- `NuGA`: Euclidean, Grassmann, canonical, Sylvester and Witt spaces; blades, bivectors, similitudes; converters; factorisation of
  isometries into the smallest number of reflections.
- `NuGA.Geometry`: affine subspaces, PGA, CGA in the canonical and the Witt layout.
- `NuGA.Algebra`, `NuGA.LinAlg`, `NuGA.Symmetry`, `NuGA.Signals`.
- `NuGA.Validations`: 29 suites with references in `BigFloat` arithmetic.
- Math guide, API guide, reference of all public names, and eight tutorial scripts.

Corrected package of 24 December 2026: `src/algebra/algebra.jl` is now `src/algebra/geometric_algebra.jl`. Its old name differed from `Algebra.jl` only in
case, so one of the two files was lost when the archive was extracted on Windows. The code is unchanged.
