# Changelog


---
## 0.7.1 - 2026-12-27

### Dependencies
- Compatible with UnitToggler.jl 0.4 and Cosmonstants.jl 1.5.2, which are now the minimum versions (previously 0.3 and 1.5.1).

### Units
- `getTime`, `getEnergy`, and `getChargeDensity` read the speed of light as a property of the unit system, `U.c_0` with `U = getUnitSystem(T)`, which Cosmonstants.jl provides again; the results do not change.

### Documentation
- The examples take the speed of light from `Cosmonstants.ɄnitSys.c_0`.


---
## 0.7.0 - 2026-12-26

### Vector algebra
- Multiplying or dividing a vector by a unit (`v * u"m"`, `u"m" * v`, `v / u"s"`) returns a vector of the same kind, as `v * 1u"m"` already did; it previously returned a plain `Vector`.
  As a consequence, `dot`, `norm`, and `norm²` of a Lorentz vector multiplied by a unit now use the Minkowski product; they previously used the Euclidean one, silently (hence `norm` now throws a `DomainError` for timelike vectors in this case too).
- **Breaking:** `copy` and broadcasting (e.g., `2 .* p`, `p .* u"m"`, `uconvert.(u"km", x)`, `p₁ .+ p₂`) return a vector of the same kind and storage, without allocating memory; they previously returned a plain `Vector`, for which `dot`, `norm`, and `norm²` are Euclidean.
  - The copy of a vector stored in an `SVector` is therefore immutable; use `collect(v)` for a mutable `Vector`.
  - Results that are not numbers of one concrete type, or are `Bool`s, are static vectors, e.g., `p .> 0`, which was previously a `BitVector`.
  - Combinations with a vector of another kind, a plain array, or a tuple still return a plain array.
- **Breaking:** `zero(v)` returns the zero vector of the same kind, units, and storage; it previously returned a plain `Vector`, and so did sums starting from it.
  `zero` is now also defined for the types of vectors, so that `sum(vectors; init = zero(eltype(vectors)))` and sums of empty arrays of vectors work.
- **Breaking:** `isapprox` (`≈`) compares the components of the vectors with the Euclidean norm, for Lorentz vectors too, also if one of them is a plain vector.
  This also holds for arrays of vectors, for which units are now supported.
  With the Minkowski norm, it previously threw a `DomainError` for timelike vectors, and could return `true` for different vectors with a null separation, e.g., `FourPosition(3., 0., 0., 0.) ≈ FourPosition(4., 0., 0., 1.)`.
- In-place broadcasting between vectors that share the same mutable storage no longer gives wrong results, e.g., `v .= view(m, 3 : -1 : 1)` with `v = VectorSpatial(m)`.
- Building a vector from individual numbers with different physical dimensions, e.g., `VectorSpatial(1.0u"m", 1.0u"s")`, throws an `ArgumentError`, as documented and as for arrays; it previously threw an `ErrorException`.

### Four-vectors
- **Breaking:** `AbstractLorentzVector` is no longer exported, but still public, as the other abstract types: use `PhysicalVectors.AbstractLorentzVector`, or import it explicitly.
- `getChargeDensity` and `getCurrentDensity` are now exported, as the corresponding functions of the other four-vectors.

### Kinematics
- New functions `getRapidity`, `getPseudorapidity`, `getTransverseMomentum`, and `getTransverseMass`, with respect to the z axis or to any other direction.

### Geometry
- `isTimelike`, `isSpacelike`, and `isLightlike` no longer depend on the scale of the vector: components whose squares overflow or underflow (e.g., above about 1.8 × 10¹⁹ in `Float32`) were classified as lightlike.
- **Breaking:** `isTimelike`, `isSpacelike`, and `isLightlike` throw a `DomainError` for vectors with components that are not finite; those with `NaN` were classified as lightlike.
- The tolerance of `isTimelike`, `isSpacelike`, and `isLightlike` now takes the metric into account, so that the result does not depend on the scale of the metric; it is unchanged for the Minkowski metric.

### Metrics
- `MetricMinkowski` and `MetricEuclid` accept matrices whose axes have very different scales, e.g., `diag(1, 1, 1, -c²)` in S.I. units, which were rejected as degenerate.
  The symmetry of the matrix is now also checked relative to the scales of the axes.

### Coordinates
- Equal vectors have equal angles: `getPolarAngle`, `getAzimuthalAngle`, and the conversions to polar, spherical, and cylindrical coordinates ignore the sign of zero components, e.g., the azimuth of `-VectorSpatial(1., 0., 0.)` is `π`, and no longer `-π`.

### Random vectors
- `DistributionCone` accepts a half-opening angle of `Float32(π)`, which is slightly larger than `π`.

### Rotations
- `rotate` accepts Lorentz vectors (e.g., `FourMomentum`): their spatial part is rotated, and the temporal component and the kind of the vector do not change.
- `isRotationMatrix` returns `false` for complex unitary matrices that are not real.

### Documentation
- `isTimelike`, `isSpacelike`, and `isLightlike`: massive particles with large Lorentz factors count as lightlike with the default tolerance (`γ` above about 5.8 × 10³ for `Float64`, and 38 for `Float32`), and how to choose `rtol` for them.
- `numberOfDimensions` is no longer described as not exported.
- Home page and `README.md`: fixed the link to KinematicalFrameworks.jl; the home page has an up-to-date list of features and a working installation command.

---
## 0.6.4 - 2026-12-24

### Workflows
- Add auto-release workflow

### Dependencies
- Compatible with UnitToggler.jl 0.3 and Cosmonstants.jl 1.5.1, which are now the minimum versions (previously 0.2 and 1.5); `getUnitSystemModule` now comes from Cosmonstants.jl, as UnitToggler.jl no longer provides it.
- **Breaking:** since UnitToggler.jl 0.3 accepts only real numbers as unitless, `getTime`, `getEnergy`, and `getChargeDensity` throw an `ArgumentError` for vectors with complex components.

---
## 0.6.3 - 2026-12-17

### Vector algebra
- **Breaking:** `a / v` (scalar divided by a `VectorSpatial` or `VectorLorentz`) is now component-wise, as documented: `2 / VectorSpatial(1, 2, 4) == VectorSpatial(2, 1, 0.5)`.
  It previously returned `a v / |v|²` (the pseudo-inverse), which was a bug.
- **Breaking:** `norm` and `norm²` (`norm2`) return a real number for vectors with complex components (the inner product is Hermitian); they previously returned a `Complex` with zero imaginary part.
- Removed a no-op `@fastmath` from the Euclidean `dot` of `VectorSpatial`.
- Documentation of `norm` and `norm²`: definition, the sign of the squared norm of Lorentz vectors, the `DomainError` for a negative squared norm (e.g., timelike vectors in the mostly-plus convention), and the absence of overflow protection.

### Metrics
- **Breaking:** `ndims` of a metric is now `2`, as for any matrix; it previously returned the dimension `D` of the space (use `numberOfDimensions` for that).
- `MetricMinkowski(Val(D), …)` and `MetricEuclid(Val(D), …)`: type-stable constructors with the dimension given as a `Val`.
  The constructors taking an `Integer` dimension forward to them: they are inferred when the dimension is a constant (e.g., a literal), and no longer allocate or compute eigenvalues.
- Fixed docstrings of `getMetricTensor`, `isMostlyPlus`, `isMostlyMinus`, `isMetricRiemannian`, and `isMetricLorentzian`.

### Units
- `getTime`, `getEnergy`, and `getChargeDensity` keep the floating-point precision of the vector (e.g., `Float32`, with or without `Unitful` units); the speed of light was previously a `Float64` that promoted the result.
  The speed of light is still selected by dispatch on the unit system (UnitToggler.jl), at compile time and without allocations.





---
## 0.6.1 - 2026-12-02

### Added
- Rotations of spatial vectors (`VectorSpatial` only; Lorentz vectors are not accepted).
  Rotations are active: counterclockwise in 2D, right-hand rule about the axis in 3D.
  - `rotate(v, θ)`: 2D rotation.
  - `rotate(v, axis, θ)`: 3D rotation about an axis (Rodrigues formula); the axis need not be normalised and may carry units.
  - `rotate(v, θ, i, j)`: rotation in the plane spanned by the basis vectors `eᵢ` and `eⱼ`, in any dimension.
  - `rotate(v, R)`: application of a rotation matrix.
  - `getRotationMatrix(θ)`, `getRotationMatrix(axis, θ)`, and `getRotationMatrix(from, to)` (smallest rotation mapping one direction onto another, numerically stable for opposite directions).
  - `isRotationMatrix(R)`: checks that a matrix is a proper rotation.
- Angles may be given in radians or as `Unitful` angles (e.g., `90u"°"`), through the new `AngleType`.
- Random spatial vectors, using Julia's `rand` interface (`rand(d)`, `rand(rng, d)`, `rand(rng, d, n)`):
  - `DistributionIsotropic(D)`: uniformly distributed directions.
  - `DistributionUniformBall(D, radius)`: uniform inside a ball.
  - `DistributionUniformBox(lower, upper)`: uniform inside an axis-aligned box.
  - `DistributionCone(axis, halfAngle)`: directions uniform in solid angle within a cone (accurate for very narrow cones).
  - `DistributionGaussian(mean, σ)`: isotropic Gaussian.
  - `DistributionVonMisesFisher(meanDirection, κ)`: directions concentrated around a mean direction (angular resolution, smearing of arrival directions); exact and accurate for very large `κ`.
  - `DistributionLambertian(normal)`: cosine-weighted directions through a surface.
  - `DistributionRotation(D)`: uniformly random (Haar) rotation matrices, in any dimension.
  - Units are propagated to the samples; mixing incompatible units throws an `ArgumentError`.
  - `eltype`, `size`, `length`, and `ndims` describe the samples, as in Distributions.jl: e.g., `ndims(d) == 1` and `size(d) == (D,)` for vector distributions, and `ndims(d) == 2` and `size(d) == (D, D)` for `DistributionRotation`; the spatial dimension is given by `numberOfDimensions(d)`.
  - Distributions behave as scalars in broadcasting.
  - New distributions can be added by sub-typing `AbstractVectorDistribution`.
- Coordinate systems for spatial vectors (physics convention: polar angle from the z axis, azimuth from the x axis):
  - `getPolarAngle`, `getAzimuthalAngle`;
  - `getPolarCoordinates`, `getSphericalCoordinates`, `getCylindricalCoordinates` (named tuples, keeping units);
  - `fromPolarCoordinates`, `fromSphericalCoordinates`, `fromCylindricalCoordinates`.
- Geometry of spatial vectors:
  - `getAngleBetween(u, v)`: angle between two vectors in any dimension (e.g., pitch angle), accurate also for tiny angles and angles close to π;
  - `getParallelComponent(v, direction)` and `getPerpendicularComponent(v, direction)`;
  - `normalize(v)`: unit vector.
- Geometry of Lorentz vectors:
  - `isTimelike`, `isSpacelike`, `isLightlike`: causal character, independent of the signature convention, with a tolerance for rounding errors;
  - `getSpacetimeInterval(x1, x2)`: squared interval between two events.
- `AbstractLorentzVector`: common supertype of `VectorLorentz`, `FourPosition`, `FourVelocity`, `FourMomentum`, and `FourCurrentDensity`.
- `julia = "1.11"` compatibility bound.

### Fixed
- The inner product of two Lorentz vectors of different types (e.g., `dot(p::FourMomentum, x::FourPosition)`, or `VectorLorentz` with any four-vector) silently used the Euclidean product instead of the Minkowski one.
  It now uses the Minkowski product, consistently with same-type products.
- Metrics are validated on construction, instead of silently accepting matrices that are not metrics of the given kind:
  - `MetricEuclid` requires a symmetric, positive-definite matrix;
  - `MetricMinkowski` requires a symmetric, non-degenerate Lorentzian matrix with time as the last coordinate. In particular, a Minkowski metric written with time first (e.g., `Diagonal([-1, 1, 1, 1])`) is no longer misinterpreted as mostly-minus with time last.
- Vectors whose components mix physical dimensions (e.g., `FourPosition(1u"kg", 0u"m", 0u"m", 1u"m")`) are rejected with an `ArgumentError`, instead of being built with an abstract element type.
- `getSpatialPart` is type stable and does not allocate memory. As a consequence, the default (metric-free) `dot` and `norm` of Lorentz vectors are about 2000 times faster.
- The tensor of `MetricEuclid` and `MetricMinkowski` is stored with a concrete type, making contractions with a metric about 100 times faster.

### Changed
- Unit-system dispatch now uses [UnitToggler.jl](https://github.com/rafaelab/UnitToggler.jl), split from Cosmonstants.jl, which still provides the physical constants:
  - `getTime`, `getEnergy`, and `getChargeDensity` take the speed of light from `getUnitSystemModule(getUnitSystem(T))`, a single method each instead of separate unitless and unitful methods;
  - non-real, unitless components (e.g., complex numbers) throw an `ArgumentError` instead of a `MethodError`;
  - requires Cosmonstants.jl ≥ 1.5 and UnitToggler.jl 0.2 (not registered; fetched via `[sources]`).
- **Breaking:** operations between vectors of incompatible kinds now throw an `ArgumentError` instead of silently falling back to generic array methods:
  - `dot` between a spatial and a Lorentz vector (previously a Euclidean product);
  - `+` and `-` between different vector types, e.g., `FourPosition + FourMomentum` or `FourPosition - VectorLorentz` (previously a plain `Vector`).
  Convert one of the operands explicitly, e.g., `FourPosition(v)`.
- **Breaking:** vectors built from an `AbstractVector` or from individual numbers are stored as immutable `SVector`s instead of `MVector`s, so that operations do not allocate memory.
  `setindex!` requires mutable storage: pass an `MVector` explicitly (e.g., `VectorSpatial(MVector(1., 2.))`) to obtain a mutable vector.
  Since four-vectors no longer share mutable storage, `FourMomentum(v)` can no longer be modified through `v`.
- **Breaking:** `MetricEuclid` and `MetricMinkowski` have an additional type parameter `L = D * D` (e.g., `MetricMinkowski{4, Float64, MostlyPlus, 16}`).
- `dot`, `getSpatialPart`, and `getTemporalPart` are defined once on `AbstractLorentzVector`, and vector arithmetic once on `AbstractPhysicalVector`, instead of separately for each vector type.
  Four-vectors support the same arithmetic as before; the non-covariant component-wise operations with scalars (`v + a`, `a - v`, `a / v`, ...) remain available for `VectorSpatial` and `VectorLorentz` only.
- `getSpatialPart` and `getTemporalPart` with a metric argument now also accept four-vectors, not only `VectorLorentz`.
- Tests use `FieldError` for invalid field access on Julia ≥ 1.12.

---
## 0.5.2

- Earlier releases; see the git history.
