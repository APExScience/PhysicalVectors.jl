export
	normalize,
	getAngleBetween,
	getParallelComponent,
	getPerpendicularComponent,
	isTimelike,
	isSpacelike,
	isLightlike,
	getSpacetimeInterval



###################################################################################################
#                                       spatial geometry                                          #
###################################################################################################

@doc """
	normalize(v::VectorSpatial) -> VectorSpatial

Return the unit vector pointing along `v`.
Units cancel, so the result is dimensionless.
Throws an `ArgumentError` for a zero vector.
"""
@inline LinearAlgebra.normalize(v::VectorSpatial) = VectorSpatial(restoreStorage(getComponents(v), getUnitAxis(v)))


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getAngleBetween(u::VectorSpatial, v::VectorSpatial) -> AbstractFloat

Compute the angle (in radians, in `[0, π]`) between two spatial vectors of any dimension.
For instance, the pitch angle of a charged particle is the angle between its velocity and the magnetic field.

The angle is computed as `2 atan(|û - v̂|, |û + v̂|)`, with `û` and `v̂` the unit vectors.
Unlike `acos(û ⋅ v̂)`, this is accurate for all angles, including very small ones and angles close to π.

# Input
- `u`, `v` [`VectorSpatial`]: the two vectors (non-zero; they may carry different units)

# Output
- `AbstractFloat`: the angle between `u` and `v`
"""
@inline getAngleBetween(u::VectorSpatial, v::VectorSpatial) = begin
	length(u) == length(v) || throw(DimensionMismatch("Vector dimensions do not match."))
	a = getUnitAxis(u)
	b = getUnitAxis(v)
	return 2 * atan(norm(a - b), norm(a + b))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getParallelComponent(v::VectorSpatial, direction::VectorSpatial) -> VectorSpatial
	getPerpendicularComponent(v::VectorSpatial, direction::VectorSpatial) -> VectorSpatial

Decompose `v` into its components parallel and perpendicular to `direction`, such that `v = parallel + perpendicular`.
For instance, the velocity of a charged particle can be decomposed with respect to the magnetic field, the perpendicular part being responsible for the gyration.
Only the direction of `direction` matters (its norm and units are irrelevant).

# Input
- `v` [`VectorSpatial`]: the vector to be decomposed
- `direction` [`VectorSpatial`]: the reference direction (non-zero)

# Output
- `VectorSpatial`: the parallel or perpendicular component of `v`, with the units of `v`
"""
@inline getParallelComponent(v::VectorSpatial, direction::VectorSpatial) = begin
	length(v) == length(direction) || throw(DimensionMismatch("Vector dimensions do not match."))
	b = getUnitAxis(direction)
	u = SVector(getComponents(v))
	return VectorSpatial(restoreStorage(getComponents(v), dot(b, u) * b))
end

@inline getPerpendicularComponent(v::VectorSpatial, direction::VectorSpatial) = begin
	length(v) == length(direction) || throw(DimensionMismatch("Vector dimensions do not match."))
	b = getUnitAxis(direction)
	u = SVector(getComponents(v))
	return VectorSpatial(restoreStorage(getComponents(v), u - dot(b, u) * b))
end



###################################################################################################
#                                      Lorentzian geometry                                        #
###################################################################################################

@doc """
	getCausalSign(v::AbstractLorentzVector, [m::AbstractMetric]; rtol) -> Int

Classify a Lorentz vector by the sign of its squared norm in the mostly-plus convention:
`-1` for timelike, `0` for lightlike, and `+1` for spacelike vectors.
The squared norm is considered zero if its magnitude does not exceed `rtol` times the sum of the squares of the components.
"""
@inline getCausalSign(v::AbstractLorentzVector, squareMostlyPlus::Number, rtol::Real) = begin
	tolerance = rtol * sum(abs2, getComponents(v))
	squareMostlyPlus < -tolerance && return -1
	squareMostlyPlus > tolerance && return 1
	return 0
end

@inline getCausalSign(v::AbstractLorentzVector; rtol::Real = getDefaultCausalTolerance(v)) = begin
	return getCausalSign(v, dot(v, v), rtol)
end

@inline getCausalSign(v::AbstractLorentzVector, m::AbstractMetric; rtol::Real = getDefaultCausalTolerance(v)) = begin
	isMetricLorentzian(m) || throw(ArgumentError("The causal character of a vector is only defined for Lorentzian metrics."))
	return getCausalSign(v, getMetricSignatureSign(m) * dot(v, v, m), rtol)
end

@inline getDefaultCausalTolerance(v::AbstractLorentzVector) = sqrt(eps(numericType(eltype(v))))


@doc """
	isTimelike(v::AbstractLorentzVector, [m::AbstractMetric]; rtol) -> Bool
	isSpacelike(v::AbstractLorentzVector, [m::AbstractMetric]; rtol) -> Bool
	isLightlike(v::AbstractLorentzVector, [m::AbstractMetric]; rtol) -> Bool

Determine the causal character of a Lorentz vector, i.e., whether it lies inside the light cone (timelike, e.g., the four-momentum of a massive particle), outside it (spacelike), or on it (lightlike or null, e.g., the four-momentum of a photon).
This does not depend on the signature convention of the metric.
Without a metric, the default Minkowski metric is used.

The squared norm `v ⋅ v` is compared with zero up to a relative tolerance `rtol` (by default, the square root of the machine epsilon), relative to the sum of the squares of the components.
With this definition, the zero vector is lightlike.

A massive particle therefore also counts as lightlike if its Lorentz factor exceeds about `1 / √(2 rtol)`, i.e., `γ ≈ 5.8 × 10³` for `Float64` and `γ ≈ 38` for `Float32` with the default tolerance.
For ultra-relativistic particles (e.g., cosmic rays), pass a smaller tolerance: `rtol = 8eps()` extends the range to `γ ≈ 1.7 × 10⁷` for `Float64`, provided that the components are accurate to rounding.
For `γ` above about `1 / √eps` (`7 × 10⁷` for `Float64`), the mass is lost in the rounding of the components, and no tolerance can recover it.

# Input
- `v` [`AbstractLorentzVector`]: the vector
- `m` [`AbstractMetric`]: optional Lorentzian metric
- `rtol` [`Real`]: relative tolerance for the vector to be considered lightlike (default: square root of the machine epsilon)

# Output
- `Bool`
"""
@inline isTimelike(v::AbstractLorentzVector, args...; kwargs...) = getCausalSign(v, args...; kwargs...) == -1
@inline isSpacelike(v::AbstractLorentzVector, args...; kwargs...) = getCausalSign(v, args...; kwargs...) == 1
@inline isLightlike(v::AbstractLorentzVector, args...; kwargs...) = getCausalSign(v, args...; kwargs...) == 0


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getSpacetimeInterval(x1::AbstractLorentzVector, x2::AbstractLorentzVector, [m::AbstractMetric]) -> Number

Compute the squared spacetime interval `Δs² = Δx ⋅ Δx` between two events, with `Δx = x2 - x1`.
Without a metric, the default (mostly-plus) Minkowski metric is used, so that `Δs² < 0` for timelike separations; the proper time between the events is then `sqrt(-Δs²) / c`.
With a mostly-minus metric, the sign is reversed.
Both events must be of the same kind (e.g., two `FourPosition`s).

# Input
- `x1`, `x2` [`AbstractLorentzVector`]: the two events
- `m` [`AbstractMetric`]: optional metric

# Output
- `Number`: the squared interval, with units of the components squared
"""
@inline getSpacetimeInterval(x1::AbstractLorentzVector, x2::AbstractLorentzVector) = norm2(x2 - x1)
@inline getSpacetimeInterval(x1::AbstractLorentzVector, x2::AbstractLorentzVector, m::AbstractMetric) = norm2(x2 - x1, m)


# ----------------------------------------------------------------------------------------------- #
