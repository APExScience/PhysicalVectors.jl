export
	getPolarAngle,
	getAzimuthalAngle,
	getPolarCoordinates,
	getSphericalCoordinates,
	getCylindricalCoordinates,
	fromPolarCoordinates,
	fromSphericalCoordinates,
	fromCylindricalCoordinates


# ----------------------------------------------------------------------------------------------- #
#
# Conventions (physics convention, ISO 80000-2)
# ---------------------------------------------
# - polar angle θ: angle from the +z axis, in [0, π]
# - azimuthal angle φ: angle from the +x axis towards the +y axis, in (-π, π]
# - spherical coordinates (r, θ, φ); cylindrical coordinates (ρ, φ, z); polar coordinates (r, φ)
# Angles are returned in radians; inputs may be in radians or `Unitful` angles (e.g., `30u"°"`).
# Coordinates are returned as named tuples, which can also be destructured: `r, θ, φ = ...`.
#


###################################################################################################
#                                    Cartesian → curvilinear                                      #
###################################################################################################

@doc """
	getPolarAngle(v::VectorSpatial{3}) -> AbstractFloat

Compute the polar angle `θ ∈ [0, π]` of a 3D vector, measured from the +z axis.
It is undefined for the zero vector, for which `0` is returned.
"""
@inline getPolarAngle(v::VectorSpatial{3}) = begin
	x, y, z = getComponents(v)
	return computeAngleFromAxis(hypot(x, y), z)
end


@doc """
	getAzimuthalAngle(v::VectorSpatial{2}) -> AbstractFloat
	getAzimuthalAngle(v::VectorSpatial{3}) -> AbstractFloat

Compute the azimuthal angle `φ ∈ (-π, π]` of a 2D or 3D vector, measured from the +x axis towards the +y axis.
Use `mod2pi` to obtain an angle in `[0, 2π)`.
It is undefined for vectors along the z axis and for the zero vector, for which `0` is returned.
"""
@inline getAzimuthalAngle(v::Union{VectorSpatial{2}, VectorSpatial{3}}) = computeAngleFromAxis(v[2], v[1])


@doc """
	computeAngleFromAxis(y, x) -> AbstractFloat

Compute `atan(y, x)`, treating negative zeros as positive ones, so that equal vectors have equal angles (e.g., `π` rather than `-π` for `y = -0.0` and `x < 0`).
This function is neither exported nor public, as it is intended for internal use within the package.
"""
@inline computeAngleFromAxis(y::Number, x::Number) = atan(y + zero(y), x + zero(x)) # -0.0 + 0.0 = 0.0


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getPolarCoordinates(v::VectorSpatial{2}) -> (r, φ)
	getSphericalCoordinates(v::VectorSpatial{3}) -> (r, θ, φ)
	getCylindricalCoordinates(v::VectorSpatial{3}) -> (ρ, φ, z)

Convert a Cartesian vector into polar, spherical, or cylindrical coordinates.
The result is a named tuple; lengths keep the units of `v` and angles are in radians.

# Input
- `v` [`VectorSpatial`]: the vector

# Output
- `NamedTuple`: the coordinates, e.g., `(r = ..., θ = ..., φ = ...)` for spherical coordinates
"""
@inline getPolarCoordinates(v::VectorSpatial{2}) = (r = hypot(v[1], v[2]), φ = getAzimuthalAngle(v))

@inline getSphericalCoordinates(v::VectorSpatial{3}) = begin
	x, y, z = getComponents(v)
	ρ = hypot(x, y)
	return (r = hypot(ρ, z), θ = computeAngleFromAxis(ρ, z), φ = computeAngleFromAxis(y, x))
end

@inline getCylindricalCoordinates(v::VectorSpatial{3}) = begin
	x, y, z = getComponents(v)
	return (ρ = hypot(x, y), φ = computeAngleFromAxis(y, x), z = z)
end



###################################################################################################
#                                    curvilinear → Cartesian                                      #
###################################################################################################

@doc """
	fromPolarCoordinates(r, φ) -> VectorSpatial{2}
	fromSphericalCoordinates(r, θ, φ) -> VectorSpatial{3}
	fromCylindricalCoordinates(ρ, φ, z) -> VectorSpatial{3}

Build a Cartesian vector from polar, spherical, or cylindrical coordinates (see the conventions above).

# Input
- `r`, `ρ`, `z` [`Number`]: lengths, possibly with units (`ρ` and `z` must have the same physical dimensions)
- `θ`, `φ` [`AngleType`]: polar and azimuthal angles, in radians or as `Unitful` angles

# Output
- `VectorSpatial`: the Cartesian vector, with the units of the lengths
"""
@inline fromPolarCoordinates(r::Number, φ::AngleType) = begin
	sφ, cφ = sincos(toRadians(φ))
	return VectorSpatial(SVector(r * cφ, r * sφ))
end

@inline fromSphericalCoordinates(r::Number, θ::AngleType, φ::AngleType) = begin
	sθ, cθ = sincos(toRadians(θ))
	sφ, cφ = sincos(toRadians(φ))
	return VectorSpatial(SVector(r * sθ * cφ, r * sθ * sφ, r * cθ))
end

@inline fromCylindricalCoordinates(ρ::Number, φ::AngleType, z::Number) = begin
	sφ, cφ = sincos(toRadians(φ))
	T = getCommonFloatType(typeof(ρ * cφ), typeof(z), "radial and axial coordinates")
	return VectorSpatial(SVector{3, T}(ρ * cφ, ρ * sφ, z))
end


# ----------------------------------------------------------------------------------------------- #
