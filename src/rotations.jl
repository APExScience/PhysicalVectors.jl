export
	getRotationMatrix,
	isRotationMatrix,
	rotate


# ----------------------------------------------------------------------------------------------- #
#
# Conventions
# -----------
# Rotations are *active*: the vector is rotated, not the coordinate system.
# They act on spatial vectors, and on the spatial part of Lorentz vectors, whose temporal component does not change.
# - 2D: a positive angle rotates counterclockwise.
# - 3D: a positive angle rotates counterclockwise about the axis (right-hand rule).
# - ND: a rotation in the plane `(i, j)` by a positive angle rotates the basis vector `eᵢ` towards `eⱼ`.
#   In 3D, the planes (1, 2), (2, 3), and (3, 1) correspond to rotations about z, x, and y.
# Angles are plain numbers in radians or dimensionless `Unitful` quantities (e.g., `90u"°"`).
#


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getUnitAxis(axis::VectorSpatial) -> SVector

Return the dimensionless unit vector pointing along `axis`.
Throws an `ArgumentError` for a zero vector.
This function is neither exported nor public, as it is intended for internal use within the package.
"""
@inline getUnitAxis(axis::VectorSpatial) = begin
	n = norm(axis.vector)
	iszero(n) && throw(ArgumentError("The direction of a zero vector is undefined."))
	return SVector(axis.vector) / n
end


@doc """
	crossProductMatrix(w::StaticVector{3}) -> SMatrix{3, 3}

Return the skew-symmetric matrix `[w]×` such that `[w]× * u == cross(w, u)`.
This function is neither exported nor public, as it is intended for internal use within the package.
"""
@inline crossProductMatrix(w::StaticVector{3}) = begin
	o = zero(w[1])
	return SMatrix{3, 3}(o, w[3], -w[2], -w[3], o, w[1], w[2], -w[1], o)
end


@doc """
	restoreStorage(original::StaticVector, result::StaticVector) -> StaticVector

Return `result` stored in the same kind of static vector as `original` (e.g., `SVector` or `MVector`), so that rotated vectors keep the mutability of their input.
This function is neither exported nor public, as it is intended for internal use within the package.
"""
@inline restoreStorage(original::StaticVector{D}, result::StaticVector{D}) where {D} = similar_type(original, eltype(result))(result)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getRotationMatrix(θ) -> SMatrix{2, 2}
	getRotationMatrix(axis::VectorSpatial{3}, θ) -> SMatrix{3, 3}
	getRotationMatrix(from::VectorSpatial{3}, to::VectorSpatial{3}) -> SMatrix{3, 3}

Build a rotation matrix (proper orthogonal: `R' * R == I` and `det(R) == 1`).
1. `getRotationMatrix(θ)`: 2D counterclockwise rotation by the angle `θ`.
2. `getRotationMatrix(axis, θ)`: 3D rotation by the angle `θ` about `axis` (right-hand rule), via the Rodrigues formula.
The axis does not need to be normalised, and may carry units.
3. `getRotationMatrix(from, to)`: 3D rotation that maps the direction of `from` onto the direction of `to`.
Whenever the two directions are not opposite, this is the smallest such rotation (about `from × to`).
For exactly opposite directions, the rotation is by π about an axis perpendicular to `from`.

# Input
- `θ` [`AngleType`]: rotation angle (radians, or a `Unitful` angle)
- `axis` [`VectorSpatial{3}`]: rotation axis
- `from`, `to` [`VectorSpatial{3}`]: directions to be aligned (need not be normalised)

# Output
- `SMatrix`: the rotation matrix
"""
@inline getRotationMatrix(θ::AngleType) = begin
	s, c = sincos(toRadians(θ))
	return SMatrix{2, 2}(c, s, -s, c)
end

function getRotationMatrix(axis::VectorSpatial{3}, θ::AngleType)
	k = getUnitAxis(axis)
	s, c = sincos(toRadians(θ))
	return c * I + s * crossProductMatrix(k) + (1 - c) * (k * k')
end

function getRotationMatrix(from::VectorSpatial{3}, to::VectorSpatial{3})
	a = getUnitAxis(from)
	b = getUnitAxis(to)
	c = dot(a, b)
	if c ≥ 0
		return getRotationMatrixNonOpposite(a, b, c)
	end

	# For directions in opposite hemispheres, 1 + a⋅b → 0 and the direct formula loses accuracy.
	# Instead, first rotate a by π onto -a (about an axis p ⟂ a), then align -a with b.
	# Choosing p along a × b (when well defined) makes the composition the smallest rotation.
	w = cross(a, b)
	p = w - dot(w, a) * a
	if norm(p) ≤ eps(eltype(p))
		p = cross(a, getLeastAlignedBasisVector(a))
	end
	p = p / norm(p)
	rotationToOpposite = 2 * (p * p') - I

	return getRotationMatrixNonOpposite(-a, b, -c) * rotationToOpposite
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getRotationMatrixNonOpposite(a::SVector{3}, b::SVector{3}, c) -> SMatrix{3, 3}

Smallest rotation mapping the unit vector `a` onto the unit vector `b`, where `c = a ⋅ b ≥ 0`.
Uses `R = I + [w]× + [w]×² / (1 + c)` with `w = a × b`, which is numerically stable for `c ≥ 0`.
"""
@inline getRotationMatrixNonOpposite(a::StaticVector{3}, b::StaticVector{3}, c::Real) = begin
	W = crossProductMatrix(cross(a, b))
	return I + W + (W * W) / (1 + c)
end


@doc """
	getLeastAlignedBasisVector(a::StaticVector{3}) -> SVector{3}

Return the Cartesian basis vector that is the least aligned with `a`, to build a vector perpendicular to `a` robustly.
"""
@inline getLeastAlignedBasisVector(a::StaticVector{3}) = begin
	T = eltype(a)
	i = argmin(abs.(a))
	return SVector{3, T}(i == 1, i == 2, i == 3)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	isRotationMatrix(R::AbstractMatrix; atol) -> Bool

Check whether `R` is a proper rotation matrix, i.e., square, real, orthogonal (`R' * R ≈ I`), and with `det(R) ≈ 1` (no reflection).
Matrices with complex elements are accepted only if their imaginary parts vanish within `atol`.

# Input
- `R` [`AbstractMatrix`]: the matrix to check
- `atol` [`Real`]: absolute tolerance; defaults to the square root of the machine epsilon of the element type

# Output
- `Bool`: `true` if `R` is a rotation matrix
"""
function isRotationMatrix(R::AbstractMatrix; atol::Real = sqrt(eps(float(real(eltype(R))))))
	size(R, 1) == size(R, 2) || return false
	isreal(R) || all(x -> abs(imag(x)) ≤ atol, R) || return false
	return isapprox(R' * R, I; atol = atol) && isapprox(det(R), 1; atol = atol)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	rotate(v::VectorSpatial{2}, θ) -> VectorSpatial{2}
	rotate(v::VectorSpatial{3}, axis::VectorSpatial{3}, θ) -> VectorSpatial{3}
	rotate(v::VectorSpatial{D}, θ, i::Integer, j::Integer) -> VectorSpatial{D}
	rotate(v::VectorSpatial{D}, R::AbstractMatrix) -> VectorSpatial{D}
	rotate(v::AbstractLorentzVector, args...) -> AbstractLorentzVector

Rotate a spatial vector, or the spatial part of a Lorentz vector (active rotation).
1. `rotate(v, θ)`: 2D counterclockwise rotation by `θ`.
2. `rotate(v, axis, θ)`: 3D rotation by `θ` about `axis` (right-hand rule), via the Rodrigues formula
`v cosθ + (k × v) sinθ + k (k ⋅ v)(1 - cosθ)`, with `k` the unit axis.
3. `rotate(v, θ, i, j)`: rotation by `θ` in the plane spanned by the basis vectors `eᵢ` and `eⱼ` (`eᵢ` turns towards `eⱼ`), in any dimension.
4. `rotate(v, R)`: apply a `D × D` rotation matrix, e.g., from `getRotationMatrix`.
`R` is not checked to be a rotation, for performance; use `isRotationMatrix` for that.

The first three forms are computed directly, without building a matrix.
For a Lorentz vector (e.g., `FourMomentum`), `args...` are the same as for a spatial vector with the dimension of its spatial part: `R` is a purely spatial matrix, and `i` and `j` are spatial indices.
The temporal component and the kind of the vector do not change, and neither does its norm.
Units of `v` are preserved, and so is its storage type (`SVector` or `MVector`).

# Input
- `v` [`VectorSpatial`, `AbstractLorentzVector`]: the vector to be rotated
- `θ` [`AngleType`]: rotation angle (radians, or a `Unitful` angle)
- `axis` [`VectorSpatial{3}`]: rotation axis (need not be normalised)
- `i`, `j` [`Integer`]: indices of the basis vectors spanning the rotation plane
- `R` [`AbstractMatrix`]: rotation matrix

# Output
- the rotated vector, of the same kind as `v`
"""
@inline rotate(v::VectorSpatial{2}, θ::AngleType) = begin
	s, c = sincos(toRadians(θ))
	x, y = v.vector
	return VectorSpatial(restoreStorage(v.vector, SVector(c * x - s * y, s * x + c * y)))
end

@inline rotate(v::VectorSpatial{3}, axis::VectorSpatial{3}, θ::AngleType) = begin
	k = getUnitAxis(axis)
	s, c = sincos(toRadians(θ))
	u = SVector(v.vector)
	w = c * u + s * cross(k, u) + ((1 - c) * dot(k, u)) * k
	return VectorSpatial(restoreStorage(v.vector, w))
end

@inline rotate(v::VectorSpatial{D}, θ::AngleType, i::Integer, j::Integer) where {D} = begin
	if ! (1 ≤ i ≤ D && 1 ≤ j ≤ D)
		throw(ArgumentError("The indices of the rotation plane must be between 1 and $(D)."))
	end
	if i == j
		throw(ArgumentError("The indices of the rotation plane must be different."))
	end
	
	s, c = sincos(toRadians(θ))
	u = SVector(v.vector) * one(c)
	ui, uj = u[i], u[j]
	w = setindex(setindex(u, c * ui - s * uj, i), s * ui + c * uj, j)

	return VectorSpatial(restoreStorage(v.vector, w))
end

@inline rotate(v::VectorSpatial{D}, R::AbstractMatrix) where {D} = begin
	if size(R) ≠ (D, D)
		throw(DimensionMismatch("Rotation matrix must be $(D) × $(D) for a $(D)D vector."))
	end
	return VectorSpatial(restoreStorage(v.vector, SMatrix{D, D}(R) * SVector(v.vector)))
end

# only the spatial part of a Lorentz vector is rotated
@inline rotate(v::AbstractLorentzVector{3}, θ::AngleType) = replaceSpatialPart(v, rotate(getSpatialPart(v), θ))
@inline rotate(v::AbstractLorentzVector{4}, axis::VectorSpatial{3}, θ::AngleType) = replaceSpatialPart(v, rotate(getSpatialPart(v), axis, θ))
@inline rotate(v::AbstractLorentzVector, θ::AngleType, i::Integer, j::Integer) = replaceSpatialPart(v, rotate(getSpatialPart(v), θ, i, j))
@inline rotate(v::AbstractLorentzVector, R::AbstractMatrix) = replaceSpatialPart(v, rotate(getSpatialPart(v), R))


@doc """
	replaceSpatialPart(v::AbstractLorentzVector, spatial::VectorSpatial) -> AbstractLorentzVector

Return a vector of the same kind and storage as `v`, with the same temporal component and the given spatial part.
This function is neither exported nor public, as it is intended for internal use within the package.
"""
@inline replaceSpatialPart(v::AbstractLorentzVector, spatial::VectorSpatial) = begin
	t = getTemporalPart(v)
	T = promote_type(eltype(spatial), typeof(t))
	return rebuildVector(v, restoreStorage(getComponents(v), push(T.(SVector(getComponents(spatial))), T(t))))
end


# ----------------------------------------------------------------------------------------------- #
