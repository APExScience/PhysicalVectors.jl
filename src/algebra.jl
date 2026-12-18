export
	dot,
	cross,
	norm2,
	norm,
	norm²


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	dot

Defines the `dot` function, which is typically used to compute the dot product of two vectors. 
This is a placeholder definition and should be extended with specific methods for the desired types.
"""
function dot 
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	cross

Defines the `cross` function commonly used for vector products. 
This is a placeholder definition and should be extended with specific methods for the desired types.
"""
function cross 
end


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	norm2(v::AbstractPhysicalVector{D, T}) -> real(T)²
	norm2(v::AbstractPhysicalVector{D, T}, m::AbstractMetric{D, U, S}) -> real(T)²
	norm²(args...) -> real(T)²

Compute the squared norm of a vector, i.e., the inner product of the vector with itself, ``\|v\|^2 = \langle v, v \rangle``.
Without a metric, the Euclidean product is used for `VectorSpatial` and the mostly-plus Minkowski product for Lorentz vectors (see `dot`); with a metric `m`, ``\langle v, v \rangle = v^\dagger g v``.
For Lorentz vectors, the result is negative for timelike vectors in the mostly-plus convention (and for spacelike vectors in the mostly-minus one).
For complex components, the inner product is Hermitian, so the result is real; its imaginary part, zero up to rounding, is discarded.

# Input
- `v` [`AbstractPhysicalVector`]: the vector
- `m` [`AbstractMetric`]: the metric used to compute the inner product (optional)

# Output
- `real(T)` squared (e.g., `Float64`, or a `Unitful` quantity in squared units): the squared norm of `v`
"""
@inline norm2(v::AbstractPhysicalVector) = real(dot(v, v))
@inline norm2(v::AbstractPhysicalVector{D, T}, m::AbstractMetric{D, U, S}) where {D, T, U, S} = real(dot(v, v, m))

const norm² = norm2


# ----------------------------------------------------------------------------------------------- #
#
@doc raw"""
	norm(v::AbstractPhysicalVector{D, T}) -> real(T)
	norm(v::AbstractPhysicalVector{D, T}, m::AbstractMetric{D, U, S}) -> real(T)

Compute the norm of a vector, ``\|v\| = \sqrt{\langle v, v \rangle}``, i.e., the square root of [`norm2`](@ref).
For a Lorentz vector, this is only defined when ``\langle v, v \rangle \geq 0``: spacelike or lightlike vectors in the mostly-plus convention (the default without a metric), timelike or lightlike vectors in the mostly-minus one.
For complex components, the result is real.
The squares of the components are summed directly, without rescaling, so components with magnitude above about the square root of the largest finite floating-point number (≈ 1.3 × 10¹⁵⁴ for `Float64`) overflow to `Inf`.

# Input
- `v` [`AbstractPhysicalVector`]: the vector
- `m` [`AbstractMetric`]: the metric used to compute the inner product (optional)

# Output
- `real(T)`: the norm of `v`

# Exceptions
- `DomainError` if ``\langle v, v \rangle < 0`` (e.g., a timelike Lorentz vector without a metric)
"""
@inline norm(v::AbstractPhysicalVector) = sqrt(norm²(v))
@inline norm(v::AbstractPhysicalVector, metric::AbstractMetric) = sqrt(norm²(v, metric))


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	throwIncompatibleVectors(operation::String, v1::AbstractPhysicalVector, v2::AbstractPhysicalVector)

Guards for physical vectors of incompatible kinds.
Without these, mixed calls fall through to the generic `AbstractVector` methods of `Base` and `LinearAlgebra`, which silently ignore the metric (e.g., a Euclidean `dot` between a spatial and
a Lorentz vector) or return plain arrays (e.g., `FourPosition + FourMomentum`).
Compatible combinations are handled by more specific methods defined for each vector type.
"""
@noinline throwIncompatibleVectors(operation::String, v1::AbstractPhysicalVector, v2::AbstractPhysicalVector) = begin
	throw(ArgumentError("`$(operation)` is not defined between $(nameof(typeof(v1))) and $(nameof(typeof(v2))); convert one of them explicitly."))
end

dot(v1::AbstractPhysicalVector, v2::AbstractPhysicalVector) = throwIncompatibleVectors("dot", v1, v2)
dot(v1::AbstractPhysicalVector, v2::AbstractPhysicalVector, ::AbstractMetric) = throwIncompatibleVectors("dot", v1, v2)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	+(v1::AbstractPhysicalVector, v2::AbstractPhysicalVector)
	-(v1::AbstractPhysicalVector, v2::AbstractPhysicalVector)
	+(v::AbstractPhysicalVector), -(v::AbstractPhysicalVector)
	*(v::AbstractPhysicalVector, a::Number), *(a::Number, v::AbstractPhysicalVector)
	/(v::AbstractPhysicalVector, a::Number)

Vector-space operations, defined once for all physical vectors.
The result has the same kind as the input (e.g., `FourMomentum + FourMomentum` is a `FourMomentum`), with the element type promoted as needed.
Adding or subtracting vectors of different kinds (e.g., `FourPosition + FourMomentum`) throws an `ArgumentError`.

`VectorSpatial` and `VectorLorentz` additionally support the component-wise operations `v + a`, `a + v`, `v - a`, `a - v`, and `a / v` with a scalar `a`.
"""
@inline Base.:(+)(v1::AbstractPhysicalVector, v2::AbstractPhysicalVector) = begin
	getVectorKind(v1) === getVectorKind(v2) || throwIncompatibleVectors("+", v1, v2)
	length(v1) == length(v2) || throw(DimensionMismatch("Vector dimensions do not match."))
	return rebuildVector(v1, getComponents(v1) + getComponents(v2))
end

@inline Base.:(-)(v1::AbstractPhysicalVector, v2::AbstractPhysicalVector) = begin
	getVectorKind(v1) === getVectorKind(v2) || throwIncompatibleVectors("-", v1, v2)
	length(v1) == length(v2) || throw(DimensionMismatch("Vector dimensions do not match."))
	return rebuildVector(v1, getComponents(v1) - getComponents(v2))
end

@inline Base.:(+)(v::AbstractPhysicalVector) = v
@inline Base.:(-)(v::AbstractPhysicalVector) = rebuildVector(v, -getComponents(v))
@inline Base.:(*)(v::AbstractPhysicalVector, a::Number) = rebuildVector(v, getComponents(v) * a)
@inline Base.:(*)(a::Number, v::AbstractPhysicalVector) = rebuildVector(v, a * getComponents(v))
@inline Base.:(/)(v::AbstractPhysicalVector, a::Number) = rebuildVector(v, getComponents(v) / a)


@doc """
	VectorWithScalarOperations

Vector types that support component-wise operations with scalars (`v + a`, `a - v`, `a / v`, ...).
These operations are not covariant, so they are not provided for physical four-vectors such as `FourMomentum`.
This type is *not* exported, as it is intended for internal use within the package.
"""
const VectorWithScalarOperations = Union{VectorSpatial, VectorLorentz}

@inline Base.:(+)(v::VectorWithScalarOperations, a::Number) = rebuildVector(v, getComponents(v) .+ a)
@inline Base.:(+)(a::Number, v::VectorWithScalarOperations) = rebuildVector(v, a .+ getComponents(v))
@inline Base.:(-)(v::VectorWithScalarOperations, a::Number) = rebuildVector(v, getComponents(v) .- a)
@inline Base.:(-)(a::Number, v::VectorWithScalarOperations) = rebuildVector(v, a .- getComponents(v))
@inline Base.:(/)(a::Number, v::VectorWithScalarOperations) = rebuildVector(v, a ./ getComponents(v))


# ----------------------------------------------------------------------------------------------- #
#