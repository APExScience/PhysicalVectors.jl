export
	getMetricTensor,
	getMetricSignatureSign,
	isMostlyMinus,
	isMostlyPlus,
	isMetricLorentzian,
	isMetricRiemannian

public 
	AbstractMetric




###################################################################################################
#                                        type definitions                                         #
###################################################################################################

@doc """
	AbstractMetric{D, T, S} <: AbstractMatrix{T}

An abstract type representing a metric tensor in a `D`-dimensional space with elements of type `T`.
This type is a subtype of `AbstractMatrix{T}`, indicating that it behaves like a matrix and can  be used to define geometric properties such as distances and angles in a given space.

# Parameters
- `D`: dimensionality of the space 
- `T`: element type of the metric tensor 
- `S`: metric signature convention (e.g., MostlyPlus, MostlyMinus)

This type is intended to be extended by concrete implementations of specific metrics.
"""
abstract type AbstractMetric{D, T, S} <: AbstractMatrix{T} end



###################################################################################################
#                                     define `Base` methods                                       #
###################################################################################################


Base.length(::AbstractMetric{D, T, S}) where {D, T, S} = D * D

Base.size(::AbstractMetric{D, T, S}) where {D, T, S} = (D, D)

Base.eltype(::AbstractMetric{D, T, S}) where {D, T, S} = T

Base.getindex(m::AbstractMetric, i::Integer, j::Integer) = m.tensor[i, j]

Base.IndexStyle(::Type{<: AbstractMetric}) = IndexCartesian()



###################################################################################################
#                                   metric-related methods                                        #
###################################################################################################



@inline numberOfDimensions(::AbstractMetric{D, T, S}) where {D, T, S} = D


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getMetricTensor(m::AbstractMetric{D, T, S}) -> SMatrix{D, D, T}

Retrieve the metric tensor from an `AbstractMetric` object.

# Input
- `m` [`AbstractMetric{D, T, S}`]: an instance of a subtype of `AbstractMetric`, where `D` is the dimensionality, `T` is the element type of the metric tensor, and `S` is the metric signature.

# Output
- `SMatrix{D, D, T}`: the metric tensor associated with the given `AbstractMetric` object.
"""
@inline getMetricTensor(m::AbstractMetric{D, T, S}) where {D, T, S} = m.tensor


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	isMostlyPlus(m::AbstractMetric) -> Bool

Determines whether the signature convention of a metric is "mostly plus".
A Riemannian metric (e.g., `MetricEuclid`) counts as "mostly plus", since all its signs are positive.

# Input
- `m` [`AbstractMetric`]: metric object

# Output
- `true` if the metric is "mostly plus" or Riemannian
- `false` if the metric is "mostly minus"
"""
@inline isMostlyPlus(::AbstractMetric{D, T, MetricSignatureRiemannian}) where {D, T} = true
@inline isMostlyPlus(::AbstractMetric{D, T, MetricSignatureLorentzian{MostlyPlus}}) where {D, T} = true
@inline isMostlyPlus(::AbstractMetric{D, T, MetricSignatureLorentzian{MostlyMinus}}) where {D, T} = false


@doc """
	isMostlyMinus(m::AbstractMetric) -> Bool

Determines whether the signature convention of a metric is "mostly minus".
A Riemannian metric (e.g., `MetricEuclid`) is not "mostly minus", since all its signs are positive.

# Input
- `m` [`AbstractMetric`]: metric object

# Output
- `true` if the metric is "mostly minus"
- `false` if the metric is "mostly plus" or Riemannian
"""
@inline isMostlyMinus(::AbstractMetric{D, T, MetricSignatureRiemannian}) where {D, T} = false
@inline isMostlyMinus(::AbstractMetric{D, T, MetricSignatureLorentzian{MostlyPlus}}) where {D, T} = false
@inline isMostlyMinus(::AbstractMetric{D, T, MetricSignatureLorentzian{MostlyMinus}}) where {D, T} = true


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getMetricSignatureSign(::AbstractMetric)
	getMetricSignatureSign(::Type{AbstractMetric})

Retrieves the signature sign of the metric.

# Output
- `+1` for "mostly plus" convention
- `-1` for "mostly minus" convention
"""
@inline getMetricSignatureSign(::Type{<: AbstractMetric{D, T, MetricSignatureRiemannian}}) where {D, T} = T(1)
@inline getMetricSignatureSign(::Type{<: AbstractMetric{D, T, MetricSignatureLorentzian{MostlyPlus}}}) where {D, T} = T(1)
@inline getMetricSignatureSign(::Type{<: AbstractMetric{D, T, MetricSignatureLorentzian{MostlyMinus}}}) where {D, T} = T(-1)
getMetricSignatureSign(m::AbstractMetric) = getMetricSignatureSign(typeof(m))


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	isMetricRiemannian(m::AbstractMetric{D, T, S}) -> Bool

Determines whether the given metric is Riemannian, based on its signature.

# Input
- `m` [`AbstractMetric`]: an instance of a subtype of `AbstractMetric`, where `D` is the dimensionality, `T` is the type of the metric tensor, and `S` is the metric signature convention.

# Output
- `true` if the metric is Riemannian
- `false` if the metric is Lorentzian
"""
@inline isMetricRiemannian(::AbstractMetric{D, T, MetricSignatureRiemannian}) where {D, T} = true
@inline isMetricRiemannian(::AbstractMetric{D, T, MetricSignatureLorentzian{S}}) where {D, T, S} = false


@doc """
	isMetricLorentzian(m::AbstractMetric{D, T, S}) -> Bool

Determines whether the given metric is Lorentzian, based on its signature.

# Input
- `m` [`AbstractMetric`]: an instance of a subtype of `AbstractMetric`, where `D` is the dimensionality, `T` is the type of the metric tensor, and `S` is the metric signature convention.

# Output
- `true` if the metric is Lorentzian
- `false` if the metric is Riemannian
"""
@inline isMetricLorentzian(::AbstractMetric{D, T, MetricSignatureRiemannian}) where {D, T} = false
@inline isMetricLorentzian(::AbstractMetric{D, T, MetricSignatureLorentzian{S}}) where {D, T, S} = true


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getMetricEigenvalueSigns(m::AbstractMatrix) -> (nPositive, nNegative)

Validate a candidate metric tensor and count its positive and negative eigenvalues, which define its signature.
Throws a `DimensionMismatch` if `m` is not square, and an `ArgumentError` if it is empty, not symmetric, or degenerate (zero eigenvalue), or has elements that are not finite.
The axes are first rescaled (see `equilibrateMetric`), which does not change the signature, so that coordinates with very different units are accepted, e.g., `diag(1, 1, 1, -c²)` in S.I. units.
Symmetry and degeneracy are then checked up to a relative tolerance equal to the square root of the machine epsilon.
An axis whose elements are all tiny cannot be distinguished from one in small units: a coordinate singularity blurred by rounding, e.g., `diag(1, 1, sin(π)^2, -1)`, is not detected as degenerate.
Validation only happens when a metric is constructed, so it does not affect the performance of computations.
This function is *not* exported, as it is intended for internal use within the package.
"""
function getMetricEigenvalueSigns(m::AbstractMatrix)
	d = size(m, 1)
	size(m) == (d, d) || throw(DimensionMismatch("Matrix must be square."))
	d > 0 || throw(ArgumentError("A metric needs at least one dimension."))

	M = float.(Matrix(m))
	tolerance = sqrt(eps(real(eltype(M))))
	all(isfinite, M) || throw(ArgumentError("The elements of a metric tensor must be finite."))
	M = equilibrateMetric(M)
	isapprox(M, transpose(M); rtol = tolerance) || throw(ArgumentError("A metric tensor must be symmetric."))

	λ = eigvals(Symmetric(M))
	scale = maximum(abs, λ)
	nPositive = count(>(tolerance * scale), λ)
	nNegative = count(<(-tolerance * scale), λ)
	nPositive + nNegative == d || throw(ArgumentError("A metric tensor must be non-degenerate (no zero eigenvalues)."))

	return nPositive, nNegative
end


@doc """
	equilibrateMetric(M::AbstractMatrix{<: AbstractFloat}) -> AbstractMatrix

Rescale the axes of a metric tensor, `Mᵢⱼ → Mᵢⱼ / (sᵢ sⱼ)` with `sᵢ > 0`, to remove large differences between their units.
By Sylvester's law of inertia, this preserves the numbers of positive and negative eigenvalues for any `s`.

The rows are first divided by the square roots of their largest magnitudes, and then iteratively by those of the sums of their magnitudes, until all sums are between 0.9 and 1.1 (symmetric Sinkhorn-Knopp iteration).
The number of iterations is limited, since convergence can be slow for some patterns of zeros; the result is then still a valid rescaling, but possibly not the best one.
Throws an `ArgumentError` if a row and the corresponding column are zero, since the metric is then degenerate.
This function is *not* exported, as it is intended for internal use within the package.
"""
function equilibrateMetric(M::AbstractMatrix{<: AbstractFloat})
	# rows and columns are combined, since the symmetry of M is only checked after the rescaling
	combineRows(f, A) = [max(f(abs, view(A, i, :)), f(abs, view(A, :, i))) for i ∈ axes(A, 1)]
	# dividing by the product keeps symmetric matrices exactly symmetric, and nonzero rows nonzero
	rescale(A, s) = A ./ (s .* transpose(s))

	largest = combineRows(maximum, M)
	if any(iszero, largest)
		throw(ArgumentError("A metric tensor must be non-degenerate (no zero eigenvalues)."))
	end
	A = rescale(M, sqrt.(largest))

	for _ ∈ 1 : 1000
		sums = combineRows(sum, A)
		all(x -> 9 ≤ 10x ≤ 11, sums) && break
		A = rescale(A, sqrt.(sums))
	end
	return A
end



###################################################################################################
#                                 implementation of metrics types                                 #
###################################################################################################


include("metric/euclid.jl")
include("metric/minkowski.jl")


# ----------------------------------------------------------------------------------------------- #
