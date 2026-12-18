export 
	MetricMinkowski


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	MetricMinkowski

A structure representing the Minkowski metric in an N-dimensional space.
This metric is parameterised by:
- `D`: the dimensionality of the space 
- `T`: the numeric type of the elements (e.g., `Float64`, `Int64`)

- `S`: the signature convention (`MostlyPlus` or `MostlyMinus`)
- `L`: the number of elements (`D * D`), needed for the tensor to be stored in a concrete type

This type is a subtype of `AbstractMetric{D, T}` and is used to represent and work with Minkowski metrics in a statically-typed manner.
The last element of the metric is the time-dependent one.

# Fields
- `tensor` [`SMatrix{D, D, T, L}`]: a static matrix that defines the Minkowski metric

# Available constructors
- `MetricMinkowski(m::AbstractMatrix{T})`: `m` must be symmetric and Lorentzian, with time as the last coordinate; the signature convention is inferred from the sign of `m[D, D]`
- `MetricMinkowski(d::Integer, ::Type{T}, ::Type{S})`
- `MetricMinkowski(d::Integer, ::Type{S}, ::Type{T})`
- `MetricMinkowski(d::Integer, ::Type{T})`
- `MetricMinkowski(d::Integer, ::Type{S})`
- `MetricMinkowski(d::Integer)`
- `MetricMinkowski(Val(D), ...)`: the same constructors with the dimension as a `Val`, which are type-stable even when `D` is not a compile-time constant at the call site
- `MetricMinkowski()` (1-dimensional default)
The default element type is `Float64` and the default convention is `MostlyPlus`.
With an `Integer` dimension, the result is inferred only if the dimension is a constant that the compiler can propagate (e.g., a literal); otherwise, pass `Val(D)`.
"""
struct MetricMinkowski{D, T, S, L} <: AbstractMetric{D, T, MetricSignatureLorentzian{S}}
	tensor::SMatrix{D, D, T, L}
end

MetricMinkowski(m::AbstractMatrix{T}) where {T} = begin
	nPositive, nNegative = getMetricEigenvalueSigns(m)
	d = size(m, 1)

	# time is the last coordinate: its diagonal entry fixes the convention, and it must be the
	# only eigenvalue of that sign (otherwise the matrix is not Lorentzian with time last)
	temporalCoefficient = m[d, d]
	iszero(temporalCoefficient) && throw(ArgumentError("The temporal diagonal entry must have a nonzero sign."))
	S = temporalCoefficient < 0 ? MostlyPlus : MostlyMinus
	nTemporal = S === MostlyPlus ? nNegative : nPositive
	if nTemporal ≠ 1
		throw(ArgumentError("A Minkowski metric must have exactly one eigenvalue with the sign of its temporal entry m[$(d), $(d)] (time is the last coordinate); got $(nPositive) positive and $(nNegative) negative eigenvalues."))
	end

	return MetricMinkowski{d, T, S, d * d}(SMatrix{d, d, T}(m))
end

MetricMinkowski(::Val{D}, ::Type{T}, ::Type{S}) where {D, T <: AbstractFloat, S <: LorentzianMetricSignatureConvention} = begin
	D isa Integer && D > 0 || throw(ArgumentError("A Minkowski metric needs a positive integer dimension, including the temporal one (got $(D))."))
	s = S <: MostlyPlus ? one(T) : -one(T)
	v = SVector{D, T}(ntuple(i -> i == D ? -s : s, Val(D)))
	return MetricMinkowski{D, T, S, D * D}(diagm(v))
end

@inline MetricMinkowski(d::Integer, ::Type{T}, ::Type{S}) where {T <: AbstractFloat, S <: LorentzianMetricSignatureConvention} = MetricMinkowski(Val(Int(d)), T, S)
@inline MetricMinkowski(d::Integer, ::Type{S}, ::Type{T}) where {T <: AbstractFloat, S <: LorentzianMetricSignatureConvention} = MetricMinkowski(Val(Int(d)), T, S)
@inline MetricMinkowski(d::Integer, ::Type{T}) where {T <: AbstractFloat} = MetricMinkowski(Val(Int(d)), T, MostlyPlus)
@inline MetricMinkowski(d::Integer, ::Type{S}) where {S <: LorentzianMetricSignatureConvention} = MetricMinkowski(Val(Int(d)), Float64, S)
@inline MetricMinkowski(d::Integer) = MetricMinkowski(Val(Int(d)), Float64, MostlyPlus)
@inline MetricMinkowski(::Val{D}, ::Type{S}, ::Type{T}) where {D, T <: AbstractFloat, S <: LorentzianMetricSignatureConvention} = MetricMinkowski(Val(D), T, S)
@inline MetricMinkowski(::Val{D}, ::Type{T}) where {D, T <: AbstractFloat} = MetricMinkowski(Val(D), T, MostlyPlus)
@inline MetricMinkowski(::Val{D}, ::Type{S}) where {D, S <: LorentzianMetricSignatureConvention} = MetricMinkowski(Val(D), Float64, S)
@inline MetricMinkowski(::Val{D}) where {D} = MetricMinkowski(Val(D), Float64, MostlyPlus)
@inline MetricMinkowski() = MetricMinkowski(Val(1), Float64, MostlyPlus)


# ----------------------------------------------------------------------------------------------- #
#
