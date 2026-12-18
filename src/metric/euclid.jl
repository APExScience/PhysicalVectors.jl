export 
	MetricEuclid


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	MetricEuclid

A structure representing an Euclidean metric in `D`-dimensional space. 
This metric is parameterised by:
- `D`: the dimensionality of the space
- `T`: the numeric type of the elements (e.g., `Float64`)
- `L`: the number of elements (`D * D`), needed for the tensor to be stored in a concrete type
This type is a subtype of `AbstractMetric{N, T}` and is used to represent and work with Euclidean metrics in a statically-typed manner.

# Fields
- `tensor` [`SMatrix{D, D, T, L}`]: a static matrix that defines the Euclidean metric

# Available constructors
- `MetricEuclid(m::AbstractMatrix{T})`: `m` must be symmetric and positive definite
- `MetricEuclid(d::Integer, ::Type{T})`
- `MetricEuclid(d::Integer)`
- `MetricEuclid(Val(D), ::Type{T})`, `MetricEuclid(Val(D))`: the same constructors with the dimension as a `Val`, which are type-stable even when `D` is not a compile-time constant at the call site
- `MetricEuclid()` (1-dimensional default)
The default element type is `Float64`.
With an `Integer` dimension, the result is inferred only if the dimension is a constant that the compiler can propagate (e.g., a literal); otherwise, pass `Val(D)`.
"""
struct MetricEuclid{D, T, L} <: AbstractMetric{D, T, MetricSignatureRiemannian}
	tensor::SMatrix{D, D, T, L}
end


MetricEuclid(m::AbstractMatrix{T}) where {T} = begin
	d = size(m, 1)
	nPositive, _ = getMetricEigenvalueSigns(m)
	nPositive == d || throw(ArgumentError("A Euclidean metric must be positive definite."))
	return MetricEuclid{d, T, d * d}(SMatrix{d, d, T}(m))
end

MetricEuclid(::Val{D}, ::Type{T}) where {D, T <: AbstractFloat} = begin
	D isa Integer && D > 0 || throw(ArgumentError("A Euclidean metric needs a positive integer dimension (got $(D))."))
	return MetricEuclid{D, T, D * D}(SMatrix{D, D, T}(I))
end

@inline MetricEuclid(d::Integer, ::Type{T}) where {T <: AbstractFloat} = MetricEuclid(Val(Int(d)), T)
@inline MetricEuclid(d::Integer) = MetricEuclid(Val(Int(d)), Float64)
@inline MetricEuclid(::Val{D}) where {D} = MetricEuclid(Val(D), Float64)
@inline MetricEuclid() = MetricEuclid(Val(1), Float64)


# ----------------------------------------------------------------------------------------------- #
