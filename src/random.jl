export
	DistributionIsotropic,
	DistributionUniformBall,
	DistributionUniformBox,
	DistributionCone,
	DistributionGaussian,
	DistributionVonMisesFisher,
	DistributionLambertian,
	DistributionRotation,
	sampleVector,
	sampleRotation,
	sampleIsotropic

public
	AbstractVectorDistribution



###################################################################################################
#                                 vector distribution types                                       #
###################################################################################################

@doc """
	AbstractVectorDistribution{D, T}

An abstract type representing a probability distribution of `D`-dimensional spatial vectors with elements of type `T`.
Concrete sub-types plug into Julia's `Random` interface, so that all the usual forms of `rand` work:
```julia
d = DistributionIsotropic(3)
rand(d)                # one VectorSpatial
rand(rng, d)           # with a given random number generator
rand(rng, d, 100)      # a Vector of 100 VectorSpatial
```
Samples are `VectorSpatial` objects backed by (immutable) `SVector`s.

To add a new distribution, sub-type `AbstractVectorDistribution{D, T}` and implement `sampleVector(rng, d) -> SVector{D, T}`.
"""
abstract type AbstractVectorDistribution{D, T} end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistributionIsotropic{D, T} <: AbstractVectorDistribution{D, T}

Unit vectors uniformly distributed over all directions in `D` dimensions (i.e., on the (D - 1)-sphere).
In 1D, the samples are ±1 with equal probability.
For points on a sphere of radius `r`, multiply the samples by `r`.

# Available constructors
- `DistributionIsotropic(d::Integer, ::Type{T} = Float64)`
"""
struct DistributionIsotropic{D, T <: AbstractFloat} <: AbstractVectorDistribution{D, T}
end

DistributionIsotropic(d::Integer, ::Type{T} = Float64) where {T <: AbstractFloat} = begin
	d ≥ 1 || throw(ArgumentError("The number of dimensions must be positive."))
	return DistributionIsotropic{Int(d), T}()
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistributionUniformBall{D, T} <: AbstractVectorDistribution{D, T}

Vectors uniformly distributed inside a `D`-dimensional ball of a given radius centred at the origin.
The radius may carry units (e.g., `2.0u"m"`), in which case so do the samples.

# Fields
- `radius` [`T`]: radius of the ball

# Available constructors
- `DistributionUniformBall(d::Integer, radius::Number = 1.)`
"""
struct DistributionUniformBall{D, T} <: AbstractVectorDistribution{D, T}
	radius::T
end

DistributionUniformBall(d::Integer, radius::Number = 1.) = begin
	d ≥ 1 || throw(ArgumentError("The number of dimensions must be positive."))
	r = float(radius)
	r > zero(r) || throw(ArgumentError("The radius must be positive."))
	return DistributionUniformBall{Int(d), typeof(r)}(r)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistributionUniformBox{D, T} <: AbstractVectorDistribution{D, T}

Vectors uniformly distributed inside an axis-aligned box: each component `i` is uniform in `[lower[i], upper[i])`.
The bounds may carry units, in which case so do the samples.

# Fields
- `lower` [`SVector{D, T}`]: lower corner of the box
- `width` [`SVector{D, T}`]: side lengths of the box (`upper - lower`)

# Available constructors
- `DistributionUniformBox(lower::AbstractVector, upper::AbstractVector)`
- `DistributionUniformBox(d::Integer, lower::Number, upper::Number)`: hypercube `[lower, upper)ᵈ`
"""
struct DistributionUniformBox{D, T} <: AbstractVectorDistribution{D, T}
	lower::SVector{D, T}
	width::SVector{D, T}
end

DistributionUniformBox(lower::AbstractVector, upper::AbstractVector) = begin
	d = length(lower)
	length(upper) == d || throw(DimensionMismatch("The lower and upper corners must have the same dimension."))
	d ≥ 1 || throw(ArgumentError("The number of dimensions must be positive."))
	T = getCommonFloatType(eltype(lower), eltype(upper), "lower and upper corners")
	lo = SVector{d, T}(lower)
	hi = SVector{d, T}(upper)
	all(lo .≤ hi) || throw(ArgumentError("Each lower bound must not exceed the corresponding upper bound."))
	return DistributionUniformBox{d, T}(lo, hi - lo)
end

DistributionUniformBox(d::Integer, lower::Number, upper::Number) = begin
	return DistributionUniformBox(fill(lower, d), fill(upper, d))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistributionCone{T} <: AbstractVectorDistribution{3, T}

Unit vectors uniformly distributed (per solid angle) inside a cone of half-opening angle `α` around a given axis, in 3D.
The angle `θ` between a sample and the axis satisfies `cos θ` uniform in `[cos α, 1]`, and the azimuth around the axis is uniform.
A half-opening angle of `π` yields isotropic directions.
The sampling is accurate for very narrow cones.

# Fields
- `rotation` [`SMatrix{3, 3, T, 9}`]: rotation taking the z axis onto the cone axis
- `oneMinusCosHalfAngle` [`T`]: `1 - cos α`

# Available constructors
- `DistributionCone(axis::VectorSpatial{3}, halfAngle)`: `halfAngle` in radians or as a `Unitful` angle, in `[0, π]`
"""
struct DistributionCone{T} <: AbstractVectorDistribution{3, T}
	rotation::SMatrix{3, 3, T, 9}
	oneMinusCosHalfAngle::T
end

DistributionCone(axis::VectorSpatial{3}, halfAngle::AngleType) = begin
	α = toRadians(halfAngle)
	zero(α) ≤ α ≤ oftype(α, π) || throw(ArgumentError("The half-opening angle of the cone must be in [0, π]."))
	F = numericType(eltype(axis))
	zAxis = VectorSpatial(SVector{3, F}(0, 0, 1))
	R = getRotationMatrix(zAxis, axis)
	T = promote_type(eltype(R), typeof(α))
	return DistributionCone{T}(SMatrix{3, 3, T, 9}(R), T(2 * sin(α / 2) ^ 2))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistributionGaussian{D, T} <: AbstractVectorDistribution{D, T}

Isotropic (spherical) Gaussian distribution of vectors: each component is independently normally distributed around the corresponding component of the mean, with the same standard deviation.
For instance, the velocities of particles in a thermal (Maxwell-Boltzmann) gas follow this distribution, with `standardDeviation = sqrt(kT / m)`.
The mean and standard deviation may carry units, in which case so do the samples.

# Fields
- `mean` [`SVector{D, T}`]: mean vector
- `standardDeviation` [`T`]: standard deviation of each component

# Available constructors
- `DistributionGaussian(mean::AbstractVector, standardDeviation::Number)`
- `DistributionGaussian(d::Integer, standardDeviation::Number)`: zero mean
"""
struct DistributionGaussian{D, T} <: AbstractVectorDistribution{D, T}
	mean::SVector{D, T}
	standardDeviation::T
end

DistributionGaussian(mean::AbstractVector, standardDeviation::Number) = begin
	d = length(mean)
	d ≥ 1 || throw(ArgumentError("The number of dimensions must be positive."))
	T = getCommonFloatType(eltype(mean), typeof(standardDeviation), "mean and standard deviation")
	σ = convert(T, standardDeviation)
	σ ≥ zero(σ) || throw(ArgumentError("The standard deviation must be non-negative."))
	return DistributionGaussian{d, T}(SVector{d, T}(mean), σ)
end

DistributionGaussian(d::Integer, standardDeviation::Number) = begin
	return DistributionGaussian(zeros(typeof(float(standardDeviation)), d), standardDeviation)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistributionVonMisesFisher{T} <: AbstractVectorDistribution{3, T}

Von Mises-Fisher distribution of unit vectors in 3D, with density `∝ exp(κ μ ⋅ x)` around the mean direction `μ`.
This is the spherical analogue of a Gaussian, commonly used to model angular resolutions and the smearing of arrival directions.
For large concentrations `κ`, the angle to `μ` is approximately Rayleigh-distributed with `σ = 1 / sqrt(κ)` (in radians); for `κ = 0`, the distribution is isotropic.
The sampling is exact (no rejection) and accurate for very large concentrations.

# Fields
- `rotation` [`SMatrix{3, 3, T, 9}`]: rotation taking the z axis onto the mean direction
- `concentration` [`T`]: concentration parameter `κ ≥ 0`
- `oneMinusExpMinus2Concentration` [`T`]: `1 - exp(-2κ)`

# Available constructors
- `DistributionVonMisesFisher(meanDirection::VectorSpatial{3}, concentration::Real)`
"""
struct DistributionVonMisesFisher{T} <: AbstractVectorDistribution{3, T}
	rotation::SMatrix{3, 3, T, 9}
	concentration::T
	oneMinusExpMinus2Concentration::T
end

DistributionVonMisesFisher(meanDirection::VectorSpatial{3}, concentration::Real) = begin
	concentration ≥ 0 || throw(ArgumentError("The concentration parameter must be non-negative."))
	R = getRotationMatrixFromZ(meanDirection)
	T = promote_type(eltype(R), typeof(float(concentration)))
	κ = T(concentration)
	return DistributionVonMisesFisher{T}(SMatrix{3, 3, T, 9}(R), κ, -expm1(-2 * κ))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistributionLambertian{T} <: AbstractVectorDistribution{3, T}

Cosine-weighted (Lambertian) distribution of unit vectors over the hemisphere around a surface normal: the density per solid angle is `∝ cos θ`, with `θ` the angle to the normal.
These are, e.g., the directions of particles crossing a flat surface from an isotropic flux, or emitted by a diffuse surface.

# Fields
- `rotation` [`SMatrix{3, 3, T, 9}`]: rotation taking the z axis onto the normal

# Available constructors
- `DistributionLambertian(normal::VectorSpatial{3})`
"""
struct DistributionLambertian{T} <: AbstractVectorDistribution{3, T}
	rotation::SMatrix{3, 3, T, 9}
end

DistributionLambertian(normal::VectorSpatial{3}) = begin
	R = getRotationMatrixFromZ(normal)
	return DistributionLambertian{eltype(R)}(R)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	DistributionRotation{D, T}

Uniform (Haar) distribution of rotation matrices in `D` dimensions, i.e., uniformly random orientations.
Unlike the other distributions, samples are rotation matrices (`SMatrix{D, D, T}`), which can be applied with `rotate(v, R)`.
- 2D: uniform rotation angle
- 3D: from a uniformly distributed unit quaternion
- ND: QR decomposition of a Gaussian random matrix, with the sign correction that makes it uniform

# Available constructors
- `DistributionRotation(d::Integer = 3, ::Type{T} = Float64)`
"""
struct DistributionRotation{D, T <: AbstractFloat}
end

DistributionRotation(d::Integer = 3, ::Type{T} = Float64) where {T <: AbstractFloat} = begin
	d ≥ 1 || throw(ArgumentError("The number of dimensions must be positive."))
	return DistributionRotation{Int(d), T}()
end




###################################################################################################
#                          define `Base` methods and other utilities                              #
###################################################################################################


Base.eltype(::Type{<: AbstractVectorDistribution{D, T}}) where {D, T} = VectorSpatial{D, T, SVector{D, T}}
Base.eltype(::Type{DistributionRotation{D, T}}) where {D, T} = SMatrix{D, D, T, D * D}

Base.size(::AbstractVectorDistribution{D, T}) where {D, T} = (D, )
Base.size(::DistributionRotation{D, T}) where {D, T} = (D, D)

Base.length(::AbstractVectorDistribution{D, T}) where {D, T} = D
Base.length(::DistributionRotation{D, T}) where {D, T} = D * D

Base.ndims(::Type{<: AbstractVectorDistribution}) = 1
Base.ndims(::Type{<: DistributionRotation}) = 2
Base.ndims(d::Union{AbstractVectorDistribution, DistributionRotation}) = ndims(typeof(d))

Base.Broadcast.broadcastable(d::Union{AbstractVectorDistribution, DistributionRotation}) = Ref(d)


# ----------------------------------------------------------------------------------------------- #
#
Random.rand(rng::AbstractRNG, sampler::Random.SamplerTrivial{<: AbstractVectorDistribution}) = begin
	return VectorSpatial(sampleVector(rng, sampler[]))
end

Random.rand(rng::AbstractRNG, ::Random.SamplerTrivial{DistributionRotation{D, T}}) where {D, T} = begin
	return sampleRotation(rng, Val(D), T)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	numberOfDimensions(d::AbstractVectorDistribution{D, T}) -> D
	numberOfDimensions(d::DistributionRotation{D, T}) -> D

Return the number of spatial dimensions `D` of the distribution `d`.
"""
@inline numberOfDimensions(::AbstractVectorDistribution{D, T}) where {D, T} = D
@inline numberOfDimensions(::DistributionRotation{D, T}) where {D, T} = D



# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getRotationMatrixFromZ(direction::VectorSpatial{3}) -> SMatrix{3, 3}

Rotation taking the z axis onto `direction`, used to orient distributions defined around the z axis.
This function is *not* exported, as it is intended for internal use within the package.
"""
function getRotationMatrixFromZ(direction::VectorSpatial{3})
	F = numericType(eltype(direction))
	zAxis = VectorSpatial(SVector{3, F}(0, 0, 1))
	return getRotationMatrix(zAxis, direction)
end



###################################################################################################
#                                     sampling functions                                          #
###################################################################################################


@doc """
	sampleVector(rng::AbstractRNG, d::AbstractVectorDistribution{D, T}) -> SVector{D, T}

Draw the components of one random vector from the distribution `d`.
This is the only method a new `AbstractVectorDistribution` needs to implement.
"""
function sampleVector 
end

@inline sampleVector(rng::AbstractRNG, ::DistributionIsotropic{D, T}) where {D, T} = begin
	return sampleIsotropic(rng, Val(D), T)
end

@inline sampleVector(rng::AbstractRNG, d::DistributionUniformBall{D, T}) where {D, T} = begin
	F = numericType(T)
	direction = sampleIsotropic(rng, Val(D), F)
	return (d.radius * rand(rng, F) ^ (one(F) / D)) * direction
end

@inline sampleVector(rng::AbstractRNG, d::DistributionUniformBox{D, T}) where {D, T} = begin
	return d.lower + d.width .* rand(rng, SVector{D, numericType(T)})
end

@inline sampleVector(rng::AbstractRNG, d::DistributionCone{T}) where {T} = begin
	δ = rand(rng, T) * d.oneMinusCosHalfAngle # 1 - cos θ
	ρ = sqrt(δ * (2 - δ)) # sin θ, without cancellation for small θ
	s, c = sincospi(2 * rand(rng, T))
	return d.rotation * SVector{3, T}(ρ * c, ρ * s, 1 - δ)
end

@inline sampleVector(rng::AbstractRNG, d::DistributionGaussian{D, T}) where {D, T} = begin
	return d.mean + d.standardDeviation * randn(rng, SVector{D, numericType(T)})
end

@inline sampleVector(rng::AbstractRNG, d::DistributionVonMisesFisher{T}) where {T} = begin
	# invert the CDF of cos θ, whose density is ∝ exp(κ cos θ), working with δ = 1 - cos θ for accuracy
	u = rand(rng, T)
	κ = d.concentration
	δ = iszero(κ) ? 2 * u : -log1p(-d.oneMinusExpMinus2Concentration * u) / κ
	δ = min(δ, T(2))
	ρ = sqrt(δ * (2 - δ)) # sin θ
	s, c = sincospi(2 * rand(rng, T))
	return d.rotation * SVector{3, T}(ρ * c, ρ * s, 1 - δ)
end

@inline sampleVector(rng::AbstractRNG, d::DistributionLambertian{T}) where {T} = begin
	# for a density ∝ cos θ per solid angle, sin²θ is uniform in [0, 1)
	u = rand(rng, T)
	ρ = sqrt(u) # sin θ
	s, c = sincospi(2 * rand(rng, T))
	return d.rotation * SVector{3, T}(ρ * c, ρ * s, sqrt(1 - u))
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	sampleRotation(rng::AbstractRNG, ::Val{D}, ::Type{T}) -> SMatrix{D, D, T}

Draw a uniformly distributed (Haar) rotation matrix in `D` dimensions.
"""
@inline sampleRotation(::AbstractRNG, ::Val{1}, ::Type{T}) where {T} = SMatrix{1, 1, T, 1}(one(T))

@inline sampleRotation(rng::AbstractRNG, ::Val{2}, ::Type{T}) where {T} = begin
	s, c = sincospi(2 * rand(rng, T))
	return SMatrix{2, 2, T, 4}(c, s, -s, c)
end

@inline sampleRotation(rng::AbstractRNG, ::Val{3}, ::Type{T}) where {T} = begin
	# a uniformly distributed unit quaternion (w, x, y, z) yields a uniformly distributed rotation
	w, x, y, z = sampleIsotropic(rng, Val(4), T)
	return @SMatrix [
		1 - 2 * (y * y + z * z)    2 * (x * y - w * z)        2 * (x * z + w * y);
		2 * (x * y + w * z)        1 - 2 * (x * x + z * z)    2 * (y * z - w * x);
		2 * (x * z - w * y)        2 * (y * z + w * x)        1 - 2 * (x * x + y * y)
	]
end

@inline sampleRotation(rng::AbstractRNG, ::Val{D}, ::Type{T}) where {D, T} = begin
	# Mezzadri (2007): Q from the QR decomposition of a Gaussian matrix
	# the signs of the diagonal of R absorbed into Q, is uniform on O(D); flipping one column if needed gives SO(D)
	F = qr(randn(rng, SMatrix{D, D, T}))
	Q = F.Q * Diagonal(sign.(diag(F.R)))
	if det(Q) < 0
		Q = Q * Diagonal(SVector{D, T}(ntuple(i -> i == 1 ? -one(T) : one(T), Val(D))))
	end
	return SMatrix{D, D, T, D * D}(Q)
end



# ----------------------------------------------------------------------------------------------- #
#
@doc """
	sampleIsotropic(rng::AbstractRNG, ::Val{D}, ::Type{T}) -> SVector{D, T}

Draw a unit vector uniformly distributed on the (D - 1)-sphere.
- 1D: ±1 with equal probability
- 2D: uniform azimuthal angle
- 3D: uniform azimuthal angle and uniform cosine of the polar angle
- ND: normalised vector of independent standard Gaussian components
"""
@inline sampleIsotropic(rng::AbstractRNG, ::Val{1}, ::Type{T}) where {T} = begin
	return SVector{1, T}(rand(rng, Bool) ? one(T) : -one(T))
end

@inline sampleIsotropic(rng::AbstractRNG, ::Val{2}, ::Type{T}) where {T} = begin
	s, c = sincospi(2 * rand(rng, T))
	return SVector{2, T}(c, s)
end

@inline sampleIsotropic(rng::AbstractRNG, ::Val{3}, ::Type{T}) where {T} = begin
	μ = 2 * rand(rng, T) - 1
	s, c = sincospi(2 * rand(rng, T))
	ρ = sqrt(max(zero(T), 1 - μ * μ))
	return SVector{3, T}(ρ * c, ρ * s, μ)
end

@inline sampleIsotropic(rng::AbstractRNG, ::Val{D}, ::Type{T}) where {D, T} = begin
	while true
		g = randn(rng, SVector{D, T})
		n = norm(g)
		if n > zero(T)
			return g / n
		end
	end
end


# ----------------------------------------------------------------------------------------------- #
