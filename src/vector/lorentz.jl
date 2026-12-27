export
	VectorLorentz,
	getSpatialPart,
	getTemporalPart,
	FourPosition,
	FourMomentum,
	FourVelocity,
	FourCurrentDensity,
	getTime,
	getPosition,
	getEnergy,
	getMomentum,
	getChargeDensity,
	getCurrentDensity

public
	AbstractLorentzVector


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	AbstractLorentzVector{D, T} <: AbstractPhysicalVector{D, T}

Common supertype of all Lorentz vectors (`VectorLorentz`, `FourPosition`, `FourMomentum`, ...).
The temporal component is stored last.
Operations that only depend on the Lorentzian structure, such as the Minkowski inner product, are defined on this type, so any two Lorentz vectors can be contracted (e.g., `dot(p, x)` for a `FourMomentum` and a `FourPosition`).
"""
abstract type AbstractLorentzVector{D, T} <: AbstractPhysicalVector{D, T} end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	VectorLorentz{D, T, V <: StaticVector{D, T}}

A structure representing a Lorentzian vector in a physical vector space.
It is parameterised by:
- `D`: dimensionality of the vector 
- `T`: element type of the vector 
- `V`: sub-type of `StaticVector{D, T}` representing the underlying static vector

# Fields
- `vector::V`: the underlying static vector storing the data

# Available constructors
- `VectorLorentz(v::StaticVector{D, T})`
- `VectorLorentz(v::AbstractVector{T})`
- `VectorLorentz(vs::Vararg{<: Number})`
"""
struct VectorLorentz{D, T, V <: StaticVector{D, T}} <: AbstractLorentzVector{D, T}
	vector::V
end

@physicalVectorConstructors VectorLorentz



function Base.getproperty(v::VectorLorentz{D, T, V}, u::Symbol) where {D, T, V}
	if u === :t
		return v.vector[end]
	elseif u === :x && D ≥ 2
		return v.vector[1]
	elseif u === :y && D ≥ 3
		return v.vector[2]
	elseif u === :z && D ≥ 4
		return v.vector[3]
	end
	return getfield(v, u)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	getSpatialPart(v::AbstractLorentzVector) -> VectorSpatial
	getSpatialPart(v::AbstractLorentzVector, m::AbstractMetric) -> VectorSpatial

Extracts the spatial part of a Lorentz vector, i.e., all components except the last one.
The dimension is known at compile time, so this does not allocate memory for `SVector`-backed vectors.

# Input
- `v` [`AbstractLorentzVector`]: a Lorentz vector from which the spatial part is to be extracted
- `m` [`AbstractMetric`]: optional metric, only used to check that the dimensions match

# Output
- `VectorSpatial`: an Euclidean vector containing the spatial components of the input Lorentz vector.
"""
@inline getSpatialPart(v::AbstractLorentzVector) = VectorSpatial(pop(getComponents(v)))
@inline getSpatialPart(v::AbstractLorentzVector, m::AbstractMetric) = begin
	length(v) == size(m, 1) || throw(DimensionMismatch("Metric and vector dimensions do not match."))
	return getSpatialPart(v)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getTemporalPart(v::AbstractLorentzVector) -> T
	getTemporalPart(v::AbstractLorentzVector, m::AbstractMetric) -> T

Extracts the temporal part of a Lorentz vector, i.e., its last component.

# Input
- `v` [`AbstractLorentzVector`]: Lorentz vector from which the temporal part is to be extracted
- `m` [`AbstractMetric`]: optional metric, only used to check that the dimensions match

# Output
- `T`: the temporal component of the input vector
"""
@inline getTemporalPart(v::AbstractLorentzVector) = last(getComponents(v))
@inline getTemporalPart(v::AbstractLorentzVector, m::AbstractMetric) = begin
	length(v) == size(m, 1) || throw(DimensionMismatch("Metric and vector dimensions do not match."))
	return getTemporalPart(v)
end


# ----------------------------------------------------------------------------------------------- #
# 
@doc """
	dot(v1::AbstractLorentzVector, v2::AbstractLorentzVector) -> Number
	dot(v1::AbstractLorentzVector, v2::AbstractLorentzVector, m::AbstractMetric) -> Number

Computes the inner product of two Lorentz vectors `v1` and `v2`. \\
Without a metric, the mostly-plus Minkowski product is used (spatial part minus temporal part).
With a metric `m`, compute `dot(v1, g * v2)`, where `g` is the metric tensor.
The two vectors may be of different Lorentz types (e.g., `dot(p::FourMomentum, x::FourPosition)`).
For complex components, the first vector is conjugated, following `LinearAlgebra.dot`.

# Input
- `v1` [`AbstractLorentzVector`]: first Lorentz vector
- `v2` [`AbstractLorentzVector`]: second Lorentz vector
- `m` [`AbstractMetric`]: optional metric tensor

# Output
- `Number`: the inner product of the two Lorentz vectors
"""
function LinearAlgebra.dot(v1::AbstractLorentzVector, v2::AbstractLorentzVector, m::AbstractMetric)
	length(v1) == length(v2) == size(m, 1) || throw(DimensionMismatch("Metric and vector dimensions do not match."))
	return dot(getComponents(v1), getMetricTensor(m) * getComponents(v2))
end

function LinearAlgebra.dot(v1::AbstractLorentzVector, v2::AbstractLorentzVector)
	length(v1) == length(v2) || throw(DimensionMismatch("Vector dimensions do not match."))
	return dot(getSpatialPart(v1), getSpatialPart(v2)) - conj(getTemporalPart(v1)) * getTemporalPart(v2)
end


# ----------------------------------------------------------------------------------------------- #
#
@inline getComponents(v::VectorLorentz) = v.vector
@inline getComponents(v::AbstractLorentzVector) = getComponents(v.vector)
@inline getVectorKind(::VectorLorentz) = VectorLorentz

Broadcast.BroadcastStyle(::Type{<: VectorLorentz}) = BroadcastStyleVector{VectorLorentz}()

@inline Base.zero(::Type{VectorLorentz{D, T, V}}) where {D, T, V} = VectorLorentz(zero(V))


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	@generateFourVector(quantity)

Macro to generate a `FourQuantity` type and its associated methods.

This macro defines a new struct type for a four-dimensional physical quantity, 
along with constructors and utility methods for operations such as dot products 
and accessing temporal and spatial parts.

# Input
- `quantity`: name of the four-dimensional quantity to be generated

# Generated Code
- A struct definition for the `quantity` type, which is a subtype of `AbstractLorentzVector`
- Constructors for the `quantity` type:
	-- from a `VectorLorentz` object
	-- from an `AbstractVector`
	-- from a variable number of scalar arguments
- Overloaded `Base.getproperty` to delegate property access to the underlying `VectorLorentz`
- `getVectorKind`, the broadcasting style, and `zero` of the type, so that arithmetic, broadcasting, and sums return vectors of the same type
Arithmetic, `dot`, `getSpatialPart`, and `getTemporalPart` are inherited from `AbstractPhysicalVector` and `AbstractLorentzVector`.
"""
macro generateFourVector(quantity)
	return quote
		@doc """
			struct $($(quantity)){D, T, V <: StaticVector{D, T}} <: AbstractLorentzVector{D, T}
		
		Constructors for the `$($(quantity))` type.
		This is a usual `FourXXX` quantity. 
		This structure allows for new methods and explicit dispatching.
		# Parameters
		- `D`: the dimensionality of the vector
		- `T`: the numeric type of the vector elements (e.g., `AbstractFloat`)
		- `V`: a subtype of `StaticVector` representing the underlying vector type
		"""
		struct $(esc(quantity)){D, T, V <: StaticVector{D, T}} <: AbstractLorentzVector{D, T}
			vector::VectorLorentz{D, T, V}
		end

		$(esc(quantity))(v::VectorLorentz{D, T}) where {D, T <: Number} = begin
			return $(quantity){D, T, typeof(v.vector)}(v)
		end

		$(esc(quantity))(v::AbstractVector{T}) where {T <: Number} = begin
			return $(quantity)(VectorLorentz(v))
		end

		$(esc(quantity))(vs::Number...) = begin
			return $(quantity)(VectorLorentz(vs...))
		end

		Base.getproperty(q::$(esc(quantity)), u::Symbol) = u === :vector ? getfield(q, :vector) : getproperty(q.vector, u)

		$(esc(:getVectorKind))(::$(esc(quantity))) = $(esc(quantity))

		Broadcast.BroadcastStyle(::Type{<: $(esc(quantity))}) = BroadcastStyleVector{$(esc(quantity))}()

		Base.zero(::Type{$(esc(quantity)){D, T, V}}) where {D, T, V} = $(esc(quantity))(zero(V))

	end
end


## generate constructors
@generateFourVector FourPosition
@generateFourVector FourVelocity
@generateFourVector FourMomentum
@generateFourVector FourCurrentDensity


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getTime(p::FourPosition) -> AbstractFloat

Computes the time component of a `FourPosition` object by dividing its temporal part by the speed of light `c`.

# Input
- `v` [`FourPosition`]: four-position object from which the time component is extracted

# Output
- `AbstractFloat`: the time component of the four-position
"""
@inline getTime(v::FourPosition{D, T, V}) where {D, T, V} = begin
	U = getUnitSystem(T)
	return getTemporalPart(v.vector) / _convertPrecision(T, U.c_0)
end

# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getPosition(p::FourPosition) -> VectorSpatial

Retrieve the spatial part of a `FourPosition` object.

# Input
- `v` [`FourPosition`]: four-position object from which the time component is extracted

# Output
- `VectorSpatial`: the spatial part of the four-position
"""
@inline getPosition(p::FourPosition) = getSpatialPart(p)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getEnergy(v::FourMomentum) -> AbstractFloat

Compute the energy of a `FourMomentum` object `v`. 
The energy is calculated as the temporal part of the four-momentum multiplied by the speed of light `c`.

# Input
- `v` [`FourMomentum`]: four-momentum object for which the energy is to be computed

# Output
- `AbstractFloat`: the energy corresponding to the given four-momentum in units of Joules
"""
@inline getEnergy(v::FourMomentum{D, T, V}) where {D, T, V} = begin
	U = getUnitSystem(T)
	return getTemporalPart(v.vector) * _convertPrecision(T, U.c_0)
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getMomentum(v::FourMomentum) -> VectorSpatial

Extracts the spatial part of a `FourMomentum` object.

# Input
- `v` [`FourMomentum`]: the four-momentum object from which the spatial part (momentum) is to be extracted

# Output
- The `VectorSpatial` representing the spatial momentum component of the input `FourMomentum`
"""
@inline getMomentum(v::FourMomentum) = getSpatialPart(v.vector)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getChargeDensity(v::FourCurrentDensity) -> AbstractFloat

Computes the charge density of a `FourCurrentDensity` object `v`.
The charge density is calculated as the temporal part of the four-current divided by the speed of light `c`.

# Input
- `v` [`FourCurrentDensity`]: four-current object for which the charge density is to be computed 

# Output
- `AbstractFloat`: the charge density corresponding to the given four-current in units of C/m³
"""
@inline getChargeDensity(v::FourCurrentDensity{D, T, V}) where {D, T, V} = begin
	U = getUnitSystem(T)
	return getTemporalPart(v.vector) / _convertPrecision(T, U.c_0)
end

# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getCurrentDensity(v::FourCurrentDensity) -> VectorSpatial

Extracts the spatial part of a `FourCurrentDensity` object.

# Input
- `v` [`FourCurrentDensity`]: the four-current object from which the spatial part (current) is to be extracted

# Output
- The `VectorSpatial` representing the spatial current component of the input `FourCurrentDensity`
"""
@inline getCurrentDensity(v::FourCurrentDensity) = getSpatialPart(v)


# ----------------------------------------------------------------------------------------------- #
