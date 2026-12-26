export
	numberOfDimensions

public
	AbstractPhysicalVector,
	getComponents,
	getVectorKind


###################################################################################################
#                                        type definitions                                         #
###################################################################################################


@doc """
	AbstractPhysicalVector{D, T}

An abstract type representing a physical vector with a specific dimension `D` and element type `T`.\\
This type inherits from `AbstractVector{T}` and serves as a base type for defining vectors that have physical or geometric interpretations.

# Parameters
- `D`: dimension of the vector (e.g., 2 for 2D, 3 for 3D)
- `T`: type of the elements in the vector (e.g., `Float64`)

This type is intended to be extended by concrete implementations that define specific behaviours and properties of physical vectors.
For instance, `VectorSpatial` and `VectorLorentz` are such concrete sub-types.
"""
abstract type AbstractPhysicalVector{D, T} <: AbstractVector{T} end



# ----------------------------------------------------------------------------------------------- #
#
@doc """
	@physicalVectorConstructors(vector)

A macro that generates constructor methods for a custom `VectorXXX` sub-typing from `AbstractPhysicalVector`.
This macro is not exported and is intended for internal use within the package.
The generated constructors allow for the creation of `VectorXXX` instances from different input types, including:
1. Static Vectors (`SVector`, `MVector`, ...):
. Accepts a `StaticVector{D, T}` where `D` is the dimension and `T` is a subtype of `Number`.
. The input is stored as is; pass an `MVector` to obtain a mutable vector.
2. Abstract Vectors:
. Accepts an `AbstractVector{T}` where `T` is a subtype of `Number`.
. Converts the input vector to an immutable `SVector`.
3. Varargs:
. Accepts a variable number of arguments of type `T` (where `T` is a subtype of `Number`).
. Promotes the arguments to a common type and stores them in an immutable `SVector`.
`SVector`s are the default storage because operations on them do not allocate memory.
The components must share a concrete type: quantities of different physical dimensions (e.g., `1u"kg"` and `1u"m"`) throw an `ArgumentError`.
"""
macro physicalVectorConstructors(vector)
	quote

		$(esc(vector))(v::StaticVector{D, T}) where {D, T <: Number} = begin
			checkComponentType(T)
			return $(esc(vector)){D, T, typeof(v)}(v)
		end

		$(esc(vector))(v::AbstractVector{T}) where {T <: Number} = begin
			S = isconcretetype(T) ? T : mapreduce(typeof, promote_type, v; init = Union{})
			return $(esc(vector))(SVector{length(v), S}(v))
		end

		$(esc(vector))(vs::Number...) = begin
			# `promote` throws a generic error for different physical dimensions
			checkComponentType(getPromotedType(vs...))
			return $(esc(vector))(SVector(promote(vs...)))
		end

	end
end


@doc """
	checkComponentType(::Type{T})

Check that the components of a physical vector have a concrete type.
A non-concrete type arises when mixing quantities of different physical dimensions (e.g., kilograms and metres), which would otherwise silently produce a slow and physically meaningless vector.
This function is neither exported nor public, as it is intended for internal use within the package.
"""
@inline checkComponentType(::Type{T}) where {T} = begin
	isconcretetype(T) && return nothing
	throw(ArgumentError("The components of a physical vector must have a common concrete type (got $(T)); quantities of different physical dimensions cannot be mixed."))
end


@doc """
	getPromotedType(vs::Number...)

Return the type to which the types of all arguments promote, which is not concrete for quantities of different physical dimensions.
The recursion is resolved at compile time also for many arguments, whereas `promote_type(map(typeof, vs)...)` allocates memory for 32 or more.
This function is neither exported nor public, as it is intended for internal use within the package.
"""
@inline getPromotedType() = Union{}
@inline getPromotedType(v::Number, vs::Number...) = promote_type(typeof(v), getPromotedType(vs...))



###################################################################################################
#                                         useful methods                                          #
###################################################################################################


Base.length(::AbstractPhysicalVector{D, T}) where {D, T} = D

Base.size(::AbstractPhysicalVector{D, T}) where {D, T} = (D, )

Base.eltype(::AbstractPhysicalVector{D, T}) where {D, T} = T

Base.getindex(v::AbstractPhysicalVector, i::Integer)  = v.vector[i]

Base.IndexStyle(::Type{<: AbstractPhysicalVector}) = IndexCartesian()

Base.setindex!(v::AbstractPhysicalVector, value, i::Integer) = begin
	# only for mutable storage (e.g., `MVector`)
	v.vector[i] = value
end


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	getComponents(v::AbstractPhysicalVector) -> StaticVector

Return the underlying static vector holding the components of a physical vector.
This function is *not* exported, as it is intended for internal use within the package.
"""
function getComponents
end


@doc """
	getVectorKind(v::AbstractPhysicalVector) -> UnionAll

Return the kind of a physical vector, i.e., its type without parameters (e.g., `VectorSpatial` or `FourMomentum`).
Vectors can only be added or subtracted if they are of the same kind.
Calling the kind on a static vector rebuilds a vector of the same kind (see `rebuildVector`).
This function is *not* exported, as it is intended for internal use within the package.
"""
function getVectorKind
end


@doc """
	rebuildVector(v::AbstractPhysicalVector, components::StaticVector) -> AbstractPhysicalVector

Build a vector of the same kind as `v` (e.g., `FourMomentum`) from new components.
The element type follows the new components, so that operations can promote types or change units.
This function is *not* exported, as it is intended for internal use within the package.
"""
@inline rebuildVector(v::AbstractPhysicalVector, components::StaticVector) = getVectorKind(v)(components)


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	numberOfDimensions(v::AbstractPhysicalVector{D, T}) -> D

Returns the number of dimensions of a given physical vector.
"""
@inline numberOfDimensions(::AbstractPhysicalVector{D, T}) where {D, T} = D


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	copy(v::AbstractPhysicalVector) -> AbstractPhysicalVector

Copy a physical vector, keeping its kind and its storage (e.g., `SVector` or `MVector`).
"""
@inline Base.copy(v::AbstractPhysicalVector) = rebuildVector(v, copy(getComponents(v)))

# in-place broadcasting needs this to detect vectors that share the same mutable storage
Base.dataids(v::AbstractPhysicalVector) = Base.dataids(getComponents(v))


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	zero(v::AbstractPhysicalVector) -> AbstractPhysicalVector
	zero(::Type{<: AbstractPhysicalVector}) -> AbstractPhysicalVector

Return the zero vector of the same kind, dimension, component type (including units), and storage as `v`, or of the given concrete type (e.g., `typeof(v)`).
It is the neutral element of the addition, e.g., to start a sum: `sum(vectors; init = zero(eltype(vectors)))`.
"""
@inline Base.zero(v::AbstractPhysicalVector) = rebuildVector(v, zero(getComponents(v)))



###################################################################################################
#                                          broadcasting                                           #
###################################################################################################


@doc """
	BroadcastStyleVector{K} <: Broadcast.AbstractArrayStyle{1}

Broadcasting style of the physical vectors of kind `K` (e.g., `FourMomentum`).

Broadcasting acts on the components, and the result is a vector of the same kind if all other arguments are scalars, units, or vectors of the same kind, e.g., `2 .* p`, `p .* u"m"`, `uconvert.(u"km", x)`, or `p₁ .+ p₂`.
Therefore `dot` and `norm` of the result use the same product as for the original vector.
The operation itself is not checked to be covariant (e.g., `p .^ 2`).
Exceptions:
- if the resulting components are not numbers of one concrete type, or are `Bool`s (e.g., `p .> 0`), the result is a plain static vector;
- if a vector of another kind, a plain array, or a tuple also takes part, the result is a plain array, since there is no common kind.

As for any other array, a vector must be wrapped in `Ref` to be treated as a single object: `f.(Ref(p), energies)` calls `f(p, energy)` for each energy.

This type is neither exported nor public, as it is intended for internal use within the package.
"""
struct BroadcastStyleVector{K} <: Broadcast.AbstractArrayStyle{1} end

Broadcast.BroadcastStyle(style::BroadcastStyleVector{K}, ::BroadcastStyleVector{K}) where {K} = style
Broadcast.BroadcastStyle(::BroadcastStyleVector, ::BroadcastStyleVector) = Broadcast.DefaultArrayStyle{1}()
Broadcast.BroadcastStyle(style::BroadcastStyleVector, ::Broadcast.DefaultArrayStyle{0}) = style
Broadcast.BroadcastStyle(::BroadcastStyleVector, ::Broadcast.DefaultArrayStyle{1}) = Broadcast.DefaultArrayStyle{1}()
Broadcast.BroadcastStyle(::BroadcastStyleVector, ::Broadcast.DefaultArrayStyle{N}) where {N} = Broadcast.DefaultArrayStyle{N}()
Broadcast.BroadcastStyle(::BroadcastStyleVector, ::Broadcast.Style{Tuple}) = Broadcast.DefaultArrayStyle{1}()

@inline Base.copy(bc::Broadcast.Broadcasted{BroadcastStyleVector{K}}) where {K} = begin
	components = Broadcast.materialize(replaceVectorsByComponents(bc))
	T = eltype(components)
	return T <: Number && T ≠ Bool && isconcretetype(T) ? K(components) : components
end


@doc """
	replaceVectorsByComponents(x)

Replace the physical vectors in a (nested) broadcasting expression by their static vectors of components, so that StaticArrays.jl evaluates it without allocating memory.
Other arguments are returned as they are.
This function is neither exported nor public, as it is intended for internal use within the package.
"""
@inline replaceVectorsByComponents(x) = x
@inline replaceVectorsByComponents(v::AbstractPhysicalVector) = getComponents(v)
@inline replaceVectorsByComponents(bc::Broadcast.Broadcasted) = Broadcast.broadcasted(bc.f, map(replaceVectorsByComponents, bc.args)...)



###################################################################################################
#                               implementation of concrete types                                  #
###################################################################################################


include("vector/spatial.jl")
include("vector/lorentz.jl")


# ----------------------------------------------------------------------------------------------- #


