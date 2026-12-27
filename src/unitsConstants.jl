# ----------------------------------------------------------------------------------------------- #
#
const UnitType = Union{Unitful.AbstractQuantity, Unitful.Units}
const AngleType = Union{Real, Unitful.DimensionlessQuantity}


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	toRadians(θ::AngleType) -> AbstractFloat

Convert an angle to a plain floating-point number in radians.
Plain real numbers are assumed to be in radians already.
This function is *not* exported, as it is intended for internal use within the package.
"""
@inline toRadians(θ::Real) = float(θ)
@inline toRadians(θ::Unitful.DimensionlessQuantity) = float(Unitful.uconvert(Unitful.NoUnits, θ))


# ----------------------------------------------------------------------------------------------- #
#
@doc """
	numericType(::Type{T}) -> Type

Return the plain floating-point type underlying `T` (e.g., `Float64` for both `Float64` and a `Unitful` quantity in metres with `Float64` values).
(UnitToggler.jl version v ≥ 0.2.1 has this implemented.)
"""
@inline numericType(::Type{T}) where {T} = typeof(float(one(T)))


@doc """
	_convertPrecision(::Type{T}, x) -> Number

Convert the constant `x` to the floating-point precision of `T`, keeping its units, if any.
It is meant for the constants of a unit system, e.g., `_convertPrecision(T, U.c_0)` with `U = getUnitSystem(T)`: they have `Float64` values, which would otherwise promote, e.g., `Float32` vectors.
This function is *not* exported, as it is intended for internal use within the package.

# Input
- `T` [`Type`]: type of the components of a vector, either a plain number or a `Unitful` quantity
- `x` [`Real` or `Unitful.AbstractQuantity`]: constant to be converted

# Output
- `Real` if `x` is a plain number
- `Unitful.Quantity` if `x` has units
"""
@inline _convertPrecision(::Type{T}, x::Real) where {T} = convert(numericType(T), x)

@inline _convertPrecision(::Type{T}, x::Unitful.AbstractQuantity) where {T} = begin
	return convert(Unitful.Quantity{numericType(T), Unitful.dimension(x), typeof(Unitful.unit(x))}, x)
end


@doc """
	getCommonFloatType(::Type{A}, ::Type{B}, description::String) -> Type

Return the floating-point type to which `A` and `B` promote.
Throws an `ArgumentError` mentioning `description` if they cannot be promoted to a concrete type, which happens for quantities of different physical dimensions (e.g., metres and seconds).
This function is *not* exported, as it is intended for internal use within the package.
"""
function getCommonFloatType(::Type{A}, ::Type{B}, description::String) where {A, B}
	T = promote_type(A, B)
	if ! isconcretetype(T)
		throw(ArgumentError("The $(description) must have the same physical dimensions (got $(A) and $(B))."))
	end
	return float(T)
end


# ----------------------------------------------------------------------------------------------- #
