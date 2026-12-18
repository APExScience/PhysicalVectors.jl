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
	_getSpeedOfLight(::Type{T}) -> Number

Return the speed of light in vacuum, ``c``, taken from Cosmonstants.jl in the unit system of `T` and converted to the floating-point precision of `T`.
The unit system is selected by dispatch through UnitToggler.jl (`getUnitSystem`): a plain number for `Real` types (S.I. value, in m/s) and a `Unitful` quantity in m/s for `Unitful` types.
Converting the precision keeps, e.g., `Float32` vectors in `Float32` when they are multiplied or divided by ``c``.
Both branches are resolved at compile time, so the result is a constant.
This function is *not* exported, as it is intended for internal use within the package.
"""
@inline _getSpeedOfLight(::Type{T}) where {T} = _getSpeedOfLight(getUnitSystem(T), numericType(T))

@inline _getSpeedOfLight(U::UnitlessSystem, ::Type{F}) where {F} = F(getUnitSystemModule(U).c)

@inline _getSpeedOfLight(U::UnitfullSystem, ::Type{F}) where {F} = begin
	c = getUnitSystemModule(U).c
	return convert(Unitful.Quantity{F, Unitful.dimension(c), typeof(Unitful.unit(c))}, c)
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
