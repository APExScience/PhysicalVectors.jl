using Test
using LinearAlgebra
using Random
using StaticArrays
using Cosmonstants
using PhysicalVectors


# accessing a missing field throws a `FieldError` since Julia 1.12, and an `ErrorException` before
const FieldAccessError = isdefined(Core, :FieldError) ? Core.FieldError : ErrorException


include("metric.jl")
include("vector.jl")
include("broadcasting.jl")
include("rotations.jl")
include("geometry.jl")
include("random.jl")
