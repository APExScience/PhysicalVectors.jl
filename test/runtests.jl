using Test
using LinearAlgebra
using Random
using StaticArrays
using Cosmonstants
using PhysicalVectors


# accessing a missing field throws a `FieldError` since Julia 1.12, and an `ErrorException` before
const FieldAccessError = isdefined(Core, :FieldError) ? Core.FieldError : ErrorException



include("testMetric.jl")
include("testVector.jl")
include("testBroadcasting.jl")
include("testRotations.jl")
include("testGeometry.jl")
include("testRandom.jl")
