# PhysicalVectors.jl


[![Build Status](https://github.com/rafaelab/PhysicalVectors.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/rafaelab/PhysicalVectors.jl/actions)
[![Documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://rafaelab.github.io/PhysicalVectors.jl/index.html)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)


PhysicalVectors.jl is a Julia package for representing and manipulating physical vectors in various geometric spaces, such as Euclidean and Lorentzian spaces. 
It provides a flexible and efficient framework for working with vectors that have physical or geometric interpretations.

The vectors can be implemented in any dimension. 
For instance, a `VectorLorentz` can be implemented in 1+1D, which enables a wide range of analyses.

This package is closely related to [KinematicalFrameworks](https://github.com/rafaelab/KinematicalFrameworks.jl), which is currently under development (private).
Functionalities such as Lorentz boosts, for example, are being implemented directly in this other package.


## Features

- Support for Euclidean and Lorentzian vector spaces.
- Abstract and concrete vector types (`VectorSpatial`, `VectorLorentz`, `FourMomentum`, etc.).
- Integration with `StaticArrays.jl` for efficient, allocation-free vector operations.
- Support for custom (validated) metrics and dot products.
- Rotations, coordinate systems (polar, spherical, cylindrical), and geometric quantities (angles, projections, causal character).
- Rapidity, pseudorapidity, transverse momentum, and transverse mass of four-momenta.
- Random vectors from common distributions (isotropic, uniform, cone, Gaussian, von Mises-Fisher, Lambertian) and random rotations.
- Support for `Unitful` quantities.
- Extensible framework for defining new vector types.


## Installation

To install the package, use the Julia package manager:
 ```julia
using Pkg
Pkg.add(url = "https://github.com/rafaelab/PhysicalVectors.jl")
```

This package is not in Julia's registry yet, until it is fully debugged.


## Examples

Vectors can be defined in any dimension desired.
```julia
x = VectorSpatial(1., 0.) ## 2D vector
```

In the case of "four" vectors (which can be in any dimension), the last entry correspond to the temporal part.
It has to be defined in a consistent way with respect to the spatial part, with the `c`s.
```julia
using Cosmonstants
c = Cosmonstants.ɄnitSys.c_0 # speed of light in S.I. units
X = FourPosition(1e10, 0., 0., c) # event at t = 1 s
x = getSpatialPart(X)
ct = getTemporalPart(X)
```
Plain numbers are interpreted in S.I. units, e.g., by `getTime`, `getEnergy`, and `getChargeDensity`.

A few operations based on four-vectors and the metric are implemented by default, including inner product.
By default, the Minkowski metric with the mostly-plus signature is used; as time is the last component, it reads (+, +, +, -).
```julia
V = VectorLorentz(3., 0., 0., 1.)
g = MetricMinkowski(4)
v = dot(V, V, g) # 8.0
dot(V, V) == v   # by default, the same (mostly-plus) Minkowski metric is used
isSpacelike(V)   # true
```

All vectors accept basic arithmetic operations.
```julia
x1 = VectorSpatial(1., 2., 0.)
x2 = VectorSpatial(0., 0., 1.)
x = x1 + x2 # VectorSpatial(1., 2., 1.)
y = 2. * x1 # VectorSpatial(2., 4., 0.)
```

Broadcasting acts on the components and keeps the type of the vector, so that `dot` and `norm` still use the right metric.
As for any other array, a vector has to be wrapped in `Ref` to be passed as a whole to a broadcast function.
```julia
p = FourMomentum(0., 0., 1., 2.) * u"GeV/c"
uconvert.(u"kg * m / s", p)            # a FourMomentum in S.I. units
2 .* p                                 # a FourMomentum
f(p, a) = a * getEnergy(p)
f.(Ref(p), [1., 2., 3.])               # f(p, 1.), f(p, 2.), and f(p, 3.)
```

Approximate comparisons (`≈`) act on the components too, and do not use the metric: two different events with a null separation are not approximately equal.
```julia
FourPosition(3., 0., 0., 0.) ≈ FourPosition(4., 0., 0., 1.)  # false
```

Spatial vectors, and the spatial part of Lorentz vectors, can be rotated (active rotations).
Angles are in radians or given as `Unitful` angles.
```julia
v = VectorSpatial(1., 0., 0.)
rotate(v, VectorSpatial(0., 0., 1.), π / 2)  # about the z axis (right-hand rule): ≈ (0, 1, 0)
rotate(VectorSpatial(1., 0.), 90u"°")        # 2D, counterclockwise: ≈ (0, 1)
rotate(v, π / 2, 1, 2)                       # in the (x, y) plane, in any dimension
R = getRotationMatrix(VectorSpatial(0., 0., 1.), VectorSpatial(1., 1., 0.))  # maps z onto (1, 1, 0) / √2
rotate(v, R)
rotate(FourMomentum(1., 0., 0., 2.), VectorSpatial(0., 0., 1.), π / 2)  # ≈ (0, 1, 0, 2), still a FourMomentum
```

Random spatial vectors are drawn from distributions, using Julia's `rand`.
```julia
using Random
rng = Xoshiro(42)                                                # seeded random-number generator
rand(DistributionIsotropic(3))                                  # random direction
rand(rng, DistributionUniformBall(3, 2.0u"m"), 100)             # 100 points uniformly inside a ball
rand(DistributionUniformBox([0., 0.], [1., 2.]))                # uniform inside a box
rand(DistributionCone(VectorSpatial(0., 0., 1.), 5u"°"))        # direction within a cone
rand(DistributionGaussian(3, 300.0u"m/s"))                       # isotropic Gaussian, zero mean
rand(DistributionVonMisesFisher(VectorSpatial(0., 0., 1.), 1e4))  # direction smeared by ~1/√κ rad
rand(DistributionLambertian(VectorSpatial(0., 0., 1.)))          # cosine-weighted, through a surface
R = rand(DistributionRotation(3))                                # uniformly random rotation matrix
```

Vectors can be converted to and from polar, spherical, and cylindrical coordinates (physics convention: θ from the z axis, φ from the x axis).
```julia
v = VectorSpatial([1., 1., √2] .* u"m")
r, θ, φ = getSphericalCoordinates(v)        # (2.0 m, π/4, π/4)
fromSphericalCoordinates(r, θ, φ) ≈ v       # true
getCylindricalCoordinates(v)                # (ρ = √2 m, φ = π/4, z = √2 m)
```

Common geometric quantities are available.
```julia
v = VectorSpatial(1., 2., 3.)
B = VectorSpatial(0., 0., 1.)
getAngleBetween(v, B)            # pitch angle, accurate also for tiny angles
getParallelComponent(v, B)       # (0, 0, 3)
getPerpendicularComponent(v, B)  # (1, 2, 0)
normalize(v)                     # unit vector

p = FourMomentum(0., 0., 1., 2.)
isTimelike(p)                    # true (massive particle)
getSpacetimeInterval(FourPosition(0., 0., 0., 0.), FourPosition(1., 0., 0., 2.))  # -3.0
```

Four-momenta can be described by their rapidity, pseudorapidity, transverse momentum, and transverse mass, with respect to the z axis (by default) or to any other direction.
```julia
p = FourMomentum(3., 0., 4., 13.) * u"GeV/c"
getRapidity(p)                                # atanh(4 / 13) ≈ 0.318
getPseudorapidity(p)                          # asinh(4 / 3) ≈ 1.099
getTransverseMomentum(p)                      # 3.0 GeV/c
uconvert(u"GeV/c^2", getTransverseMass(p))    # √(13² - 4²) ≈ 12.37 GeV/c²
getRapidity(p, VectorSpatial(1., 0., 0.))     # along the x axis: atanh(3 / 13) ≈ 0.235
```

`Unitful` quantities are accepted as components, and units can also be attached to a whole vector, e.g., `FourMomentum(0., 0., 1., 2.) * u"kg * m / s"`.
Mixing physical dimensions within a vector, as in `FourPosition(1u"kg", 0u"m", 0u"m", 1u"m")`, throws an `ArgumentError`.
Vectors are stored as immutable `SVector`s by default, so that operations do not allocate memory; pass an `MVector` explicitly to obtain a mutable vector.



## Building the documentation

From the repository root, prepare the documentation environment with the local package checkout (once):

```sh
julia --startup-file=no --project=docs -e 'using Pkg; Pkg.develop(path = "."); Pkg.instantiate()'
```

Then build the HTML documentation in `docs/build/` with:

```sh
julia --startup-file=no --project=docs docs/make.jl
```

Julia runs with `--startup-file=no` so personal startup dependencies, such as Revise, cannot prevent the build from starting. The package's local dependencies must be available at the paths specified in `Project.toml`.

## Development notes

I was tempted to implement specific physical quantities such as `PositionVector`, `VelocityVector`, etc.
While this would be great for dispatching, it also creates some complications that would require loads of lines of code to fix, as well as some advanced macros.
Therefore, the basic types are really `VectorSpatial` (for ND vectors), and `VectorLorentz` (for (N + 1)D vectors, where N is the number of spatial dimensions).
Nevertheless, convenient types that I use a lot such as `FourMomentum`, `FourPosition`, `FourVelocity`, and `FourCurrentDensity` are provided.
