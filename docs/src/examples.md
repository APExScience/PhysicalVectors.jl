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


`Unitful` quantities are accepted as components, and units can also be attached to a whole vector, e.g., `FourMomentum(0., 0., 1., 2.) * u"kg * m / s"`.
Mixing physical dimensions within a vector, as in `FourPosition(1u"kg", 0u"m", 0u"m", 1u"m")`, throws an `ArgumentError`.
Vectors are stored as immutable `SVector`s by default, so that operations do not allocate memory; pass an `MVector` explicitly to obtain a mutable vector.



