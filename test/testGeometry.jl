@testset "Geometry" begin

	@testset "normalisation and angles" begin
		v = VectorSpatial([3., 0., 4.] .* u"m")
		@test normalize(v) ≈ VectorSpatial(0.6, 0., 0.8)
		@test eltype(normalize(v)) == Float64
		@test_throws ArgumentError normalize(VectorSpatial(0., 0.))

		ex = VectorSpatial(1., 0., 0.)
		@test getAngleBetween(ex, VectorSpatial(0., 2., 0.)) ≈ π / 2
		@test getAngleBetween(ex, VectorSpatial(-3., 0., 0.)) ≈ π
		@test getAngleBetween(ex, ex) == 0
		@test getAngleBetween(VectorSpatial(1., 1.), VectorSpatial(1., 0.)) ≈ π / 4
		# accurate for tiny angles and close to π, where acos fails
		@test getAngleBetween(ex, VectorSpatial(1., 1e-12, 0.)) ≈ 1e-12 rtol = 1e-10
		# near π, the angle itself is only representable to ~eps(π) ≈ 4e-16, hence the looser tolerance
		@test π - getAngleBetween(ex, VectorSpatial(-1., 1e-12, 0.)) ≈ 1e-12 rtol = 1e-3
		@test getAngleBetween(v, VectorSpatial([0., 1., 0.] .* u"km/s")) ≈ π / 2
		@test getAngleBetween(VectorSpatial(1., 2., 3., 4.), VectorSpatial(-1., -2., -3., -4.)) ≈ π
		@test_throws ArgumentError getAngleBetween(ex, VectorSpatial(0., 0., 0.))
		@test_throws DimensionMismatch getAngleBetween(ex, VectorSpatial(1., 0.))
	end

	@testset "parallel and perpendicular components" begin
		rng = Random.Xoshiro(11)
		for _ ∈ 1 : 100
			v = VectorSpatial(randn(rng, 3))
			b = VectorSpatial(randn(rng, 3))
			vParallel = getParallelComponent(v, b)
			vPerpendicular = getPerpendicularComponent(v, b)
			@test vParallel + vPerpendicular ≈ v
			@test abs(dot(vPerpendicular, b)) < 1e-12 * norm(v) * norm(b)
			@test norm(cross(vParallel, b)) < 1e-12 * norm(v) * norm(b)
			@test getParallelComponent(v, 3 * b) ≈ vParallel
			@test getParallelComponent(v, -b) ≈ vParallel
		end
		v = VectorSpatial([1., 2., 3.] .* u"m/s")
		B = VectorSpatial([0., 0., 1e-9] .* u"T")
		@test getParallelComponent(v, B) ≈ VectorSpatial([0., 0., 3.] .* u"m/s")
		@test getPerpendicularComponent(v, B) ≈ VectorSpatial([1., 2., 0.] .* u"m/s")
		@test_throws ArgumentError getParallelComponent(v, VectorSpatial(0., 0., 0.))
	end

	@testset "causal character" begin
		for vectorType ∈ (VectorLorentz, FourPosition, FourMomentum)
			timelike = vectorType(1., 0., 0., 2.)
			spacelike = vectorType(2., 0., 0., 1.)
			lightlike = vectorType(0., 3., 4., 5.)
			for args ∈ ((), (MetricMinkowski(4, MostlyPlus),), (MetricMinkowski(4, MostlyMinus),))
				@test isTimelike(timelike, args...) && ! isSpacelike(timelike, args...) && ! isLightlike(timelike, args...)
				@test isSpacelike(spacelike, args...) && ! isTimelike(spacelike, args...) && ! isLightlike(spacelike, args...)
				@test isLightlike(lightlike, args...) && ! isTimelike(lightlike, args...) && ! isSpacelike(lightlike, args...)
			end
		end
		# rounding errors do not spoil the light cone, unless the tolerance is set to zero
		k = FourMomentum(0.1, 0.2, 0.3, sqrt(0.14))
		@test isLightlike(k)
		@test isLightlike(1e20 * k)
		@test isLightlike(FourMomentum([0.1, 0.2, 0.3, sqrt(0.14)] .* u"GeV"))
		@test isTimelike(FourMomentum(0., 0., 1e-3, 1.))
		@test ! isLightlike(FourMomentum(0., 0., 1., 1. + 1e-6))
		@test isLightlike(VectorLorentz(0., 0.))
		@test isLightlike(VectorLorentz(1., 1. + 1e-6); rtol = 1e-5)
		@test_throws ArgumentError isTimelike(VectorLorentz(0., 1.), MetricEuclid(2))
		# ultra-relativistic massive particles: p ⋅ p / Σpᵢ² ≈ -1 / 2γ², so they count as lightlike for γ > 1 / √(2 rtol)
		buildMomentum(F, γ) = FourMomentum(F[0, 0, sqrt(big(γ) ^ 2 - 1), γ])
		for (F, γBelow, γAbove) ∈ ((Float64, 5e3, 6e3), (Float32, 35, 42))
			@test isTimelike(buildMomentum(F, γBelow))
			@test isLightlike(buildMomentum(F, γAbove))
			@test isTimelike(buildMomentum(F, γAbove); rtol = 8eps(F))
		end
		@test isTimelike(buildMomentum(Float64, 1e7); rtol = 8eps())
		@test isLightlike(buildMomentum(Float64, 1e9); rtol = 0)
		# photons remain lightlike with the smaller tolerance
		rng = Xoshiro(7)
		for F ∈ (Float32, Float64)
			directions = rand(rng, DistributionIsotropic(3, F), 1000)
			@test all(n -> isLightlike(FourMomentum(n..., norm(n)); rtol = 8eps(F)), directions)
		end
	end

	@testset "spacetime interval" begin
		x1 = FourPosition(1., 2., 3., 10.)
		x2 = FourPosition(2., 2., 3., 13.)
		@test getSpacetimeInterval(x1, x2) == 1. - 9.
		@test getSpacetimeInterval(x1, x2) == getSpacetimeInterval(x2, x1)
		@test getSpacetimeInterval(x1, x2, MetricMinkowski(4, MostlyMinus)) == 9. - 1.
		@test getSpacetimeInterval(FourPosition([0., 0.] .* u"m"), FourPosition([3., 5.] .* u"m")) == -16u"m^2"
		@test_throws ArgumentError getSpacetimeInterval(x1, FourMomentum(1., 2., 3., 4.))
	end

end


@testset "Coordinates" begin

	@testset "angles and conventions" begin
		@test getPolarAngle(VectorSpatial(0., 0., 1.)) == 0
		@test getPolarAngle(VectorSpatial(0., 0., -1.)) ≈ π
		@test getPolarAngle(VectorSpatial(1., 0., 0.)) ≈ π / 2
		@test getAzimuthalAngle(VectorSpatial(0., 1., 0.)) ≈ π / 2
		@test getAzimuthalAngle(VectorSpatial(0., -1.)) ≈ -π / 2
		@test getAzimuthalAngle(VectorSpatial(-1., 0.)) ≈ π
		@test getPolarCoordinates(VectorSpatial(1., 1.)) == (r = sqrt(2.), φ = π / 4)
		r, θ, φ = getSphericalCoordinates(VectorSpatial(1., 1., sqrt(2.)))
		@test (r, θ, φ) == (2., π / 4, π / 4)
		ρ, φ, z = getCylindricalCoordinates(VectorSpatial([3., 4., -1.] .* u"m"))
		@test ρ == 5u"m" && z == -1u"m" && φ ≈ atan(4, 3)
	end

	@testset "round trips" begin
		rng = Random.Xoshiro(12)
		for _ ∈ 1 : 100
			v3 = VectorSpatial(randn(rng, 3))
			v2 = VectorSpatial(randn(rng, 2))
			@test fromSphericalCoordinates(getSphericalCoordinates(v3)...) ≈ v3
			@test fromCylindricalCoordinates(getCylindricalCoordinates(v3)...) ≈ v3
			@test fromPolarCoordinates(getPolarCoordinates(v2)...) ≈ v2
			@test getSphericalCoordinates(v3).r ≈ norm(v3)
			@test getSphericalCoordinates(v3).θ ≈ getAngleBetween(v3, VectorSpatial(0., 0., 1.))
		end
	end

	@testset "units and angles" begin
		@test fromSphericalCoordinates(2u"m", 90u"°", 0) ≈ VectorSpatial([2., 0., 0.] .* u"m") atol = 1e-15u"m"
		@test fromPolarCoordinates(1u"km", 180u"°") ≈ VectorSpatial([-1., 0.] .* u"km") atol = 1e-15u"km"
		@test fromCylindricalCoordinates(1u"m", 0, 2u"cm") ≈ VectorSpatial([1., 0., 0.02] .* u"m")
		@test_throws ArgumentError fromCylindricalCoordinates(1u"m", 0, 2u"s")
		v = VectorSpatial([1., 2., 3.] .* u"m")
		@test fromSphericalCoordinates(getSphericalCoordinates(v)...) ≈ v
		@test fromCylindricalCoordinates(getCylindricalCoordinates(v)...) ≈ v
	end

end
