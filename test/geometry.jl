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

	@testset "causal character: scale of the vector" begin
		# squares would overflow or underflow without rescaling
		for F ∈ (Float32, Float64), s ∈ (floatmax(F) / 8, 1, 8 * floatmin(F))
			@test isTimelike(FourPosition(F[0, 0, 0, 1] * F(s)))
			@test isSpacelike(FourPosition(F[1, 0, 0, 0] * F(s)))
			@test isLightlike(FourPosition(F[0, 3, 4, 5] * F(s)); rtol = 0)
			@test isTimelike(FourPosition(F[0, 0, 0, 1] * F(s)), MetricMinkowski(4, F, MostlyMinus))
		end
		@test isTimelike(FourPosition([0f0, 0f0, 0f0, 1f20] .* u"m"))
		@test isTimelike(FourPosition(MVector(0., 0., 0., 1e200)))
		@test isTimelike(FourPosition(1, 0, 0, 2))
		@test isLightlike(FourPosition([0., 0.] .* u"m"))
		for x ∈ (NaN, Inf, -Inf), f ∈ (isTimelike, isSpacelike, isLightlike)
			@test_throws DomainError f(VectorLorentz(x, 1.))
			@test_throws DomainError f(VectorLorentz(1., x), MetricMinkowski(2))
		end
		@test_throws DimensionMismatch isTimelike(VectorLorentz(1., 2.), MetricMinkowski(4))
	end

	@testset "causal character: scale of the metric" begin
		k = FourMomentum(0.1, 0.2, 0.3, sqrt(0.14))
		for s ∈ (1e-9, 1e-3, 1., 1e9), convention ∈ (MostlyPlus, MostlyMinus)
			g = MetricMinkowski(s * Matrix(MetricMinkowski(4, convention)))
			@test isTimelike(VectorLorentz(0., 0., 0., 1.), g)
			@test isSpacelike(VectorLorentz(1., 0., 0., 0.), g)
			@test isLightlike(k, g)
		end
		# metrics close to the largest and smallest floating-point numbers
		for F ∈ (Float32, Float64), s ∈ (floatmax(F) / 2, nextfloat(zero(F)))
			g = MetricMinkowski(s * Matrix(MetricMinkowski(4, F)))
			@test isSpacelike(VectorLorentz(F[1.9, 1.9, 1.9, 0.1]), g)
			@test isTimelike(VectorLorentz(F[0.1, 0.1, 0.1, 1.9]), g)
			@test isLightlike(VectorLorentz(F[3, 4, 0, 5]), g)
		end
		# coordinates (x, y, z, t) in S.I. units
		c = Cosmonstants.ɄnitSys.c_0
		g = MetricMinkowski(Matrix(Diagonal([1., 1., 1., -c ^ 2])))
		@test isLightlike(VectorLorentz(c, 0., 0., 1.), g)
		@test isTimelike(VectorLorentz(0.9c, 0., 0., 1.), g)
		@test isSpacelike(VectorLorentz(1.1c, 0., 0., 1.), g)
		# metric with off-diagonal terms: 2x² + 2xt - 3t² vanishes for x / t = (√7 - 1) / 2
		g = MetricMinkowski([2. 1.; 1. -3.])
		@test isLightlike(VectorLorentz((sqrt(7) - 1) / 2, 1.), g)
		@test isTimelike(VectorLorentz(0.8, 1.), g)
		@test isSpacelike(VectorLorentz(0.85, 1.), g)
	end

	@testset "causal character: type stability and allocations" begin
		countAllocations(v) = @allocated isTimelike(v)
		countAllocations(v, m) = @allocated isTimelike(v, m)
		for v ∈ (FourMomentum(1., 0., 0., 2.), FourMomentum(1f0, 0f0, 0f0, 2f0), FourMomentum([1., 0., 0., 2.] .* u"GeV/c"))
			m = MetricMinkowski(4)
			@test @inferred isTimelike(v)
			@test @inferred isTimelike(v, m)
			countAllocations(v)
			countAllocations(v, m)
			@test countAllocations(v) == 0
			@test countAllocations(v, m) == 0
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

	@testset "negative zeros" begin
		# equal vectors have equal angles, in (-π, π]
		for F ∈ (Float32, Float64), unit ∈ (1, u"m")
			v2 = VectorSpatial(F[-1, -0.] * unit)
			v3 = VectorSpatial(F[-1, -0., -0.] * unit)
			@test getAzimuthalAngle(v2) === getAzimuthalAngle(v3) === F(π)
			@test getPolarCoordinates(v2).φ === F(π)
			@test getSphericalCoordinates(v3).φ === getCylindricalCoordinates(v3).φ === F(π)
		end
		@test getAzimuthalAngle(-VectorSpatial(0., 0., 1.)) === 0.
		@test getPolarAngle(-VectorSpatial(0., 0., 0.)) === getSphericalCoordinates(-VectorSpatial(0., 0., 0.)).θ === 0.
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
