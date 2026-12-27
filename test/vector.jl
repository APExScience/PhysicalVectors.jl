@testset "VectorSpatial Tests" begin

	@testset "constructor with StaticVector" begin
		v = VectorSpatial(SVector(1., 2., 3.0))
		@test v.vector == SVector(1., 2., 3.0)
		@test length(v) == 3
		@test eltype(v) == Float64
	end

	@testset "constructor with StaticVector for Float32" begin
		v = VectorSpatial(SVector{3, Float32}(ones(Float32, 3)))
		@test v.vector == ones(3)
		@test length(v) == 3
		@test eltype(v) == Float32
	end

	@testset "constructor with AbstractVector" begin
		v = VectorSpatial([1., 2., 3.0])
		@test v.vector == MVector(1., 2., 3.0)
		@test length(v) == 3
		@test eltype(v) == Float64
	end

	@testset "constructor with Varargs" begin
		v = VectorSpatial(1., 2., 3.0)
		@test v.vector == MVector(1., 2., 3.0)
		@test length(v) == 3
		@test eltype(v) == Float64
	end

	@testset "property access" begin
		v = VectorSpatial(SVector(1.0, 3.0))
		@test v.x == 1.0
		@test v.y == 3.0
	end

	@testset "dot product" begin
		v1 = VectorSpatial(SVector(1., 2., 3.0))
		v2 = VectorSpatial(SVector(4.0, 5.0, 6.0))
		@test dot(v1, v2) == 1.0 * 4.0 + 2.0 * 5.0 + 3.0 * 6.0
	end

	@testset "dot product with metric" begin
		v1 = VectorSpatial(SVector(1., 2., 3.0))
		v2 = VectorSpatial(SVector(4.0, 5.0, 6.0))
		metric = MetricEuclid(3) 
		@test dot(v1, v2, metric) == dot(v1, v2)
	end


	@testset "test higher dimensions" begin
		v1 = VectorSpatial(SVector(1., 2., 3.0, 4.0, 5.0, 6.0, 7.0))
		v2 = VectorSpatial(SVector(7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0))
		@test length(v1) == 7
		@test dot(v1, v2) == sum(i * (8 - i) for i = 1 : 7) 
	end

	@testset "test lower dimensions" begin
		v1 = VectorSpatial(SVector(1., 2.))
		v2 = VectorSpatial(SVector(3.0, 4.0))
		@test length(v1) == 2
		@test v1.x == 1.0
		@test v1.y == 2.0
		@test dot(v1, v2) == 1.0 * 3.0 + 2.0 * 4.0
	end

end


@testset "VectorLorentz Tests" begin

	@testset "constructor with StaticVector" begin
		v = VectorLorentz(SVector(1., 2., 3.0, 4.0))
		@test v.vector == SVector(1., 2., 3.0, 4.0)
		@test length(v) == 4
		@test eltype(v) == Float64
	end

	@testset "constructor with AbstractVector" begin
		v = VectorLorentz([1., 2., 3., 4.])
		@test v.vector == MVector(1., 2., 3., 4.)
		@test length(v) == 4
		@test eltype(v) == Float64
	end

	@testset "constructor with Varargs" begin
		v = VectorLorentz(1., 2., 3.0, 4.)
		@test v.vector == MVector(1., 2., 3., 4.)
		@test length(v) == 4
		@test eltype(v) == Float64
	end

	@testset "property access" begin
		v = VectorLorentz(SVector(1., 2., 3.0, 4.0))
		@test v.x == 1.0
		@test v.y == 2.0
		@test v.z == 3.0
		@test v.t == 4.0
	end

	@testset "spatial part extraction" begin
		v = VectorLorentz(SVector(1., 2., 3., 4.))
		spatial = getSpatialPart(v)
		@test spatial isa VectorSpatial
		@test spatial.vector == SVector(1., 2., 3.)
		@test length(spatial) == 3
		@test eltype(spatial) == Float64
	end

	@testset "temporal part extraction" begin
		v = VectorLorentz(SVector(1., 2., 3., 4.))
		temporal = getTemporalPart(v)
		@test temporal == 4.
	end

	@testset "dot product" begin
		v1 = VectorLorentz(SVector{4, Float64}(1., 2., 3., 4.))
		v2 = VectorLorentz(SVector{4, Float64}(4., 3., 2., 2.))
		@test dot(v1, v2, MetricMinkowski(4)) == 1. * 4. + 2. * 3. + 3. * 2. - 4. * 2.
	end

	@testset "dot product with metric" begin
		v1 = VectorLorentz(SVector{4, Float64}(1., 2., 3., 4.))
		v2 = VectorLorentz(SVector{4, Float64}(4., 3., 2., 1.))
		metric1 = MetricMinkowski(4, Float64, MostlyMinus)
		metric2 = MetricMinkowski(4, Float64, MostlyPlus)
		@test dot(v1, v2, metric1) == 4.0 * 1.0 - (1.0 * 4.0 + 2.0 * 3.0 + 3.0 * 2.0)
		@test dot(v1, v2, metric2) == (1.0 * 4.0 + 2.0 * 3.0 + 3.0 * 2.0) - 4.0 * 1.0
	end

	@testset "property access for 1+1D" begin
		v = VectorLorentz(SVector(1., 2.))
		@test v.x == 1.
		@test v.t == 2.
	end

	@testset "spatial part extraction for 1+1D" begin
		v = VectorLorentz(SVector(1., 2.))
		spatial = getSpatialPart(v)
		@test spatial.vector == SVector(1.) 
		@test length(spatial) == 1
		@test eltype(spatial) == Float64
	end

	@testset "temporal part extraction for 1+1D" begin
		v = VectorLorentz(SVector(1., 2.))
		temporal = getTemporalPart(v)
		@test temporal == 2.
	end

	@testset "dot product for 1+1D" begin
		v1 = VectorLorentz(SVector(1., 2.))
		v2 = VectorLorentz(SVector(3., 4.))
		mA = MetricMinkowski(2, Float64, MostlyPlus)
		mB = MetricMinkowski(2, Float64, MostlyMinus)
		@test dot(v1, v2, mA) == 1. * 3. - 2. * 4.
		@test dot(v1, v2, mB) == -1. * 3. + 2. * 4.
	end

	@testset "dot product with metric for 1+1D" begin
		v1 = VectorLorentz(SVector(1., 2.))
		v2 = VectorLorentz(SVector(3., 4.))
		metric = MetricMinkowski(2, Float64, MostlyPlus)
		@test dot(v1, v2, metric) == 1. * 3. -  2. * 4.
	end

	@testset "coordinate extraction" begin
		v = VectorLorentz(1., 2.)
		@test getSpatialPart(v, MetricMinkowski(2)) == VectorSpatial(1.)
		@test_throws DimensionMismatch getSpatialPart(v, MetricMinkowski(4))
		@test getTemporalPart(v, MetricMinkowski(2)) == 2.
		@test_throws DimensionMismatch getTemporalPart(v, MetricMinkowski(4))
		mixedMetric = MetricMinkowski(2, Float32)
		@test getSpatialPart(v, mixedMetric) == VectorSpatial(1.)
		@test getTemporalPart(v, mixedMetric) == 2.
		unitVector = VectorLorentz([1., 2.] .* u"m")
		@test getSpatialPart(unitVector, mixedMetric) == VectorSpatial(1u"m")
		@test getTemporalPart(unitVector, mixedMetric) == 2u"m"
		@test_throws DimensionMismatch getSpatialPart(unitVector, MetricMinkowski(4))
		@test_throws DimensionMismatch getTemporalPart(unitVector, MetricMinkowski(4))
		@test v.x == 1.
		@test v.t == 2.
		@test_throws FieldAccessError v.y
		@test_throws FieldAccessError VectorLorentz(1., 2., 3.).z
		@test_throws FieldAccessError VectorLorentz(1.).x
		@test VectorLorentz(1., 2., 3., 4., 5.).z == 3.
	end

end


@testset "Vector Operations Tests" begin
	v1 = VectorSpatial(SVector(1., 2., 3.))
	v2 = VectorSpatial(SVector(4., 5., 6.))
	v3 = VectorLorentz(SVector(1., 2., 3., 4.))
	v4 = VectorLorentz(SVector(4., 3., 2., 1.))
	scalar = 2.

	@testset "arithmetic and promotion" begin
		for vectorType ∈ (VectorSpatial, VectorLorentz, FourPosition, FourVelocity, FourMomentum, FourCurrentDensity)
			v = vectorType(1, 2.)
			@test eltype(v) == Float64
			@test collect(v) == [1., 2.]
			for result ∈ (v + v, v - v, +v, -v, 2 * v, v * 2, v / 2)
				@test result isa vectorType
			end
			@test collect(v + v) == [2., 4.]
			@test collect(v - v) == [0., 0.]
			@test collect(-v) == [-1., -2.]
			@test collect(v / 2) == [0.5, 1.]
			@test dot(v + v, v + v) == 4 * dot(v, v)
			@test dot(-v, -v) == dot(v, v)
			@test_throws DimensionMismatch v + vectorType(1.)
			@test_throws DimensionMismatch vectorType(1.) - v
			@test_throws DimensionMismatch dot(v, vectorType(1.))
		end
	end

	@testset "vector addition" begin
		result = v1 + v2
		@test result isa VectorSpatial
		@test result.vector == SVector(5.0, 7.0, 9.0)

		result = v3 + v4
		@test result isa VectorLorentz
		@test result.vector == SVector(5., 5., 5., 5.)
	end

	@testset "vector subtraction" begin
		result = v1 - v2
		@test result isa VectorSpatial
		@test result.vector == SVector(-3., -3., -3.)
	end

	@testset "vector scalar multiplication" begin
		result1 = v1 * scalar
		result2 = scalar * v1
		@test result1 isa VectorSpatial
		@test result2 isa VectorSpatial
		@test result1.vector == SVector(2., 4., 6.)
		@test result2.vector == SVector(2., 4., 6.)
	end

	@testset "vector scalar division" begin
		result = v1 / scalar
		@test result isa VectorSpatial
		@test result.vector == SVector(0.5, 1.0, 1.5)
	end

	@testset "multiplication and division by units" begin
		unitAllocations(v) = @allocated v * u"m"
		for vectorType ∈ (VectorSpatial, VectorLorentz, FourPosition, FourVelocity, FourMomentum, FourCurrentDensity), F ∈ (Float32, Float64)
			v = vectorType(F[3, 0, 1])
			for result ∈ (v * u"m", u"m" * v, v / u"m^-1")
				@test result isa vectorType{3, typeof(one(F) * u"m")}
				@test result == v * 1u"m"
			end
			@test (@inferred v * u"m") isa vectorType
			@test (@inferred v / u"s") == v / 1u"s"
			@test (v * u"m") / u"m" == v
			unitAllocations(v)
			@test unitAllocations(v) == 0
		end
		# the product of a Lorentz vector with units is the Minkowski one, not the Euclidean one
		p = FourMomentum(3., 0., 0., 1.)
		@test norm²(p * u"kg * m / s") == 8u"(kg * m / s)^2"
		@test norm²(p * u"kg * m / s") == norm²(p) * u"(kg * m / s)^2"
		@test PhysicalVectors.getComponents(VectorSpatial(MVector(1., 2.)) * u"m") isa MVector
	end

	@testset "scalar divided by vector (component-wise)" begin
		result = scalar / v1
		@test result isa VectorSpatial
		@test result.vector == SVector(2., 1., 2. / 3.)
		@test (scalar / v3) isa VectorLorentz
		@test (scalar / v3).vector == SVector(2., 1., 2. / 3., 0.5)
		@test PhysicalVectors.getComponents(1. / VectorSpatial(MVector(1., 2.))) isa MVector
		@test (1. / VectorSpatial([1., 2.] .* u"m")).vector == SVector(1., 0.5) .* u"m^-1"
		@test (1f0 / VectorSpatial(1f0, 2f0)) isa VectorSpatial{2, Float32}
	end

	@testset "vector dot product" begin
		result = dot(v1, v2)
		@test result == 1.0 * 4.0 + 2.0 * 5.0 + 3.0 * 6.0
	end

	@testset "vector norm" begin
		result = norm(v1)
		@test result == sqrt(1 + 4. + 9.)
	end

	@testset "vector norm: complex components give a real result" begin
		v = VectorSpatial(3. + 4im, 0. + 0im)
		@test norm2(v) === 25.
		@test norm(v) === 5.
		@test norm(v, MetricEuclid(2)) === 5.
		# ⟨w, w⟩ = |1 + i|² - |2i|² = 2 - 4
		w = VectorLorentz(1. + 1im, 2im)
		@test norm2(w) === -2.
		@test norm(w, MetricMinkowski(2, MostlyMinus)) === sqrt(2.)
	end

	@testset "vector norm: timelike Lorentz vector" begin
		@test_throws DomainError norm(VectorLorentz(0., 1.))
		@test norm(VectorLorentz(0., 1.), MetricMinkowski(2, MostlyMinus)) == 1.
	end

	@testset "cross product" begin
		result = cross(v1, v2)
		@test result isa VectorSpatial
		@test result == SVector(-3., 6., -3.)
	end

	@testset "default products and complex conjugation" begin
		for vectorType ∈ (VectorLorentz, FourPosition, FourVelocity, FourMomentum, FourCurrentDensity)
			v = vectorType(1, 2)
			@test dot(v, v) == -3
			v = vectorType([1., 2.] .* u"m")
			@test dot(v, v) == -3 * u"m^2"
			@test dot(v, v, MetricMinkowski(2)) == -3u"m^2"
			a = vectorType(1. + 2im, 3. + 4im)
			b = vectorType(2. - 1im, 5. - 2im)
			expected = conj(a[1]) * b[1] - conj(a[2]) * b[2]
			@test dot(a, b) == expected
			@test dot(a, b, MetricMinkowski(2)) == expected
			@test dot(a, b, MetricMinkowski(2, MostlyMinus)) == -expected
		end
		@test dot(VectorLorentz(2), VectorLorentz(2)) == -4
		@test dot(VectorLorentz(2u"m"), VectorLorentz(2u"m")) == -4 * u"m^2"
	end

	@testset "mixed Lorentz types use the Minkowski product" begin
		lorentzTypes = (VectorLorentz, FourPosition, FourVelocity, FourMomentum, FourCurrentDensity)
		for typeA ∈ lorentzTypes, typeB ∈ lorentzTypes
			a = typeA(1., 2.)
			b = typeB(3., 4.)
			@test a isa PhysicalVectors.AbstractLorentzVector
			@test dot(a, b) == 1. * 3. - 2. * 4.
			@test dot(a, b) == dot(VectorLorentz(1., 2.), VectorLorentz(3., 4.))
			@test dot(a, b, MetricMinkowski(2, MostlyMinus)) == -(1. * 3. - 2. * 4.)
			@test_throws DimensionMismatch dot(a, typeB(1., 2., 3.))
		end

		p = FourMomentum(0., 0., 0., 1.)
		x = FourPosition(1., 0., 0., 2.)
		@test dot(p, x) == -2.
		@test dot(p, x) == dot(x, p)
		@test dot(FourMomentum([1., 2.] .* u"kg * m / s"), FourPosition([3., 4.] .* u"m")) == -5u"kg * m^2 / s"
	end

	@testset "incompatible vector kinds throw" begin
		s = VectorSpatial(1., 2.)
		l = VectorLorentz(1., 2.)
		@test_throws ArgumentError dot(s, l)
		@test_throws ArgumentError dot(l, s)
		@test_throws ArgumentError dot(s, l, MetricEuclid(2))
		@test_throws ArgumentError s + l
		@test_throws ArgumentError l - s
		@test_throws ArgumentError FourPosition(1., 2.) + FourMomentum(1., 2.)
		@test_throws ArgumentError FourPosition(1., 2.) - VectorLorentz(1., 2.)
	end

end


@testset "Unit Toggler Tests" begin
	
	v1a = VectorSpatial(SVector(1., 2., 3.))
	v1b = VectorSpatial(SVector{3}([1., 2., 3.] .* u"m"))
	v2a = VectorLorentz(1., 2., 3., 4.)
	v2b = VectorLorentz([1., 2., 3., 4.] .* u"m / s")

	@test getUnitSystem(eltype(v1a)) == UnitlessSystem()
	@test getUnitSystem(eltype(v1b)) == UnitfullSystem()
	@test getUnitSystem(eltype(v2a)) == UnitlessSystem()
	@test getUnitSystem(eltype(v2b)) == UnitfullSystem()
	@test getUnitSystemModule(getUnitSystem(eltype(v1a))) === Cosmonstants.Unitless
	@test getUnitSystemModule(getUnitSystem(eltype(v1b))) === Cosmonstants.Unitfull

	# the constants of a unit system are its properties
	@test getUnitSystem(eltype(v1a)).c_0 === Cosmonstants.Unitless.c_0
	@test getUnitSystem(eltype(v1b)).c_0 === Cosmonstants.Unitfull.c_0
	@test Cosmonstants.ɄnitSys.c_0 isa Real
	@test Cosmonstants.UnitSys.c_0 isa Unitful.AbstractQuantity
	@test Cosmonstants.UnitSys.c_0 == Cosmonstants.ɄnitSys.c_0 * u"m / s"

	# the getters convert the temporal part with the speed of light of the matching unit system
	c = Cosmonstants.ɄnitSys.c_0
	@test getTime(FourPosition(0., 0., 0., c)) == 1.
	@test getTime(FourPosition([0., 0., 0., c] .* u"m")) == 1u"s"
	@test getEnergy(FourMomentum(0., 0., 0., 1.)) == c
	@test getEnergy(FourMomentum([0., 0., 0., 1.] .* u"kg * m / s")) == c * u"J"
	@test PhysicalVectors.getChargeDensity(FourCurrentDensity(0., 0., 0., c)) == 1.
	@test PhysicalVectors.getChargeDensity(FourCurrentDensity([0., 0., 0., c] .* u"A / m^2")) == 1u"C / m^3"
	@test getChargeDensity(FourCurrentDensity(1., 2., 3., 2c)) == 2.
	@test getCurrentDensity(FourCurrentDensity(1., 2., 3., c)) == VectorSpatial(1., 2., 3.)
	@test getCurrentDensity(FourCurrentDensity([1., 2., 3., c] .* u"A / m^2")) == VectorSpatial(1., 2., 3.) * u"A / m^2"
	@test_throws ArgumentError getTime(FourPosition(0im, 0im, 0im, 1im))

	@testset "unit toggler: precision of the input is kept" begin
		for F ∈ (Float32, Float64)
			x = FourPosition(F[0, 0, 0, 1])
			xu = FourPosition(F[0, 0, 0, 1] .* u"m")
			p = FourMomentum(F[0, 0, 0, 1])
			pu = FourMomentum(F[0, 0, 0, 1] .* u"kg * m / s")
			j = FourCurrentDensity(F[0, 0, 0, 1])
			ju = FourCurrentDensity(F[0, 0, 0, 1] .* u"A / m^2")
			@test (@inferred getTime(x)) isa F
			@test (@inferred getTime(xu)) isa Unitful.Quantity{F}
			@test (@inferred getEnergy(p)) isa F
			@test (@inferred getEnergy(pu)) isa Unitful.Quantity{F}
			@test (@inferred PhysicalVectors.getChargeDensity(j)) isa F
			@test (@inferred PhysicalVectors.getChargeDensity(ju)) isa Unitful.Quantity{F}
			@test getTime(x) ≈ 1 / F(c)
			@test getTime(xu) ≈ 1u"m" / F(c)u"m / s"
			@test getEnergy(pu) ≈ F(c) * u"J"
		end
	end

	@testset "unit toggler: no allocations" begin
		timeAllocations(x) = @allocated getTime(x)
		energyAllocations(p) = @allocated getEnergy(p)
		x = FourPosition([0., 0., 0., 1.] .* u"m")
		p = FourMomentum(0f0, 0f0, 0f0, 1f0)
		timeAllocations(x)
		energyAllocations(p)
		@test timeAllocations(x) == 0
		@test energyAllocations(p) == 0
	end

end


@testset "Storage, components, and performance" begin

	getComponents = PhysicalVectors.getComponents

	@testset "default immutable storage" begin
		for vectorType ∈ (VectorSpatial, VectorLorentz, FourPosition, FourMomentum)
			@test vectorType(1., 2.).vector isa SVector || vectorType(1., 2.).vector.vector isa SVector
			@test getComponents(vectorType([1., 2.])) isa SVector
			@test getComponents(vectorType(1., 2.) + vectorType(3., 4.)) isa SVector
		end
		@test_throws ErrorException VectorSpatial(1., 2.)[1] = 5.
		w = VectorSpatial(MVector(1., 2.))
		w[1] = 5.
		@test w == VectorSpatial(5., 2.)
		@test getComponents(w + w) isa MVector
	end

	@testset "component types" begin
		@test_throws ArgumentError FourPosition(1.0u"kg", 0., 0., 1.0u"m")
		for vectorType ∈ (VectorSpatial, VectorLorentz, FourPosition)
			@test_throws ArgumentError vectorType(1.0u"m", 1.0u"s")
			@test_throws ArgumentError vectorType([1.0u"m", 1.0u"s"])
			@test_throws ArgumentError vectorType(1u"kg", 0u"m", 0u"m", 1u"m")
			@test (@inferred vectorType(1, 2.0, 3f0)) == [1., 2., 3.]
			@test vectorType(1u"m", 2.0u"km") == [1., 2000.] .* u"m"
		end
		# building a vector from many numbers does not allocate memory either
		buildUniform(x) = VectorSpatial(ntuple(i -> x, Val(33))...)
		buildMixed(x, y) = VectorSpatial(ntuple(i -> isodd(i) ? x : y, Val(33))...)
		uniformAllocations(x) = @allocated buildUniform(x)
		mixedAllocations(x, y) = @allocated buildMixed(x, y)
		uniformAllocations(1.)
		mixedAllocations(1., 2)
		@test uniformAllocations(1.) == 0
		@test mixedAllocations(1., 2) == 0
		@test_throws ArgumentError VectorSpatial(SVector{2, Real}(1, 2.))
		@test eltype(VectorSpatial(Real[1, 2.])) == Float64
		@test eltype(VectorLorentz(1, 2.)) == Float64
	end

	@testset "type stability" begin
		p = FourMomentum(1., 2., 3., 10.)
		x = FourPosition(0., 1., 0., 3.)
		s = VectorSpatial(1., 2., 3.)
		@test (@inferred getSpatialPart(p)) isa VectorSpatial{3, Float64, SVector{3, Float64}}
		@test (@inferred dot(p, x)) == 2. - 30.
		@test (@inferred norm2(p)) == 14. - 100.
		@test (@inferred p + p) isa typeof(p)
		@test (@inferred 2 * s) isa typeof(s)
		@test (@inferred dot(p, x, MetricMinkowski(4))) == dot(p, x)
	end

end
