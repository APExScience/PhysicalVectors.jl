@testset "Copy and broadcasting" begin

	vectorTypes = (VectorSpatial, VectorLorentz, FourPosition, FourVelocity, FourMomentum, FourCurrentDensity)
	getComponents = PhysicalVectors.getComponents

	@testset "copy" begin
		for vectorType ∈ vectorTypes
			v = vectorType(3., 0., 1.)
			@test (@inferred copy(v)) === v
			w = vectorType(MVector(3., 0., 1.))
			u = copy(w)
			@test u isa typeof(w)
			u[1] = 7.
			@test w[1] == 3.
			@test u[1] == 7.
		end
		@test norm²(copy(FourMomentum(3., 0., 0., 1.))) == 8.
	end

	@testset "zero" begin
		for vectorType ∈ vectorTypes, unit ∈ (1f0, 1., 1.0u"m")
			v = vectorType([3., 0., 1.] .* unit)
			z = @inferred zero(v)
			@test z === (@inferred zero(typeof(v)))
			@test z isa typeof(v)
			@test iszero(z)
			@test v + z === z + v === v
			vs = [v, 2 * v]
			@test sum(vs; init = zero(v)) === sum(vs; init = zero(eltype(vs))) === 3 * v
			@test sum(empty(vs)) === z
		end
		m = VectorSpatial(MVector(1., 2.))
		z = zero(m)
		@test z isa typeof(m)
		@test zero(typeof(m)) isa typeof(m)
		z[1] = 5.
		@test m == [1., 2.]
		p = FourMomentum(3., 0., 0., 1.)
		@test norm²(sum([p, p]; init = zero(p))) == 32.
	end

	@testset "the kind is kept with scalars, units, and vectors of the same kind" begin
		for vectorType ∈ vectorTypes, F ∈ (Float32, Float64)
			v = vectorType(F[3, 0, 1])
			w = vectorType(F[1, 2, 3])
			@test (@inferred broadcast(*, 2, v)) === 2 * v
			@test (@inferred broadcast(+, v, w)) === v + w
			@test 2 .* v .- w ./ 2 === 2 * v - w / 2
			@test v .* u"m" === v * u"m"
			@test v .* 2u"m" === v * 2u"m"
			@test uconvert.(u"m", v * u"km") == 1000 * v * u"m"
			@test uconvert.(u"m", v * u"km") isa vectorType
			@test ustrip.(u"m", v * u"km") == 1000 * v
			@test (v .^ 2) isa vectorType{3, F}
			@test collect(v .^ 2) == F[9, 0, 1]
			@test Float32.(v) isa vectorType{3, Float32}
			@test big.(v) isa vectorType{3, BigFloat}
			@test complex.(v) isa vectorType{3, Complex{F}}
		end
		# hence inner products keep using the metric
		p = FourMomentum(3., 0., 0., 1.)
		@test norm²(big.(p)) == norm²(1 .* p) == 8.
		@test norm²(p .* u"kg * m / s") == 8u"(kg * m / s)^2"
		@test_throws DomainError norm(1 .* FourMomentum(0., 0., 1., 2.))
	end

	@testset "results that are not physical vectors" begin
		p = FourMomentum(3., 0., 0., -1.)
		x = FourPosition(1., 2., 3., 4.)
		@test (p .> 0) isa SVector{4, Bool}
		@test (p .> 0) == [true, false, false, false]
		@test p[p .> 0] == [3.]
		@test all(isfinite.(p))
		@test string.(p) isa SVector{4, String}
		# there is no common kind with a different kind, or with a plain collection
		@test p .* x == [3., 0., 0., -4.]
		@test p .* x isa Vector{Float64}
		@test (p .* x) .+ p isa Vector{Float64}
		for w ∈ ([1., 1., 1., 2.], SVector(1., 1., 1., 2.), (1., 1., 1., 2.))
			@test p .* w == w .* p == [3., 0., 0., -2.]
			@test ! (p .* w isa PhysicalVectors.AbstractPhysicalVector)
			@test ! (2 .* p .* w isa PhysicalVectors.AbstractPhysicalVector)
		end
		@test p .* x' == collect(p) * collect(x)'
		@test p .* x' isa Matrix{Float64}
		@test_throws DimensionMismatch p .+ FourMomentum(1., 2.)
	end

	@testset "a vector as a scalar" begin
		# as for any other array, `Ref` is needed to pass the whole vector to each call
		energy(p::FourMomentum, scale) = scale * p[end]
		p = FourMomentum(0., 0., 1., 2.)
		@test energy.(Ref(p), [1., 2., 3.]) == [2., 4., 6.]
		@test Ref(p) .* [1., 2.] == [p, 2 * p]
		@test_throws DimensionMismatch energy.(p, [1., 2., 3.])
	end

	@testset "in-place broadcasting" begin
		v = VectorSpatial(MVector(1., 2., 3.))
		w = VectorSpatial(4., 5., 6.)
		v .= 2 .* v .+ w
		@test v == [6., 9., 12.]
		@test v isa VectorSpatial{3, Float64, MVector{3, Float64}}
		v .= view(v, 3 : -1 : 1)
		@test v == [12., 9., 6.]
		@test getComponents(2 .* v) isa MVector
		# source and destination share their storage
		m = MVector(1., 2., 3.)
		u = VectorSpatial(m)
		u .= view(m, 3 : -1 : 1)
		@test u == [3., 2., 1.]
		m .= view(u, 3 : -1 : 1)
		@test u == [1., 2., 3.]
		a = zeros(3)
		a .= 2 .* w
		@test a == [8., 10., 12.]
	end

	@testset "no allocations" begin
		scaleAllocations(v) = @allocated 2 .* v
		unitAllocations(v) = @allocated v .* u"m"
		fusedAllocations(v, w) = @allocated 2 .* v .- w ./ 3
		copyAllocations(v) = @allocated copy(v)
		for vectorType ∈ vectorTypes
			v = vectorType(1., 2., 3., 4.)
			for allocations ∈ (scaleAllocations, unitAllocations, copyAllocations)
				allocations(v)
				@test allocations(v) == 0
			end
			fusedAllocations(v, v)
			@test fusedAllocations(v, v) == 0
		end
	end

end


@testset "Approximate comparison" begin

	for unit ∈ (1, u"kg * m / s")
		# timelike, lightlike, and spacelike
		for components ∈ ([0., 0., 1., 2.], [0., 3., 4., 5.], [3., 0., 0., 1.])
			p = FourMomentum(components .* unit)
			q = FourMomentum(components .* (1 + 1e-12) .* unit)
			@test p ≈ p
			@test p ≈ q
			@test ! (p ≈ 1.001 * p)
			@test isapprox(p, 1.001 * p; rtol = 1e-2)
			@test isapprox(p, 1.001 * p; atol = 0.1 * unit)
			@test ! isapprox(p, 1.001 * p; atol = 1e-6 * unit)
			@test p ≈ collect(q)
			@test collect(q) ≈ p
		end
		# different events with a null separation
		@test ! (FourPosition([3., 0., 0., 0.] .* unit) ≈ FourPosition([4., 0., 0., 1.] .* unit))
		@test VectorSpatial([1., 2.] .* unit) ≈ VectorSpatial([1., 2. + 1e-12] .* unit)
	end
	@test (@inferred isapprox(FourMomentum(0., 0., 1., 2.), FourMomentum(0., 0., 1., 2.)))
	@test FourMomentum(0f0, 0f0, 1f0, 2f0) ≈ FourMomentum(0., 0., 1., 2.)
	@test FourPosition([0., 1.] .* u"km") ≈ FourPosition([0., 1000.] .* u"m")
	@test ! (FourPosition([0., 1.] .* u"m") ≈ FourPosition([0., 1.] .* u"s"))
	@test ! (FourPosition([0., 1.] .* u"m") ≈ FourPosition(0., 1.))
	@test ! (FourPosition(0., 1.) ≈ FourPosition([0., 1.] .* u"m"))
	@test ! (FourPosition(NaN, 1.) ≈ FourPosition(NaN, 1.))
	@test isapprox(FourPosition(NaN, 1.), FourPosition(NaN, 1.); nans = true)
	@test_throws ArgumentError FourPosition(1., 2.) ≈ FourMomentum(1., 2.)
	@test_throws DimensionMismatch FourPosition(1., 2.) ≈ FourPosition(1., 2., 3.)
	@test_throws DimensionMismatch FourPosition([1., 2.] .* u"m") ≈ FourPosition(1., 2., 3.)
	@test_throws DimensionMismatch FourPosition(1., 2.) ≈ [1., 2., 3.]

	@testset "arrays of vectors" begin
		for unit ∈ (1, u"kg * m / s")
			ps = [FourMomentum([0., 0., 1., 2.] .* unit), FourMomentum([0., 0., 0., 0.] .* unit)]
			qs = [FourMomentum([0., 0., 1., 2.] .* unit), FourMomentum([0., 0., 0., 1e-12] .* unit)]
			@test ps ≈ ps
			@test ps ≈ qs # the norm runs over all vectors
			@test ! all(ps .≈ qs)
			@test ! (ps ≈ 1.001 .* ps)
			@test isapprox(ps, 1.001 .* ps; atol = 0.1 * unit)
			@test permutedims(ps) ≈ permutedims(qs)
			@test ! ([FourPosition([3., 0., 0., 0.] .* unit)] ≈ [FourPosition([4., 0., 0., 1.] .* unit)])
			@test_throws DimensionMismatch ps ≈ qs[1 : 1]
		end
		@test_throws ArgumentError [FourPosition(1., 2.)] ≈ [FourMomentum(1., 2.)]
		@test_throws DimensionMismatch [FourPosition(1., 2.), FourPosition(1., 2., 3.)] ≈ [FourPosition(1., 2., 3.), FourPosition(1., 2.)]
	end

end
