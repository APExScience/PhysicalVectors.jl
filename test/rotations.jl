@testset "Rotations" begin

	ex = VectorSpatial(1., 0., 0.)
	ey = VectorSpatial(0., 1., 0.)
	ez = VectorSpatial(0., 0., 1.)

	@testset "2D rotations" begin
		@test rotate(VectorSpatial(1., 0.), π / 2) ≈ VectorSpatial(0., 1.) atol = 1e-15
		@test rotate(VectorSpatial(0., 1.), π / 2) ≈ VectorSpatial(-1., 0.) atol = 1e-15
		@test rotate(VectorSpatial(1., 0.), 90u"°") ≈ rotate(VectorSpatial(1., 0.), π / 2)
		@test getRotationMatrix(π / 3) * SVector(1., 2.) ≈ rotate(VectorSpatial(1., 2.), π / 3)
		@test isRotationMatrix(getRotationMatrix(0.7))
		@test rotate(VectorSpatial(1., 2.), 0.4, 1, 2) ≈ rotate(VectorSpatial(1., 2.), 0.4)
	end

	@testset "3D rotations follow the right-hand rule" begin
		@test rotate(ex, ez, π / 2) ≈ ey atol = 1e-15
		@test rotate(ey, ex, π / 2) ≈ ez atol = 1e-15
		@test rotate(ez, ey, π / 2) ≈ ex atol = 1e-15
		@test rotate(ex, 2 * ez, π / 2) ≈ ey atol = 1e-15
		@test rotate(ex, ez, 2π) ≈ ex atol = 1e-15
		@test rotate(ex, ex, 1.) ≈ ex
		@test_throws ArgumentError rotate(ex, VectorSpatial(0., 0., 0.), 1.)
	end

	@testset "plane rotations" begin
		v = VectorSpatial(1., 2., 3.)
		@test rotate(v, 0.3, 1, 2) ≈ rotate(v, ez, 0.3)
		@test rotate(v, 0.3, 2, 3) ≈ rotate(v, ex, 0.3)
		@test rotate(v, 0.3, 3, 1) ≈ rotate(v, ey, 0.3)
		@test rotate(v, 0.3, 2, 1) ≈ rotate(v, ez, -0.3)
		w = VectorSpatial(1., 2., 3., 4., 5.)
		@test norm(rotate(w, 1.1, 2, 5)) ≈ norm(w)
		@test rotate(w, 1.1, 2, 5)[[1, 3, 4]] == w[[1, 3, 4]]
		@test_throws ArgumentError rotate(v, 0.3, 1, 1)
		@test_throws ArgumentError rotate(v, 0.3, 0, 2)
		@test_throws ArgumentError rotate(v, 0.3, 1, 4)
	end

	@testset "rotation matrices" begin
		axis = VectorSpatial(1., -2., 0.5)
		v = VectorSpatial(0.3, 1.2, -0.7)
		R = getRotationMatrix(axis, 0.9)
		@test isRotationMatrix(R)
		@test rotate(v, R) ≈ rotate(v, axis, 0.9)
		@test R * normalize(collect(axis)) ≈ normalize(collect(axis))
		@test getRotationMatrix(axis, 0.9) * getRotationMatrix(axis, -0.9) ≈ I
		@test_throws DimensionMismatch rotate(v, getRotationMatrix(0.3))
		@test ! isRotationMatrix([1. 0. 0.; 0. 1. 0.; 0. 0. -1.])
		@test ! isRotationMatrix([1. 1.; 0. 1.])
		@test ! isRotationMatrix(ones(2, 3))
		@test ! isRotationMatrix([im 0; 0 -im]) # unitary, with unit determinant, but not real
		@test isRotationMatrix(complex(R))
		@test rotate(v, Matrix(R)) ≈ rotate(v, R)
	end

	@testset "alignment rotation" begin
		rng = Random.Xoshiro(42)
		pairs = [(randn(rng, 3), randn(rng, 3)) for _ ∈ 1 : 200]
		push!(pairs, ([1., 2., 3.], [1., 2., 3.]), ([1., 2., 3.], [2., 4., 6.]))
		push!(pairs, ([1., 2., 3.], [-1., -2., -3.]), ([0., 0., 1.], [0., 0., -1.]), ([1., 0., 0.], [-1., 1e-12, 0.]))
		for (a, b) ∈ pairs
			R = getRotationMatrix(VectorSpatial(a), VectorSpatial(b))
			@test isRotationMatrix(R)
			@test R * normalize(a) ≈ normalize(b) atol = 1e-12
			# the smallest rotation turns by the angle between a and b: tr(R) = 1 + 2 cos θ
			cosθ = dot(normalize(a), normalize(b))
			@test tr(R) ≈ 1 + 2 * cosθ atol = 1e-10
		end
		@test getRotationMatrix(VectorSpatial(1., 2., 3.), VectorSpatial(1., 2., 3.)) ≈ I
	end

	@testset "invariants, units, and storage" begin
		rng = Random.Xoshiro(7)
		for _ ∈ 1 : 100
			u = VectorSpatial(randn(rng, 3))
			v = VectorSpatial(randn(rng, 3))
			axis = VectorSpatial(randn(rng, 3))
			θ = 2π * rand(rng)
			@test norm(rotate(u, axis, θ)) ≈ norm(u)
			@test dot(rotate(u, axis, θ), rotate(v, axis, θ)) ≈ dot(u, v)
			@test cross(rotate(u, axis, θ), rotate(v, axis, θ)) ≈ rotate(cross(u, v), axis, θ)
		end

		v = VectorSpatial([1., 2., 3.] .* u"m")
		w = rotate(v, ez, π / 2)
		@test unit(w[1]) == u"m"
		@test w ≈ VectorSpatial([-2., 1., 3.] .* u"m")
		@test rotate(VectorSpatial(1., 0., 0.), VectorSpatial([0., 0., 2.] .* u"m"), π / 2) ≈ ey atol = 1e-15

		@test rotate(VectorSpatial(SVector(1., 2., 3.)), ez, 0.1).vector isa SVector
		@test rotate(VectorSpatial(MVector(1., 2., 3.)), ez, 0.1).vector isa MVector
		@test eltype(rotate(VectorSpatial(1f0, 2f0), 0.5f0)) == Float32
		@test eltype(rotate(VectorSpatial(1f0, 2f0, 3f0), VectorSpatial(0f0, 0f0, 1f0), 0.5f0)) == Float32
	end

	@testset "Lorentz vectors" begin
		axis = VectorSpatial(1., -2., 0.5)
		R = getRotationMatrix(axis, 0.9)
		for vectorType ∈ (VectorLorentz, FourPosition, FourVelocity, FourMomentum, FourCurrentDensity), unit ∈ (1, u"m")
			v = vectorType([1., 2., 3., 5.] * unit)
			x = getSpatialPart(v)
			for args ∈ ((axis, 0.9), (R, ), (0.9, 1, 3), (axis, 30u"°"))
				w = @inferred rotate(v, args...)
				@test w isa vectorType
				@test getSpatialPart(w) == rotate(x, args...)
				@test getTemporalPart(w) === getTemporalPart(v)
				@test norm²(w) ≈ norm²(v)
			end
			u = vectorType([1., 2., 5.] * unit)
			@test rotate(u, 0.4) isa vectorType
			@test getSpatialPart(rotate(u, 0.4)) == rotate(getSpatialPart(u), 0.4)
		end
		@test PhysicalVectors.getComponents(rotate(FourMomentum(MVector(1., 2., 3., 5.)), axis, 0.9)) isa MVector
		@test eltype(rotate(FourMomentum(1f0, 2f0, 3f0, 5f0), VectorSpatial(0f0, 0f0, 1f0), 0.5f0)) == Float32
		@test eltype(rotate(FourMomentum(1f0, 2f0, 3f0, 5f0), axis, 0.5)) == Float64
		@test eltype(rotate(FourMomentum(1, 2, 3, 5), axis, 0.5)) == Float64

		# the arguments refer to the spatial part only
		p = FourMomentum(1., 2., 3., 5.)
		@test_throws ArgumentError rotate(p, 0.1, 1, 4)
		@test_throws DimensionMismatch rotate(p, Matrix(1. * I, 4, 4))
		@test_throws MethodError rotate(p, 0.1)
		@test_throws MethodError getRotationMatrix(VectorLorentz(1., 2., 3.), 0.1)

		countAllocations(v, args...) = @allocated rotate(v, args...)
		w = VectorLorentz(SVector{40}(ntuple(Float64, 40)))
		countAllocations(w, 0.3, 1, 2)
		@test countAllocations(w, 0.3, 1, 2) == 0
		countAllocations(p, axis, 0.9)
		countAllocations(p, R)
		@test countAllocations(p, axis, 0.9) == 0
		@test countAllocations(p, R) == 0
	end

end
