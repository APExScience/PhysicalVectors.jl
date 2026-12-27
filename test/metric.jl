@testset "MetricEuclid Tests" begin

	@testset "constructor with SMatrix" begin
		m = MetricEuclid(SMatrix{3, 3, Float64}(Diagonal([1, 1, 1.])))
		@test m.tensor == SMatrix{3, 3, Float64}(I)
		@test size(m) == (3, 3)
		@test eltype(m) == Float64
	end

	@testset "constructor with AbstractMatrix" begin
		m = MetricEuclid([1. 0. 0.; 0. 1. 0.; 0. 0. 1.])
		@test m.tensor == SMatrix{3, 3, Float64}(I)
		@test size(m) == (3, 3)
		@test eltype(m) == Float64
	end

	@testset "constructor with dimension and type" begin
		m = MetricEuclid(3, Float32)
		@test m.tensor == Diagonal(ones(Float32, 3))
		@test size(m) == (3, 3)
		@test eltype(m) == Float32
	end

	@testset "constructor with dimension and default type" begin
		m = MetricEuclid(3)
		@test m.tensor == Diagonal(ones(3))
		@test size(m) == (3, 3)
		@test ndims(m) == 2
		@test eltype(m) == Float64
	end

	@testset "constructor with dimension: type stability" begin
		@test (@inferred MetricEuclid(Val(3))) === MetricEuclid(3)
		@test (@inferred MetricEuclid(Val(3), Float32)) === MetricEuclid(3, Float32)
		@test (@inferred MetricEuclid()) === MetricEuclid(1)
		@test_throws ArgumentError MetricEuclid(0)
	end
	
	@testset "accessing metric properties" begin
		m = MetricEuclid(3)
		@test size(m) == (3, 3)
		@test length(m) == 9
		@test eltype(m) == Float64
		@test m[1, 1] == 1.
		@test m[2, 2] == 1.
		@test m[1, 2] == 0.
	end

	@testset "getMetricTensor Function" begin
		m = MetricEuclid(3)
		matrix = getMetricTensor(m)
		@test matrix == Diagonal(ones(3))
		@test size(matrix) == (3, 3)
		@test eltype(matrix) == Float64
	end

end



@testset "MetricMinkowski Tests" begin

	@testset "constructor with StaticMatrix" begin
		m = MetricMinkowski(SMatrix{4, 4, Float64}(Diagonal([-1., -1., -1., 1.])))
		@test m.tensor == SMatrix{4, 4, Float64}(Diagonal([-1., -1., -1., 1.]))
		@test size(m) == (4, 4)
		@test eltype(m) == Float64
	end

	@testset "constructor with AbstractMatrix" begin
		m = MetricMinkowski([-1.0 0.0 0.0 0.0; 0.0 -1.0 0.0 0.0; 0.0 0.0 -1.0 0.0; 0.0 0.0 0.0 1.0])
		@test m.tensor == SMatrix{4, 4, Float64}(Diagonal([-1.0, -1.0, -1.0, 1.0]))
		@test size(m) == (4, 4)
		@test eltype(m) == Float64
	end

	@testset "constructor with dimension and type" begin
		m = MetricMinkowski(4, Float32, MostlyPlus)
		@test m.tensor == Diagonal([1.0f0, 1.0f0, 1.0f0, -1.0f0])
		@test size(m) == (4, 4)
		@test eltype(m) == Float32
	end

	@testset "constructor with dimension (default type and signature)" begin
		m = MetricMinkowski(4)
		@test m.tensor == Diagonal([1., 1., 1., -1.])
		@test size(m) == (4, 4)
		@test ndims(m) == 2
		@test eltype(m) == Float64
	end

	@testset "constructor with dimension: type stability" begin
		@test (@inferred MetricMinkowski(Val(4))) === MetricMinkowski(4)
		@test (@inferred MetricMinkowski(Val(3), Float32, MostlyMinus)) === MetricMinkowski(3, Float32, MostlyMinus)
		@test (@inferred MetricMinkowski(Val(3), MostlyMinus, Float32)) === MetricMinkowski(3, MostlyMinus, Float32)
		@test (@inferred MetricMinkowski(Val(2), Float32)) === MetricMinkowski(2, Float32)
		@test (@inferred MetricMinkowski(Val(2), MostlyMinus)) === MetricMinkowski(2, MostlyMinus)
		@test (@inferred MetricMinkowski()) === MetricMinkowski(1)
		# a literal dimension is propagated as a constant
		buildLiteral() = MetricMinkowski(4, Float32)
		@test (@inferred buildLiteral()) isa MetricMinkowski{4, Float32, MostlyPlus, 16}
		@test_throws ArgumentError MetricMinkowski(0)
		@test_throws ArgumentError MetricMinkowski(Val(-1))
	end

	@testset "signature conventions" begin
		m1 = MetricMinkowski(4, Float64, MostlyPlus)
		m2 = MetricMinkowski(4, Float64, MostlyMinus)
		@test isMostlyPlus(m1) == true
		@test isMostlyMinus(m1) == false
		@test isMostlyPlus(m2) == false
		@test isMostlyMinus(m2) == true
		@test m1.tensor == Diagonal([1., 1., 1., -1.])
		@test m2.tensor == Diagonal([-1., -1., -1., 1.])
	end

	@testset "invalid constructor (non-square matrix)" begin
		@test_throws DimensionMismatch MetricMinkowski([1.0 0.0; 0.0 -1.0; 0.0 0.0])
	end

	@testset "metric validation" begin
		# Minkowski: time is the last coordinate and the only one with the sign of m[d, d]
		@test_throws ArgumentError MetricMinkowski(Matrix(Diagonal([-1., 1., 1., 1.]))) # time first
		@test_throws ArgumentError MetricMinkowski(Matrix(Diagonal([-1., -1., -1., -1.]))) # Riemannian
		@test_throws ArgumentError MetricMinkowski(Matrix(Diagonal([1., -1., 1., -1.]))) # two time dimensions
		@test_throws ArgumentError MetricMinkowski(Matrix(Diagonal([1., 1., 0., -1.]))) # degenerate
		@test_throws ArgumentError MetricMinkowski([1. 2.; 0. -1.]) # not symmetric
		@test_throws ArgumentError MetricMinkowski([1. 0.; 0. 0.])
		@test isMostlyPlus(MetricMinkowski(Matrix(Diagonal([1., 1., 1., -1.]))))
		@test isMostlyMinus(MetricMinkowski(Matrix(Diagonal([-1., -1., -1., 1.]))))
		@test isMostlyPlus(MetricMinkowski([2. 1.; 1. -3.]))
		@test isMostlyPlus(MetricMinkowski(fill(-2., 1, 1)))
		@test isMostlyMinus(MetricMinkowski(fill(2., 1, 1)))
		# axes in very different units (`Float32` has the smallest range of eigenvalues)
		c = Cosmonstants.ɄnitSys.c_0
		for F ∈ (Float32, Float64)
			@test isMostlyPlus(MetricMinkowski(Matrix(Diagonal(F[1, 1, 1, -c ^ 2]))))
			@test isMostlyMinus(MetricMinkowski(Matrix(Diagonal(F[-1, -1, -1, c ^ 2]))))
			@test MetricEuclid(Matrix(Diagonal(F[1, 1e10, 5e9]))) isa MetricEuclid{3, F}
		end
		# nearly null axes, for which the diagonal entries do not give the scale
		@test isMostlyPlus(MetricMinkowski([0. 1. 0.; 1. 0. 0.; 0. 0. 1.][[1, 3, 2], [1, 3, 2]] - Diagonal([0., 0., 1e-20])))
		# the signature is recovered for random scales of the axes
		rng = Xoshiro(21)
		for _ ∈ 1 : 200
			# Lorentzian by construction: the spatial block is positive definite and the temporal entry is negative
			A = randn(rng, 3, 3)
			b = randn(rng, 3)
			g = [(A * A' + I) b; b' -1.]
			s = exp10.(8 .* (2 .* rand(rng, 4) .- 1))
			@test isMostlyPlus(MetricMinkowski(Matrix(Symmetric(g .* s .* s'))))
		end
		@test_throws ArgumentError MetricMinkowski([1. 1. 0.; 1. 1. 0.; 0. 0. -1e17]) # degenerate, whatever the scales
		@test_throws ArgumentError MetricMinkowski([1. 1. 0.; 0. 1. 0.; 0. 0. -1e17]) # not symmetric, whatever the scales
		# a scaling by the largest elements alone does not recover the signature here
		B = [0. 1. 1.; 1. 0. -1.; 1. -1. -1.]
		for d ∈ ([1., c, 1.], [1., 1., c], [c, 1., 1 / c])
			@test isMostlyPlus(MetricMinkowski(Matrix(Symmetric(d .* B .* d'))))
		end
		# extreme asymmetric matrices, whose small elements must not underflow in the rescaling
		@test_throws ArgumentError MetricMinkowski([1e300 1e-200; 0. 0.])
		@test_throws ArgumentError MetricMinkowski(Float32[1f38 1f-27; 0 0])
		@test_throws ArgumentError MetricEuclid(Float16[100 1e-7; 0 0])
		@test_throws ArgumentError MetricMinkowski([1. 0.; 0. -Inf])
		@test_throws ArgumentError MetricEuclid([1. 0.; 0. NaN])
		# a tiny asymmetry from rounding is accepted
		@test MetricMinkowski([1. 1e-17; 0. -1.]) isa MetricMinkowski

		# Euclid: symmetric and positive definite
		@test_throws ArgumentError MetricEuclid([1. 0.; 0. -1.])
		@test_throws ArgumentError MetricEuclid([1. 5.; 0. 1.])
		@test_throws ArgumentError MetricEuclid([1. 2.; 2. 1.]) # symmetric, but indefinite
		@test_throws ArgumentError MetricEuclid(zeros(2, 2))
		@test_throws DimensionMismatch MetricEuclid(ones(2, 3))
		@test MetricEuclid([2. 1.; 1. 3.]) isa MetricEuclid
		@test MetricEuclid([2 0; 0 3]) isa MetricEuclid{2, Int}
	end

	@testset "concrete tensor storage" begin
		for m ∈ (MetricEuclid(3), MetricEuclid([2. 1.; 1. 3.]), MetricMinkowski(4), MetricMinkowski([2. 1.; 1. -3.]))
			@test isconcretetype(fieldtype(typeof(m), :tensor))
		end
		v = FourMomentum(1., 2., 3., 4.)
		@test (@inferred dot(v, v, MetricMinkowski(4))) == -2.
	end

	@testset "property access" begin
		m = MetricMinkowski(4, Float64, MostlyMinus)
		@test size(m) == (4, 4)
		@test length(m) == 16
		@test eltype(m) == Float64
		@test m[1, 1] == -1.
		@test m[2, 2] == -1.
		@test m[1, 2] == 0.
		@test m[4, 4] == 1.
	end

	@testset "getMetricTensor Function" begin
		m = MetricMinkowski(4, MostlyPlus)
		tensor = getMetricTensor(m)
		@test tensor == Diagonal([1., 1., 1., -1.])
		@test size(tensor) == (4, 4)
		@test eltype(tensor) == Float64
	end

	@testset "explicit metric contractions and dimensions" begin
		for vectorType ∈ (VectorSpatial, VectorLorentz, FourPosition, FourVelocity, FourMomentum, FourCurrentDensity)
			v = vectorType(1., 2.)
			@test dot(v, v, MetricEuclid(2)) == 5.
			@test dot(v, v, MetricEuclid([2. 0.; 0. 3.])) == 14.
			@test dot(v, v, MetricEuclid([2. 1.; 1. 3.])) == 18.
			@test dot(v, v, MetricMinkowski([2. 0.; 0. -3.])) == -10.
			@test dot(v, v, MetricMinkowski([2. 1.; 1. -3.])) == -6.
			@test_throws DimensionMismatch dot(v, v, MetricMinkowski(4))
			@test_throws DimensionMismatch dot(v, vectorType(1.), MetricEuclid(2))
			@test_throws DimensionMismatch dot(vectorType(1.), v, MetricEuclid(2))
		end
	end

	@testset "interface and signatures" begin
		for d ∈ (1, 2, 4), convention ∈ (MostlyPlus, MostlyMinus)
			m = MetricMinkowski(d, Float32, convention)
			@test length(m) == d * d
			@test collect(vec(m)) == collect(vec(m.tensor))
			@test numberOfDimensions(m) == d
			@test isMetricLorentzian(m)
			@test ! isMetricRiemannian(m)
			@test isMostlyPlus(m) == (convention == MostlyPlus)
			@test getMetricSignatureSign(m) == (convention == MostlyPlus ? 1 : -1)
			@test getMetricSignatureSign(typeof(m)) == getMetricSignatureSign(m)
			@test isMostlyPlus(MetricMinkowski(m.tensor)) == isMostlyPlus(m)
			@test isMostlyPlus(MetricMinkowski(Matrix(m.tensor))) == isMostlyPlus(m)
		end

		m = MetricEuclid(3)
		@test length(m) == 9
		@test collect(vec(m)) == collect(vec(m.tensor))
		@test isMetricRiemannian(m)
		@test ! isMetricLorentzian(m)
		@test getMetricSignatureSign(m) == getMetricSignatureSign(typeof(m)) == 1
		for convention ∈ (MostlyPlus, MostlyMinus)
			v = VectorLorentz(2.)
			@test dot(v, v, MetricMinkowski(1, convention)) == (convention == MostlyPlus ? -4. : 4.)
		end
	end

end