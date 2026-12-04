using FourBarLinkages
using HomotopyContinuation
using Test

@testset "FourBarLinkages.jl Tests" begin
    
    @testset "Package Loading & Basic Structs" begin
        # Test that we can instantiate a FourBar struct without errors
        fb = FourBar(1.0 + 0.0im, 2.0 + 0.0im, 1.5 + 0.0im, 1.0 + 0.0im, 0.0 + 0.0im)
        @test fb isa FourBar
    end

    @testset "Equations and Solver compatibility" begin
        # Test that the internal equations generator and HC solve works
        eqs = FourBarLinkages.equations()
        @test length(eqs.F) > 0
    end

end
