using Test
using Oceananigans
using Oceananigans.Units
using ClimaOceanBiogeochemistry: CarbonAlkalinityNutrients, NutrientsPlanktonBacteriaDetritus

@testset "CarbonSolvers" begin
    include("test_carbon_solvers.jl")
end

@testset "Float32" begin
    include("test_float32.jl")

    grid = RectilinearGrid(Float32; size = 16, z = (-256, 0), topology = (Flat, Flat, Bounded))
    biogeochemistry = CarbonAlkalinityNutrients(; grid)
    model = HydrostaticFreeSurfaceModel(grid; tracers=(:T, :S), biogeochemistry)
    set!(model, T=20, S=35, DIC=2.1, ALK=2.35, PO₄=2e-3, NO₃=3e-2, Fe=1e-6)
    simulation = Simulation(model, Δt=10minutes, stop_iteration=3)
    run!(simulation)
    @test eltype(model.tracers.DIC) == Float32
    @test all(isfinite, interior(model.tracers.DIC))
    @test all(isfinite, interior(biogeochemistry.ocean_pH))
end

@testset "NutrientsPlanktonBacteriaDetritus" begin
    grid = RectilinearGrid(size=(4, 6, 8), extent=(1, 2, 3))
    @test NutrientsPlanktonBacteriaDetritus(grid) isa NutrientsPlanktonBacteriaDetritus
end

@testset "CarbonAlkalinityNutrients" begin
    grid = RectilinearGrid(size = 64, z = (-256, 0), topology = (Flat, Flat, Bounded))
    @test CarbonAlkalinityNutrients(; grid) isa CarbonAlkalinityNutrients

    model = HydrostaticFreeSurfaceModel(grid;
                                        tracers=(:T, :S), # Required BGC tracers will be added automatically
                                        biogeochemistry = CarbonAlkalinityNutrients(; grid))

    @test :PO₄ ∈ keys(model.tracers)

    simulation = Simulation(model, Δt=10minutes, stop_iteration=3)

    @test try 
        run!(simulation)
        true
    catch
        false
    end
end
