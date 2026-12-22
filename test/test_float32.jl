using Test
using ClimaOceanBiogeochemistry.CarbonSystemSolvers: CarbonSystemParameters, CarbonChemistryCoefficients
using ClimaOceanBiogeochemistry.CarbonSystemSolvers.UniversalRobustCarbonSolver: UniversalRobustCarbonSystem
using ClimaOceanBiogeochemistry.CarbonSystemSolvers.AlkalinityCorrectionCarbonSolver: AlkalinityCorrectionCarbonSystem
using ClimaOceanBiogeochemistry.CarbonSystemSolvers.DirectCubicCarbonSolver: DirectCubicCarbonSystem
using ClimaOceanBiogeochemistry: schmidt_number_coefficients

all_fields_have_type(x, FT) = all(getfield(x, n) isa FT for n in fieldnames(typeof(x)))

@testset "Float32 carbon chemistry" begin
    params = CarbonSystemParameters(Float32)

    for Δp in (0f0, 100f0) # surface and ~1000 m (pressure corrections)
        coefficients = CarbonChemistryCoefficients(params, 25f0, 35f0, Δp)
        @test all_fields_have_type(coefficients, Float32)
    end

    inputs = (Θᶜ=25f0, Sᴬ=35f0, Δpᵦₐᵣ=0f0, Cᵀ=2050f-6, Aᵀ=2350f-6, pH=8f0, pCO₂ᵃᵗᵐ=280f-6)

    robust = UniversalRobustCarbonSystem(; inputs..., Pᵀ=1f-6, Siᵀ=15f-6, params)
    @test all_fields_have_type(robust, Float32)
    @test isfinite(robust.pH)

    correction = AlkalinityCorrectionCarbonSystem(; inputs..., Pᵀ=1f-6, Siᵀ=15f-6, params)
    @test all_fields_have_type(correction, Float32)

    cubic = DirectCubicCarbonSystem(; inputs..., params)
    @test all_fields_have_type(cubic, Float32)
    @test isfinite(cubic.pH)

    # Float32 agrees with Float64 to single precision
    robust64 = UniversalRobustCarbonSystem(; Θᶜ=25.0, Sᴬ=35.0, Δpᵦₐᵣ=0.0, Cᵀ=2050e-6, Aᵀ=2350e-6,
                                           pH=8.0, pCO₂ᵃᵗᵐ=280e-6, Pᵀ=1e-6, Siᵀ=15e-6,
                                           params=CarbonSystemParameters(Float64))
    @test robust.pH ≈ robust64.pH rtol=1e-4

    @test all_fields_have_type(schmidt_number_coefficients(Float32), Float32)
end
