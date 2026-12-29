# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test, LinearAlgebra, Random, WaveEnvelopes, WaveTimeSteppers
import WaterWaveBase as BaseW
import WaterWaveBenchmarks as WB
using WaterWaveTestSuite

const groups = ["products","waves","bands","balances","precision","solver","arrays","manual",
                "strengths","surface","inverse","conversion","projection","trains","sources","checks","packets",
                "davey_stewartson","spatial","shoaling","crossing","currents","viscous_wind","resonances",
                "readers"]
@testset "WaveEnvelopes" begin
    for group in (isempty(ARGS) ? groups : ARGS)
        group in groups || error("choose one of $(join(groups, ", "))")
        @testset "$group" begin
            include("$group.jl")
        end
    end
end
