using JET
using FiniteStatePopulationDynamics
using Test

@testset "JET static analysis" begin
    JET.test_package(FiniteStatePopulationDynamics; target_modules = (FiniteStatePopulationDynamics,), toplevel_logger = nothing)
end
