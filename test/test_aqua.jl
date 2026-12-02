using Aqua
using FiniteStatePopulationDynamics
using Test

@testset "Aqua package quality" begin
    # `set_state!` is a shared verb declared in StructuredPopulationCore specifically
    # so FiniteStatePopulationDynamics can define the 4-arg event mutator method
    # `set_state!(integrator, domain, label, value)` without a name clash.
    Aqua.test_all(
        FiniteStatePopulationDynamics;
        piracies = (treat_as_own = [set_state!],),
    )
end
