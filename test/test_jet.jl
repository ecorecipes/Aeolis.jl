using JET
using Aeolis
using Test

@testset "JET static analysis" begin
    JET.test_package(Aeolis; target_modules = (Aeolis,), toplevel_logger = nothing)
end
