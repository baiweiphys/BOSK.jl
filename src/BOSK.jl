"""
Description: Top-level module entry for BOSK.
Collects solvers and exposes a helper to select the appropriate solver
based on plasma parameter flags.
Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
Created: 2026-01-02
Changelog:
2026-02-12: Optimized select_solver, added SolverCache
2026-02-21: Added perpendicular solver module

"""

module BOSK

using SpecialFunctions: loggamma

# Core physical constants
include("PhysicalConstants.jl")
using .PhysicalConstants: PlasmaConfig

# Plasma parameters
include("PlasmaParameters.jl")


# Utils
const utils_path = abspath(joinpath(@__DIR__, "utils"))
include(joinpath(utils_path, "eigensolver.jl"))


# Solvers (skpara)  
const solvers_para_path = abspath(joinpath(@__DIR__, "skpara/solvers_para"))
include(joinpath(solvers_para_path, "solver_sm.jl"))
include(joinpath(solvers_para_path, "solver_sk.jl"))
include(joinpath(solvers_para_path, "solver_mixed.jl"))

# Solvers (skperp)  
const solvers_perp_path = abspath(joinpath(@__DIR__, "skperp/solvers_perp"))
include(joinpath(solvers_perp_path, "solver_skperp.jl"))


export solver_sm!, solver_sk!, solver_mixed!, solver_skperp!, eigensolver, PlasmaParameters


"""
SolverCache
Holdds pre-allocated memory to reuse across solver iterations.
"is_initialized" flag allows for lazy allocation on the first call.
"""
mutable struct SolverCache
    M::Union{Matrix{ComplexF64}}
    is_initialized::Bool

    function SolverCache()
        #Initialize with an empty matrix, will be resized on first run 
        new(Matrix{ComplexF64}(undef, 0, 0), false)
    end
end



"""
select_solver(plasmaParams, select_eigsolver, phys) -> (kx,kz)->(eigs, vecs)
Return a solver closure based on `plasmaParams.flags`:
- SK (parallel):      `solver_sk`
- SM (parallel):      `solver_sm`
- Mixed (parallel):   `solver_mixed`
- SK (perpendicular): `solver_skperp`
"""
function select_solver(
    plasmaParams,
    select_eigsolver::Int,
    phys::PlasmaConfig,
    EPS0::Float64=1.0e-2)

    (; is_sk, is_sm, is_para) = plasmaParams.flags

    # Create a single SolverCache instance for this solver loop
    cache = SolverCache()


    if is_para == false
        return (kx, kz) -> solver_skperp!(cache, kx, kz, plasmaParams, select_eigsolver, phys, EPS0)
    elseif count(is_sm) == 0 && is_para == true
        return (kx, kz) -> solver_sk!(cache, kx, kz, plasmaParams, select_eigsolver, phys)
    elseif count(is_sk) == 0 && is_para == true
        return (kx, kz) -> solver_sm!(cache, kx, kz, plasmaParams, select_eigsolver, phys)
    elseif count(is_sk) > 0 && count(is_sm) > 0 && is_para == true
        return (kx, kz) -> solver_mixed!(cache, kx, kz, plasmaParams, select_eigsolver, phys)
    end

end # select_solver

end # module BOSK