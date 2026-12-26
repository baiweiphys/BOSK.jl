"""
Description: Calculate the coefficients of sm_bsj for the parallel
plasma waves with a subtracted-Maxwellian distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

const utils_path = abspath(joinpath(@__DIR__, "..", "..", "utils"))
include(joinpath(utils_path, "func_Jpole.jl"))

function sm_bsj(
    s::Int, jj::Int, 
    J_opt::Float64,
    As_sm::AbstractVector{Float64}
    )

    # J-pole
    (bj, _) = func_Jpole(J_opt)
    bsj = 0.5 * bj[jj] * (As_sm[s] + 1.0)

    return bsj
end
