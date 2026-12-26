"""
Description: Calculate the coefficients of sm_bsnj for the parallel
plasma waves with a subtracted-Maxwellian distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

const utils_path = abspath(joinpath(@__DIR__, "..", "..", "utils"))
include(joinpath(utils_path, "func_Jpole.jl"))


function sm_bsnj(
    s::Int, n::Int, jj::Int, 
    J_opt::Float64, 
    kz::Float64,
    As_sm::AbstractVector{Float64},
    wcs::AbstractVector{Float64}, 
    us0::AbstractVector{Float64})

    # J-pole
    (bj, _) = func_Jpole(J_opt)
    bsnj = -0.5 * bj[jj] * kz * us0[s] * (As_sm[s] + 1.0) - 0.5 * bj[jj] * n * wcs[s] * As_sm[s]

    return bsnj
end
