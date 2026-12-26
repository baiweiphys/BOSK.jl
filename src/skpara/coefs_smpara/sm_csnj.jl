"""
Description: Calculate the coefficients of sm_csnj for the parallel
plasma waves with a subtracted-Maxwellian distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

const utils_path = abspath(joinpath(@__DIR__, "..", "..", "utils"))
include(joinpath(utils_path, "func_Jpole.jl"))


function sm_csnj(
    s::Int, n::Int, jj::Int, 
    J_opt::Float64, 
    kz::Float64,
    vtsz::AbstractVector{Float64},
    wcs::AbstractVector{Float64}, 
    us0::AbstractVector{Float64})

    # J-pole
    (_, cj) = func_Jpole(J_opt)
    csnj = n * wcs[s] + kz * us0[s] + cj[jj] * kz * vtsz[s]

    return csnj
end
