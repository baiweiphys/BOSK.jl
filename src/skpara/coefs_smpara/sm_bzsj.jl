"""
Description: Calculate the coefficients of sm_bzsj for the parallel
plasma waves with a subtracted-Maxwellian distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

const utils_path = abspath(joinpath(@__DIR__, "..", "..", "utils"))
include(joinpath(utils_path, "func_Jpole.jl"))


function sm_bzsj(
    s::Int, 
    jj::Int,
    J_opt::Float64,
    kz::Float64,
    csnj,
    wps::AbstractVector{Float64},
    vtsz::AbstractVector{Float64},
    phys::PlasmaConfig
)

    # J-pole
    (bj, cj) = func_Jpole(J_opt)
    bzsj = -2im * phys.epsilon0 * wps[s]^2 * bj[jj] * cj[jj] * csnj(s, 0, jj) / kz / vtsz[s]

    return bzsj
end
