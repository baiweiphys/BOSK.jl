"""
Description: Calculate the coefficients of sk_bx11sl for the parallel
plasma waves with a subtracted-kappa distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

function sk_bx11sl(
    s::Int, l::Int, bsl, 
    As_sk::AbstractVector{Float64},
    wps::AbstractVector{Float64},
    phys::PlasmaConfig)

    bx11sl = -1im * phys.epsilon0 * wps[s]^2 * (1.0 + As_sk[s]) * bsl(s, l)

    return bx11sl
end