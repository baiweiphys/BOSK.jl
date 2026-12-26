"""
Description: Calculate the coefficients of sk_bx21snl for the parallel
plasma waves with a subtracted-kappa distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

function sk_bx21snl(
    s::Int, n::Int, l::Int,
    bsl, As_sk::AbstractVector{Float64},
    wps::AbstractVector{Float64},
    phys::PlasmaConfig)

    bx21snl = phys.epsilon0 * wps[s]^2 * n * bsl(s, l) * (1.0 + As_sk[s])

    return bx21snl
end