"""
Description: Calculate the coefficients of sk_bzsl for the parallel
plasma waves with a subtracted-kappa distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

function sk_bzsl(
    s::Int, l::Int,
    bsl, wps::AbstractVector{Float64},
    phys::PlasmaConfig)

    bzsl = -2im * l * phys.epsilon0 * wps[s]^2 * bsl(s, l)

    return bzsl
end
