"""
Description: Calculate the coefficients of sk_bx10 for the parallel
plasma waves with a subtracted-kappa distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

function sk_bx10(
    As_sk::AbstractVector{Float64},
    wps::AbstractVector{Float64},
    phys::PlasmaConfig)

    bx10 = -1im * phys.epsilon0 * sum(wps .^ 2 .* As_sk)

    return bx10

end