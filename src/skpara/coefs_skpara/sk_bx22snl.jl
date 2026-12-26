"""
Description: Calculate the coefficients of sk_bx22snl for the parallel
plasma waves with a subtracted-kappa distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-12: Optimized. 
"""

function sk_bx22snl(
    s::Int, n::Int, l::Int,
    bsn, bsl,
    wps::AbstractVector{Float64},
    phys::PlasmaConfig)

    bx22snl = phys.epsilon0 * wps[s]^2 * n * bsn(s, n) * bsl(s, l)

    return bx22snl

end
