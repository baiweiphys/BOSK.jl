"""
Description: Calculate the coefficients of sk_bx12snl for the parallel
plasma waves with a subtracted-kappa distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

function sk_bx12snl(
    s::Int, n::Int, l::Int,
    bsn, bsl,
    wps::AbstractVector{Float64},
    phys::PlasmaConfig)

    bx12snl = -1im * phys.epsilon0 * wps[s]^2 * bsn(s, n) * bsl(s, l)

    return bx12snl
end
