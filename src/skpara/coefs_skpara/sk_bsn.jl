"""
Description: Calculate the coefficients of sk_bsn for the parallel
plasma waves with a subtracted-kappa distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

function sk_bsn(
    s::Int, n::Int,
    kz::Float64,
    kappas::AbstractVector{Int},
    vtsz::AbstractVector{Float64},
    As_sk::AbstractVector{Float64},
    wcs::AbstractVector{Float64})

    bsn = n * wcs[s] - 1im * sqrt(kappas[s]) * kz * vtsz[s] * (As_sk[s] + 1.0)

    return bsn

end
