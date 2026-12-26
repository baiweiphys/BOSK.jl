"""
Description: Calculate the coefficients of sk_csn for the parallel
plasma waves with a subtracted-kappa distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

function sk_csn(
    s::Int, n::Int,
    kz::Float64,
    kappas::AbstractVector{Int},
    vtsz::AbstractVector{Float64},
    wcs::AbstractVector{Float64},
    us0::AbstractVector{Float64}
    )

    csn = n * wcs[s] + kz * us0[s] - 1im * sqrt(kappas[s]) * kz * vtsz[s]

    return csn
end
