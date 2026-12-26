"""
Description: Calculate the coefficients of sk_bsnl for the parallel
plasma waves with a subtracted-kappa distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-12-27
Changelog:
2026-02-10: Optimized. 
"""


function sk_bsl(
    s::Int, l::Int,
    kz::Float64,
    kappas::AbstractVector{Int},
    vtsz::AbstractVector{Float64}
)

    kappa = kappas[s]
    z = 2im * sqrt(kappa) * kz * vtsz[s]

    # Use gammaln to avoid factorial overflow
    log_gamma_part = loggamma(kappa + 1.0) + loggamma(2.0 * kappa - l) -
                     loggamma(2 * kappa + 1.0) - loggamma(kappa - l + 1.0)


    gamma_part = exp(log_gamma_part)
    zpow = z^(l - 1)

    bsl = (-2.0 * kappa + 1.0) * gamma_part * zpow

    return bsl
end



