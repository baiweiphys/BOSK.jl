"""
Description: Calculate the coefficients of sm_bx1 for the parallel 
plasma wave model with a subtracted-Maxwellian distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-03
Last Modified: 2026-02-03
"""

function sm_bx1(
    S_sm::Int, J::Int,
    bsnj, csnj,
    wps::AbstractVector{Float64},
    As_sm::AbstractVector{Float64},
    phys::PlasmaConfig)

    coef1 = -1.0 * sum(wps .^ 2 .* As_sm)
    coef2 = 0.0

    Nvec = [-1, 1]
    for s = 1:S_sm
        for (_, n) in enumerate(Nvec)
            for jj = 1:J
                coef2 += wps[s]^2 * bsnj(s, n, jj) / csnj(s, n, jj)
            end
        end
    end
    bx1 = 1im * phys.epsilon0 * (coef1 + coef2)

    return bx1
end