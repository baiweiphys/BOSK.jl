"""
Description: Calculate the coefficients of sm_by1 for the parallel 
plasma wave model with a subtracted-Maxwellian distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-03
Last Modified: 2026-02-03
"""

function sm_by1(
    S_sm::Int, J::Int,
    bsnj, csnj,
    wps::AbstractVector{Float64},
    phys::PlasmaConfig)

    coef = 0.0
    Nvec = [-1, 1]
    for s = 1:S_sm
        for (_, n) in enumerate(Nvec)
            for jj = 1:J
                coef += wps[s]^2 * n * bsnj(s, n, jj) / csnj(s, n, jj)
            end
        end
    end
    by1 = phys.epsilon0 * coef

    return by1
end
