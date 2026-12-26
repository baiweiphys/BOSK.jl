"""
Description: Calculate the coefficients of sm_by1snj for the parallel 
plasma wave model with a subtracted-Maxwellian distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-03
Last Modified: 2026-02-10
"""

function sm_by1snj(
    s::Int, n::Int, jj::Int,
    bsj, bsnj, csnj,
    wps::AbstractVector{Float64},
    phys::PlasmaConfig)

    by1snj = -1.0 * phys.epsilon0 * wps[s]^2 * n * (bsj(s, jj) + bsnj(s, n, jj) / csnj(s, n, jj))

    return by1snj
end
