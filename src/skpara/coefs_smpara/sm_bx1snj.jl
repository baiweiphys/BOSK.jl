"""
Description: Calculate the coefficients of sm_bx1snj for the parallel 
plasma wave model with a subtracted-Maxwellian distribution.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-03
Last Modified: 2026-02-03
"""

function sm_bx1snj(
    s::Int, n::Int, jj::Int,
    bsj, bsnj, csnj,
    wps::AbstractVector{Float64},
    phys::PlasmaConfig)

    bx1snj = -1im * phys.epsilon0 * wps[s]^2 * (bsj(s, jj) + bsnj(s, n, jj) / csnj(s, n, jj))

    return bx1snj
end
