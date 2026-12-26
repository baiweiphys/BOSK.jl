"""
Description:  Calculate the coefficients of bz3 for the z-component of
perpendicular plasma waves exhibiting a SK distribution.
Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
Created: 2026-02-20
Changelog:
2026-02-22: Fixed a bug: Ns(s) -> Ns[s]
"""

# example:
# funcS(Jnum, dJnum, num, den, betas) = funcS_sk(n, kappas, lambdas, betas, Jnum, dJnum, num, den, EPS0)
# S1_sk = kappas(s) / (kappas(s) + 0.5) * funcS(2.0, 0.0, 1.0, 0.5, 1.0);
# S2_sk = kappas(s) / (kappas(s) + 0.5) * funcS(2.0, 0.0, 1.0, 0.5, beta_sk);
# S3_sk = funcS(2.0, 0.0, 1.0, 1.5, 1.0)
# S4_sk = funcS(2.0, 0.0, 1.0, 1.5, beta_sk)
# S5_sk = funcS(1.0, 1.0, 2.0, 1.5, 1.0)
# S6_sk = funcS(0.0, 2.0, 3.0, 1.5, 1.0)


const utils_path = abspath(joinpath(@__DIR__, "..", "..", "utils"))
include(joinpath(utils_path, "funcS_sk.jl"))


function skperp_bz3(
    S::Int,
    Ns::AbstractArray{Int},
    kappas::AbstractVector{Int},
    deltas::AbstractVector{Float64},
    vtsz::AbstractVector{Float64},
    vtsx::AbstractVector{Float64},
    wps::AbstractVector{Float64},
    us0::AbstractVector{Float64},
    phys::PlasmaConfig)


    bz3 = 0.0 + 0.0im
    # loop over species
    for s = 1:S
        N_sk = Ns[s]
        for (ind_n, _) in enumerate(-N_sk:N_sk)
            bz3 += 1im * phys.epsilon0 * wps[s] .^ 2 *
                   (vtsx[s]^2 - deltas[s] * vtsz[s]^2 - deltas[s] * (2.0 - 1.0 / kappas[s]) * us0[s]^2) / vtsx[s]^2
        end
    end

    return bz3
end
