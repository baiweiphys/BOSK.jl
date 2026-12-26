"""
Description:  Calculate the coefficients of bz3sn for the z-component of
perpendicular plasma waves exhibiting a SK distribution.
Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
Created: 2026-02-20
Changelog:
2026-02-20:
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


function skperp_bz3sn(
    s::Int, n::Int,
    kappas::AbstractVector{Int},
    betas::AbstractVector{Float64},
    deltas::AbstractVector{Float64},
    vtsz::AbstractVector{Float64},
    vtsx::AbstractVector{Float64},
    wps::AbstractVector{Float64},
    lambdas::AbstractVector{Float64},
    us0::AbstractVector{Float64},
    phys::PlasmaConfig,
    EPS0::Float64)


    @inline funcS(p1, p2, p3, p4, beta_sk) = funcS_sk(n, kappas[s], lambdas[s], beta_sk, p1, p2, p3, p4, EPS0)
    S1 = kappas[s] / (kappas[s] + 0.5) * funcS(2.0, 0.0, 1.0, 0.5, 1.0)
    S2 = kappas[s] / (kappas[s] + 0.5) * funcS(2.0, 0.0, 1.0, 0.5, betas[s])
    S3 = funcS(2.0, 0.0, 1.0, 1.5, 1.0)
    S4 = funcS(2.0, 0.0, 1.0, 1.5, betas[s])


    tmp1 = (1.0 - betas[s] * deltas[s]) / (1.0 - betas[s])
    tmp2 = (1.0 - deltas[s]) / betas[s] / (1.0 - betas[s])
    tmp0 = 1im * phys.epsilon0 * wps[s]^2 / lambdas[s] * vtsz[s]^2 / vtsx[s]^2

    bz3sn = tmp0*(
            tmp1*(S1 + 2.0*us0[s]^2/vtsz[s]^2*S3) -
            tmp2*(S2 + 2.0*us0[s]^2/vtsz[s]^2*S4))

    return bz3sn
end
