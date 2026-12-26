"""
Description: Solving for the wave mode roots of the parallel plasma wave 
model using a mixed distribution in SM-SK plasmas.
Optimized solver for mixed plasma. (In-place).
Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
Created: 2025-12-16
Changelog:
2026-02-12: Optimized solver_mixed. 
"""

# Subtracted-Kappa (SK) modules
const coefs_skpara_path = abspath(joinpath(@__DIR__, "..", "coefs_skpara"))
include(joinpath(coefs_skpara_path, "sk_bsl.jl"))
include(joinpath(coefs_skpara_path, "sk_bsn.jl"))
include(joinpath(coefs_skpara_path, "sk_csn.jl"))
#
include(joinpath(coefs_skpara_path, "sk_bx10.jl"))
include(joinpath(coefs_skpara_path, "sk_bx11sl.jl"))
include(joinpath(coefs_skpara_path, "sk_bx12snl.jl"))
include(joinpath(coefs_skpara_path, "sk_bx21snl.jl"))
include(joinpath(coefs_skpara_path, "sk_bx22snl.jl"))
include(joinpath(coefs_skpara_path, "sk_bzsl.jl"))


# Subtracted-Maxwellian (SM) modules
const coefs_smpara_path = abspath(joinpath(@__DIR__, "..", "coefs_smpara"))
include(joinpath(coefs_smpara_path, "sm_bsj.jl"))
include(joinpath(coefs_smpara_path, "sm_bsnj.jl"))
include(joinpath(coefs_smpara_path, "sm_csnj.jl"))
#
include(joinpath(coefs_smpara_path, "sm_bx1.jl"))
include(joinpath(coefs_smpara_path, "sm_bx1snj.jl"))
#
include(joinpath(coefs_smpara_path, "sm_bx2.jl"))
include(joinpath(coefs_smpara_path, "sm_bx2snj.jl"))
#
include(joinpath(coefs_smpara_path, "sm_by1.jl"))
include(joinpath(coefs_smpara_path, "sm_by1snj.jl"))
include(joinpath(coefs_smpara_path, "sm_by2.jl"))
#
include(joinpath(coefs_smpara_path, "sm_bzsj.jl"))


# matrices
const MatricesPara_path = abspath(joinpath(@__DIR__, "..", "matrices_para"))
include(joinpath(MatricesPara_path, "Mx_sk_mixed.jl"))
include(joinpath(MatricesPara_path, "My_sk_mixed.jl"))
include(joinpath(MatricesPara_path, "Mz_sk_mixed.jl"))
include(joinpath(MatricesPara_path, "Mxy_sm_mixed.jl"))
include(joinpath(MatricesPara_path, "Mz_sm_mixed.jl"))

# utils
# const utils_path = abspath(joinpath(@__DIR__, "..", "utils"))
# include(joinpath(utils_path, "eigensolver.jl"))


function solver_mixed!(
    cache,
    kx::Float64,
    kz::Float64,
    PlasmaParameters,
    select_eigsolver::Int,
    phys::PlasmaConfig)


    # Parameters
    (; S, Ns, J_opt) = PlasmaParameters.meta
    (; is_sk, is_sm, is_para) = PlasmaParameters.flags
    (; Tsz, Tsx, vtsz, vtsx, As, us0) = PlasmaParameters.thermo
    (; wps, wcs, rhocs, lambdaDs, ms, ns0) = PlasmaParameters.physics
    (; kappas, betas, Deltas) = PlasmaParameters.dist_params
    J = floor(Int, J_opt)
    # lambdas = 0.5 * kx^2 * rhocs .^ 2  # for argument of the modified bessel function


    # SK parameters
    S_sk = count(is_sk)
    # Ns_sk = Ns[is_sk]
    kappas_sk = kappas[is_sk]
    vtsz_sk = vtsz[is_sk]
    # vtsx_sk = vtsx[is_sk]
    # Tsz_sk = Tsz[is_sk]
    # Tsx_sk = Tsx[is_sk]
    wps_sk = wps[is_sk]
    wcs_sk = wcs[is_sk]
    us0_sk = us0[is_sk]
    As_sk = As[is_sk]
    # rhocs_sk = rhocs[is_sk]
    # lambdaDs_sk = lambdaDs[is_sk]
    # lambdas_sk = lambdas[is_sk]


    # SM parameters
    S_sm = count(is_sm)
    Ns_sm = Ns[is_sm]
    vtsz_sm = vtsz[is_sm]
    # vtsx_sm = vtsx[is_sm]
    # Tsz_sm = Tsz[is_sm]
    # Tsx_sm = Tsx[is_sm]
    wps_sm = wps[is_sm]
    wcs_sm = wcs[is_sm]
    us0_sm = us0[is_sm]
    As_sm = As[is_sm]
    # rhocs_sm = rhocs[is_sm]
    # lambdaDs_sm = lambdaDs[is_sm]
    # lambdas_sm = lambdas[is_sm]


    # SK functions
    @inline csn(s, n) = sk_csn(s, n, kz, kappas_sk, vtsz_sk, wcs_sk, us0_sk)
    @inline bsl(s, l) = sk_bsl(s, l, kz, kappas_sk, vtsz_sk)
    @inline bsn(s, n) = sk_bsn(s, n, kz, kappas_sk, vtsz_sk, As_sk, wcs_sk)

    # for x-component (SK)
    bx10_sk = sk_bx10(As_sk, wps_sk, phys)
    @inline bx11sl(s, l) = sk_bx11sl(s, l, bsl, As_sk, wps_sk, phys)
    @inline bx12snl(s, n, l) = sk_bx12snl(s, n, l, bsn, bsl, wps_sk, phys)
    @inline bx21snl(s, n, l) = sk_bx21snl(s, n, l, bsl, As_sk, wps_sk, phys)
    @inline bx22snl(s, n, l) = sk_bx22snl(s, n, l, bsn, bsl, wps_sk, phys)


    # for y-component (SK)
    @inline by11snl(s, n, l) = -1.0 * bx21snl(s, n, l)
    @inline by12snl(s, n, l) = -1.0 * bx22snl(s, n, l)
    by20_sk = bx10_sk
    @inline by21sl(s, l) = bx11sl(s, l)
    @inline by22snl(s, n, l) = bx12snl(s, n, l)

    # for z-component (SK)
    @inline bzsl(s, l) = sk_bzsl(s, l, bsl, wps_sk, phys)


    # SM functions
    @inline csnj(s, n, jj) = sm_csnj(s, n, jj, J_opt, kz, vtsz_sm, wcs_sm, us0_sm)
    @inline bsj(s, jj) = sm_bsj(s, jj, J_opt, As_sm)
    @inline bsnj(s, n, jj) = sm_bsnj(s, n, jj, J_opt, kz, As_sm, wcs_sm, us0_sm)

    # for x-component (SM) 
    bx1_sm = sm_bx1(S_sm, J, bsnj, csnj, wps_sm, As_sm, phys)
    @inline bx1snj(s, n, jj) = sm_bx1snj(s, n, jj, bsj, bsnj, csnj, wps_sm, phys)
    bx2_sm = sm_bx2(S_sm, J, bsnj, csnj, wps_sm, phys)
    @inline bx2snj(s, n, jj) = sm_bx2snj(s, n, jj, bsj, bsnj, csnj, wps_sm, phys)

    # for y-component (SM) 
    by1_sm = sm_by1(S_sm, J, bsnj, csnj, wps_sm, phys)
    @inline by1snj(s, n, jj) = sm_by1snj(s, n, jj, bsj, bsnj, csnj, wps_sm, phys)
    by2_sm = sm_by2(S_sm, J, bsnj, csnj, wps_sm, As_sm, phys)
    @inline by2snj(s, n, jj) = bx1snj(s, n, jj)

    # for z-component (SM) 
    @inline bzsj(s, jj) = sm_bzsj(s, jj, J_opt, kz, csnj, wps_sm, vtsz_sm, phys)



    # MEMORY ALLOCATION FOR THE GLOBAL MATRIX
    if !cache.is_initialized
        # 1. Calc SK size
        len_SNLJ = sum(kappas_sk .* (kappas_sk .+ 1))
        len_SLJ = sum(kappas_sk .* (kappas_sk .+ 3) .÷ 2)
        len_Mxy_sk = len_SNLJ + 1
        len_Mz_sk = len_SLJ + 1
        # 2. Calc BM size
        len_Mxy_sm = 2 * S_sm * J + 1
        len_Mz_sm = S_sm * J + 1
        # 3. Total structure
        total_rows = 2 * len_Mxy_sk + len_Mz_sk + 2 * len_Mxy_sm + len_Mz_sm + 8
        total_cols = total_rows

        cache.M = zeros(ComplexF64, total_rows, total_cols)
        cache.is_initialized = true
    end

    M = cache.M
    fill!(M, 0.0 + 0.0im)  # Reset the matrix to zero before filling it with new values.


    # ASSEMBLE THE GLOBAL MATRIX
    #######################
    # ExyzNo = 7 for Jx1_sm
    # ExyzNo = 6 for Jy1_sm
    # ExyzNo = 5 for Ex
    # ExyzNo = 4 for Ey
    # ExyzNo = 3 for Ez
    # BxyzNo = 2 for Bx
    # BxyzNo = 1 for By
    # BxyzNo = 0 for Bz
    #####################
    current_row = 1  # To keep track of the current row index for filling the matrix

    # Step 1: Mx SK (MatrixNo=1)
    h_x_sk = Mx_sk_mixed!(M, current_row, S_sk, S_sm, J, kappas_sk, csn, bx10_sk, bx11sl, bx21snl, bx12snl, bx22snl)
    current_row += h_x_sk

    # My SK (MatrixNo=2)
    h_y_sk = My_sk_mixed!(M, current_row, S_sk, S_sm, J, kappas_sk, csn, by20_sk, by11snl, by21sl, by12snl, by22snl)
    current_row += h_y_sk

    # Mz SK (MatrixNo=3)
    h_z_sk = Mz_sk_mixed!(M, current_row, S_sk, S_sm, J, kappas_sk, csn, bzsl)
    current_row += h_z_sk


    #Step 2:  SM plasma matrix
    # Mx SM (MatrixNo=4)
    h_x_sm = Mxy_sm_mixed!(M, current_row, S_sm, J, kappas_sk, csnj, bx1snj, bx2snj, 4)
    current_row += h_x_sm

    # My SM (MatrixNo=5)
    h_y_sm = Mxy_sm_mixed!(M, current_row, S_sm, J, kappas_sk, csnj, by1snj, by2snj, 5)
    current_row += h_y_sm

    # Mz SM (MatrixNo=6)
    h_z_sm = Mz_sm_mixed!(M, current_row, S_sm, J, kappas_sk, csnj, bzsj, wps_sm, phys)
    current_row += h_z_sm


    # Step 3: The perturbed currents of first term of SM
    # Incorporation the first-term of SM (dJx1_sm, Jdy1_sm).
    # SM perturbations (dJx1)
    M[end-7, end-5] += bx1_sm  # the first term of dEx
    M[end-7, end-4] += bx2_sm  # the second term of dEy

    # SM perturbations (dJy1)
    M[end-6, end-5] += by1_sm # the first term of dEx
    M[end-6, end-4] += by2_sm # the second term of dEy


    # Step 4.1: The perturbed currents of Maxwell's equations for the SK plasmas
    # Maxwell's equations for Ex                   
    ind_Jx_sk = getIndexOfMatrix_mixed(S_sm, J, kappas_sk, 1)
    M[end-5, ind_Jx_sk[end]] -= 1im / phys.epsilon0  # for the second item of Ex
    # Maxwell's equations for Ey
    ind_Jy_sk = getIndexOfMatrix_mixed(S_sm, J, kappas_sk, 2)
    M[end-4, ind_Jy_sk[end]] -= 1im / phys.epsilon0  # for the third item of Ey
    # Maxwell's equations Ez
    ind_Jz_sk = getIndexOfMatrix_mixed(S_sm, J, kappas_sk, 3)
    M[end-3, ind_Jz_sk[end]] -= 1im / phys.epsilon0  # for the second item of Ez



    # Step 4.2: The perturbed currents of Maxwell's equations for the SM plasmas
    # Maxwell's equations for Ex
    # kx = 0
    ind_Jx_sm = getIndexOfMatrix_mixed(S_sm, J, kappas_sk, 4)
    M[end-5, end-1] += phys.c2 * kz # for the first item of Ex
    M[end-5, end-7] -= 1im / phys.epsilon0 # for dJx1_sm
    @views M[end - 5, ind_Jx_sm[1:end-1]] .-= 1im / phys.epsilon0 # for dJx2_sm

    # Maxwell's equations for Ey
    ind_Jy_bm = getIndexOfMatrix_mixed(S_sm, J, kappas_sk, 5)
    M[end-4, end-2] -= phys.c2 * kz  # for the first item of Ey
    M[end-4, end] += phys.c2 * kx  # for the second item of Ey
    M[end-4, end-6] -= 1im / phys.epsilon0 # for dJy1_sm
    @views M[end - 4, ind_Jy_bm[1:end-1]] .-= 1im / phys.epsilon0 # for dJy2_sm

    # Maxwell's equations for Ez
    ind_Jz_sm = getIndexOfMatrix_mixed(S_sm, J, kappas_sk, 6)
    M[end-3, end-1] -= phys.c2 * kx    # for the first item of Ez
    @views M[end - 3, ind_Jz_sm[1:end-1]] .-= 1im / phys.epsilon0  # for dJz2_sm


    # Step 5: Maxwell's equations for the perturbed quantities of Bx, By and Bz.
    M[end-2, end-4] -= kz   # for Bx
    M[end-1, end-5] += kz   # for the first item of By
    M[end-1, end-3] -= kx   # for the second item of By
    M[end, end-4] += kx     # for Bz


    ##Solver##
    eigenvalues, eigenvectors = eigensolver(M, select_eigsolver)
    # eigenvalues, eigenvectors = eigensolver(M, select_eigsolver=1, nev=10, sort_by=:real_desc)
    # eigenvalues, eigenvectors = eigensolver(M, select_eigsolver=1, nev=10)

    return (eigenvalues, eigenvectors)
end
