"""
Description: Solving for the wave mode roots of the parallel plasma wave 
model using a mixed distribution in SK plasmas.
Optimized solver for SK plasma. (In-place).
Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
Created: 2025-12-16
Changelog:
2026-02-12: Optimized solver_sk. 
"""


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


# matrices
const matrices_para_path = abspath(joinpath(@__DIR__, "..", "matrices_para"))
include(joinpath(matrices_para_path, "Mx_sk.jl"))
include(joinpath(matrices_para_path, "My_sk.jl"))
include(joinpath(matrices_para_path, "Mz_sk.jl"))


function solver_sk!(
    cache,
    kx::Float64,
    kz::Float64,
    PlasmaParameters,
    select_eigsolver::Int,
    phys::PlasmaConfig)


    # Parameters
    (; S, Ns, J_opt) = PlasmaParameters.meta
    # (; is_sk, is_sm, is_para) = PlasmaParameters.flags
    (; Tsz, Tsx, vtsz, vtsx, As, us0) = PlasmaParameters.thermo
    (; wps, wcs, rhocs, lambdaDs, ms, ns0) = PlasmaParameters.physics
    (; kappas, betas, Deltas) = PlasmaParameters.dist_params
    # J = floor(Int, J_opt)
    # lambdas = 0.5 * kx^2 * rhocs .^ 2  # for argument of the modified bessel function
    #
    S_sk = S
    kappas_sk = kappas


    # SK functions
    @inline csn(s, n) = sk_csn(s, n, kz, kappas, vtsz, wcs, us0)
    @inline bsl(s, l) = sk_bsl(s, l, kz, kappas, vtsz)
    @inline bsn(s, n) = sk_bsn(s, n, kz, kappas, vtsz, As, wcs)

    # for x-component (SK)
    bx10_sk = sk_bx10(As, wps, phys)
    @inline bx11sl(s, l) = sk_bx11sl(s, l, bsl, As, wps, phys)
    @inline bx12snl(s, n, l) = sk_bx12snl(s, n, l, bsn, bsl, wps, phys)
    @inline bx21snl(s, n, l) = sk_bx21snl(s, n, l, bsl, As, wps, phys)
    @inline bx22snl(s, n, l) = sk_bx22snl(s, n, l, bsn, bsl, wps, phys)

    # for y-component (SK)
    @inline by11snl(s, n, l) = -1.0 * bx21snl(s, n, l)
    @inline by12snl(s, n, l) = -1.0 * bx22snl(s, n, l)
    by20_sk = bx10_sk
    @inline by21sl(s, l) = bx11sl(s, l)
    @inline by22snl(s, n, l) = bx12snl(s, n, l)

    # for z-component (SK)
    @inline bzsl(s, l) = sk_bzsl(s, l, bsl, wps, phys)



    # MEMORY ALLOCATION FOR THE GLOBAL MATRIX
    if !cache.is_initialized
        # 1. Calc SK size
        len_SNLJ = sum(kappas_sk .* (kappas_sk .+ 1))
        len_SLJ = sum(kappas_sk .* (kappas_sk .+ 3) .÷ 2)
        len_Mxy_sk = len_SNLJ + 1
        len_Mz_sk = len_SLJ + 1
        # 2. Total structure
        total_rows = 2 * len_Mxy_sk + len_Mz_sk + 6
        total_cols = total_rows

        cache.M = zeros(ComplexF64, total_rows, total_cols)
        cache.is_initialized = true
    end

    M = cache.M
    fill!(M, 0.0 + 0.0im)  # Reset the matrix to zero before filling it with new values.

    # ASSEMBLE THE GLOBAL MATRIX
    ##################
    # ExyzNo = 5 for Ex
    # ExyzNo = 4 for Ey
    # ExyzNo = 3 for Ez
    # BxyzNo = 2 for Bx
    # BxyzNo = 1 for By
    # BxyzNo = 0 for Bz
    ##################  
    current_row = 1  # To keep track of the current row index for filling the matrix


    # Step 1: Fill the SK blocks
    # Mx SK (MatrixNo=1)
    h_x_sk = Mx_sk!(M, current_row, S_sk, kappas_sk,
        csn, bx10_sk,
        bx11sl, bx21snl,
        bx12snl, bx22snl)
    current_row += h_x_sk

    # My SK (MatrixNo=2)
    h_y_sk = My_sk!(M, current_row, S_sk, kappas_sk,
        csn, by20_sk,
        by11snl, by21sl,
        by12snl, by22snl)
    current_row += h_y_sk

    # Mz SK (MatrixNo=3)
    h_z_sk = Mz_sk!(M, current_row, S_sk, kappas_sk,
        csn, bzsl)
    current_row += h_z_sk


    # Step 2: Maxwell's equations for Ex
    # kx = 0
    ind_Jx_sk = getIndexOfMatrix_sk(kappas_sk, 1)
    M[end-5, end-1] += phys.c2 * kz  # for the first item of Ex
    M[end-5, ind_Jx_sk[end]] -= 1im / phys.epsilon0  # for the second item of Ex

    # Maxwell's equations for Ey
    ind_Jy_sk = getIndexOfMatrix_sk(kappas_sk, 2)
    M[end-4, end-2] -= phys.c2 * kz  # for the first item of Ey
    M[end-4, end] += phys.c2 * kx    # for the second item of Ey
    M[end-4, ind_Jy_sk[end]] -= 1im / phys.epsilon0 # for the third item of Ey

    # Maxwell's equations Ez
    ind_Jz_sk = getIndexOfMatrix_sk(kappas_sk, 3)
    M[end-3, end-1] -= phys.c2 * kx  # for the first item of Ez
    M[end-3, ind_Jz_sk[end]] -= 1im / phys.epsilon0  # for the second item of Ez

    # Maxwell's equations for Bx, By and Bz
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
