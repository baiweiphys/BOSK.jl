"""
Description: Solving for the wave mode roots of the parallel plasma wave 
model using a mixed distribution in SM plasmas.
Optimized solver for BM plasma. (In-place).
Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
Created: 2025-12-16
Changelog:
2026-02-12: Optimized solver_sm. 
"""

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
const matrices_para_path = abspath(joinpath(@__DIR__, "..", "matrices_para"))
include(joinpath(matrices_para_path, "Mxy_sm.jl"))
include(joinpath(matrices_para_path, "Mz_sm.jl"))


function solver_sm!(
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
    J = floor(Int, J_opt)

    # lambdas = @. 0.5 * kx^2 * rhocs^2  # for argument of the modified bessel function
    # Ns_sm = Ns
    S_sm = S


    # SM functions
    @inline csnj(s, n, jj) = sm_csnj(s, n, jj, J_opt, kz, vtsz, wcs, us0)
    @inline bsj(s, jj) = sm_bsj(s, jj, J_opt, As)
    @inline bsnj(s, n, jj) = sm_bsnj(s, n, jj, J_opt, kz, As, wcs, us0)

    # for x-component (SM) 
    bx1_sm = sm_bx1(S_sm, J, bsnj, csnj, wps, As, phys)
    @inline bx1snj(s, n, jj) = sm_bx1snj(s, n, jj, bsj, bsnj, csnj, wps, phys)
    bx2_sm = sm_bx2(S_sm, J, bsnj, csnj, wps, phys)
    @inline bx2snj(s, n, jj) = sm_bx2snj(s, n, jj, bsj, bsnj, csnj, wps, phys)

    # for y-component (SM) 
    by1_sm = sm_by1(S_sm, J, bsnj, csnj, wps, phys)
    @inline by1snj(s, n, jj) = sm_by1snj(s, n, jj, bsj, bsnj, csnj, wps, phys)
    by2_sm = sm_by2(S_sm, J, bsnj, csnj, wps, As, phys)
    @inline by2snj(s, n, jj) = bx1snj(s, n, jj)

    # for z-component (SM) 
    @inline bzsj(s, jj) = sm_bzsj(s, jj, J_opt, kz, csnj, wps, vtsz, phys)


    # MEMORY ALLOCATION FOR THE GLOBAL MATRIX
    if !cache.is_initialized
        # 1. Calc SM size
        len_Mxy_sm = 2 * S_sm * J + 1
        len_Mz_sm = S_sm * J + 1
        # 2. Total structure
        total_rows = 2 * len_Mxy_sm + len_Mz_sm + 8
        total_cols = total_rows

        cache.M = zeros(ComplexF64, total_rows, total_cols)
        cache.is_initialized = true
    end

    M = cache.M
    fill!(M, 0.0 + 0.0im)  # Reset the matrix to zero before filling it with new values.


    # ASSEMBLE THE GLOBAL MATRIX
    """
    # ExyzNo = 7 for dJx1_sm
    # ExyzNo = 6 for dJy1_sm
    # ExyzNo = 5 for Ex
    # ExyzNo = 4 for Ey
    # ExyzNo = 3 for Ez
    # BxyzNo = 2 for Bx
    # BxyzNo = 1 for By
    # BxyzNo = 0 for Bz
    """
    current_row = 1  # To keep track of the current row index for filling the matrix


    ## Step 1.1 Mx SM (MatrixNo=1)
    h_x_sm = Mxy_sm!(M, current_row, S, J, csnj, bx1snj, bx2snj, 1)  # Matrix No.1
    current_row += h_x_sm

    # Step 1.2 My SM (MatrixNo=2)
    h_y_sm = Mxy_sm!(M, current_row, S, J, csnj, by1snj, by2snj, 2)  # Matrix No.2
    current_row += h_y_sm

    # Step 1.3 Mz SM (MatrixNo=3)
    h_z_sm = Mz_sm!(M, current_row, S, J, csnj, bzsj, wps, phys)  # Matrix No.3
    current_row += h_z_sm


    ## Step 2: The perturbed currents of first term of SM
    # Incorporation the first-term of BM (Jx1_sm, Jy1_sm).
    # SM perturbations (Jx1)
    M[end-7, end-5] += bx1_sm  # the first term of dEx
    M[end-7, end-4] += bx2_sm  # the second term of dEy

    # SM perturbations (Jy1)
    M[end-6, end-5] += by1_sm  # the first term of dEx
    M[end-6, end-4] += by2_sm  # the second term of dEy

  
    ### Step 3: Maxwell's equation
    # kx = 0
    # Maxwell's equations for Ex
    ind_Jx_sm = getIndexOfMatrix_sm(S, J, 1)
    M[end-5, end-1] += phys.c2 * kz  # for the first item of Ex
    M[end-5, end-7] -= 1im / phys.epsilon0  # for dJx1
    @views M[end - 5, ind_Jx_sm[1:end-1]] .-= 1im / phys.epsilon0  # for dJx2

    # Maxwell's equations for Ey
    ind_Jy_sm = getIndexOfMatrix_sm(S, J, 2)
    M[end-4, end-2] -= phys.c2 * kz  # for the first item of Ey
    M[end-4, end] += phys.c2 * kx    # for the second item of Ey
    M[end-4, end-6] -= 1im / phys.epsilon0  # for dJy1
    @views M[end - 4, ind_Jy_sm[1:end-1]] .-= 1im / phys.epsilon0  # for dJy2

    # Maxwell's equations Ez
    ind_Jz_sm = getIndexOfMatrix_sm(S, J, 3)
    M[end-3, end-1] -= phys.c2 * kx  # for the first item of Ez
    @views M[end - 3, ind_Jz_sm[1:end-1]] .-= 1im / phys.epsilon0 # for dJz2

    # Maxwell's equations for Bx, By and Bz
    M[end-2, end-4] -= kz  # for Bx
    M[end-1, end-5] += kz  # for the first item of By
    M[end-1, end-3] -= kx  # for the second item of By
    M[end, end-4] += kx    # for Bz


    ##Solver##
    eigenvalues, eigenvectors = eigensolver(M, select_eigsolver)
    # eigenvalues, eigenvectors = eigensolver(M, select_eigsolver=1, nev=10, sort_by=:real_desc)
    # eigenvalues, eigenvectors = eigensolver(M, select_eigsolver=1, nev=10)

    return (eigenvalues, eigenvectors)

end
