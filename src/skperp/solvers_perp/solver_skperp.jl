"""
Description: Optimized solver for SK plasma. (In-place).
Uses optimized Mxy_skperp! and Mz_skperp! functions to assemble the global matrix for the SK plasma case.
Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
Created: 2025-12-16
Changelog:
2026-02-20: Optimized solver_skperp. 
"""

const coefs_skperp_path = abspath(joinpath(@__DIR__, "..", "coefs_skperp"))
include(joinpath(coefs_skperp_path, "skperp_bx1sn.jl"))
include(joinpath(coefs_skperp_path, "skperp_bx2sn.jl"))
#
include(joinpath(coefs_skperp_path, "skperp_by1sn.jl"))
include(joinpath(coefs_skperp_path, "skperp_by2sn.jl"))
#
include(joinpath(coefs_skperp_path, "skperp_bz3.jl"))
include(joinpath(coefs_skperp_path, "skperp_bz3sn.jl"))


# matrices
const matrices_perp_path = abspath(joinpath(@__DIR__, "..", "matrices_perp"))
include(joinpath(matrices_perp_path, "Mxy_skperp.jl"))
include(joinpath(matrices_perp_path, "Mz_skperp.jl"))


function solver_skperp!(
    cache,
    kx::Float64,
    kz::Float64,
    PlasmaParameters,
    select_eigsolver::Int,
    phys::PlasmaConfig,
    EPS0::Float64=1.0e-2)


    # Parameters
    (; S, Ns, J_opt) = PlasmaParameters.meta
    (; is_sk, is_sm, is_para) = PlasmaParameters.flags
    (; Tsz, Tsx, vtsz, vtsx, As, us0) = PlasmaParameters.thermo
    (; wps, wcs, rhocs, lambdaDs, ms, ns0) = PlasmaParameters.physics
    (; kappas, betas, Deltas) = PlasmaParameters.dist_params
    lambdas = 0.5 * kx^2 * rhocs .^ 2  # for argument of the modified bessel function


    # SK functions
    # for x-component (SK) 
    @inline bx1sn(s, n) = skperp_bx1sn(s, n, kappas, betas, Deltas, wps, lambdas, phys, EPS0)
    @inline bx2sn(s, n) = skperp_bx2sn(s, n, kappas, betas, Deltas, wps, lambdas, phys, EPS0)

    # for y-component (SK) 
    @inline by1sn(s, n) = skperp_by1sn(s, n, kappas, betas, Deltas, wps, lambdas, phys, EPS0)
    @inline by2sn(s, n) = skperp_by2sn(s, n, kappas, betas, Deltas, wps, lambdas, phys, EPS0)

    # for z-component (SK) 
    bz3_sk = skperp_bz3(S, Ns, kappas, Deltas, vtsz, vtsx, wps, us0, phys)
    @inline bz3sn(s, n) = skperp_bz3sn(s, n, kappas, betas, Deltas, vtsz, vtsx, wps, lambdas, us0, phys, EPS0)



    # MEMORY ALLOCATION FOR THE GLOBAL MATRIX
    if !cache.is_initialized
        # 1. Calc SK (perpendicular) size
        len_M_skperp = 2 * sum(Ns) + S + 1
        # 2. Total structure
        total_rows = 3 * len_M_skperp + 6
        total_cols = total_rows

        cache.M = zeros(ComplexF64, total_rows, total_cols)
        cache.is_initialized = true
    end

    M = cache.M
    fill!(M, 0.0 + 0.0im)  # Reset the matrix to zero before filling it with new values.



    # ASSEMBLE THE GLOBAL MATRIX
    """
    # ExyzNo = 5 for Ex
    # ExyzNo = 4 for Ey
    # ExyzNo = 3 for Ez
    # BxyzNo = 2 for Bx
    # BxyzNo = 1 for By
    # BxyzNo = 0 for Bz
    """
    current_row = 1  # To keep track of the current row index for filling the matrix


    ## Step 1.1 Mx SK (perpendicular,  MatrixNo=1)
    h_x_skperp = Mxy_skperp!(M, current_row, S, Ns, wcs, bx1sn, bx2sn, 1)  # Matrix No.1
    current_row += h_x_skperp

    # Step 1.2 My SK (perpendicular,  MatrixNo=2)
    h_y_skperp = Mxy_skperp!(M, current_row, S, Ns, wcs, by1sn, by2sn, 2)  # Matrix No.2
    current_row += h_y_skperp

    # Step 1.3 Mz SK (perpendicular,  MatrixNo=3)
    h_z_skperp = Mz_skperp!(M, current_row, S, Ns, wcs, bz3_sk, bz3sn)  # Matrix No.3
    # current_row += h_z_skperp



    ### Step 2: Maxwell's equation
    # Maxwell's equations for Ex
    # kz = 0 for perpendicular propagation.
    ind_Jx = getIndexOfMatrix_skperp(S, Ns, 1)
    M[end-5, end-1] += phys.c2 * kz  # for the first item of Ex
    M[end-5, ind_Jx[1:end-1]] .-= 1im / phys.epsilon0  # for the second item of Ex

    # Maxwell's equations for Ey
    ind_Jy = getIndexOfMatrix_skperp(S, Ns, 2)
    M[end-4, end-2] -= phys.c2 * kz  # for the first item of Ey
    M[end-4, end] += phys.c2 * kx    # for the second item of Ey
    M[end-4, ind_Jy[1:end-1]] .-= 1im / phys.epsilon0  # for the third item of Ey

    # Maxwell's equations Ez
    ind_Jz = getIndexOfMatrix_skperp(S, Ns, 3)
    M[end-3, end-1] -= phys.c2 * kx  # for the first item of Ez
    M[end-3, ind_Jz[1:end-1]] .-= 1im / phys.epsilon0 # for the second item of Ez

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