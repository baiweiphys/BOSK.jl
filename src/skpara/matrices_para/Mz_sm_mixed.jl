"""
Description: Calculate matrix Mz_sm_mixed for a SM plasmas.
Optimized solver for mixed SM plasma (In-place).
% @Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
Created: 2025-12-03
Changelog:
2026-02-12: Optimized Mz_sm_mixed (In-place). 
"""

include("SJ2oneDim_sm.jl")
include("getIndexOfMatrix_mixed.jl")

function Mz_sm_mixed!(
    M_out::AbstractMatrix{ComplexF64},   # Global pre-allocated matrix
    row_start::Int,   # Start row for this BM block
    S_sm::Int, J::Int,
    kappas_sk::AbstractVector{Int},
    csnj, bzsj,
    wps::AbstractVector{Float64},
    phys::PlasmaConfig)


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
    EzNo = 3

    @inline ind_Mz_sm(s, jj) = SJ2oneDim_sm(J, s, jj)

    # Step 1.1: Calculate the number of rows for this SM block
    # len_Mxy_sm = 2 * S_sm * J + 1
    len_Mz_sm = S_sm * J + 1

    # Step 1.2: Calculate the number of rows for this SK block
    # len_SNLJ = sum(kappas_sk .* (kappas_sk .+ 1))
    # len_SLJ = sum(kappas_sk .* (kappas_sk .+ 3) .÷ 2)
    # len_Mxy_sk = len_SNLJ + 1
    # len_Mz_sk = len_SLJ + 1


    # Step 2: Get column offset in the GLOBAL matrix
    MatrixNo = 6  # Mz_sm corresponds to MatrixNo = 6 in the SM-SK matrix
    ind_Matrix = getIndexOfMatrix_mixed(S_sm, J, kappas_sk, MatrixNo)
    firstInd = ind_Matrix[1] - 1

    # Step 3: Global column indices for fields (Ex, Ey, Ez)
    total_cols = size(M_out, 2)
    col_ez = total_cols - EzNo

    # The summation row (last row of this BM block)
    row_summation_global = row_start + len_Mz_sm - 1


    # Step 4: Assemble Matrix
    Nvec = [-1, 1]
    @inbounds for s = 1:S_sm
        M_out[row_summation_global, col_ez] += 0.5im * phys.epsilon0 * wps[s]^2
        for jj = 1:J
                # local indices
                sj = ind_Mz_sm(s, jj)
                # global indices
                current_row = row_start + sj - 1
                target_col = firstInd + sj
                # Cache physics values
                cs0j_val = csnj(s, 0, jj)
                bzs0j_val = bzsj(s, jj)

                # update main row (z_{sj})
                M_out[current_row, target_col] += cs0j_val
                M_out[current_row, col_ez] += bzs0j_val

                # update. summation row (dJz)
                M_out[row_summation_global, target_col] += cs0j_val
        end
    end

    return len_Mz_sm
end
