"""
Description: Calculate matrix Mxy_sm_mixed for a SM plasmas.
Optimized solver for Mixed SM plasma (In-place).
% @Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
Created: 2025-12-03
Changelog:
2026-02-10: Optimized Mxy_sm_mixed (In-place). 
"""

include("SNJ2oneDim_sm.jl")
include("getIndexOfMatrix_mixed.jl")

function Mxy_sm_mixed!(
    M_out::AbstractMatrix{ComplexF64},   # Global pre-allocated matrix
    row_start::Int,   # Start row for this BM block
    S_sm::Int, J::Int,
    kappas_sk::AbstractVector{Int},
    csnj, bxy1snj, bxy2snj,
    MatrixNo::Int)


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
    ExNo = 5
    EyNo = 4


    @inline ind_Mxy_sm(s, ind_n, j) = SNJ2oneDim_sm(J, s, ind_n, j)

    # Step 1.1: Calculate the number of rows for this SM block
    len_Mxy_sm = 2 * S_sm * J + 1
    # len_Mz_sm = S_sm * J + 1

    # Step 1.2: Calculate the number of rows for this SK block
    # len_SNLJ = sum(kappas_sk .* (kappas_sk .+ 1))
    # len_SLJ = sum(kappas_sk .* (kappas_sk .+ 3) .÷ 2)
    # len_Mxy_sk = len_SNLJ + 1
    # len_Mz_sk = len_SLJ + 1


    # Step 2: Get column offset in the GLOBAL matrix
    ind_Matrix = getIndexOfMatrix_mixed(S_sm, J, kappas_sk, MatrixNo)
    firstInd = ind_Matrix[1] - 1

    # Step 3: Global column indices for fields (Ex, Ey, Ez)
    total_cols = size(M_out, 2)
    col_ex = total_cols - ExNo
    col_ey = total_cols - EyNo

    # The summation row (last row of this BM block)
    row_summation_global = row_start + len_Mxy_sm - 1


    # Step 4: Assemble Matrix
    Nvec = [-1, 1]
    @inbounds for s = 1:S_sm
        for (ind_n, n) in enumerate(Nvec)
            for jj = 1:J
                # local indices
                snj = ind_Mxy_sm(s, ind_n, jj)
                # global indices
                current_row = row_start + snj - 1
                target_col = firstInd + snj
                # Cache physics values
                csnj_val = csnj(s, n, jj)
                bxy1snj_val = bxy1snj(s, n, jj)
                bxy2snj_val = bxy2snj(s, n, jj)

                # update main row (xy_{snj})
                M_out[current_row, target_col] += csnj_val
                M_out[current_row, col_ex] += bxy1snj_val
                M_out[current_row, col_ey] += bxy2snj_val

                # update. summation row (dJxy2)
                M_out[row_summation_global, target_col] += csnj_val
                M_out[row_summation_global, col_ex] += bxy1snj_val
                M_out[row_summation_global, col_ey] += bxy2snj_val
            end
        end
    end

    return len_Mxy_sm
end
