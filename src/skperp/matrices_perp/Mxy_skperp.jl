"""
Description: Compute the matrix Mxy_sk for the perpendicular 
propagation plasma wave model with a SK distribution.
@Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
Created: 2025-12-03
Changelog:
2026-02-20: Optimized Mxy_sk (In-place). 
"""


include("getIndexOfMatrix_skperp.jl")

function Mxy_skperp!(
    M_out::AbstractMatrix{ComplexF64},   # Global pre-allocated matrix
    row_start::Int,   # Start row for this BM block
    S_sk::Int,
    Ns_sk::AbstractVector{Int},
    wcs::AbstractVector{Float64},
    bxy1sn, bxy2sn,
    MatrixNo::Int)


    #Assemble matrix
    #################
    # ExNo = 5 for Ex
    # EyNo = 4 for Ey
    # EzNo = 3 for Ez
    # BxNo = 2 for Bx
    # ByNo = 1 for By
    # BzNo = 0 for Bz
    #################
    ExNo = 5
    EyNo = 4


    # Step 1: Get column offset in the GLOBAL matrix
    SN = 2 * sum(Ns_sk) + S_sk
    ind = getIndexOfMatrix_skperp(S_sk, Ns_sk, MatrixNo)
    FirstInd = ind[1] - 1

    # Step 2
    # Calculate block height for BM part
    len_Mxy_sk = SN + 1

    # The summation row (last row of this BM block)
    row_summation_global = row_start + len_Mxy_sk - 1


    # Step 3: Global column indices for fields (Ex, Ey, Ez)
    total_cols = size(M_out, 2)
    col_ex = total_cols - ExNo
    col_ey = total_cols - EyNo


    # Step 4: Assemble Matrix
    @inbounds for s = 1:S_sk
        N_sk = Ns_sk[s]
        for (ind_n, n) in enumerate(-N_sk:N_sk)
            # local indices
            sn = (s - 1) * (2 * N_sk + 1) + ind_n
            # global indices for the main row (xy_{sn})
            curr_row = row_start + sn - 1
            target_col = FirstInd + sn
            M_out[curr_row, target_col] += n * wcs[s]
            M_out[curr_row, col_ex] += bxy1sn(s, n)
            M_out[curr_row, col_ey] += bxy2sn(s, n)

            # Update the summation row (dJx or dJy)
            M_out[row_summation_global, target_col] += n * wcs[s]
            M_out[row_summation_global, col_ex] += bxy1sn(s, n)
            M_out[row_summation_global, col_ey] += bxy2sn(s, n)
        end
    end

    return len_Mxy_sk
end
