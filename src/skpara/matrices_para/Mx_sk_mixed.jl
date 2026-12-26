"""
Description: Assembles the Mx_sk_mixed block within the global Mixed matrix. 
This function is designed to compute the Mx matrix used in the analysis of parallel 
plasma waves in a mixed distribution of SK and SM plasmas. 
Optimized solver for Mixed SK plasma (In-place).
Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
Created: 2025-12-06
Changelog:
2026-02-11: Optimized Mx_sk_mixed block. 
"""

include("SNLJ2oneDim_sk.jl")
include("getIndexOfMatrix_mixed.jl")


function Mx_sk_mixed!(
    M_out::AbstractMatrix{ComplexF64},   # Global pre-allocated matrix
    row_start::Int,
    S_sk::Int, S_sm::Int,
    J::Int,
    kappas_sk::AbstractVector{Int},
    csn_sk, bx10_sk::Complex{Float64},
    bx11sl, bx21snl,
    bx12snl, bx22snl)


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


    # Step 0
    @inline ind_snlj(s, ind_n, l, jj) = SNLJ2oneDim_sk(kappas_sk, s, ind_n, l, jj)


    # Step 1.1: Calculate the number of rows for this SM block
    # len_Mxy_sm = 2 * S_sm * J + 1
    # len_Mz_sm = S_sm * J + 1

    # Step 1.2: Calculate the number of rows for this SK block
    len_SNLJ = sum(kappas_sk .* (kappas_sk .+ 1))
    # len_SLJ = sum(kappas_sk .* (kappas_sk .+ 3) .÷ 2)
    len_Mxy_sk = len_SNLJ + 1
    # len_Mz_sk = len_SLJ + 1


    # Step 2: Global column offset
    MatrixNo = 1 # for Mx_sk
    ind_Matrix = getIndexOfMatrix_mixed(S_sm, J, kappas_sk, MatrixNo)
    firstInd = ind_Matrix[1] - 1


    # Step 3: Pre-calculate constant column indices
    total_cols = size(M_out, 2)
    col_ex = total_cols - ExNo
    col_ey = total_cols - EyNo

    # The summation row (last row of this SK block)
    row_summation_global = row_start + len_Mxy_sk - 1


    # Step 4: Assemble Matrix
    Nvec = [-1, 1]
    @inbounds for s = 1:S_sk
        kappa_sk = kappas_sk[s]
        for (ind_n, n) in enumerate(Nvec)
            csn_val = csn_sk(s, n)
            for l = 1:kappa_sk
                # Cache physics values
                bx11sl_val = bx11sl(s, l)
                bx21snl_val = bx21snl(s, n, l)
                bx12snl_val = bx12snl(s, n, l)
                bx22snl_val = bx22snl(s, n, l)
                for jj = 1:l
                    # Local index within the block
                    snlj = ind_snlj(s, ind_n, l, jj)
                    # Global indices
                    current_row = row_start + snlj - 1
                    target_col = firstInd + snlj
                    # update Diagonnal-like term
                    M_out[current_row, target_col] += csn_val
                    if (jj < l)
                        snlj_next = ind_snlj(s, ind_n, l, jj + 1)
                        M_out[current_row, firstInd+snlj_next] += 1.0
                    end
                    # update field terms
                    if (l > 1 && jj == l - 1)
                        M_out[current_row, col_ex] += bx11sl_val
                        M_out[current_row, col_ey] += bx21snl_val
                    end
                    if (jj == l)
                        M_out[current_row, col_ex] += bx12snl_val
                        M_out[current_row, col_ey] += bx22snl_val
                    end
                end
            end
        end
    end

    # Step 5: Jx summation row
    @inbounds for s = 1:S_sk
        kappa_sk = kappas_sk[s]
        for (ind_n, n) in enumerate(Nvec)
            for l = 1:kappa_sk
                # Cache physics values
                bx11sl_val = bx11sl(s, l)
                bx21snl_val = bx21snl(s, n, l)
                # Local index within the block
                snl1 = ind_snlj(s, ind_n, l, 1)
                M_out[row_summation_global, firstInd+snl1] += 1.0
                if (l == 1)
                    M_out[row_summation_global, col_ex] += bx11sl_val
                    M_out[row_summation_global, col_ey] += bx21snl_val
                end
            end
        end
    end

    M_out[row_summation_global, col_ex] += bx10_sk

    return len_Mxy_sk
end
