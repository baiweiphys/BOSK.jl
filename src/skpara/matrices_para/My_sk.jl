"""
Description: Assembles the My_sk block within the global SK matrix. 
This function is designed to compute the My matrix used in the analysis of parallel 
plasma waves in a SK plasmas. 
Optimized solver for SK plasma (In-place).
Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
Created: 2025-11-06
Changelog:
2026-02-11: Optimized My_sk block. 
"""

include("SNLJ2oneDim_sk.jl")
include("getIndexOfMatrix_sk.jl")


function My_sk!(
    M_out::AbstractMatrix{ComplexF64},   # Global pre-allocated matrix
    row_start::Int,
    S_sk::Int,
    kappas_sk::AbstractVector{Int},
    csn_sk, by20_sk::Complex{Float64},
    by11snl, by21sl,
    by12snl, by22snl)


    # ASSEMBLE THE GLOBAL MATRIX
    """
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
    @inline indy_snlj(s, ind_n, l, jj) = SNLJ2oneDim_sk(kappas_sk, s, ind_n, l, jj)

    # Step 1: Calculate the number of rows for this SK block
    len_SNLJ = sum(kappas_sk .* (kappas_sk .+ 1))
    # len_SLJ = sum(kappas_sk .* (kappas_sk .+ 3) .÷ 2)
    len_Mxy_sk = len_SNLJ + 1
    # len_Mz_sk = len_SLJ + 1


    # Step 2: Global column offsets
    MatrixNo = 2 # for My_sk
    ind_Matrix = getIndexOfMatrix_sk(kappas_sk, MatrixNo)
    firstInd = ind_Matrix[1] - 1


    # Step 3: Pre-calculate column indices
    total_cols = size(M_out, 2)
    col_ex = total_cols - ExNo
    col_ey = total_cols - EyNo
    row_summation_global = row_start + len_Mxy_sk - 1


    # Step 4: Assemble Matrix
    Nvec = [-1, 1]
    @inbounds for s = 1:S_sk
        kappa_sk = kappas_sk[s]
        for (ind_n, n) in enumerate(Nvec)
            csn_val = csn_sk(s, n)
            for l = 1:kappa_sk
                # Cache physics values
                by11snl_val = by11snl(s, n, l)
                by21sl_val = by21sl(s, l)
                by12snl_val = by12snl(s, n, l)
                by22snl_val = by22snl(s, n, l)
                for jj = 1:l
                    # Local index within the block
                    snlj = indy_snlj(s, ind_n, l, jj)
                    # Global indices
                    curr_row = row_start + snlj - 1
                    curr_col = firstInd + snlj
                    # update Diagonnal-like term
                    M_out[curr_row, curr_col] += csn_val
                    if (jj < l)
                        snlj_next = indy_snlj(s, ind_n, l, jj + 1)
                        M_out[curr_row, firstInd+snlj_next] += 1.0
                    end
                    if (l > 1 && jj == l - 1)
                        M_out[curr_row, col_ex] += by11snl_val
                        M_out[curr_row, col_ey] += by21sl_val
                    end
                    if (jj == l)
                        M_out[curr_row, col_ex] += by12snl_val
                        M_out[curr_row, col_ey] += by22snl_val
                    end
                end
            end
        end
    end

    # Step 5: Jy summation row
    @inbounds for s = 1:S_sk
        kappa_sk = kappas_sk[s]
        for (ind_n, n) in enumerate(Nvec)
            M_out[row_summation_global, col_ex] += by11snl(s, n, 1)
            M_out[row_summation_global, col_ey] += by21sl(s, 1)
            for l = 1:kappa_sk
                # Local index within the block
                snl1 = indy_snlj(s, ind_n, l, 1)
                M_out[row_summation_global, firstInd+snl1] += 1.0
            end
        end
    end
    M_out[row_summation_global, col_ey] += by20_sk

    return len_Mxy_sk
end
