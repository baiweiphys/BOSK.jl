"""
Description: Assembles the Mz_sk block within the global SK matrix. 
This function is designed to compute the Mz matrix used in the analysis of parallel 
plasma waves in a SK plasmas. 
Optimized solver for SK plasma (In-place).
Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
Created: 2025-12-06
Changelog:
2026-02-08: Optimized Mz_zk block. 
"""

include("SLJ2oneDim_sk.jl")
include("getIndexOfMatrix_sk.jl")


function Mz_sk!(
    M_out::AbstractMatrix{ComplexF64},   # Global pre-allocated matrix
    row_start::Int,
    S_sk::Int,
    kappas_sk::AbstractVector{Int},
    csn_sk, bzsl_sk)


    # ASSEMBLE THE GLOBAL MATRIX
    """
    # ExyzNo = 5 for Ex
    # ExyzNo = 4 for Ey
    # ExyzNo = 3 for Ez
    # BxyzNo = 2 for Bx
    # BxyzNo = 1 for By
    # BxyzNo = 0 for Bz
    """
    EzNo = 3


    # Step 0
    @inline function indz_slj(s::Int, l::Int, jj::Int)
        SLJ2oneDim_sk(kappas_sk, s, l, jj)
    end


    # Step 1: Calculate the number of rows for this SK block
    # len_SNLJ = sum(kappas_sk .* (kappas_sk .+ 1))
    len_SLJ = sum(kappas_sk .* (kappas_sk .+ 3) .÷ 2)
    # len_Mxy_sk = len_SNLJ + 1
    len_Mz_sk = len_SLJ + 1


    # Step 2: Global column offsets
    MatrixNo = 3  # for Mz_sk 
    ind_Matrix = getIndexOfMatrix_sk(kappas_sk, MatrixNo)
    firstInd = ind_Matrix[1] - 1


    # Step 3: Pre-calculate column indices
    total_cols = size(M_out, 2)
    col_ez = total_cols - EzNo
    
    # The summation row (last row of this SK block)
    row_summation_global = row_start + len_Mz_sk - 1


    # Step 4: Assemble Matrix
    @inbounds for s = 1:S_sk
        kappa_sk = kappas_sk[s]
        cs0_val = csn_sk(s, 0)
        for l = 1:kappa_sk
            # Cache physics values
            bzsl_val = bzsl_sk(s, l)
            for jj = 1:(l+1)
                # Local index within the block
                slj = indz_slj(s, l, jj)
                # Global indices
                curr_row = row_start + slj - 1
                curr_col = firstInd + slj
                # update Diagonnal-like term
                M_out[curr_row, curr_col] += cs0_val
                if (jj <= l)
                    slj_next = indz_slj(s, l, jj + 1)
                    M_out[curr_row, firstInd+slj_next] += 1.0
                end
                if (l > 1 && jj == l - 1)
                    M_out[curr_row, col_ez] += bzsl_val
                end
                if (jj == l)
                    M_out[curr_row, col_ez] += 2.0 * cs0_val * bzsl_val
                elseif (jj == l + 1)
                    M_out[curr_row, col_ez] += cs0_val^2 * bzsl_val
                end
            end
        end
    end


    # step 5: jz summation row
    @inbounds for s = 1:S_sk
        M_out[row_summation_global, col_ez] += bzsl_sk(s, 1)
        for l = 1:kappas_sk[s]
            col_sl1 = firstInd + indz_slj(s, l, 1)
            M_out[row_summation_global, col_sl1] += 1.0
        end
    end

    # fill!(M_out, 0.0 + 0.0im)  # Reset the matrix to zero before filling it with new values.

    return len_Mz_sk
end
