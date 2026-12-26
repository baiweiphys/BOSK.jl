"""
Description: To locate the submatrix exhibiting a Subtracted-kappa distribution 
and return its index.
Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
Created: 2026-02-20
Changelog:
2026-02-20:
"""

function getIndexOfMatrix_skperp(
    S::Int,
    Ns::AbstractVector{Int},
    MatrixNo::Int)


    # Calculate matrix size for Subtracted Kappa species
    SN = 2 * sum(Ns) + S
    len_M_sk = SN + 1

    if MatrixNo == 1
        # for Mx_subtracted_kappa
        ind = 1:len_M_sk
    elseif MatrixNo == 2
        # for My_subtracted_kappa
        ind = len_M_sk+1:2*len_M_sk
    elseif MatrixNo == 3
        # for Mz_subtracted_kappa
        ind = 2*len_M_sk+1:3*len_M_sk
    else
        error("The Subtracted Kappa MatrixNo must be an integer in the range 1 to 3.")
    end

    return ind
end
