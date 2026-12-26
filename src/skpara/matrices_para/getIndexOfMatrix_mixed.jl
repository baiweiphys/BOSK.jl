"""
Description: To obtain the index of the submatrix within a composite 
(or block-diagonal) matrix that exhibits a mixed SK-SM plasma.
Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

function getIndexOfMatrix_mixed(
    S_sm::Int, J::Int,
    kappas_sk::AbstractVector{Int},
    MatrixNo::Int)


    # Calculate matrix size for SK species
    len_SNLJ = sum(kappas_sk .* (kappas_sk .+ 1))
    len_SLJ = sum(kappas_sk .* (kappas_sk .+ 3) .÷ 2)
    len_Mx_sk = len_SNLJ + 1
    len_My_sk = len_SNLJ + 1
    len_Mz_sk = len_SLJ + 1

    # Calculate matrix size for SM species
    len_Mx_sm = 2 * S_sm * J + 1
    len_My_sm = 2 * S_sm * J + 1
    len_Mz_sm = S_sm * J + 1


    # The indices 1 to 3 correspond to SK matrix
    # The indices 4 to 6 correspond to SM matrix
    if MatrixNo == 1
        # for dJx of SK
        ind = 1:len_Mx_sk
    elseif MatrixNo == 2
        # for dJy of SK
        ind = len_Mx_sk+1:len_Mx_sk+len_My_sk
    elseif MatrixNo == 3
        # for dJz of SK
        ind = len_Mx_sk+len_My_sk+1:len_Mx_sk+len_My_sk+len_Mz_sk
    elseif MatrixNo == 4
        # for dJx of SM
        ind = len_Mx_sk+len_My_sk+len_Mz_sk+1:len_Mx_sk+len_My_sk+len_Mz_sk+len_Mx_sm
    elseif MatrixNo == 5
        # for dJy of SM
        ind = len_Mx_sk+len_My_sk+len_Mz_sk+len_Mx_sm+1:len_Mx_sk+len_My_sk+len_Mz_sk+len_Mx_sm+len_My_sm
    elseif MatrixNo == 6
        # for dJz of SM
        ind = len_Mx_sk+len_My_sk+len_Mz_sk+len_Mx_sm+len_My_sm+1:len_Mx_sk+len_My_sk+len_Mz_sk+len_Mx_sm+len_My_sm+len_Mz_sm
    else
        error("The mixed MatrixNo must be an integer in the range 1 to 6.")
    end

    return ind
end