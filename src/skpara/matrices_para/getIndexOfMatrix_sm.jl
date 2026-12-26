"""
Description: To obtain the index of the submatrix within a composite 
(or block-diagonal) matrix that exhibits a subtracted-Maxwellian (SM) plasma.
Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

function getIndexOfMatrix_sm(
    S_sm::Int, J::Int, 
    MatrixNo::Int)


    # Calculate matrix size for SM species
    len_Mx_sm = 2 * S_sm * J + 1
    len_My_sm = 2 * S_sm * J + 1
    len_Mz_sm = S_sm * J + 1

    if MatrixNo == 1
        # for Mx_sm
        ind = 1:len_Mx_sm
    elseif MatrixNo == 2
        # for My_sm
        ind = len_Mx_sm+1:len_Mx_sm+len_My_sm
    elseif MatrixNo == 3
        # for Mz_sm
        ind = len_Mx_sm+len_My_sm+1:len_Mx_sm+len_My_sm+len_Mz_sm
    else
        error("The SM MatrixNo must be an integer in the range 1 to 3.")
    end

    return ind
end
