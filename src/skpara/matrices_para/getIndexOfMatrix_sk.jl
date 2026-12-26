"""
Description: To obtain the index of the submatrix within a composite 
(or block-diagonal) matrix that exhibits a SK plasma.
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

function getIndexOfMatrix_sk(
    kappas_sk::AbstractVector{Int},
    MatrixNo::Int)

    # Calculate matrix size for SK species
    len_SNLJ = sum(kappas_sk .* (kappas_sk .+ 1))
    len_SLJ = sum(kappas_sk .* (kappas_sk .+ 3) .÷ 2)
    len_Mx_sk = len_SNLJ + 1
    len_My_sk = len_SNLJ + 1
    len_Mz_sk = len_SLJ + 1


    if MatrixNo == 1
        # for dJx of SK
        ind = 1:len_Mx_sk
    elseif MatrixNo == 2
        # for dJy of SK
        ind = len_Mx_sk+1:len_Mx_sk+len_My_sk
    elseif MatrixNo == 3
        #  for dJz of SK     
        ind = len_Mx_sk+len_My_sk+1:len_Mx_sk+len_My_sk+len_Mz_sk
    else
        error("The SK MatrixNo must be an integer in the range 1 to 3.")
    end

    return ind

end
