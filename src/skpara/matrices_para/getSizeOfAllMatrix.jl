"""
Description: To obtain the size of the complete matrix.
Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
Created: 2025-11-24
Changelog:
2026-02-10: Optimized. 
"""

include("getIndexOfMatrix_sk.jl")
include("getIndexOfMatrix_sm.jl")
include("getIndexOfMatrix_mixed.jl")

function getSizeOfAllMatrix(
    J::Int,
    sk_mask::AbstractVector{Bool},
    sm_mask::AbstractVector{Bool},
    kappas::AbstractVector{Int})

    
    S_sk = count(sk_mask)
    S_sm = count(sm_mask)
    kappas_sk = kappas[sk_mask]
    len = 0

    if S_sm == 0
        MatrixNo_sk = 3
        tmp_sk = getIndexOfMatrix_sk(kappas_sk, MatrixNo_sk)
        len = tmp_sk[end] + 6
    elseif S_sk == 0
        MatrixNo_sm = 3
        tmp_sm = getIndexOfMatrix_sm(S_sm, J, MatrixNo_sm)
        len = tmp_sm[end] + 8
    else
        MatrixNo_mixed = 6
        tmp_mixed = getIndexOfMatrix_mixed(S_sm, kappas_sk, J, MatrixNo_mixed)
        len = tmp_mixed[end] + 8
    end

    return len

end






