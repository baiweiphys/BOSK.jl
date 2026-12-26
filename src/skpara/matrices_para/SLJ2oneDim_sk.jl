"""
Description: Calculate the 1-dimensional SK array index SK plasma in z-direction 
corresponding to the given parameters (kappas_sk,s,l,j) 
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2026-01-06
Changelog:
2026-02-12: Optimized SLJ2oneDim_sk. 
"""

function SLJ2oneDim_sk(
    kappas_sk::AbstractVector{Int},
    s::Int,l::Int, j::Int)

    
    # Validate input parameters
    if (l < 1 || l > kappas_sk[s])
        error("l out of range")
    elseif (j < 1 || j > l + 1)
        error("j out of range")
    end


    # 1. Count the elements at the species s-1.
    soff_sk = 0
    for ind_s in 1:(s-1)
        kappa = kappas_sk[ind_s]
        soff_sk += kappa * (kappa + 3) ÷ 2
    end
    # soff_sk = mapreduce(i -> kappas_sk[i] * (kappas_sk[i] + 3) ÷ 2, +, 1:(s-1); init=0)



    # 2. Calculate the offset for the index l-1.
    lm1 = l - 1
    if lm1 > 0
        loff_sk = lm1 * (lm1 + 3) ÷ 2
    else
        loff_sk = 0
    end

    ind = soff_sk + loff_sk + j
    # println("1-dimensional array index: $ind")

    return ind
end
