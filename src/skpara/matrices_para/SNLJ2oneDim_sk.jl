"""
Description: Calculate the 1-dimensional SK array index SK plasma in x-, 
y-direction corresponding to the given parameters (kappas_sk,s,ind_n,l,j)
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2026-01-06
Changelog:
2026-02-12: Optimized SNLJ2oneDim_sk. 
"""

function SNLJ2oneDim_sk(
    kappas_sk::AbstractVector{Int},
    s::Int, ind_n::Int, 
    l::Int, j::Int)
    
    # Validate input parameters
    if (ind_n < 1 || ind_n > 2)
        error("ind_n out of range")
    elseif (l < 1 || l > kappas_sk[s])
        error("l out of range")
    elseif (j < 1 || j > l)
        error("j out of range")
    end

    
    # 1. Count the elements at the species s-1.
    soff_sk = 0
    for ind_s in 1:(s-1)
        kappa = kappas_sk[ind_s]
        soff_sk += kappa * (kappa + 1)
    end
    # soff_sk = mapreduce(i -> kappas_sk[i] * (kappas_sk[i] + 1), +, 1:(s-1); init=0)



    # 2. Count the elements at the index n-1.
    if ind_n>1
        kappa_curr = kappas_sk[s]
        noff_sk = kappa_curr * (kappa_curr + 1) ÷ 2
    else 
        noff_sk = 0
    end


    # 3. Calculate the offset for the index l-1.
    if l>1
         kappa_curr = kappas_sk[s]
         loff_sk = (l - 1) * l ÷ 2
    else
        loff_sk = 0
    end

    ind = soff_sk + noff_sk + loff_sk + j

    # println("1-dimensional array index: $ind")
    return ind
end
