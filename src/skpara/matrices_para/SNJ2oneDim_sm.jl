"""
Description: Calculate the 1-dimensional subtracted-Maxwellian array 
index corresponding to the given parameters (J, s, ind_n, j).
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2026-01-06
Changelog:
2026-02-11: Optimized SNJ2oneDim_sm. 
"""

function SNJ2oneDim_sm(
    J::Int, s::Int, 
    ind_n::Int, j::Int)

    # Check input parameters
    if (ind_n < 1 || ind_n > 2)
        error("ind_n out of range")
    elseif (j < 1 || j > J)
        error("j out of range")
    end


    # 1. Count the elements at the species s-1.
    soff_sm = (s - 1)* 2 * J

    # 2. Calculate the elements at the ind_n-1
    noff_sm = (ind_n - 1) * J

    ind = soff_sm + noff_sm + j
    # println("1-dimensional array index: $ind")

    return ind
end