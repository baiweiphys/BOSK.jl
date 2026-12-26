"""
Description: Calculate the 1-dimensional subtracted-Maxwellian array 
index corresponding to the given parameters (J, s, j).
Author: Bai Wei (baiweiphys@gmail.com)
Created: 2026-01-06
Changelog:
2026-02-12: Optimized SJ2oneDim_sm. 
"""

function SJ2oneDim_sm(
    J::Int, s::Int, j::Int)

    # Check input parameters
    if (j < 1 || j > J)
        error("j out of range")
    end

    # Count the elements at the species s-1.
    soff_sm = (s - 1) * J

    ind = soff_sm + j
    # println("1-dimensional array index: $ind")

    return ind
end