"""
read_bosk(path::AbstractString; delim=' ') -> (df, par_data)

Read a bosk.in file and return a DataFrame and its column-ordered matrix.
The file is expected to have a header row with column names.

Usage:
    include(joinpath(PROJECT_ROOT, "tools", "read_bosk.jl"))
    df, par_data = read_bosk("./bosk.in")
    df.Tsz
    df.kappas
"""

using CSV
using DataFrames

function read_bosk(path::AbstractString; delim::Char=' ')
    df = CSV.read(path, DataFrame;
        delim=delim,
        header=true,
        ignorerepeated=true,
        types=Float64)
    par_data = Matrix(df)  # preserves column order
    return df, par_data
end
