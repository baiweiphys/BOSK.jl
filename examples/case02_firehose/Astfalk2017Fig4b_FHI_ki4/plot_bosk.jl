"""
Description: # Plots for 3D plasma dispersion relation: frequency and growth rate contour plots
Author: Bai Wei (baiweiphys@gmail.com, baiwei12@mail.ustc.edu.cn)
Created: 2026-02-22
Changelog:
2026-02-22: 
"""


using JLD2  # for .jld2 files
using LaTeXStrings
using Plots
using Measures

const PROJECT_ROOT = abspath(joinpath(@__DIR__, "..", "..", ".."))
include(joinpath(PROJECT_ROOT, "tools", "create_data_folder.jl"))
include(joinpath(PROJECT_ROOT, "tools", "export_plots.jl"))
include(joinpath(PROJECT_ROOT, "tools", "publication_plots.jl"))

# Define the path to the generated data file
# dat_file = "output/bopbk_data.jld2"

# Load the entire dataset into a Dictionary
# res = load(dat_file)

# Extract specific variables from the Dictionary
# theta_deg = res["theta_deg"]
# kk = res["kk"]
# ww = res["ww"]
# wcs = res["wcs"]
# kk0 = res["kk0"]


@load "output/bosk_data.jld2" theta_deg kk0 ww wcs
apply_publication_theme!()

# -------------------------------
# Prepare data for contour plots
norm_val = abs(wcs[2])
wr = real(ww / norm_val)
wi = imag(ww / norm_val)

# Create and display the plot directly
firstNo = 1
lastNo = size(wr, 2)
rootsNo = firstNo:lastNo
plt = plot(
    # First subplot: Real frequency (ω_r/ω_{ci})
    scatter(kk0, wr[:, rootsNo],
        color=:black, markersize=2,
        xlabel=L"k d_{i}", ylabel=L"\omega_r/\omega_{ci}",
        # xlims=(0, 0.37), 
        ylims=(-10, 10),
        grid=true, legend=false),

    # Second subplot: Growth rate (γ/ω_ci)
    plot(kk0, wi[:, rootsNo],
        lc=:blue,
        lw=1.5,
        ls=:solid,
        marker=:circle,
        markersize=4,
        xlabel=L"k d_{i}", ylabel=L"\gamma/\omega_{ci}",
        # xlims=(0, 0.37), 
        ylims=(-1.0e-3, 1.4e-3),
        grid=true, legend=false),
    #
    layout=(2, 1),     # 2 rows, 1 column layout
    size=(600, 800)
)

# Display the plot
display(plt)

# Save in multiple formats for different requirements
prefix::String = "dispersion_relation"
plot_dir = create_data_folder(pwd(), "fig")
export_plots(plt, prefix; dir=plot_dir, formats=[".pdf"], dpi=600)
# export_plots(plt, prefix, dir=plot_dir, formats=[".pdf", ".png", ".svg"], dpi=300)
