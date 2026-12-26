using Plots
using Plots.Measures

"""
    font_kw(fontfamily, size)
Helper function to create a font object. 
"""
font_kw(fontfamily, size) = isnothing(fontfamily) ? font(size) : font(fontfamily, size)

"""
    apply_publication_theme!(...)
Sets global plotting defaults. 
Note: size is in PIXELS. (600, 400) is a good standard for notebooks.
"""
function apply_publication_theme!(;
    fontfamily=nothing,
    guidefontsize=20,
    tickfontsize=12,
    legendfontsize=14,
    titlefontsize=14,
    linewidth=1.5,
    margin_mm=2,
    size=(600, 400),       # Updated default to be visible
    dpi=100                # Standard screen DPI
)
    gr()

    # Key Fix: You must pass 'size' into the default() function
    default(
        # Canvas & Resolution
        size=size,
        dpi=dpi,

        # Font settings
        guidefont=font_kw(fontfamily, guidefontsize),
        tickfont=font_kw(fontfamily, tickfontsize),
        legendfont=font_kw(fontfamily, legendfontsize),
        titlefont=font_kw(fontfamily, titlefontsize),

        # Line and Marker settings
        linewidth=linewidth,
        markerstrokewidth=0.5,

        # Frame and Grid
        framestyle=:box,
        grid=true,
        gridalpha=0.15,

        # Margin control
        margin=margin_mm * mm,
        left_margin=(margin_mm + 2) * mm,
        bottom_margin=(margin_mm + 0.1) * mm,
        right_margin=(margin_mm + 2) * mm,
        top_margin=(margin_mm + 2) * mm
    )
end

# --- How to use ---

# 1. For Jupyter display (standard size)
apply_publication_theme!(size=(600, 400))

# 2. For Exporting to a paper (High resolution)
# If a journal wants a 3.5 inch wide figure, and you use 300 DPI:
# 3.5 * 300 = 1050 pixels.
# apply_publication_theme!(size=(1050, 700), dpi=300)

plot(rand(10), title="Now the size is correct")