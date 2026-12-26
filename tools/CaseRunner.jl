# tools/CaseRunner.jl
module CaseRunner

using Revise

export run_case


"""
    run_case(name, path; main_file="main_bosk.jl", plot_file="plot_bosk.jl",
             run_main=true, run_plot=true)

Run the calculation and plotting scripts in `path`.

- `name`: Name used for the case module.
- `path`: Directory containing the scripts; relative paths are resolved from the current working directory.
- `main_file`: Calculation script filename.
- `plot_file`: Plotting script filename.
- `run_main`: Set to `false` to skip the calculation script.
- `run_plot`: Set to `false` to skip the plotting script.

Examples:
```julia
run_case("Case01", "path/to/case")                    # Run both scripts
run_case("Case01", "path/to/case"; run_main=false)    # Run only the plot script
run_case("Case01", "path/to/case"; run_plot=false)    # Run only the calculation script
```
"""
function run_case(name::String, path::String;
    main_file::String="main_bosk.jl",
    plot_file::String="plot_bosk.jl",
    run_main::Bool=true,
    run_plot::Bool=true
)

    # Create the case module name.
    mod_name = Symbol("Module_", name)

    # Define the module in Main.
    @eval module $mod_name
        using Revise

        # Set paths and run options for this case.
        target_path = abspath($path)
        main_script = joinpath(target_path, $main_file)
        plot_script = joinpath(target_path, $plot_file)

        do_main = $run_main
        do_plot = $run_plot

        println(">>> STARTING CASE: ", $name)

        cd(target_path) do
            # Run the calculation script.
            if do_main
                if isfile(main_script)
                    @info "Running $main_script ..."
                    includet(main_script)
                else
                    @error "Main script not found: $main_script"
                end
            else
                @info "Skipping main script as requested."
            end

            # Run the plotting script.
            if do_plot
                if isfile(plot_script)
                    @info "Running $plot_script ..."
                    includet(plot_script)
                else
                    @error "Plot script not found: $plot_script"
                end
            else
                @info "Skipping plot script as requested."
            end
        end

        println(">>> FINISHED CASE: ", $name, "\n")
    end

    # Prevent Jupyter from displaying the module.
    return nothing
end

end # module CaseRunner