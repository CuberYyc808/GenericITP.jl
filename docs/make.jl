pushfirst!(LOAD_PATH, joinpath(@__DIR__, ".."))

using Documenter, GenericITP

makedocs(
    sitename = "GenericITP.jl",
    modules = [GenericITP],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        edit_link = nothing,
    ),
    pages = [
        "Home" => "index.md",
        "Trajectories" => "trajectory.md",
        "Waveforms" => "waveform.md",
        "Accuracy and run time" => "performance.md",
        "Conventions" => "conventions.md",
        "API Reference" => "api.md",
    ],
    checkdocs = :none,
    warnonly = [:missing_docs, :docs_block, :cross_references],
)

deploydocs(
    repo = "github.com/CuberYyc808/GenericITP.jl.git",
    devbranch = "main",
)
