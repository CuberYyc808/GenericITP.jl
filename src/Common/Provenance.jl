# Which code produced a result: package versions, source paths and git commits of the development checkouts.

function _git_info(dir)
    try
        # a source tree without its own .git (e.g. a git-archive snapshot) must not report the enclosing repository's commit
        top = readchomp(pipeline(`git -C $dir rev-parse --show-toplevel`; stderr=devnull))
        if realpath(top) != realpath(dir)
            pf = joinpath(dir, "PROVENANCE.txt")      # snapshots made by `git archive` carry their commit here
            return Dict{String,Any}("commit" => isfile(pf) ? "snapshot: " * readline(pf) : "unknown (not a git checkout: $dir)")
        end
        c = readchomp(pipeline(`git -C $dir rev-parse HEAD`; stderr=devnull))
        dirty = !isempty(readchomp(`git -C $dir status --porcelain --untracked-files=no`))
        b = readchomp(`git -C $dir rev-parse --abbrev-ref HEAD`)
        Dict{String,Any}("commit" => c, "branch" => b, "dirty" => dirty)
    catch
        pf = joinpath(dir, "PROVENANCE.txt")
        isfile(pf) ? Dict{String,Any}("commit" => "snapshot: " * readline(pf)) : Dict{String,Any}()
    end
end

function provenance()
    d = Dict{String,Any}("julia" => string(VERSION), "threads" => Threads.nthreads())
    for (name, mod) in (("GenericITP", @__MODULE__), ("GeneralizedSasakiNakamura", GSN), ("SpinWeightedSpheroidalHarmonics", SWSH), ("KerrGeodesics", KG))
        # GenericITP itself by its source location: pathof and pkgversion are nothing when it is loaded with
        # include("src/GenericITP.jl"); using .GenericITP
        own = mod === @__MODULE__; p = own ? nothing : pathof(mod)
        root = own ? normpath(joinpath(@__DIR__, "..", "..")) : p === nothing ? "" : dirname(dirname(p))
        v = pkgversion(mod)
        v === nothing && own && (v = get(TOML.parsefile(joinpath(root, "Project.toml")), "version", nothing))
        info = Dict{String,Any}("path" => root, "version" => string(v))
        merge!(info, _git_info(root))
        d[name] = info
    end
    d
end
