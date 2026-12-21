# Development tasks of SimEK, called by the Makefile:
#
#     julia --project=. scripts/dev.jl <task> [argument]
#
# Tasks: help, install, install-tools, examples, coverage [badge file], lint, format,
#        format-check, bump <patch|minor|major>, clean.
#
# The development tools (Aqua, Coverage, JuliaFormatter) are installed by `install` in the
# shared Julia environment `simek-dev`, which is added to the load path when a task needs
# them. They are therefore not dependencies of SimEK.

using Dates, Pkg

const ROOT = dirname(@__DIR__)
const DEV_ENV = "simek-dev"
const DEV_TOOLS = ["Aqua", "Coverage", "JuliaFormatter"]
const CODE_DIRS = ["src", "test", "scripts", "examples"]

const TASK = isempty(ARGS) ? "help" : ARGS[1]
const TASK_ARG = length(ARGS) >= 2 ? ARGS[2] : ""

# Packages are loaded at top level, so that they are visible to the functions called below.
if TASK in ("lint", "coverage", "format", "format-check")
    push!(LOAD_PATH, "@" * DEV_ENV)
    try
        TASK == "lint" && @eval using Aqua, SimEK
        TASK == "coverage" && @eval using Coverage
        TASK in ("format", "format-check") && @eval using JuliaFormatter
    catch err
        err isa ArgumentError || rethrow()
        println(stderr, "Development tools not found. Run `make install-dev` first.")
        exit(1)
    end
end

code_dirs() = [joinpath(ROOT, d) for d in CODE_DIRS if isdir(joinpath(ROOT, d))]

"Print the Makefile targets that carry a `## description` comment."
function help()
    println("SimEK Development Commands:\n")
    targets = Tuple{String,String}[]
    for line in eachline(joinpath(ROOT, "Makefile"))
        m = match(r"^([a-zA-Z_-]+):.*?## (.*)$", line)
        m === nothing || push!(targets, (m[1], m[2]))
    end
    for (target, description) in sort(targets)
        printstyled(rpad(target, 20); color=:cyan)
        println(" ", description)
    end
    return nothing
end

"Install the development tools in the shared environment `simek-dev`."
function install_tools()
    Pkg.activate(DEV_ENV; shared=true)
    Pkg.add(DEV_TOOLS)
    Pkg.instantiate()   # downloads packages recorded in the manifest but missing from the depot
    return nothing
end

"Install the development tools and instantiate the package, examples and docs environments."
function install()
    install_tools()
    for project in (ROOT, joinpath(ROOT, "examples"), joinpath(ROOT, "docs"))
        Pkg.activate(project)
        Pkg.instantiate()
        Pkg.precompile()
    end
    return nothing
end

"""
Run all examples (the scripts in the subfolders of examples/), each in its own Julia process
with the examples environment. The environment is resolved first, so that changes of the dependencies of
SimEK are taken into account.
"""
function examples()
    dir = joinpath(ROOT, "examples")
    Pkg.activate(dir)
    Pkg.resolve()
    Pkg.instantiate()
    scripts = sort([
        relpath(joinpath(root, f), dir) for (root, _, files) in walkdir(dir) for f in files if endswith(f, ".jl")
    ])
    failed = String[]
    for script in scripts
        printstyled("\n▶ ", script, "\n"; color=:cyan, bold=true)
        cmd = `$(Base.julia_cmd()) --project=$dir $(joinpath(dir, script))`
        success(pipeline(cmd; stdout=stdout, stderr=stderr)) || push!(failed, script)
    end
    isempty(failed) || (println(stderr, "\nFailed examples: ", join(failed, ", ")); exit(1))
    println("\nAll $(length(scripts)) examples completed; figures are in the output/ folders.")
    return nothing
end

"""
Run the tests with coverage tracking, print the coverage of src/ and write lcov.info. If the path
`badge` is given, the data of the coverage badge (shields.io endpoint) are written to this file.
"""
function coverage(badge::AbstractString)
    Pkg.test("SimEK"; coverage=true)
    files = Coverage.process_folder(joinpath(ROOT, "src"))
    println("\nLine coverage of src/:")
    for fc in sort(files; by=f -> f.filename)
        covered, total = Coverage.get_summary(fc)
        total == 0 && continue
        name = relpath(fc.filename, ROOT)
        println(
            "  ",
            rpad(name, 40),
            lpad(covered, 5),
            " / ",
            lpad(total, 5),
            "  (",
            round(100 * covered / total; digits=1),
            " %)",
        )
    end
    covered, total = Coverage.get_summary(files)
    println(
        "  ",
        rpad("Total", 40),
        lpad(covered, 5),
        " / ",
        lpad(total, 5),
        "  (",
        round(100 * covered / total; digits=1),
        " %)",
    )
    Coverage.LCOV.writefile(joinpath(ROOT, "lcov.info"), files)
    if !isempty(badge)
        percent = floor(Int, 100 * covered / total)
        color = if percent >= 90
            "brightgreen"
        elseif percent >= 75
            "yellow"
        else
            "red"
        end
        write(badge, """{"schemaVersion": 1, "label": "coverage", "message": "$percent%", "color": "$color"}\n""")
    end
    println("\nLCOV report written to lcov.info. Remove the coverage files with `make clean`.")
    return nothing
end

"Check the package quality with Aqua.jl (ambiguities, exports, dependencies, compat, piracy)."
function lint()
    Aqua.test_all(SimEK)
    return nothing
end

"Format the code, or only check the formatting if `check` is true."
function format_code(; check::Bool)
    formatted = JuliaFormatter.format(code_dirs(); overwrite=!check, verbose=check)
    if check && !formatted
        println(stderr, "Some files are not formatted. Run `make format`.")
        exit(1)
    end
    println(formatted ? "All files are formatted." : "Files have been formatted.")
    return nothing
end

"""
Increase the patch, minor or major version number in `Project.toml`, `CITATION.cff` (with the
current date as release date), the README and the installation page of the documentation.
"""
function bump(level::AbstractString)
    project = read(joinpath(ROOT, "Project.toml"), String)
    m = match(r"(?m)^version = \"([^\"]+)\"", project)
    m === nothing && error("No version entry found in Project.toml")
    v = VersionNumber(m[1])
    new = if level == "patch"
        VersionNumber(v.major, v.minor, v.patch + 1)
    elseif level == "minor"
        VersionNumber(v.major, v.minor + 1, 0)
    elseif level == "major"
        VersionNumber(v.major + 1, 0, 0)
    else
        error("Unknown version level \"$level\"; use patch, minor or major")
    end
    date = today()

    # File, message and replacements
    updates = [
        ("Project.toml", "version", [m.match => "version = \"$new\""]),
        (
            "CITATION.cff",
            "version, date-released: $date",
            ["\nversion: $v" => "\nversion: $new", r"(?m)^date-released: [\d-]+" => "date-released: $date"],
        ),
        ("README.md", "v$v → v$new", ["v$v" => "v$new"]),
        ("docs/src/guide/installation.md", "v$v → v$new", ["v$v" => "v$new"]),
    ]

    # All files are checked before the first one is written
    texts = map(updates) do (file, _, replacements)
        text = read(joinpath(ROOT, file), String)
        all(occursin(old, text) for (old, _) in replacements) ||
            error("Version $v or its release date not found in $file. No file was changed.")
        return replace(text, replacements...)
    end

    println("Version bumped: $v → $new")
    for ((file, message, replacements), text) in zip(updates, texts)
        write(joinpath(ROOT, file), text)
        n = count(last(first(replacements)), text)
        println("  ", rpad(file, 34), message, n > 1 ? " ($n places)" : "")
    end
    println("Still to be updated by hand: CHANGELOG.md")
    return nothing
end

"Remove coverage (*.cov, lcov.info) and allocation (*.mem) files."
function clean()
    removed = 0
    for dir in code_dirs(), (root, _, files) in walkdir(dir), f in files
        if endswith(f, ".cov") || endswith(f, ".mem")
            rm(joinpath(root, f))
            removed += 1
        end
    end
    lcov = joinpath(ROOT, "lcov.info")
    isfile(lcov) && (rm(lcov); removed += 1)
    println("Removed $removed file(s).")
    return nothing
end

if TASK == "help"
    help()
elseif TASK == "install"
    install()
elseif TASK == "install-tools"
    install_tools()
elseif TASK == "examples"
    examples()
elseif TASK == "coverage"
    coverage(TASK_ARG)
elseif TASK == "lint"
    lint()
elseif TASK == "format"
    format_code(; check=false)
elseif TASK == "format-check"
    format_code(; check=true)
elseif TASK == "bump"
    bump(TASK_ARG)
elseif TASK == "clean"
    clean()
else
    println(stderr, "Unknown task \"$TASK\". Run `make help`.")
    exit(1)
end
