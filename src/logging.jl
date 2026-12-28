# Configure simulation logging. Log messages are displayed in the terminal and can
# optionally be written to a log file. They use Julia's standard logging system
# (`@debug`, `@info`, `@warn`). The progress line (`Progress`) is displayed only
# in the terminal.

# SimEK version and release date, read from `CITATION.cff`
const CITATION_FILE = joinpath(dirname(@__DIR__), "CITATION.cff")
include_dependency(CITATION_FILE)
const RELEASE_DATE = String(match(r"date-released: ([\d-]+)", read(CITATION_FILE, String))[1])

const LOG_LEVELS = (debug=Logging.Debug, info=Logging.Info, warn=Logging.Warn, error=Logging.Error)

# Settings of the messages, changed by `set_logging`
mutable struct LogSettings
    level::Logging.LogLevel
    progress::Bool
    file::Union{String,Nothing}
end

const LOG = LogSettings(Logging.Info, true, nothing)

"""
    set_logging(; level=:info, progress=true, file=nothing)

Specifies which messages are displayed by [`solve_flow!`](@ref), [`run!`](@ref) and 
[`steady_state!`](@ref), and whether they are also written to a log file. The settings apply to all
simulations and remain in effect until `set_logging()` is called again or Julia is
restarted. Each call sets the complete configuration: unspecified keywords take their default\
values. Thus, calling `set_logging()` without arguments restores the default settings.

- `level`: lowest level of the messages shown on the terminal. The levels are, in increasing
  order, `:debug` (details of the numerical solution, such as the number of time steps),
  `:info` (main steps of the simulation), `:warn` (warnings) and `:error` (errors).
- `progress`: whether the simulated percentage and the elapsed time are shown on the terminal
  during a simulation. They are updated every 0.5 s by default; the interval can be changed with,
  e.g., `SimEK.PROGRESS_INTERVAL[] = 5.0`.
- `file`: path of the log file, or `nothing`.

# Example
```julia
set_logging(; file="simulation.log")            # default messages, also written to a file
set_logging(; level=:warn, progress=false)      # only warnings, without a log file
```
"""
function set_logging(; level::Symbol=:info, progress::Bool=true, file::Union{AbstractString,Nothing}=nothing)
    haskey(LOG_LEVELS, level) ||
        throw(ArgumentError("Unknown level :$level; the levels are $(join(repr.(keys(LOG_LEVELS)), ", "))"))
    path = file === nothing ? nothing : abspath(file)
    path === nothing || open(path, "a") do io
        position(io) > 0 && println(io)      # empty line after the previous messages
        return println(io, "SimEK v$(pkgversion(@__MODULE__)) (released $RELEASE_DATE)")
    end
    LOG.level, LOG.progress, LOG.file = LOG_LEVELS[level], progress, path
    return nothing
end

# Run the simulation function `f` using the logging settings configured by `set_logging`.
# The summary of `model`, if provided, and any error that terminates the simulation are
# also written to the log file.
function with_messages(f, model=nothing)
    try
        LOG.file === nothing && return with_logger(f, own_debug(terminal_logger()))
        return open(LOG.file, "a") do io
            file = MinLevelLogger(FormatLogger(write_record, io), min(LOG.level, Logging.Info))
            model === nothing || with_logger(() -> @info(sprint(show, MIME("text/plain"), model)), file)
            try
                return with_logger(f, own_debug(TeeLogger(terminal_logger(), file)))
            catch err
                with_logger(() -> @error(sprint(showerror, err)), file)
                rethrow()
            end
        end
    finally
        clear_progress()
    end
end

# Terminal logger: Julia's current logger, filtered by the selected log level. The
# progress line is cleared before each log message is displayed.
function terminal_logger()
    logger = current_logger()
    # The logger of Julia does not show debug messages by default
    LOG.level < Logging.Info && (logger = LevelOverrideLogger(LOG.level, logger))
    remove_line(record) = (clear_progress(); record)
    return MinLevelLogger(TransformerLogger(remove_line, logger), LOG.level)
end

# Exclude the debug messages of other packages
function own_debug(logger)
    return EarlyFilteredLogger(logger) do record
        return record.level >= Logging.Info || Base.moduleroot(record._module) === @__MODULE__
    end
end

# Write a record to the log file: time, level and message
function write_record(io::IO, record)
    start = string(Libc.strftime("%Y-%m-%d %H:%M:%S", time()), "  ", rpad(record.level, 7))
    lines = [split(string(record.message), '\n'); ["$key = $value" for (key, value) in record.kwargs]]
    println(io, start, join(lines, "\n" * " "^length(start)))
    return nothing
end

"""
    PROGRESS_INTERVAL

This setting defines the minimum wall-clock time (s) between two successive updates of the
progress line, which is shown during a simulation unless it is disabled by
[`set_logging`](@ref). Its default value is 0.5 s, and it can be changed by assignment, for
example `SimEK.PROGRESS_INTERVAL[] = 5.0`.
"""
const PROGRESS_INTERVAL = Ref(0.5)

# Progress of a simulation, shown at intervals of at least `interval` seconds
mutable struct Progress
    t0::Float64
    t1::Float64
    start::Float64
    last::Float64
    interval::Float64
    io::IO
end

Progress(t0, t1; io::IO=stderr, interval::Real=PROGRESS_INTERVAL[]) = Progress(t0, t1, time(), 0.0, interval, io)

const PROGRESS_WIDTH = 72

# Stream on which the progress line is currently shown, or `nothing`
const PROGRESS_LINE = Ref{Union{IO,Nothing}}(nothing)

# Progress of the time integration
function show_progress!(p::Progress, t)
    elapsed = time() - p.start
    elapsed - p.last >= p.interval || return nothing
    percent = 100 * (t - p.t0) / (p.t1 - p.t0)
    show_line(p.io, @sprintf("  Simulated %3.0f %% (t = %.4g s of %.4g s), %.1f s elapsed", percent, t, p.t1, elapsed))
    p.last = elapsed
    return nothing
end

# Progress of the steady-state simulation (see `solve_steady`): shows the parameter λ (0 to
# 1) as a percentage, the numbers of continuation steps, and Newton iterations
function show_continuation!(p::Progress, λ, steps, iterations)
    elapsed = time() - p.start
    elapsed - p.last >= p.interval || return nothing
    message = @sprintf(
        "  Steady state %3.0f %% (%d steps, %d Newton iterations), %.1f s elapsed", 100λ, steps, iterations, elapsed
    )
    show_line(p.io, message)
    p.last = elapsed
    return nothing
end

# Show the progress line, which replaces the previous one
function show_line(io::IO, message)
    print(io, "\r", rpad(message, PROGRESS_WIDTH))
    flush(io)
    PROGRESS_LINE[] = io
    return nothing
end

# Remove the progress line, if it is shown
function clear_progress()
    io = PROGRESS_LINE[]
    io === nothing || print(io, "\r", " "^PROGRESS_WIDTH, "\r")
    PROGRESS_LINE[] = nothing
    return nothing
end
