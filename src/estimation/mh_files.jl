# The files of the MCMC of the estimation command, for the `load_mh_file` and `mh_recover` options.
#
# MATLAB Dynare 7.2 (Dynare Team, GPL-3+) writes the draws of each chain to
# <model>/metropolis/<model>_mh<f>_blck<b>.mat (at most MaxNumberOfBytes per file: in practice one
# file per chain, written when the chain ends) and the state of the run to
# <model>_mh_history_<k>.mat (matlab/estimation/posterior_sampler_initialization.m,
# posterior_sampler_core.m, write_mh_history_file.m, load_last_mh_history_file.m). Dynare.jl keeps
# its own files in the same folder: <model>_mh_history.jls (an MHRecord) and <model>_mh_blck<b>.jls
# (an MHChainFile), written at the start of the run, every MH_CHECKPOINT draws of each chain and at
# its end. Each chain file holds the random stream of the chain after its last draw, so that a
# chain continued with load_mh_file or mh_recover draws what an uninterrupted run would have.
# load_mh_file also reads MATLAB's files (MAT.jl).

"""
    MH_CHECKPOINT

Draws of a chain between two saves of its file (MATLAB saves a chain's draws every
`ceil(MaxNumberOfBytes/(npar+2)/8)` draws, about a million, so in practice at its end; Dynare.jl
saves more often, so that `mh_recover` has something to recover).
"""
const MH_CHECKPOINT = 1000

"""
    MHStorage(dir, fname)

Where the MCMC files are: the folder `dir` (`<model>/metropolis`) and the model name `fname`.
"""
struct MHStorage
    dir::String
    fname::String
end
MHStorage(context::Context) = MHStorage(joinpath(context.modfileinfo.modfilepath, "metropolis"),
                                        basename(context.modfileinfo.modfilepath))
mh_history_file(s::MHStorage) = joinpath(s.dir, "$(s.fname)_mh_history.jls")
mh_chain_file(s::MHStorage, b) = joinpath(s.dir, "$(s.fname)_mh_blck$(b).jls")

"""
    MHRecord

Dynare.jl's record of an MCMC run (MATLAB: `record` of the mh_history file), in MATLAB's order of
the parameters: draws per chain of each session (`sessions`; MATLAB: `record.MhDraws(:,1)`), the
upper Cholesky factor of the proposal covariance before scaling and the scale (MATLAB:
`record.ProposalCovariance`, `record.ProposalScaleVec`), the point each chain started the last
session from and its random stream then (MATLAB: `InitialParameters`, `InitialSeeds`), the accepted
proposals of each chain in the last completed session, and whether the last session ended
(MATLAB: `MCMCConcludedSuccessfully`).
"""
mutable struct MHRecord
    npar::Int
    nblck::Int
    sessions::Vector{Int}
    proposal_chol::Matrix{Float64}
    jscale::Float64
    initial::Matrix{Float64}
    initial_logpost::Vector{Float64}
    start_rngs::Vector{Any}
    accepted::Vector{Int}
    completed::Bool
end

"""
    MHChainFile

The saved draws of one chain (all sessions, MATLAB's order of the parameters), the accepted
proposals of the current session up to the last saved draw, and the chain's random stream after
it.
"""
struct MHChainFile
    draws::Matrix{Float64}
    logpost::Vector{Float64}
    accepted::Int
    rng::Any
end

"""
    MHState

Where the chains of a session start or continue from: the draws already made (per chain, MATLAB's
order), the point and log posterior to continue from, each chain's random stream (`nothing`: a new
one, seeded as in a new run), the accepted proposals and the draws left in the current session,
its length, and the record to update.
"""
struct MHState
    draws::Vector{Matrix{Float64}}
    logpost::Vector{Vector{Float64}}
    x::Matrix{Float64}
    lp::Vector{Float64}
    rngs::Vector{Any}
    accepted::Vector{Int}
    remaining::Vector{Int}
    session_replic::Int
    record::MHRecord
end

mh_copy_rng(r::MHDefaultRandom) = MHDefaultRandom(copy(r.rng))   # copy(TaskLocalRNG) is a Xoshiro
mh_copy_rng(r::MHRandomSource) = deepcopy(r)

# written to a temporary file first, so that an interrupted write leaves the previous file
function mh_save(path::AbstractString, x)
    mkpath(dirname(path))
    tmp = path * ".tmp"
    serialize(tmp, x)
    mv(tmp, path; force = true)
    return nothing
end

"""
    mh_new_files!(storage, record)

Starts the files of a new run (MATLAB: posterior_sampler_initialization.m erases the old mh files
and writes a new history file).
"""
function mh_new_files!(storage::MHStorage, record::MHRecord)
    mkpath(storage.dir)
    for f in readdir(storage.dir)
        if startswith(f, "$(storage.fname)_mh_blck") && (endswith(f, ".jls") || endswith(f, ".jls.tmp"))
            rm(joinpath(storage.dir, f))
        end
    end
    mh_save(mh_history_file(storage), record)
    return nothing
end

# MATLAB's history and draw files of the model (load_last_mh_history_file.m)
function matlab_mh_history_file(storage::MHStorage)
    isdir(storage.dir) || return nothing
    re = Regex("^" * storage.fname * raw"_mh_history_(\d+)\.mat$")
    ks = Int[]
    for f in readdir(storage.dir)
        m = match(re, f)
        m === nothing || push!(ks, parse(Int, m.captures[1]))
    end
    isempty(ks) && return nothing
    return joinpath(storage.dir, "$(storage.fname)_mh_history_$(maximum(ks)).mat")
end

matlab_number(x) = x isa AbstractArray ? only(x) : x
matlab_matrix(x) = x isa AbstractArray ? Matrix{Float64}(reshape(x, size(x, 1), :)) : fill(Float64(x), 1, 1)

"""
    read_matlab_mh_files(storage, npar) -> (record, draws, logpost)

MATLAB Dynare 7.2's MCMC files of the model: the last history file (`record`) and the draws of each
chain, files `<model>_mh1_blck<b>.mat`, `<model>_mh2_blck<b>.mat`, ... one after the other.
"""
function read_matlab_mh_files(storage::MHStorage, npar::Int)
    path = matlab_mh_history_file(storage)
    path === nothing && error("estimation: load_mh_file: no MCMC files in $(storage.dir)")
    rec = MAT.matread(path)["record"]
    nblck = Int(matlab_number(rec["Nblck"]))
    mhdraws = matlab_matrix(rec["MhDraws"])
    nfiles = Int(sum(mhdraws[:, 2]))
    draws = Matrix{Float64}[]
    logpost = Vector{Float64}[]
    for b in 1:nblck
        x = zeros(0, npar)
        lp = Float64[]
        for f in 1:nfiles
            file = joinpath(storage.dir, "$(storage.fname)_mh$(f)_blck$(b).mat")
            isfile(file) || error("estimation: load_mh_file: $file is missing")
            v = MAT.matread(file)
            x2 = matlab_matrix(v["x2"])
            size(x2, 2) == npar ||
                error("estimation: load_mh_file: the MCMC files of $(storage.dir) have $(size(x2, 2)) parameters, the model estimates $npar")
            x = vcat(x, x2)
            append!(lp, vec(matlab_matrix(v["logpo2"])))
        end
        push!(draws, x)
        push!(logpost, lp)
    end
    return rec, draws, logpost
end

"""
    mh_load_state(storage, npar, replic, nblck; recover = false, display = true) -> MHState

The state the chains continue from, as matlab/estimation/posterior_sampler_initialization.m sets
it (Dynare 7.2):
- `load_mh_file` (`recover = false`): from the last draw of each chain of the previous run, with
  the proposal of that run (its Cholesky factor and scale: `set_proposal_density_to_previous_value`)
  and `replic` new draws per chain (a new session); the number of chains is the previous run's
  (MATLAB prints a message when the options ask for another number). The previous run must have
  ended (MATLAB's error otherwise). Dynare.jl's own files continue each chain's random stream, so
  that a run of `n` draws continued with `m` gives the draws of a run of `n + m`; MATLAB's files
  (read when Dynare.jl has none) give the draws but not the random streams, and each chain then
  gets a new stream.
- `mh_recover`: the run that did not end (Dynare.jl's files only): the chains that ended are kept,
  the others continue from their last saved draw with their saved random stream, so that the
  recovered run gives the draws of an uninterrupted one. `replic` is replaced by the run's (MATLAB's
  message).
"""
function mh_load_state(storage::MHStorage, npar::Int, replic::Int, nblck::Int; recover::Bool = false,
                       display::Bool = true)
    native = isfile(mh_history_file(storage))
    if !native
        recover && error("estimation: mh_recover: no MCMC files of Dynare.jl in $(storage.dir) (recovering a run of MATLAB Dynare is not supported yet)")
        return mh_load_matlab_state(storage, npar, replic, nblck; display = display)
    end
    record = deserialize(mh_history_file(storage))::MHRecord
    record.npar == npar ||
        error("estimation: the MCMC files of $(storage.dir) have $(record.npar) parameters, the model estimates $npar")
    if record.nblck != nblck && display
        println("The specified number of blocks doesn't match with the previous number of blocks!")
        println("You declared $nblck blocks, but the previous number of blocks was $(record.nblck).")
        println("I will run the Metropolis-Hastings with $(record.nblck) blocks.")
    end
    nb = record.nblck
    files = [isfile(mh_chain_file(storage, b)) ? deserialize(mh_chain_file(storage, b))::MHChainFile : nothing for b in 1:nb]
    if !recover
        record.completed ||
            error("estimation: You are trying to load an MCMC that did not finish successfully. Please use mh_recover.")
        any(f -> f === nothing, files) && error("estimation: load_mh_file: a chain file of $(storage.dir) is missing")
        draws = [f.draws for f in files]
        logpost = [f.logpost for f in files]
        x = reduce(vcat, [transpose(f.draws[end, :]) for f in files])
        lp = [f.logpost[end] for f in files]
        if replic > 0
            push!(record.sessions, replic)
            record.initial = copy(x)
            record.initial_logpost = copy(lp)
            record.start_rngs = Any[mh_copy_rng(f.rng) for f in files]
            record.completed = false
            return MHState(draws, logpost, x, lp, Any[f.rng for f in files], zeros(Int, nb), fill(replic, nb),
                           replic, record)
        end
        return MHState(draws, logpost, x, lp, Any[f.rng for f in files], copy(record.accepted), zeros(Int, nb),
                       record.sessions[end], record)
    end
    # mh_recover
    if record.completed
        println("It appears that you don't need to use the mh_recover option!")
        println("You have to edit the mod file and remove the mh_recover option in the estimation command.")
        error("estimation: mh_recover option not required!")
    end
    session = record.sessions[end]
    if replic != session && display
        println("You cannot specify a different mh_replic than in the chain you are trying to recover")
        println("I am resetting mh_replic to $session")
    end
    previous = sum(record.sessions) - session
    draws = Matrix{Float64}[]
    logpost = Vector{Float64}[]
    x = similar(record.initial)
    lp = similar(record.initial_logpost)
    rngs = Any[]
    accepted = zeros(Int, nb)
    remaining = zeros(Int, nb)
    for b in 1:nb
        f = files[b]
        k = f === nothing ? 0 : size(f.draws, 1)
        k >= previous || error("estimation: mh_recover: the file of chain $b has $k draws, the sessions before the last one $previous")
        if k > previous
            # draws of the current session were saved: continue from the last one
            display && println(k == previous + session ? "Chain $b is complete!" : "Chain $b is not complete!")
            push!(draws, f.draws)
            push!(logpost, f.logpost)
            x[b, :] = f.draws[end, :]
            lp[b] = f.logpost[end]
            push!(rngs, f.rng)
            accepted[b] = f.accepted
            remaining[b] = previous + session - k
        else
            display && println("Chain $b is not complete!")
            push!(draws, f === nothing ? zeros(0, npar) : f.draws)
            push!(logpost, f === nothing ? Float64[] : f.logpost)
            x[b, :] = record.initial[b, :]
            lp[b] = record.initial_logpost[b]
            push!(rngs, mh_copy_rng(record.start_rngs[b]))
            remaining[b] = session
        end
    end
    return MHState(draws, logpost, x, lp, rngs, accepted, remaining, session, record)
end

function mh_load_matlab_state(storage::MHStorage, npar::Int, replic::Int, nblck::Int; display::Bool = true)
    rec, draws, logpost = read_matlab_mh_files(storage, npar)
    nb = length(draws)
    if nb != nblck && display
        println("The specified number of blocks doesn't match with the previous number of blocks!")
        println("You declared $nblck blocks, but the previous number of blocks was $nb.")
        println("I will run the Metropolis-Hastings with $nb blocks.")
    end
    concluded = matlab_number(get(rec, "MCMCConcludedSuccessfully", NaN))
    (!isnan(concluded) && concluded == 0) &&
        error("estimation: You are trying to load an MCMC that did not finish successfully. Please use mh_recover.")
    mhdraws = matlab_matrix(rec["MhDraws"])
    sessions = Int.(mhdraws[:, 1])
    all(size(d, 1) == sum(sessions) for d in draws) ||
        error("estimation: load_mh_file: the MATLAB files of $(storage.dir) don't hold the $(sum(sessions)) draws per chain of their record")
    d = matlab_matrix(rec["ProposalCovariance"])
    jscales = vec(matlab_matrix(rec["ProposalScaleVec"]))
    all(==(jscales[1]), jscales) ||
        error("estimation: load_mh_file: a proposal scale that differs across parameters (MATLAB's ProposalScaleVec) is not supported yet")
    x = matlab_matrix(rec["LastParameters"])
    lp = vec(matlab_matrix(rec["LastLogPost"]))
    accepted = round.(Int, vec(matlab_matrix(rec["AcceptanceRatio"])) .* sessions[end])
    display && println("Loading the MCMC draws of MATLAB Dynare ($(sum(sessions)) draws per chain); " *
                       "the chains continue with new random streams")
    record = MHRecord(npar, nb, sessions, d, jscales[1], copy(x), copy(lp), Any[nothing for _ in 1:nb], accepted, true)
    if replic > 0
        push!(record.sessions, replic)
        record.completed = false
        return MHState(draws, logpost, x, lp, Any[nothing for _ in 1:nb], zeros(Int, nb), fill(replic, nb), replic, record)
    end
    return MHState(draws, logpost, x, lp, Any[nothing for _ in 1:nb], accepted, zeros(Int, nb), sessions[end], record)
end
