module RandomWalk

import ..VecI64, ..VecF64, ..OVecF64, ..MatI64, ..MatF64, ..AMatI64, ..AMatF64
import Random: TaskLocalRNG, seed!
import Statistics: mean, stdm

"""
A cell-centred `N[1] × N[2] × ⋯ × N[d]` lattice on the `d` dimensional
rectangle `(0, L[1]) × (0, L[2]) × ⋯ × (0, L[d])`.  The column vectors
`point[:,k]` and `idx[:,k]` give respectively the coordinates and Cartesian 
indices of the `k`th lattice point.  The column vector `neighbour[:,k]`
lists the nearest-neighbours of the `k`th point, with suitable modifications
to enforce zero-flux boundary conditions in the random walk.
"""
struct Lattice
    N::VecI64
    L::VecF64
    point::MatF64
    idx::MatI64
    neighbour::MatI64
end

function Lattice(N::VecI64, L::VecF64)
    dim = length(N)
    h = L ./ N
    cartesian = CartesianIndices(Tuple(N))
    linear = LinearIndices(Tuple(N))
    npoints = length(cartesian)
    point = MatF64(undef, dim, npoints)
    idx = MatI64(undef, dim, npoints)
    for (k, a) in enumerate(cartesian), i in 1:dim
        idx[i,k] = a[i]
    end
    up = VecI64(undef, dim)
    down = VecI64(undef, dim)
    neighbour = MatI64(undef, 2dim, npoints)
    for k = 1:npoints, i = 1:dim
        if idx[i,k] < N[i]
            @. up = idx[:,k]
            up[i] += 1
            neighbour[2i-1,k] = linear[Tuple(up)...]
        else
            neighbour[2i-1,k] = k
        end
        if idx[i,k] > 1
            @. down = idx[:,k]
            down[i] -= 1
            neighbour[2i,k] = linear[Tuple(down)...]
        else
            neighbour[2i,k] = k
        end
        point[i,k] = (idx[i,k] - 0.5) * h[i]
    end
    return Lattice(N, L, point, idx, neighbour)
end

"""
    waiting_time(rng, α, b)

Returns a sample from the Mittag-Leffler waiting time distribution using
the random number generator `rng`.
"""
function waiting_time(rng::TaskLocalRNG, α::Float64, b::Float64)
    U = 1.0 - rand()
    V = 1.0 - rand()
    S = max(0.0, sinpi(α) / tanpi(α*V) - cospi(α))
    return -b * log(U) * S^(1/α)
end

"""
    walk!(tally, initial_state, α_lat, b_lat, snapshot, lat, rng)

Computes the number `tally[k,m]` of random walkers at the `k`th lattice
point at the time `snapshot[m]`.  Here, `initial_state[n]` holds the linear
index of the initial lattice point of the `n`th random walker.  Also,
`α_lat[k]` and `b_lat[k]` hold the values of `α(x)` and `b(x)` when `x` is 
Jthe `k`th lattice point (i.e., with coordinates `lat.point[:,k]`).
"""
function walk!(tally::AMatI64, initial_state::VecI64, 
               α_lat::VecF64, b_lat::VecF64,
               snapshot::VecF64, lat::Lattice, rng::TaskLocalRNG)
    (; neighbour) = lat
    two_dim = size(neighbour, 1)
    M = length(snapshot)
    fill!(tally, 0)
    for n in eachindex(initial_state)
        k = initial_state[n] # initial lattice point for nth walker
        t = 0.0
        m = 1
        while true
            t += waiting_time(rng, α_lat[k], b_lat[k])
            while m ≤ M && snapshot[m] < t
                tally[k,m] += 1
                m += 1
            end
            m > M && break
            k = neighbour[rand(1:two_dim),k]
        end
    end
    Nw = length(initial_state)
    for m = 2:lastindex(snapshot)
        nwalkers = 0
        for k = 1:size(lat.point, 2)
            nwalkers += tally[k,m]
        end
        if nwalkers ≠ Nw
            t = snapshot[m]
            error("$nwalkers walkers at time $t differs from inital $Nw")
        end
    end
    return Nw
end

"""
    parallel_walk(initial_state, α_lat, b_lat, snapshot, lat)

Computes `nt` realisations, returned as `tally[k,m][i]` for `1 ≤ i ≤ nt`, 
of the random walk, where `nt` is the number of Julia's threads.
"""                      
function parallel_walk(initial_state::VecI64, α_lat::VecF64, b_lat::VecF64,
                       snapshot::VecF64, lat::Lattice)
    (; point, neighbour) = lat
    npoints = size(neighbour, 2)
    nt = Threads.nthreads()
    tallies = zeros(Int64, npoints, length(snapshot), nt)
    nwalkers = zeros(Int64, nt)
    Threads.@threads for i = 1:nt
        rng = TaskLocalRNG()
        seed!(rng, i)
        tally_i = view(tallies, :, :, i)
        nwalkers[i] = begin
            walk!(tally_i, initial_state, α_lat, b_lat, snapshot, lat, rng)
        end
    end
    nsnapshots = length(snapshot)
    tally = Matrix{VecI64}(undef, npoints, nsnapshots)
    for k = 1:npoints, m in eachindex(snapshot)
        tally[k,m] = zeros(Int64, nt)
    end
    Nw = length(initial_state)
    for i = 1:nt
        if nwalkers[i] ≠ Nw
            error("$(nwalkers[i]) walkers in thread $i differs from initial $Nw")
        end
        for m in eachindex(snapshot)
            for k = 1:npoints
                tally[k,m][i] = tallies[k,m,i]
            end
        end
    end
    return tally, Nw
end


"""
    expected_tally(tally)

Returns the expected tally `xtally` and its standard error, computed from
the realisations stored in `tally`, as returned by `parallel_walk`.
"""
function expected_tally(tally::Matrix{VecI64})
    npoints, nsnapshots = size(tally)
    xtally = zeros(size(tally))
    std_err = zeros(size(tally))
    nt = length(tally[1,1])
    this_tally = zeros(nt)
    Nw = zeros(Int64, nsnapshots)
    for k = 1:npoints, m = 1:nsnapshots
        this_tally .= tally[k,m]
        Nw[m] += tally[k,m][1]
        xtally[k,m] = mean(this_tally)
        std_err[k,m] = stdm(this_tally, xtally[k,m])
    end
    return xtally, std_err
end

"""
   normalise!(xtally, std_err, Nw, lat; ∫p₀=1.0)

Rescales the expected tally so that the corresponding piecewise-constant 
function has the same integral as the initial density `p₀`.  The `std_err`
is rescaled to match.
"""
function normalise!(xtally::MatF64, std_err::MatF64, Nw::Int64, 
                           lat::Lattice; ∫p₀=1.0)
    (; N, L, point) = lat
    npoints, nsnapshots = size(xtally)
    cell_measure = prod(L ./ N)
    scale_factor = ∫p₀ / (Nw * cell_measure)
    for m = 1:nsnapshots
        for k = 1:npoints
            xtally[k,m]  *= scale_factor
            std_err[k,m] *= scale_factor 
        end
    end
end

"""
    assign_points(p₀, Nw, lat)

Assigns approximately `Nw` random walkers to the points in the lattice `lat`, 
in proportion to the initial density `p_0(x)`.
"""
function assign_points(p₀::Function, Nw::Int64, lat::Lattice)
    (; N, L, point) = lat
    npoints = size(point, 2)
    cell_measure = prod(L ./ N)
    density = [ p₀(point[:,k]) for k = 1:npoints ] 
    ∫p₀ = cell_measure * sum(density)
    scale_factor = Nw * cell_measure / ∫p₀
    initial_state = Int64[]
    i = 0
    for k = 1:npoints
        nwalkers_here = round(Int64, scale_factor * density[k])
        for j = 1:nwalkers_here
            i += 1
            push!(initial_state, k)
        end
    end
    return initial_state, ∫p₀
end

"""
    uniform(Nw, lat)

Constructs an initial state with equal numbers of random walkers at each
lattice point.
"""
function uniform(Nw::Int64, lat::Lattice)
    N = prod(lat.N)
    d, r = divrem(Nw, N)
    if r ≠ 0
        error("Number of walkers must be divisble by number of lattice points")
    end
    initial_state = zeros(Int64, Nw)
    for j = 0:d-1
        for i = 1:N
            initial_state[i + j * N] = i
        end
    end
    return initial_state    
end

function L2_error(P::VecF64, p::VecF64, lat::Lattice)
    (; N, L, point) = lat
    npoints = length(point)
    cell_measure = prod(L ./ N)
    err = 0.0
    for k = 1:npoints
        err += (P[k] - p[k])^2 * cell_measure
    end
    return sqrt(err)
end

end # module
