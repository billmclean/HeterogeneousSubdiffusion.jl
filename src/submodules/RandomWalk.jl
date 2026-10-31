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
    walk!(rng, W, initial_state, snapshot, lat, α_lat, b_lat)

Computes the number `W[k,m]` of random walkers at the `k`th lattice
point at the time `snapshot[m]`.  Here, `initial_state[n]` holds the linear
index of the initial lattice point of the `n`th random walker.  Also,
`α_lat[k]` and `b_lat[k]` hold the values of `α(x)` and `b(x)` when `x` is 
Jthe `k`th lattice point (i.e., with coordinates `lat.point[:,k]`).
"""
function walk!(rng::TaskLocalRNG, W::AMatI64, initial_state::VecI64, 
               snapshot::VecF64, lat::Lattice, 
               α_lat::VecF64, b_lat::VecF64)
    (; neighbour) = lat
    two_dim = size(neighbour, 1)
    M = length(snapshot)
    fill!(W, 0)
    for n in eachindex(initial_state)
        k = initial_state[n] # initial lattice point for nth walker
        t = 0.0
        m = 1
        while true
            t += waiting_time(rng, α_lat[k], b_lat[k])
            k′ = neighbour[rand(1:two_dim),k]
            if k′ ≠ k
                while m ≤ M && snapshot[m] < t
                    W[k,m] += 1
                    m += 1
                end
                k = k′
                m > M && break
            end
        end
    end
end

"""
    walk!(rng, W, initial_state, snapshot, lat, α_lat, b_lat, Q_lat)

Generalised version that incorporates transit probabilities.
`Q_lat[j,k]` is the probability that a jumper transits from lattice
point `k` to lattice point `neighbour[j,k]` if `j`th neighbour is chosen.
"""
function walk!(rng::TaskLocalRNG, W::AMatI64, initial_state::VecI64, 
               snapshot::VecF64, lat::Lattice, 
               α_lat::VecF64, b_lat::VecF64, Q_lat::MatF64)
    (; neighbour) = lat
    two_dim = size(neighbour, 1)
    M = length(snapshot)
    fill!(W, 0)
    for n in eachindex(initial_state)
        k = initial_state[n] # initial lattice point for nth walker
        t = 0.0
        m = 1
        while true
            t += waiting_time(rng, α_lat[k], b_lat[k])
            j = rand(rng, 1:two_dim)
            k′ = neighbour[j,k]
            if k′ ≠ k
                if rand(rng) < Q[j,k]
                    while m ≤ M && snapshot[m] < t
                        W[k,m] += 1
                        m += 1
                    end
                    k = k′
                    m > M && break
                end
            end
        end
    end
end

"""
    walk!(rng, V, W, initial_state, snapshot, Δt, lat, α_lat, b_lat, Q_lat)

Specialised version only for 1D that also computes `V[k,m]`, the number 
of walkers that jump from lattice point `k-1` to lattice point `k` in 
the time interval `t[m] - Δt[m]/2 < t < t[m] + Δt[m]/2`.
"""
function walk!(rng::TaskLocalRNG, V::AMatI64, W::AMatI64, 
               initial_state::VecI64, snapshot::VecF64, Δt::VecF64, 
               lat::Lattice, α_lat::VecF64, b_lat::VecF64, Q_lat::MatF64)
    (; N, neighbour) = lat
    two_dim = size(neighbour, 1)
    if two_dim ≠ 2
        error("Implemented only for 1D problems")
    end
    M = length(snapshot)
    fill!(W, 0)
    for n in eachindex(initial_state)
        k = initial_state[n] # initial lattice point for nth walker
        t = 0.0
        m = 1
        while true
            t += waiting_time(rng, α_lat[k], b_lat[k])
            j = rand(rng, 1:two_dim)
            next_k = neighbour[j,k]
            if next_k ≠ k && rand(rng) < Q_lat[j,k]
                k, m = jump!(V, W, t, snapshot, Δt, k, next_k, m)
                m > M && break
            end
        end
    end
end

"""
    walk!(rng, V, W, initial_state, snapshot, Δt, lat, α_lat, b_lat)

Simplified version for 1D only that assumes `Q(x) = 1` for all `x`.
"""
function walk!(rng::TaskLocalRNG, V::AMatI64, W::AMatI64, 
               initial_state::VecI64, snapshot::VecF64, Δt::VecF64, 
               lat::Lattice, α_lat::VecF64, b_lat::VecF64)
    (; N, neighbour) = lat
    two_dim = size(neighbour, 1)
    if two_dim ≠ 2
        error("Implemented only for 1D problems")
    end
    M = length(snapshot)
    fill!(W, 0)
    for n in eachindex(initial_state)
        k = initial_state[n] # initial lattice point for nth walker
        t = 0.0
        m = 1
        while true
            t += waiting_time(rng, α_lat[k], b_lat[k])
            next_k = neighbour[rand(rng, 1:two_dim),k]
            if next_k ≠ k
                k, m = jump!(V, W, t, snapshot, Δt, k, next_k, m)
                m > M && break
            end
        end
    end
end

function jump!(V::AMatI64, W::AMatI64, t::Float64, snapshot::VecF64, Δt::VecF64,
               k::Int64, next_k::Int64, m::Int64)
    M = length(snapshot)
    while m ≤ M && snapshot[m] < t
        W[k,m] += 1
        m += 1
    end
    if m > 1 && abs(t - snapshot[m-1]) < Δt[m-1]/2
        if next_k == k-1
            V[k-1,m-1] -= 1
        elseif next_k == k+1
            V[k,m-1] += 1
        else
            error("Bad neighbour list at lattice point $k")
        end
    end
    if m ≤ M && abs(t - snapshot[m]) < Δt[m]/2
        if next_k == k-1
            V[k-1,m] -= 1
        elseif next_k == k+1
            V[k,m] += 1
        else
            error("Bad neighbour list at lattice point $k")
        end
    end
    return next_k, m
end

function check_conservation_of_walkers(W::AMatI64, initial_state::VecI64)
    Nw = length(initial_state)
    for m = 1:size(W, 2)
        this_Nw = 0
        for k = 1:size(W, 1)
            this_Nw += W[k,m]
        end
        if this_Nw ≠ Nw
            t = snapshot[m]
            error("$this_Nw walkers at time $t differs from inital $Nw")
        end
    end
    return Nw
end

"""
    realisations(R, initial_state, snapshot, lat, α_lat, b_lat)

Computes `R` realisations, returned as `W_samples[k,m][r]` for `1 ≤ r ≤ R`, 
of the random walk.  For load balancing, choose `R` to be a multiple of 
the number of threads.
"""                      
function realisations(R::Int64, initial_state::VecI64, snapshot::VecF64, 
                      lat::Lattice, α_lat::VecF64, b_lat::VecF64)
    (; point, neighbour) = lat
    npoints = size(neighbour, 2)
    W = zeros(Int64, npoints, length(snapshot), R)
    nwalkers = zeros(Int64, R)
    Threads.@threads for r = 1:R
        rng = TaskLocalRNG()
        seed!(rng, r)
        Wʳ = view(W, :, :, r)
        walk!(rng, Wʳ, initial_state, snapshot, lat, α_lat, b_lat)
        nwalkers[r] = check_conservation_of_walkers(Wʳ, initial_state)
    end
    W_samples = Matrix{VecI64}(undef, npoints, length(snapshot))
    for k = 1:npoints, m in eachindex(snapshot)
        W_samples[k,m] = zeros(Int64, R)
    end
    Nw = length(initial_state)
    for r = 1:R
        if nwalkers[r] ≠ Nw
            error("$(nwalkers[r]) walkers in thread $r differs from initial $Nw")
        end
        for m in eachindex(snapshot)
            for k = 1:npoints
                W_samples[k,m][r] = W[k,m,r]
            end
        end
    end
    return W_samples, Nw
end

"""
    realisations(R, initial_state, snapshot, Δt, lat, α_lat, b_lat)

Specialised version for 1D only, that also computes `X_samples` for estimating
the flux.
"""
function realisations(R::Int64, initial_state::VecI64, snapshot::VecF64, 
                      Δt::VecF64, lat::Lattice, α_lat::VecF64, b_lat::VecF64;
                      Q_lat=zeros(0,0))
    (; point, neighbour) = lat
    if size(neighbour, 1) ≠ 2
        error("Implemented only for dim = 1")
    end
    npoints = size(neighbour, 2)
    X = zeros(Int64, npoints-1, length(snapshot), R)
    W = zeros(Int64, npoints, length(snapshot), R)
    nwalkers = zeros(Int64, R)
    Threads.@threads for r = 1:R
        rng = TaskLocalRNG()
        seed!(rng, r)
        Xʳ = view(X, :, :, r)
        Wʳ = view(W, :, :, r)
        if size(Q_lat) == (0, 0)
            walk!(rng, Xʳ, Wʳ, initial_state, snapshot, Δt, lat, α_lat, b_lat)
        else
            walk!(rng, Xʳ, Wʳ, initial_state, snapshot, Δt, lat, α_lat, b_lat,
                  Q_lat)
        end
        nwalkers[r] = check_conservation_of_walkers(Wʳ, initial_state)
    end
    nsnapshots = length(snapshot)
    W_samples = Matrix{VecI64}(undef, npoints, nsnapshots)
    X_samples = Matrix{VecI64}(undef, npoints-1, nsnapshots)
    for k = 1:npoints, m in eachindex(snapshot)
        W_samples[k,m] = zeros(Int64, R)
    end
    for k = 1:npoints-1, m in eachindex(snapshot)
        X_samples[k,m] = zeros(Int64, R)
    end
    Nw = length(initial_state)
    for r = 1:R
        if nwalkers[r] ≠ Nw
            error("$(nwalkers[r]) walkers in thread $r differs from initial $Nw")
        end
        for m in eachindex(snapshot)
            for k = 1:npoints
                W_samples[k,m][r] = W[k,m,r]
            end
            for k = 1:npoints-1
                X_samples[k,m][r] = X[k,m,r]
            end
        end
    end
    return W_samples, X_samples, Nw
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
    dim, npoints = size(point)
    cell_measure = prod(L ./ N)
    density = zeros(npoints)
    x = zeros(dim)
    for k = 1:npoints
        x .= point[:,k]
        density[k] = p₀(x)
    end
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

function transit_probabilities(κⱼ, θ::VecF64, lat::Lattice)
    (; L, N, point, neighbour) = lat
    h = L ./ N
    dim = size(point, 1)
    npoints = size(point, 2)
    x = zeros(dim)
    Q = zeros(2dim, npoints)
    for k = 1:npoints
        x .= point[:,k]
        j = 1
        for i = 1:dim
            x[i] += h[i]/2
            Q[j,k] = 1 / (θ[i] * κⱼ[i](x))
            j += 1
            x[i] -= h[i]
            Q[j,k] = 1 / (θ[i] * κⱼ[i](x))
            j += 1
        end
    end
    ij = argmax(Q)
    if Q[ij] > 1
        error("Bad transit probability Q[$ij] = $(Q[ij])")
    end
    ij = argmin(Q)
    if Q[ij] < 0
        error("Bad transit probability Q[$ij] = $(Q[ij])")
    end
    return Q
end

"""
    expectation(W_samples)

Returns the expected value `xW` of `W` and its standard error, computed from
the realisations stored in `W_samples`, as returned by `realisations`.
"""
function expectation(W_samples::Matrix{VecI64})
    npoints, nsnapshots = size(W_samples)
    density = zeros(size(W_samples))
    std_err = zeros(size(density))
    R = length(W_samples[1,1])
    buffer = zeros(R)
    for k = 1:npoints, m = 1:nsnapshots
        buffer .= W_samples[k,m]
        density[k,m] = mean(buffer)
        std_err[k,m] = stdm(buffer, density[k,m])
    end
    return density, std_err
end

"""
   expectation(W_samples, std_err, Nw, lat; ∫p₀=1.0)

This version rescales `density` and `std_err` so that the former
integrates to `∫p₀`.
"""
function expectation(W_samples::Matrix{VecI64}, Nw::Int64, 
                  lat::Lattice; ∫p₀=1.0)
    (; N, L) = lat
    density, std_err = expectation(W_samples)
    npoints, nsnapshots = size(density)
    cell_measure = prod(L ./ N)
    scale_factor = ∫p₀ / (Nw * cell_measure)
    for m = 1:nsnapshots
        for k = 1:npoints
            density[k,m]  *= scale_factor
            std_err[k,m] *= scale_factor 
        end
    end
    return density, std_err
end

function expectation(X_samples::Matrix{VecI64}, Nw::Int64, Δt::VecF64; ∫p₀=1.0)
    flux, flux_std_err = expectation(X_samples)
    for m = 1:size(flux, 2)
        scale_factor = ∫p₀ / (Nw * Δt[m])
        for k = 1:size(flux, 1)
            flux[k,m]  *= scale_factor
            flux_std_err[k,m] *= scale_factor 
        end
    end
    return flux, flux_std_err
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

function L2_error(density::VecF64, p::VecF64, lat::Lattice)
    (; N, L, point) = lat
    npoints = length(point)
    cell_measure = prod(L ./ N)
    err = 0.0
    for k = 1:npoints
        err += (density[k] - p[k])^2 * cell_measure
    end
    return sqrt(err)
end

end # module
