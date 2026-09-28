module RandomWalk

import ..VecI64, ..VecF64, ..OVecF64, ..MatI64, ..MatF64, ..AMatI64, ..AMatF64
import Random: TaskLocalRNG, seed!
import Statistics: mean, stdm

struct Lattice
    N::VecI64
    L::VecF64
    point::MatF64
    idx::MatI64
    neighbour::MatI64
end

function Lattice(N::VecI64, L::VecF64)
    dim = length(N)
    Δx = L ./ N
    cartesian = CartesianIndices(Tuple(N))
    linear = LinearIndices(Tuple(N))
    npoints = length(cartesian)
    point = MatF64(undef, dim, npoints)
    idx = MatI64(undef, dim, npoints)
    for (i, I) in enumerate(cartesian), a in 1:dim
        idx[a,i] = I[a]
    end
    up = VecI64(undef, dim)
    down = VecI64(undef, dim)
    neighbour = MatI64(undef, 2dim, npoints)
    for i = 1:npoints, a = 1:dim
        if idx[a,i] < N[a]
            @. up = idx[:,i]
            up[a] += 1
            neighbour[2a-1,i] = linear[Tuple(up)...]
        else
            neighbour[2a-1,i] = i
        end
        if idx[a,i] > 1
            @. down = idx[:,i]
            down[a] -= 1
            neighbour[2a,i] = linear[Tuple(down)...]
        else
            neighbour[2a,i] = i
        end
        point[a,i] = (idx[a,i] - 0.5) * Δx[a]
    end
    return Lattice(N, L, point, idx, neighbour)
end

function waiting_time(rng::TaskLocalRNG, α::Float64, b::Float64)
    U = 1.0 - rand()
    V = 1.0 - rand()
    S = max(0.0, sinpi(α) / tanpi(α*V) - cospi(α))
    return -b * log(U) * S^(1/α)
end

function walk!(tally::AMatI64, initial_state::VecI64, 
               α_lat::VecF64, b_lat::VecF64,
               snapshot::VecF64, lat::Lattice, rng::TaskLocalRNG)
    (; neighbour) = lat
    two_dim = size(neighbour, 1)
    M = length(snapshot)
    fill!(tally, 0)
    for i in eachindex(initial_state)
        k = initial_state[i] # initial lattice point for ith walker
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
end

function parallel_walk(initial_state::VecI64, α_lat::VecF64, b_lat::VecF64,
                       snapshot::VecF64, lat::Lattice)
    (; point, neighbour) = lat
    npoints = size(neighbour, 2)
    nt = Threads.nthreads()
    tallies = zeros(Int64, npoints, length(snapshot), nt)
    Threads.@threads for i = 1:nt
        rng = TaskLocalRNG()
        seed!(rng, i)
        tally_i = view(tallies, :, :, i)
        walk!(tally_i, initial_state, α_lat, b_lat, snapshot, lat, rng)
    end
    nsnapshots = length(snapshot)
    tally = Matrix{VecI64}(undef, npoints, nsnapshots)
    for k = 1:npoints, m in eachindex(snapshot)
        tally[k,m] = zeros(Int64, nt)
    end
    nwalkers = zeros(Int64, nsnapshots)
    for i = 1:nt
        for k = 1:npoints, m in eachindex(snapshot)
            tally[k,m][i] = tallies[k,m,i]
            nwalkers[m] += tallies[k,m,i]
        end
    end
    return tally
end

function step_points(P::AMatF64, x::OVecF64, idx::VecI64)
    Nₓ = lastindex(x)
    x_step = zeros(3Nₓ-1)
    P_step = zeros(3Nₓ-1, length(idx))
    for j = 1:Nₓ-1
        x_step[3j-2] = x[j-1]
        x_step[3j-1] = x[j]
        x_step[3j] = NaN
        for l in eachindex(idx)
            P_step[3j-2,l] = P_step[3j-1,l] = P[j,idx[l]]
            P_step[3j,l] = NaN
        end
    end
    j = Nₓ
    x_step[3j-2] = x[j-1]
    x_step[3j-1] = x[j]
    for l in eachindex(idx)
        P_step[3j-2,l] = P_step[3j-1,l] = P[j,idx[l]]
    end
    return x_step, P_step
end

function staircase_points(P::AMatF64, x::OVecF64, idx::VecI64)
    Nₓ = lastindex(x)
    x_stairs = zeros(2Nₓ)
    P_stairs = zeros(length(idx), 2Nₓ)
    for j = 1:Nₓ
        x_stairs[2j-1] = x[j-1]
        x_stairs[2j]   = x[j]
        for l in eachindex(idx)
            P_stairs[l,2j-1] = P_stairs[l,2j] = P[j,idx[l]]
        end
    end
    return x_stairs, P_stairs
end

function start_points(p₀::Function, nwalkers_per_thread::Int64, 
                      lat::Lattice)
    (; N, L, point) = lat
    npoints = size(point, 2)
    cell_measure = prod(L ./ N)
    density = [ p₀(point[:,k]) for k = 1:npoints ] 
    ∫p₀ = cell_measure * sum(density)
    scale_factor = nwalkers_per_thread * cell_measure / ∫p₀
    start = Int64[]
    i = 0
    for k = 1:npoints
        nwalkers_here = round(Int64, scale_factor * density[k])
        for j = 1:nwalkers_here
            i += 1
            push!(start, k)
        end
    end
    return start, ∫p₀
end

function expected_tally(tally::Matrix{VecI64})
    npoints, nsnapshots = size(tally)
    xtally = zeros(size(tally))
    std_err = zeros(size(tally))
    nt = length(tally[1,1])
    this_tally = zeros(nt)
    nwalkers_per_thread = zeros(Int64, nsnapshots)
    for k = 1:npoints, m = 1:nsnapshots
        this_tally .= tally[k,m]
        nwalkers_per_thread[m] += tally[k,m][1]
        xtally[k,m] = mean(this_tally)
        std_err[k,m] = stdm(this_tally, xtally[k,m])
    end
    return xtally, std_err, nwalkers_per_thread
end

function expected_density(tally::Matrix{VecI64}, lat::Lattice; ∫p₀=1.0)
    (; N, L, point) = lat
    npoints, nsnapshots = size(tally)
    density, std_err, nwalkers_per_thread = expected_tally(tally)
    cell_measure = prod(L ./ N)
    scale_factor = ∫p₀ / (nwalkers_per_thread[1] * cell_measure)
    for k = 1:npoints, m = 1:nsnapshots
        density[k,m] *= scale_factor
        std_err[k,m] *= scale_factor 
    end
    return density, std_err, nwalkers_per_thread
end

function nearest_lattice_point(x₁::Float64, x₂::Float64, lat::Lattice)
    point = lat.point
    npoints = size(point,2)
    least_dist = hypot(x₁ - point[1,1], x₂ - point[2,1])
    nearest_point = 1
    for n = 2:npoints
        dist =  hypot(x₁ - point[1,n], x₂ - point[2,n])
        if dist < least_dist
            nearest_point = n
            least_dist = dist
        end
    end
    return nearest_point, least_dist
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
