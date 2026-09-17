module RandomWalk

import ..VecI64, ..VecF64, ..OVecF64, ..MatI64, ..MatF64, ..AMatI64, ..AMatF64
import Random: TaskLocalRNG, seed!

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
    display(idx)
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

function walk!(tally::AMatI64, start::VecI64, α_lat::VecF64, b_lat::VecF64,
               snapshot::VecF64, lat::Lattice, rng::TaskLocalRNG)
    (; neighbour) = lat
    two_dim = size(neighbour, 1)
    M = length(snapshot)
    fill!(tally, 0)
    for i in eachindex(start)
        k = start[i] # initial lattice point for ith walker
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

function parallel_walk(walkers_per_thread::Int64, start::VecI64,
                       α_lat::VecF64, b_lat::VecF64,
                       snapshot::VecF64, lat::Lattice)
    (; point) = lat
    nt = Threads.nthreads()
    tallies = zeros(Int64, length(point), length(snapshot), nt)
    Threads.@threads for i = 1:nt
        rng = TaskLocalRNG()
        seed!(rng, i)
        tally_i = view(tallies, :, :, i)
        walk!(tally_i, start, α_lat, b_lat, snapshot, lat, rng)
    end
    tally = zeros(Int64, length(point), length(snapshot))
    for i = 1:nt
        for k in eachindex(point), m in eachindex(snapshot)
            tally[k,m] += tallies[k,m,i]
        end
    end
    return tally
end

function tally_to_density(tally::MatI64, lat::Lattice)
    (; N, L, point) = lat
    npoints = length(point)
    M = size(tally, 2)
    nwalkers = sum(@view tally[:, 1])
    cell_measure = prod(L ./ N)
    return (1 / (nwalkers * cell_measure)) * tally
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

end # module
