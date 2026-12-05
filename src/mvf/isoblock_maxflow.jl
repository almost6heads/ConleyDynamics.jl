#
# Internal helper functions for isolating blocks: Integer maximum flow
#
# The minimum cuts of the isolating block computation are found with
# Dinic's algorithm. Graphs.jl no longer provides maximum flows (they
# moved to GraphsFlows.jl), so the implementation is self-contained.
# A FIFO push-relabel method with global relabeling was 5 to 100 times
# slower on these networks, whose flow values are small compared to
# the number of source arcs.
#

struct IsoblockFlowNetwork
    #
    # Flow network with compressed adjacency lists. The arcs leaving
    # the node u are the arcs first[u]:first[u+1]-1, every arc is stored
    # together with its reverse arc, rev contains the index of the
    # reverse arc, and cap contains the residual capacities.
    #
    nnodes::Int
    first::Vector{Int}
    to::Vector{Int}
    rev::Vector{Int}
    cap::Vector{Int}
end

function IsoblockFlowNetwork(nnodes::Int, tail::Vector{Int}, head::Vector{Int},
                             cap::Vector{Int})
    #
    # Create the network with the arcs tail[i] -> head[i] of capacity cap[i]
    #

    # Count the arcs at every node, including the reverse arcs

    m = length(tail)
    first = zeros(Int, nnodes+1)
    for k in 1:m
        first[tail[k]] += 1
        first[head[k]] += 1
    end
    acc = 1
    for u in 1:nnodes
        d = first[u]
        first[u] = acc
        acc += d
    end
    first[nnodes+1] = acc

    # Store every arc together with its reverse arc

    pos = first[1:nnodes]
    to  = Vector{Int}(undef, 2*m)
    rev = Vector{Int}(undef, 2*m)
    rc  = zeros(Int, 2*m)
    for k in 1:m
        u = tail[k]
        v = head[k]
        a = pos[u]
        b = pos[v]
        pos[u] += 1
        pos[v] += 1
        to[a]  = v
        rev[a] = b
        rc[a]  = cap[k]
        to[b]  = u
        rev[b] = a
    end

    return IsoblockFlowNetwork(nnodes, first, to, rev, rc)
end

function isoblock_maxflow!(net::IsoblockFlowNetwork, s::Int, t::Int)
    #
    # Compute a maximum flow from s to t with Dinic's algorithm. Afterwards
    # net.cap contains the residual capacities, and the function
    # isoblock_sink_side gives a minimum cut.
    #
    n     = net.nnodes
    first = net.first
    to    = net.to
    rev   = net.rev
    cap   = net.cap
    level = fill(-1, n)
    cur   = zeros(Int, n)
    queue = Vector{Int}(undef, n)
    stack = Vector{Int}()
    total = 0

    while true

        # Breadth-first search for the level graph. It stops after the
        # level of the sink, and only the explored nodes are reset, so
        # that a phase costs time in the size of the explored part.

        level[s] = 0
        qhead = 1
        qtail = 1
        queue[1] = s
        while qhead <= qtail
            u = queue[qhead]
            qhead += 1
            if (level[t] >= 0) && (level[u] >= level[t])
                break
            end
            for a in first[u]:first[u+1]-1
                v = to[a]
                if (cap[a] > 0) && (level[v] < 0)
                    level[v] = level[u] + 1
                    qtail += 1
                    queue[qtail] = v
                end
            end
        end
        if level[t] < 0
            break
        end
        for k in 1:qtail
            cur[queue[k]] = first[queue[k]]
        end

        # Blocking flow by an iterative depth-first search

        while true
            empty!(stack)
            u = s
            while u != t
                advanced = false
                while cur[u] < first[u+1]
                    a = cur[u]
                    v = to[a]
                    if (cap[a] > 0) && (level[v] == level[u] + 1)
                        push!(stack, a)
                        u = v
                        advanced = true
                        break
                    end
                    cur[u] = a + 1
                end
                if !advanced
                    if u == s
                        break
                    end
                    a = pop!(stack)
                    u = to[rev[a]]
                    cur[u] += 1
                end
            end
            if u != t
                break
            end
            b = minimum(cap[a] for a in stack)
            for a in stack
                cap[a] -= b
                cap[rev[a]] += b
            end
            total += b
        end

        for k in 1:qtail
            level[queue[k]] = -1
        end
    end

    return total
end

function isoblock_sink_side(net::IsoblockFlowNetwork, t::Int)
    #
    # Determine the nodes which can reach t in the residual network of a
    # maximum flow. The complement is the inclusion-maximal source side
    # of a minimum cut.
    #
    seen = falses(net.nnodes)
    seen[t] = true
    stack = [t]
    while !isempty(stack)
        v = pop!(stack)
        for a in net.first[v]:net.first[v+1]-1
            u = net.to[a]
            if !seen[u] && (net.cap[net.rev[a]] > 0)
                seen[u] = true
                push!(stack, u)
            end
        end
    end
    return seen
end
