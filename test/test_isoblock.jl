using Random

@testset "Isolating blocks" begin

    # Random simplicial complexes and multivector fields, and brute-force
    # references which enumerate all unions of multivectors

    function random_simplicial(rng)
        nv = rand(rng, 3:6)
        labels = string.(1:nv)
        tops = Vector{Vector{String}}()
        for _ in 1:rand(rng, 1:4)
            push!(tops, labels[sort(randperm(rng, nv)[1:3])])
        end
        for _ in 1:rand(rng, 0:3)
            push!(tops, labels[sort(randperm(rng, nv)[1:2])])
        end
        return create_simplicial_complex(labels, unique(tops))
    end

    function random_mvf(lc, rng)
        V = [[c] for c in 1:lc.ncells]
        for _ in 1:40
            length(V) < 2 && break
            i, j = randperm(rng, length(V))[1:2]
            U = sort(vcat(V[i], V[j]))
            if lefschetz_is_locally_closed(lc, U)
                V = [V[k] for k in 1:length(V) if (k != i) && (k != j)]
                push!(V, U)
            end
        end
        return [mv for mv in V if length(mv) > 1]
    end

    function full_partition(lc, mvf)
        covered = isempty(mvf) ? Int[] : reduce(vcat, mvf)
        return vcat(mvf, [[c] for c in 1:lc.ncells if !(c in covered)])
    end

    function random_AB(rng, n)
        B = sort(randperm(rng, n)[1:rand(rng, 0:min(3, n))])
        rest = setdiff(1:n, B)
        A = sort(rest[randperm(rng, length(rest))[1:rand(rng, 0:min(2, length(rest)))]])
        return A, B
    end

    function union_of(V, mask)
        S = Int[]
        for k in 1:length(V)
            if (mask >> (k - 1)) & 1 == 1
                append!(S, V[k])
            end
        end
        return sort(S)
    end

    function brute_isoblock(lc, V, A, B, w)
        best = nothing
        for mask in 0:(1 << length(V)) - 1
            S = union_of(V, mask)
            any(in(B), S) && continue
            all(in(S), A) || continue
            lefschetz_is_locally_closed(lc, S) || continue
            v = sum(w[S]; init=zero(eltype(w)))
            if (best === nothing) || (v > best)
                best = v
            end
        end
        return best
    end

    function is_compatible(S, V)
        return all(mv -> all(in(S), mv) || !any(in(S), mv), V)
    end

    @testset "Maximum convex subsets of posets" begin
        rng = MersenneTwister(1)
        for trial in 1:60
            n = rand(rng, 1:9)
            hi = Int[]
            lo = Int[]
            for q in 1:n
                for p in q+1:n
                    if rand(rng) < 0.25
                        push!(hi, p)
                        push!(lo, q)
                    end
                end
            end
            leq = [i == j for i in 1:n, j in 1:n]
            for k in 1:length(hi)
                leq[lo[k], hi[k]] = true
            end
            for k in 1:n, i in 1:n, j in 1:n
                leq[i, j] |= leq[i, k] & leq[k, j]
            end
            w = rand(rng, 0:4, n)
            forbidden = BitVector(rand(rng, n) .< 0.2)
            forced = BitVector(rand(rng, n) .< 0.15) .& .!forbidden
            if trial % 10 == 0
                forced .|= forbidden .& (rand(rng, n) .< 0.5)
            end

            # Brute force over all convex subsets

            opt = nothing
            for mask in 0:(1 << n) - 1
                S = BitVector([(mask >> (p - 1)) & 1 == 1 for p in 1:n])
                any(S .& forbidden) && continue
                all(S[forced]) || continue
                convex = !any(y -> !S[y] && any(x -> S[x] && leq[x, y], 1:n) &&
                                    any(z -> S[z] && leq[y, z], 1:n), 1:n)
                convex || continue
                v = sum(w[S]; init=0)
                if (opt === nothing) || (v > opt)
                    opt = v
                end
            end

            res = ConleyDynamics.isoblock_max_convex(n, hi, lo, w, forced, forbidden)
            if opt === nothing
                @test res === nothing
            else
                @test res[2] == opt
                @test sum(w[res[1]]; init=0) == opt
                @test all(res[1][forced]) && !any(res[1] .& forbidden)
            end
        end
    end

    @testset "Maximum flows" begin
        rng = MersenneTwister(8)
        for trial in 1:40
            nn = rand(rng, 2:9)
            s = nn + 1
            t = nn + 2
            tl = Int[]
            hd = Int[]
            cp = Int[]
            for _ in 1:rand(rng, 0:25)
                u = rand(rng, 1:nn+2)
                v = rand(rng, 1:nn+2)
                ((u == v) || (u == t) || (v == s)) && continue
                push!(tl, u)
                push!(hd, v)
                push!(cp, rand(rng, 0:6))
            end
            net = ConleyDynamics.IsoblockFlowNetwork(nn+2, tl, hd, cp)
            f = ConleyDynamics.isoblock_maxflow!(net, s, t)
            T = ConleyDynamics.isoblock_sink_side(net, t)
            @test !T[s]
            @test f == sum((cp[k] for k in 1:length(tl) if !T[tl[k]] && T[hd[k]]); init=0)

            # Brute-force minimum cut

            best = typemax(Int)
            for mask in 0:(1 << nn) - 1
                side = vcat([(mask >> (k - 1)) & 1 == 1 for k in 1:nn], [true, false])
                cut = sum((cp[k] for k in 1:length(tl) if side[tl[k]] && !side[hd[k]]); init=0)
                best = min(best, cut)
            end
            @test f == best
        end
    end

    @testset "Strongly connected components" begin
        rng = MersenneTwister(33)
        for trial in 1:30
            lc = random_simplicial(rng)
            mvs, _ = ConleyDynamics.isoblock_partition(lc, random_mvf(lc, rng), "test")
            n = lc.ncells
            nxt = zeros(Int, n)
            for mv in mvs
                for k in 1:length(mv)
                    if length(mv) > 1
                        nxt[mv[k]] = mv[mod1(k+1, length(mv))]
                    end
                end
            end
            comp, ncomp = ConleyDynamics.isoblock_scc(lc.boundary.columns, nxt)
            g = ConleyDynamics.SimpleDiGraph(n)
            for c in 1:n
                for f in lc.boundary.columns[c]
                    ConleyDynamics.add_edge!(g, c, f)
                end
                if nxt[c] > 0
                    ConleyDynamics.add_edge!(g, c, nxt[c])
                end
            end
            ref = ConleyDynamics.strongly_connected_components(g)
            @test ncomp == length(ref)
            @test all(length(unique(comp[cl])) == 1 for cl in ref)
        end

        # A long cycle and a long path must not overflow the stack

        n = 100_000
        down = [Int[] for _ in 1:n]
        @test ConleyDynamics.isoblock_scc(down, [mod1(c+1, n) for c in 1:n])[2] == 1
        @test ConleyDynamics.isoblock_scc(down, [c < n ? c+1 : 0 for c in 1:n])[2] == n
    end

    @testset "Trivial multivector field" begin
        rng = MersenneTwister(2)
        for trial in 1:40
            lc = random_simplicial(rng)
            lc.ncells > 13 && continue
            A, B = random_AB(rng, lc.ncells)
            w = trial % 3 == 0 ? rand(rng, 1:5, lc.ncells) : ones(Int, lc.ncells)
            opt = brute_isoblock(lc, [[c] for c in 1:lc.ncells], A, B, w)
            res = ConleyDynamics.isoblock_largest_trivial(lc, A, B, w)
            if opt === nothing
                @test res === nothing
            else
                @test res[2] == opt
                @test lefschetz_is_locally_closed(lc, res[1])
                @test issubset(A, res[1]) && isempty(intersect(res[1], B))
            end
        end

        # A triangle without one of its edges

        lc = create_simplicial_complex(["x","p","q"], [["x","p","q"]])
        S, val = ConleyDynamics.isoblock_largest_trivial(lc, Int[], [lc.indices["qx"]])
        @test val == 5
        @test !(lc.indices["pqx"] in S)
    end

    @testset "largest_isoblock agrees with brute force" begin
        rng = MersenneTwister(5)
        for trial in 1:150
            lc = random_simplicial(rng)
            n = lc.ncells
            mvf = rand(rng) < 0.8 ? random_mvf(lc, rng) : Vector{Vector{Int}}()
            V = full_partition(lc, mvf)
            length(V) > 13 && continue
            A, B = random_AB(rng, n)
            w = trial % 4 == 0 ? rand(rng, 1:5, n) : ones(Int, n)
            opt = brute_isoblock(lc, V, A, B, w)
            S, res = largest_isoblock(lc, mvf, A, B; weight=w, details=true)
            @test S == largest_isoblock(lc, mvf, A, B; weight=w)
            if opt === nothing
                @test res.status == :infeasible
                @test isempty(S) && !isempty(A)
                continue
            end
            @test lefschetz_is_locally_closed(lc, S)
            @test issubset(A, S) && isempty(intersect(S, B))
            @test is_compatible(S, V)
            @test res.value == sum(w[S])
            @test res.value <= opt <= res.upper
            if res.status == :optimal
                @test res.value == opt
            end
            if isempty(mvf)
                @test res.value == opt == res.upper
            end

            # Random restarts are feasible, never worse, and reproducible

            Sr, rr = largest_isoblock(lc, mvf, A, B; weight=w, restarts=4, details=true)
            @test lefschetz_is_locally_closed(lc, Sr) && is_compatible(Sr, V)
            @test issubset(A, Sr) && isempty(intersect(Sr, B))
            @test res.value <= rr.value == sum(w[Sr]) <= opt
            @test Sr == largest_isoblock(lc, mvf, A, B; weight=w, restarts=4)
        end
    end

    @testset "Bounds of largest_isoblock are exact for their problems" begin
        rng = MersenneTwister(21)
        for trial in 1:60
            lc = random_simplicial(rng)
            n = lc.ncells
            n > 12 && continue
            mvf = random_mvf(lc, rng)
            V = full_partition(lc, mvf)
            A, B = random_AB(rng, n)
            w = trial % 3 == 0 ? rand(rng, 1:4, n) : ones(Int, n)

            # The V-hull is the intersection of all isolating blocks containing A

            blocks = Vector{Int}[]
            for mask in 0:(1 << length(V)) - 1
                S = union_of(V, mask)
                if all(in(S), A) && lefschetz_is_locally_closed(lc, S)
                    push!(blocks, S)
                end
            end
            H = reduce(intersect, blocks)
            Bsat = union_of(V, sum(1 << (k - 1) for k in 1:length(V) if any(in(B), V[k]); init=0))
            _, res = largest_isoblock(lc, mvf, A, B; weight=w, details=true)
            @test (res.status != :infeasible) == !any(in(Bsat), H)
            res.status == :infeasible && continue
            mvs, mvid = ConleyDynamics.isoblock_partition(lc, mvf, "test")
            Hind = ConleyDynamics.isoblock_vhull(lc, mvs, mvid, ConleyDynamics.isoblock_indicator(n, A))
            @test findall(Hind) == sort(H)

            # The upper bound is the largest locally closed set
            # which contains H and avoids the saturation of B

            up = brute_isoblock(lc, [[c] for c in 1:n], H, Bsat, w)
            @test res.upper == up
        end
    end

    @testset "Small examples and edge cases" begin

        # A path with a multivector of two cells

        lc = create_simplicial_complex(["a","b","c"], [["a","b"],["b","c"]])
        i = lc.indices
        S, res = largest_isoblock(lc, [[i["b"], i["bc"]]], Int[], [i["b"]]; details=true)
        @test (res.value, res.upper, res.status) == (3, 3, :optimal)
        @test S == sort([i["a"], i["c"], i["ab"]])
        S1, r1 = largest_isoblock(lc, [["b","bc"]], String[], ["b"]; details=true)
        @test S1 == S && r1.value == res.value

        # Infeasible and trivial problems

        lc = create_simplicial_complex(["a","b","c"], [["a","b","c"]])
        j = lc.indices
        @test largest_isoblock(lc, [], [], []) == collect(1:lc.ncells)
        S, r = largest_isoblock(lc, [], [1], [1]; details=true)
        @test isempty(S) && r.status == :infeasible && r.value == r.upper == 0
        S, r = largest_isoblock(lc, [], [], 1:lc.ncells; details=true)
        @test isempty(S) && r.status == :optimal
        @test occursin("status", sprint(show, MIME"text/plain"(), r))

        # Invalid input

        @test_throws ArgumentError largest_isoblock(lc, [], [], []; weight=zeros(lc.ncells))
        @test_throws ArgumentError largest_isoblock(lc, [], [], []; restarts=-1)
        @test_throws ArgumentError largest_isoblock(lc, [], ["nonsense"], [])
        @test_throws ArgumentError largest_isoblock(lc, [], [1, "a"], [])
        @test_throws ArgumentError largest_isoblock(lc, [[j["a"], j["abc"]]], [], [])
        @test_throws ArgumentError largest_isoblock(lc, [[j["a"], j["ab"]], [j["ab"], j["abc"]]], [], [])
        @test_throws ArgumentError IsoblockDetails(0, 0, :given)

        # Indices out of range and Bool vectors are rejected, and the
        # messages name the function which was called

        @test_throws ArgumentError largest_isoblock(lc, [], [lc.ncells + 1], [])
        @test_throws ArgumentError largest_isoblock(lc, [], [0], [])
        @test_throws ArgumentError largest_isoblock(lc, [], trues(3), [])
        msg = "largest_isoblock: The multivectors overlap in cell $(j["ab"])"
        @test_throws ArgumentError(msg) largest_isoblock(lc, [[j["a"], j["ab"]],
                                                              [j["ab"], j["abc"]]], [], [])
    end

    @testset "invariant_part" begin

        # Agreement with morse_sets and morse_interval

        rng = MersenneTwister(12)
        for trial in 1:30
            lc = random_simplicial(rng)
            mvf = random_mvf(lc, rng)
            V = full_partition(lc, mvf)
            ms = morse_sets(lc, V)
            isempty(ms) && continue
            @test invariant_part(lc, mvf, collect(1:lc.ncells)) == sort(morse_interval(lc, V, ms))
            for m in ms
                @test invariant_part(lc, mvf, m) == sort(m)
            end
        end

        # Criticality is decided by the whole multivector

        lc = create_simplicial_complex(["a","b"], [["a","b"]])
        i = lc.indices
        @test invariant_part(lc, [[i["a"], i["ab"]]], [i["a"], i["ab"]]) == Int[]
        @test invariant_part(lc, [[i["a"], i["ab"]]], [i["a"]]) == Int[]
        @test invariant_part(lc, [[i["a"], i["ab"]]], 1:lc.ncells) == [i["b"]]
        lc = create_simplicial_complex(["a","b","c"], [["a","b"],["b","c"]])
        i = lc.indices
        star = [i["b"], i["ab"], i["bc"]]
        @test invariant_part(lc, [star], [i["ab"]]) == [i["ab"]]

        # In a set which is not locally closed, the flow jumps from abd to d,
        # and the cycle abd -> d -> abe -> ab -> abd leaves both multivectors

        lc = create_simplicial_complex(["a","b","d","e"], [["a","b","d"],["a","b","e"]])
        i = lc.indices
        S = [i["abd"], i["ab"], i["d"], i["abe"]]
        @test invariant_part(lc, [[i["abd"], i["ab"]], [i["d"], i["abe"]]], S) == sort(S)

        # The example from the manual

        lc, mvf = example_forman2d()
        A = ["ADE","EF","HI","F","G","I","J","FG","FI","GJ","IJ"]
        B = ["D","E","BF","FGJ"]
        S = largest_isoblock(lc, mvf, A, B)
        S0 = ["ADE","DEH","EFI","EHI","DE","EF","EH","EI","FG","FI","GJ","HI","IJ",
              "F","G","I","J"]
        @test length(S) == 25
        @test invariant_part(lc, mvf, S) == sort(convert_cells(lc, S0))
        @test conley_index(lc, S) == [0, 1, 0]
    end

    @testset "isoblock_component" begin
        lc = create_simplicial_complex(string.(1:5), [["1","2"],["3","4","5"]])
        i = lc.indices
        S = collect(1:lc.ncells)
        c1 = isoblock_component(lc, [], S, [i["1"]])
        @test c1 == sort([i["1"], i["2"], i["12"]])
        @test isoblock_component(lc, [], S, [i["1"], i["3"]]) == S
        @test length(isoblock_component(lc, [], S)) == lc.ncells - 3
        w = zeros(lc.ncells)
        w[i["12"]] = 5.0
        w[i["3"]] = 1.0
        @test isoblock_component(lc, [], S; weight=w) == c1
        @test_throws ArgumentError isoblock_component(lc, [], [i["1"]], [i["2"]])
        @test_throws ArgumentError isoblock_component(lc, [], S, [lc.ncells + 1])

        # The input has to be an isolating block

        lc = create_simplicial_complex(["a","b","c"], [["a","b"],["b","c"]])
        i = lc.indices
        mvf = [[i["b"], i["bc"]]]
        @test_throws ArgumentError isoblock_component(lc, mvf, [i["bc"]])
        @test isoblock_component(lc, mvf, [i["a"], i["ab"]]) == sort([i["a"], i["ab"]])
        t = create_simplicial_complex(["a","b","c"], [["a","b","c"]])
        @test_throws ArgumentError isoblock_component(t, [], [t.indices["a"], t.indices["abc"]])

        # Components of a block are blocks again

        rng = MersenneTwister(4)
        for trial in 1:30
            lc = random_simplicial(rng)
            mvf = random_mvf(lc, rng)
            _, B = random_AB(rng, lc.ncells)
            S = largest_isoblock(lc, mvf, Int[], B)
            isempty(S) && continue
            C = isoblock_component(lc, mvf, S)
            @test !isempty(C) && issubset(C, S)
            @test lefschetz_is_locally_closed(lc, C) && is_compatible(C, full_partition(lc, mvf))
        end
    end

    @testset "Cell measures" begin
        @test ConleyDynamics.cell_vector_area([[0.0,0.0,0.0],[3.0,0.0,0.0],[0.0,4.0,0.0]]) ≈ 6.0
        @test ConleyDynamics.cell_vector_area([[0.0,0,0,0],[0.0,3,0,0],[0.0,0,0,4]]) ≈ 6.0
        @test ConleyDynamics.cell_tet_volume([0.,0,0],[1.,0,0],[0.,1,0],[0.,0,1]) ≈ 1/6
        @test ConleyDynamics.cell_tet_volume([0.,0,0,0],[0.,2,0,0],[0.,0,3,0],[0.,0,0,1]) ≈ 1.0

        # A frustum, with a unit square at the bottom and a square of
        # side two at the top, has volume 7/3

        P = [[x * (1 + z), y * (1 + z), z] for x in (0.0, 1.0) for y in (0.0, 1.0)
                                           for z in (0.0, 1.0)]
        @test ConleyDynamics.cell_hex_volume(P) ≈ 7 / 3

        # The cyclic order of a quadrilateral comes from its edges, and
        # a nonconvex quadrilateral gets its own area

        lc, coords = create_cubical_rectangle(1, 1)
        q = findfirst(==(2), lc.dimensions)
        @test cell_measures(lefschetz_to_euclidean(lc, coords), [q])[1] ≈ 1.0
        cnc = [p == [1.0, 1.0] ? [0.3, 0.3] : p for p in coords]
        @test cell_measures(lefschetz_to_euclidean(lc, cnc), [q])[1] ≈ 0.3

        # The measures add up to the size of the domain

        ec = create_simplicial_rectangle(4, 3; euclidean=true)
        xs = [p[1] for c in ec.coords for p in c]
        ys = [p[2] for c in ec.coords for p in c]
        area = (maximum(xs) - minimum(xs)) * (maximum(ys) - minimum(ys))
        @test sum(cell_measures(ec)[ec.dimensions .== 2]) ≈ area
        lc, coords = create_cubical_box(3, 2, 2)
        rng = MersenneTwister(3)
        cP = [all(x -> 0.0 < x < 1.0, c) ? c .+ 0.02 .* (2 .* rand(rng, 3) .- 1) : c
              for c in convert_spatial_coordinates(coords, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0])]
        eb = lefschetz_to_euclidean(lc, cP)
        @test sum(cell_measures(eb)[eb.dimensions .== 3]) ≈ 1.0

        # The vertices of a hexahedron can be listed in any order

        cperm = [eb.dimensions[c] == 3 ? eb.coords[c][randperm(rng, 8)] : eb.coords[c]
                 for c in 1:eb.ncells]
        ep = EuclideanComplex(eb.labels, eb.dimensions, eb.boundary, cperm)
        @test cell_measures(ep) ≈ cell_measures(eb)
        b4 = lefschetz_to_euclidean(lc, [vcat(p, 0.0) for p in coords])
        @test_throws ArgumentError cell_measures(b4, [findfirst(==(3), b4.dimensions)])
    end

    @testset "Weights" begin
        ec = create_simplicial_rectangle(4, 3; euclidean=true)
        n = ec.ncells
        wm = ConleyDynamics.isoblock_raw_weights(ec, :measure, "test")
        @test all(wm[ec.dimensions .!= 2] .== 0) && all(wm[ec.dimensions .== 2] .> 0)
        w, w0, scale, K = ConleyDynamics.isoblock_weights(wm)
        @test K == n + 1 && w == K .* w0 .+ 1 && maximum(w0) == 10^6
        w, w0, scale, K = ConleyDynamics.isoblock_weights([0.0, 2.0, 3.0])
        @test w0 == [0, 2, 3] && K == 4 && scale == 1
        @test_logs (:warn,) ConleyDynamics.isoblock_weights([0.0; fill(2.0^55, 10)])
        @test_logs (:warn, r"2\^59") ConleyDynamics.isoblock_weights(fill(2.0^58, 3))
        lcp = create_simplicial_complex(["a","b"], [["a","b"]])
        @test_throws ArgumentError largest_isoblock(lcp, [], [], []; weight=:measure)
        @test_throws ArgumentError largest_isoblock(lcp, [], [], []; weight=[1, -1, 1])
        @test_throws ArgumentError largest_isoblock(lcp, [], [], []; weight=:nonsense)
        @test_throws ArgumentError largest_isoblock(lcp, [], [], []; weight=Any[1, "a", 1])
        @test largest_isoblock(lcp, [], [], []; weight=Any[1, 2.5, 1]) == [1, 2, 3]

        # Real weights are optimal for the trivial field

        rng = MersenneTwister(11)
        lc = create_simplicial_complex(string.(1:5), [["1","2","3"],["2","3","4"],["4","5"]])
        for trial in 1:15
            w = 3 .* rand(rng, lc.ncells)
            if trial % 5 == 0
                w[rand(rng, 1:lc.ncells, 4)] .= 0
            end
            B = sort(randperm(rng, lc.ncells)[1:rand(rng, 0:3)])
            opt = brute_isoblock(lc, [[c] for c in 1:lc.ncells], Int[], B, w)
            S, res = largest_isoblock(lc, [], Int[], B; weight=w, details=true)
            @test res.value ≈ opt rtol=1e-5
            @test res.status == :optimal
        end

        # Ties are broken in favor of more cells, and
        # function weights can select cells

        lc = create_simplicial_complex(["a","b","c"], [["a","b"],["b","c"]])
        w = zeros(lc.ncells)
        w[lc.indices["a"]] = 1.0
        S, r = largest_isoblock(lc, [], [], []; weight=w, details=true)
        @test length(S) == lc.ncells && r.value == r.upper == 1
        _, r = largest_isoblock(ec, [], [], []; weight=c -> ec.dimensions[c] == 2, details=true)
        @test r.value == count(==(2), ec.dimensions)
    end
end
