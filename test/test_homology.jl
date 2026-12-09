using Random

@testset "Homology algorithm variants" begin
    labels = ["A","B","C","D","E","F"]
    simplices = [["A","B"],["A","C"],["B","C"],["B","D"],["D","E","F"]]
    sc = create_simplicial_complex(labels, simplices)

    # All three algorithms should agree on the same complex
    @test homology(sc, algorithm="matrix") == [1, 1, 0]
    @test homology(sc, algorithm="morse")  == [1, 1, 0]
    @test homology(sc, algorithm="pmorse") == [1, 1, 0]

    # Torus: all algorithms agree
    torus = simplicial_torus(2)
    @test homology(torus, algorithm="matrix") == [1, 2, 1]
    @test homology(torus, algorithm="morse")  == [1, 2, 1]
    @test homology(torus, algorithm="pmorse") == [1, 2, 1]
end

@testset "Relative homology" begin
    labels = ["A","B","C","D","E","F"]
    simplices = [["A","B"],["A","C"],["B","C"],["B","D"],["D","E","F"]]
    sc = create_simplicial_complex(labels, simplices)

    # Empty subcomplex gives same as absolute homology
    @test relative_homology(sc, String[]) == homology(sc)

    # Relative homology of the full complex over itself is all zeros
    @test all(relative_homology(sc, sc.labels) .== 0)

    # clomo pair and relative_homology agree with conley_index
    cl1, mo1 = lefschetz_clomo_pair(sc, ["F"])
    @test relative_homology(sc, cl1, mo1) == conley_index(sc, ["F"])

    cl2, mo2 = lefschetz_clomo_pair(sc, ["DEF"])
    @test relative_homology(sc, cl2, mo2) == conley_index(sc, ["DEF"])
end

@testset "Persistent homology" begin
    labels = ["A","B","C","D","E","F"]
    simplices = [["A","B"],["A","C"],["B","C"],["B","D"],["D","E","F"]]
    sc = create_simplicial_complex(labels, simplices)

    filtration = [1,1,1,2,2,2,1,1,1,3,2,2,2,4]
    phsingles, phpairs = persistent_homology(sc, filtration)

    # Each dimension must have a list of singles and pairs
    @test length(phsingles) == sc.dim + 1
    @test length(phpairs)   == sc.dim + 1

    # All birth/death pairs must satisfy birth < death
    for dim_pairs in phpairs
        for (b, d) in dim_pairs
            @test b < d
        end
    end
end

@testset "Homology edge cases" begin
    # Single vertex
    lc_pt = create_simplicial_complex(["v"], Vector{Vector{String}}())
    @test homology(lc_pt) == [1]

    # Two disconnected vertices
    lc_2pt = create_simplicial_complex(["u","v"], Vector{Vector{String}}())
    @test homology(lc_2pt) == [2]
end

@testset "Homology of subcomplex" begin
    # A dimension-1 path complex: subsets that don't reach the ambient
    # top dimension used to throw a BoundsError
    labels = ["a","b","c"]
    simplices = [["a","b"],["b","c"]]
    lc = create_simplicial_complex(labels, simplices)

    @test homology(lc, ["a"])          == [1, 0]
    @test homology(lc, ["a","b"])      == [2, 0]
    @test homology(lc, ["a","b","c"])  == [3, 0]
    @test homology(lc, ["a","b","ab"]) == [1, 0]

    # A dimension-2 complex, with a subcomplex whose dimension lands
    # strictly between 0 and lc.dim, to exercise the zero-padding
    # in the middle of the Betti vector
    labels2 = ["A","B","C","D","E","F"]
    simplices2 = [["A","B"],["A","C"],["B","C"],["B","D"],["D","E","F"]]
    lc2 = create_simplicial_complex(labels2, simplices2)

    @test lc2.dim == 2
    @test homology(lc2, ["B","D","BD"]) == [1, 0, 0]
end

@testset "Morse reductions with many critical cells" begin
    # Square grids with every other square removed in both directions,
    # so that the Morse matching has to choose many critical cells
    for (n, p) in ((12, 2), (10, 0), (8, 3))
        lc, coords = create_cubical_rectangle(n, n, p=p)
        squares = findall(isequal(2), lc.dimensions)
        keep = [s for (k, s) in enumerate(squares) if !(isodd((k-1) % n) && isodd((k-1) ÷ n))]
        lcc = lefschetz_closed_subcomplex(lc, lefschetz_closure(lc, keep))
        betti = homology(lcc, algorithm="matrix")
        @test betti[2] > 5
        @test homology(lcc, algorithm="morse") == betti
        @test homology(lcc, algorithm="pmorse") == betti
        # Persistent homology with a few large levels. The algorithms
        # may list the persistence intervals in different orders.
        sorted(ph) = (sort.(ph[1]), sort.(ph[2]))
        for K in (2, 3, 5)
            fv0 = [1 + mod(7919 * c, K) for c in 1:lcc.ncells]
            lcs, fv = lefschetz_filtration(lcc, fv0)
            ph = sorted(persistent_homology(lcs, fv, algorithm="matrix"))
            @test sorted(persistent_homology(lcs, fv, algorithm="morse")) == ph
            @test sorted(persistent_homology(lcs, fv, algorithm="pmorse")) == ph
        end
    end
end

@testset "Homology and cohomology generators" begin

    # Brute-force checks, defined inside the test set so that they do
    # not leak into the other test files

    function field_rank(mat::Matrix, p::Int)
        #
        # Rank of a dense matrix over GF(p) for p > 0, or over the
        # rationals for p = 0, by Gaussian elimination
        #
        if p > 0
            a = mod.(mat, p)
        else
            a = Rational{BigInt}.(mat)
        end
        nr, nc = size(a)
        rank = 0
        for j in 1:nc
            piv = findfirst(i -> !iszero(a[i,j]), rank+1:nr)
            piv === nothing && continue
            piv += rank
            rank += 1
            a[rank,:], a[piv,:] = a[piv,:], a[rank,:]
            if p > 0
                inv = invmod(a[rank,j], p)
            else
                inv = 1 // a[rank,j]
            end
            for i in 1:nr
                if (i != rank) && !iszero(a[i,j])
                    a[i,:] = a[i,:] - (a[i,j] * inv) * a[rank,:]
                    if p > 0
                        a[i,:] = mod.(a[i,:], p)
                    end
                end
            end
        end
        return rank
    end

    function check_generators(lc, subc, betti, hgens, cgens)
        #
        # Check that the generators are supported in subc, that they
        # are cycles and cocycles of the subcomplex, and that their
        # pairing is nonsingular in every dimension
        #
        p     = lc.boundary.char
        bnd   = full_from_sparse(lc.boundary)
        insub = falses(lc.ncells)
        insub[subc] .= true
        ok = length(hgens) == length(cgens) == length(betti)
        for k in 1:length(betti)
            h  = full_from_sparse(hgens[k])
            c  = full_from_sparse(cgens[k])
            dh = bnd * h
            dc = transpose(bnd) * c
            if p > 0
                dh = mod.(dh, p)
                dc = mod.(dc, p)
            end
            ok &= (size(h, 2) == betti[k]) && (size(c, 2) == betti[k])
            ok &= all(iszero, h[.!insub, :]) && all(iszero, c[.!insub, :])
            ok &= all(iszero, dh[insub, :]) && all(iszero, dc[insub, :])
            ok &= field_rank(Matrix(transpose(c) * h), p) == betti[k]
        end
        return ok
    end

    function random_simplicial(rng, p)
        nv = rand(rng, 4:7)
        labels = string.(1:nv)
        tops = Vector{Vector{String}}()
        for _ in 1:rand(rng, 2:5)
            d = rand(rng, 2:min(4, nv))
            push!(tops, labels[sort(randperm(rng, nv)[1:d])])
        end
        return create_simplicial_complex(labels, unique(tops), p=p)
    end

    @testset "Closed surfaces" begin
        cases = [(simplicial_torus(0), [1, 2, 1]),
                 (simplicial_klein_bottle(0), [1, 1, 0]),
                 (simplicial_klein_bottle(2), [1, 2, 1]),
                 (simplicial_projective_plane(2), [1, 1, 1]),
                 (simplicial_projective_plane(3), [1, 0, 0])]
        for (lc, betti) in cases
            allcells = collect(1:lc.ncells)
            for alg in ("morse", "matrix")
                hg = homology_generators(lc, algorithm=alg)
                cg = cohomology_generators(lc, algorithm=alg)
                @test check_generators(lc, allcells, betti, hg, cg)
            end
        end
    end

    @testset "Random locally closed sets and pairs" begin
        rng = MersenneTwister(7)
        for trial in 1:40
            p  = [0, 2, 3][1 + trial % 3]
            lc = random_simplicial(rng, p)
            n  = lc.ncells
            K  = sort(randperm(rng, n)[1:rand(rng, 1:n)])
            L  = lefschetz_closure(lc, sort(randperm(rng, n)[1:rand(rng, 0:2)]))
            L  = intersect(L, lefschetz_closure(lc, K))
            if isempty(L)
                L0 = Int[]
            else
                L0 = L[1:rand(rng, 1:length(L))]
            end
            subc = setdiff(lefschetz_closure(lc, K), lefschetz_closure(lc, L0))
            isempty(subc) && continue
            subc = sort(subc)

            # Generators of the locally closed set and of the pair

            alg = isodd(trial) ? "morse" : "matrix"
            betti = homology(lc, subc)
            hg = homology_generators(lc, subc, algorithm=alg)
            cg = cohomology_generators(lc, subc, algorithm=alg)
            @test check_generators(lc, subc, betti, hg, cg)

            @test relative_homology(lc, K, L0) == betti
            hg = homology_generators(lc, K, L0, algorithm=alg)
            cg = cohomology_generators(lc, K, L0, algorithm=alg)
            @test check_generators(lc, subc, betti, hg, cg)
        end
    end

    @testset "Labels and edge cases" begin
        lc = simplicial_torus(2)
        n  = lc.ncells

        # Label input gives the same generators as index input

        subc = lefschetz_lchull(lc, [1, n])
        hg  = homology_generators(lc, subc)
        hgl = homology_generators(lc, lc.labels[subc])
        @test all(sparse_is_equal(hg[k], hgl[k]) for k in 1:3)
        sub0 = lefschetz_closure(lc, [n])[1:2]
        cg   = cohomology_generators(lc, [n], sub0)
        cgl  = cohomology_generators(lc, lc.labels[[n]], lc.labels[sub0])
        @test all(sparse_is_equal(cg[k], cgl[k]) for k in 1:3)

        # Empty sets give generator matrices without columns

        @test [g.ncol for g in homology_generators(lc, Int[])] == [0, 0, 0]
        @test [g.ncol for g in cohomology_generators(lc, [1], [1])] == [0, 0, 0]
        @test all(g.nrow == n for g in cohomology_generators(lc, Int[]))

        # Invalid input

        @test_throws ArgumentError homology_generators(lc, algorithm="other")
        @test_throws ArgumentError cohomology_generators(lc, [1], algorithm="x")
        @test_throws ArgumentError homology_generators(lc, [n, 1])
        @test_throws ArgumentError cohomology_generators(lc, [n, 1])
        @test_throws ArgumentError homology_generators(lc, [1], [n])
        @test_throws ArgumentError cohomology_generators(lc, [1], [n])
    end
end
