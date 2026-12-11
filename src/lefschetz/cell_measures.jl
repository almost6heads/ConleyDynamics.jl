export cell_measures

"""
    cell_measures(ec::EuclideanComplex, [cells=1:ec.ncells])

Determine the measures of the cells of a Euclidean complex.

The input argument `ec` contains the Euclidean complex, and `cells`
lists the cell indices whose measure is needed. The function returns
a `Vector{Float64}` with the `k`-dimensional measure of every given
`k`-cell, namely one for vertices, the length of edges, the area of triangles
and quadrilaterals, and the volume of tetrahedra and hexahedra.

Lengths, areas, and the volumes of tetrahedra are computed in any
ambient dimension. The area of a quadrilateral is the area of the
polygon which is bounded by its four edges, so that it is correct also
for planar quadrilaterals which are not convex. Hexahedra need ambient
dimension 3, and their volume is the exact volume of the trilinear image
of the unit cube. The order of their vertices is determined from their
edges, so that the coordinates of a cell can be listed in any order.
"""
function cell_measures(ec::EuclideanComplex, cells=1:ec.ncells)
    #
    # Determine the measures of the cells of a Euclidean complex
    #
    m = zeros(length(cells))
    for (i, c) in enumerate(cells)
        P = ec.coords[c]
        k = ec.dimensions[c]
        if k == 0
            m[i] = 1.0
        elseif k == 1
            m[i] = sqrt(sum(abs2, P[2] - P[1]))
        elseif k == 2
            if length(P) == 3
                m[i] = cell_vector_area(P)
            elseif length(P) == 4
                m[i] = cell_vector_area(cell_quad_cycle(ec, c))
            else
                throw(ArgumentError("cell_measures: The 2-cell $(ec.labels[c]) " *
                                    "is neither a triangle nor a quadrilateral"))
            end
        elseif k == 3
            if length(P) == 4
                m[i] = cell_tet_volume(P[1], P[2], P[3], P[4])
            elseif length(P) == 8
                if length(P[1]) != 3
                    throw(ArgumentError("cell_measures: Hexahedra need " *
                                        "ambient dimension 3"))
                end
                m[i] = cell_hex_volume(cell_hex_order(ec, c))
            else
                throw(ArgumentError("cell_measures: The 3-cell $(ec.labels[c]) " *
                                    "is neither a tetrahedron nor a hexahedron"))
            end
        else
            throw(ArgumentError("cell_measures: Cell dimensions above 3 " *
                                "are not supported"))
        end
    end
    return m
end

#
# Internal helper functions for the cell measures
#

function cell_vector_area(pts)
    #
    # Determine the area of the polygon which is traversed in the given
    # cyclic vertex order, in any ambient dimension. This is the norm of
    # the vector area, i.e., of the bivector (1/2) Σ p_i ∧ p_{i+1}. For
    # a planar polygon this is its area, also if it is not convex. In
    # dimension 3 it is half the norm of the sum of the cross products.
    #
    d  = length(pts[1])
    np = length(pts)
    B  = zeros(d, d)
    for i in 1:np
        a = pts[i]
        b = pts[mod1(i+1, np)]
        for j in 1:d
            for k in j+1:d
                B[j,k] += a[j] * b[k] - a[k] * b[j]
            end
        end
    end
    return sqrt(sum(abs2, B)) / 2
end

function cell_quad_cycle(ec::EuclideanComplex, c::Int)
    #
    # Return the coordinates of the vertices of the quadrilateral c in
    # the cyclic order of its boundary, as determined by its four edges
    #
    facets = ec.boundary.columns::Vector{Vector{Int}}
    edges  = [facets[e] for e in facets[c]]
    if (length(edges) != 4) || !all(e -> length(e) == 2, edges)
        throw(ArgumentError("cell_measures: The 2-cell $(ec.labels[c]) " *
                            "does not have four edges"))
    end

    cyc  = [edges[1][1], edges[1][2]]
    used = falses(4)
    used[1] = true
    while length(cyc) < 4
        i = findfirst(k -> !used[k] && (cyc[end] in edges[k]), 1:4)
        if i === nothing
            throw(ArgumentError("cell_measures: The edges of $(ec.labels[c]) " *
                                "do not form a cycle"))
        end
        used[i] = true
        if edges[i][1] == cyc[end]
            push!(cyc, edges[i][2])
        else
            push!(cyc, edges[i][1])
        end
    end

    return [ec.coords[v][1] for v in cyc]
end

function cell_hex_order(ec::EuclideanComplex, c::Int)
    #
    # Return the coordinates of the vertices of the hexahedron c in
    # binary order, i.e., the corner (a,b,c) has the index 4a + 2b + c + 1.
    # The order is determined from the edge graph of the hexahedron, which
    # has to be the graph of a cube. The labeling is unique up to a
    # symmetry of the cube, which does not change the volume.
    #
    facets = ec.boundary.columns::Vector{Vector{Int}}
    fname  = "cell_measures"
    edges  = unique([e for f in facets[c] for e in facets[f]])
    verts  = unique([v for e in edges for v in facets[e]])
    if (length(edges) != 12) || (length(verts) != 8) ||
       !all(e -> length(facets[e]) == 2, edges)
        throw(ArgumentError(fname * ": The 3-cell $(ec.labels[c]) " *
                            "is not a hexahedron"))
    end

    # Determine the neighbors of every vertex in the edge graph

    nbrs = Dict(v => Vector{Int}() for v in verts)
    for e in edges
        p, q = facets[e]
        push!(nbrs[p], q)
        push!(nbrs[q], p)
    end
    if !all(v -> length(nbrs[v]) == 3, verts)
        throw(ArgumentError(fname * ": The edges of $(ec.labels[c]) " *
                            "do not form a cube"))
    end

    # Label the vertices. The corner 000 and its three neighbors are
    # chosen, every other corner is the common neighbor of two labeled
    # corners which is not labeled yet.

    order = zeros(Int, 8)
    order[1] = verts[1]
    order[5], order[3], order[2] = nbrs[verts[1]]
    for (k, i, j) in ((7, 5, 3), (6, 5, 2), (4, 3, 2), (8, 7, 6))
        common = setdiff(intersect(nbrs[order[i]], nbrs[order[j]]), order)
        if length(common) != 1
            throw(ArgumentError(fname * ": The edges of $(ec.labels[c]) " *
                                "do not form a cube"))
        end
        order[k] = common[1]
    end

    return [ec.coords[v][1] for v in order]
end

function cell_tet_volume(a, b, c, d)
    #
    # Determine the volume of a tetrahedron in any ambient
    # dimension from the Gram determinant of its edge vectors
    #
    M = hcat(b - a, c - a, d - a)
    return sqrt(max(cell_det3(M' * M), 0.0)) / 6
end

function cell_det3(M)
    #
    # Determinant of a 3x3 matrix
    #
    return M[1,1] * (M[2,2] * M[3,3] - M[2,3] * M[3,2]) -
           M[1,2] * (M[2,1] * M[3,3] - M[2,3] * M[3,1]) +
           M[1,3] * (M[2,1] * M[3,2] - M[2,2] * M[3,1])
end

function cell_hex_volume(P)
    #
    # Determine the volume of the hexahedron which is the image of the
    # unit cube under the trilinear map through its eight vertices, which
    # are given in binary order, i.e., the corner (a,b,c) has the index
    # 4a + 2b + c + 1. The faces of the hexahedron are bilinear patches,
    # which two neighboring cells share, so that the volumes of the cells
    # of a mesh add up to the volume of the domain. The Jacobian
    # determinant has degree at most two in each variable, and the
    # two-point Gauss rule in each variable is therefore exact.
    #
    g = (0.5 - 0.5 / sqrt(3.0), 0.5 + 0.5 / sqrt(3.0))
    total = 0.0
    for ξ in g
        for η in g
            for ζ in g
                dξ = zeros(3)
                dη = zeros(3)
                dζ = zeros(3)
                for a in 0:1
                    for b in 0:1
                        for c in 0:1
                            v  = P[4*a + 2*b + c + 1]
                            fa = a == 1 ? ξ : 1 - ξ
                            fb = b == 1 ? η : 1 - η
                            fc = c == 1 ? ζ : 1 - ζ
                            sa = a == 1 ? 1.0 : -1.0
                            sb = b == 1 ? 1.0 : -1.0
                            sc = c == 1 ? 1.0 : -1.0
                            dξ .+= sa * fb * fc .* v
                            dη .+= fa * sb * fc .* v
                            dζ .+= fa * fb * sc .* v
                        end
                    end
                end
                total += cell_det3(hcat(dξ, dη, dζ))
            end
        end
    end
    return abs(total) / 8
end
