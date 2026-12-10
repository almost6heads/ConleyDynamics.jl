#
# Internal helper functions for circular coordinates: The integral
# lift of a cocycle, the edge lists of the 1-skeleton, the harmonic
# smoothing by conjugate gradients, and the circular means over the
# vertices of the cells
#
# The method follows de Silva, Morozov, Vejdemo-Johansson (Discrete
# Comput. Geom., 2011). An integral 1-cocycle alpha is replaced by the
# cohomologous real cocycle alpha + delta f of least weighted norm, and
# the circular coordinate of a vertex v is f(v) mod 1. Along every edge
# from v to w, the coordinate then changes by alpha(e) + f(w) - f(v)
# modulo one, so that it winds around the circle alpha(z) times along
# an integral cycle z.
#

function circ_lift_scalar(s, p::Int)
    #
    # Lift a field element to a representative over the integers or
    # the rationals. For p > 0 the representative lies in (-p/2, p/2],
    # for p = 0 the rational number is returned unchanged
    #
    if p == 0
        return Rational{Int}(s)
    end

    m = mod(Int(s), p)
    if 2 * m > p
        m = m - p
    end
    return m
end

function circ_mod1(x::Float64)
    #
    # Reduce a real number modulo one to the interval [0,1). The
    # function mod alone returns 1.0 for tiny negative numbers
    #
    y = mod(x, 1.0)
    if y >= 1.0
        y = 0.0
    end
    return y
end

function circ_edge_lists(lc::AbstractComplex, subcI::Vector{Int},
                         fname::String)
    #
    # Determine the vertices and edges of a closed subcomplex, together
    # with the two vertices of every edge. The boundary of every edge
    # has to be w - v for two vertices v and w. The function returns
    # the vertices, a vector which maps every cell to its vertex index,
    # the edges, and the vertices v and w of the edges as vertex indices
    #
    p   = lc.boundary.char
    bnd = lc.boundary

    # Number the vertices of the subcomplex

    verts  = [k for k in subcI if lc.dimensions[k] == 0]
    vindex = zeros(Int, lc.ncells)
    for (m, k) in enumerate(verts)
        vindex[k] = m
    end

    # Find the two vertices of every edge

    edges  = [k for k in subcI if lc.dimensions[k] == 1]
    eminus = zeros(Int, length(edges))
    eplus  = zeros(Int, length(edges))
    for (m, k) in enumerate(edges)
        faces = bnd.columns[k]
        coefs = [circ_lift_scalar(c, p) for c in bnd.entries[k]]
        if (length(faces) != 2) || !(sort(coefs) == [-1, 1])
            throw(ArgumentError(fname * ": The boundary of every edge " *
                                "has to be the difference of two vertices"))
        end
        if coefs[1] == 1
            eplus[m]  = vindex[faces[1]]
            eminus[m] = vindex[faces[2]]
        else
            eplus[m]  = vindex[faces[2]]
            eminus[m] = vindex[faces[1]]
        end
    end

    # Return the results

    return verts, vindex, edges, eminus, eplus
end

function circ_integral_cocycle(lc::AbstractComplex, subcI::Vector{Int},
                               alpha::Vector, fname::String)
    #
    # Lift a 1-cocycle over the field of the Lefschetz complex to an
    # integral 1-cocycle on a closed subcomplex. Over GF(p) the values
    # are lifted to (-p/2, p/2], over the rationals the cocycle is
    # multiplied by the least common multiple of its denominators and
    # divided by the greatest common divisor of the resulting values.
    # The function returns the integral values on all cells, which
    # vanish outside the edges of the subcomplex, and the scale factor
    #
    p   = lc.boundary.char
    bnd = lc.boundary

    # Lift the values on the edges

    alphaQ = zeros(Rational{Int}, lc.ncells)
    for k in subcI
        lc.dimensions[k] == 1 || continue
        if (p > 0) && !isinteger(alpha[k])
            throw(ArgumentError(fname * ": Over GF(p) the cochain " *
                                "values have to be integers"))
        end
        alphaQ[k] = circ_lift_scalar(alpha[k], p)
    end

    # Scale to integers. The least common multiple of the denominators
    # can overflow for very large denominators

    scale  = 1
    alphaZ = Int[]
    try
        for k in subcI
            scale = lcm(scale, denominator(alphaQ[k]))
        end
        alphaZ = [Int(numerator(scale * a)) for a in alphaQ]
    catch err
        err isa OverflowError || rethrow()
        throw(ArgumentError(fname * ": The denominators of the " *
                            "cochain are too large"))
    end

    # Over the rationals, divide by the greatest common divisor, so
    # that all positive multiples of a cocycle give the same result

    if p == 0
        g = 0
        for k in subcI
            g = gcd(g, alphaZ[k])
        end
        if g > 1
            alphaZ = div.(alphaZ, g)
            scale  = scale // g
        end
    end

    # Check the cocycle condition over the integers on the 2-cells

    for k in subcI
        lc.dimensions[k] == 2 || continue
        dalpha = Rational{Int}(0)
        for (r, v) in zip(bnd.columns[k], bnd.entries[k])
            dalpha += circ_lift_scalar(v, p) * alphaZ[r]
        end
        if !iszero(dalpha)
            throw(ArgumentError(fname * ": The lift of the cochain " *
                                "is not an integral cocycle"))
        end
    end

    # Return the results

    return alphaZ, scale
end

function circ_dot(x::Vector{Float64}, y::Vector{Float64})
    #
    # Compute the scalar product of two vectors without allocations
    #
    s = 0.0
    for k in eachindex(x)
        s += x[k] * y[k]
    end
    return s
end

function circ_laplacian!(y::Vector{Float64}, x::Vector{Float64},
                         eminus::Vector{Int}, eplus::Vector{Int},
                         weights::Vector{Float64})
    #
    # Apply the weighted graph Laplacian of the 1-skeleton to x
    #
    fill!(y, 0.0)
    for m in eachindex(eminus)
        d = weights[m] * (x[eplus[m]] - x[eminus[m]])
        y[eplus[m]]  += d
        y[eminus[m]] -= d
    end
    return y
end

function circ_harmonic_cg(nv::Int, eminus::Vector{Int}, eplus::Vector{Int},
                          weights::Vector{Float64}, alpha::Vector{Float64};
                          tol::Float64=1e-10, maxiter::Int=0)
    #
    # Find the vertex function f which minimizes the weighted norm of
    # alpha + delta f, where alpha is given on the edges. This is the
    # solution of the singular system L f = -B W alpha with the weighted
    # graph Laplacian L = B W B^T, solved by conjugate gradients with
    # Jacobi preconditioning. The system is consistent, and f is unique
    # up to locally constant functions, which do not change the harmonic
    # cocycle. The function returns f, the number of iterations, and the
    # relative residual
    #
    if maxiter <= 0
        maxiter = max(1000, 2 * nv)
    end

    # Right-hand side and diagonal of the Laplacian

    rhs  = zeros(Float64, nv)
    diag = zeros(Float64, nv)
    for m in eachindex(eminus)
        rhs[eplus[m]]   -= weights[m] * alpha[m]
        rhs[eminus[m]]  += weights[m] * alpha[m]
        diag[eplus[m]]  += weights[m]
        diag[eminus[m]] += weights[m]
    end
    for k in 1:nv
        if diag[k] == 0.0
            diag[k] = 1.0
        end
    end

    # Preconditioned conjugate gradients

    f     = zeros(Float64, nv)
    res   = copy(rhs)
    z     = res ./ diag
    dir   = copy(z)
    ldir  = zeros(Float64, nv)
    rz    = circ_dot(res, z)
    bnorm = sqrt(circ_dot(rhs, rhs))
    rnorm = bnorm
    iter  = 0
    if bnorm == 0.0
        return f, iter, 0.0
    end

    while (rnorm > tol * bnorm) && (iter < maxiter)
        iter += 1
        circ_laplacian!(ldir, dir, eminus, eplus, weights)
        step = rz / circ_dot(dir, ldir)
        for k in 1:nv
            f[k]   += step * dir[k]
            res[k] -= step * ldir[k]
            z[k]    = res[k] / diag[k]
        end
        rznew = circ_dot(res, z)
        ratio = rznew / rz
        for k in 1:nv
            dir[k] = z[k] + ratio * dir[k]
        end
        rz    = rznew
        rnorm = sqrt(circ_dot(res, res))
    end

    # Return the results

    return f, iter, rnorm / bnorm
end

function circ_cell_means(lc::AbstractComplex, subcI::Vector{Int},
                         vindex::Vector{Int}, thetav::Vector{Float64})
    #
    # Extend the circular coordinates from the vertices to all cells of
    # a closed subcomplex, by the circular mean over the vertices of
    # each cell. Cells outside the subcomplex get the value NaN
    #
    bnd = lc.boundary

    # Collect the vertices of every cell, in the order of the dimensions

    cellverts = Vector{Vector{Int}}(undef, lc.ncells)
    order = sort(subcI, by=k -> lc.dimensions[k])
    for k in order
        if lc.dimensions[k] == 0
            cellverts[k] = [k]
        else
            vk = Vector{Int}()
            for r in bnd.columns[k]
                append!(vk, cellverts[r])
            end
            cellverts[k] = unique(vk)
        end
    end

    # Compute the circular means

    theta = fill(NaN, lc.ncells)
    for k in subcI
        cs = 0.0
        sn = 0.0
        for v in cellverts[k]
            cs += cospi(2.0 * thetav[vindex[v]])
            sn += sinpi(2.0 * thetav[vindex[v]])
        end
        theta[k] = circ_mod1(atan(sn, cs) / (2.0 * pi))
    end

    # Return the results

    return theta
end
