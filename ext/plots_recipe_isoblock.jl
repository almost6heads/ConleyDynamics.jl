# -----------------------------------------------------------------------
# IsoblockPlot recipe — isolating block with its invariant part, exit
# set, and the multivectors which meet the sets A and B. It uses the
# helpers _mvf_region_polygons and _avg_edge_length of plots_recipe_mvf.jl.
# -----------------------------------------------------------------------

function _isoblock_regions(ec::EuclideanComplex, mvs::Vector{Vector{Int}}, r::Float64)
    #
    # Collect the region polygons of several multivectors
    #
    xs, ys = Float64[], Float64[]
    for mv in mvs
        x, y = _mvf_region_polygons(ec, mv, r)
        append!(xs, x)
        append!(ys, y)
    end
    return xs, ys
end

function _isoblock_part(mv::Vector{Int}, inS::BitVector)
    #
    # Return 0 if the multivector lies outside S, 2 if it lies
    # in S, and 1 if it is split, i.e., only partly in S
    #
    k = count(c -> inS[c], mv)
    if k == 0
        return 0
    elseif k == length(mv)
        return 2
    else
        return 1
    end
end

@recipe function f(data::IsoblockPlot)
    ec  = data.complex
    n   = ec.ncells
    col = map(c -> parse(Colorant, c), ConleyDynamics.ISOBLOCK_COLORS)
    inS = falses(n)
    inS[data.set] .= true
    inI = falses(n)
    inI[data.inv] .= true
    r   = data.tubefac * _avg_edge_length(ec)

    aspect_ratio            --> :equal
    framestyle              --> :none
    legend                  --> :outerbottom
    legend_column           --> -1
    foreground_color_legend --> nothing

    # --- Faint complex ---
    xs, ys = Float64[], Float64[]
    for k in 1:n
        ec.dimensions[k] == 1 || continue
        p, q = ec.coords[k]
        push!(xs, p[1], q[1], NaN)
        push!(ys, p[2], q[2], NaN)
    end
    @series begin
        seriestype := :path
        linecolor  := colorant"gray50"
        linealpha  := 0.6
        linewidth  := 0.7
        label      := ""
        xs, ys
    end

    # --- Multivector regions, one series per role ---
    # A multivector which is only partly in S is drawn hatched as "split".
    # This only happens if S is not an isolating block.
    isout(mv)   = _isoblock_part(mv, inS) == 0
    isblock(mv) = (_isoblock_part(mv, inS) == 2) && (_isoblock_part(mv, inI) < 2)
    isinv(mv)   = (_isoblock_part(mv, inS) == 2) && (_isoblock_part(mv, inI) == 2)
    issplit(mv) = _isoblock_part(mv, inS) == 1
    roles = ((:other, "outside", isout,   0.35, :solid),
             (:block, "block",   isblock, 0.55, :solid),
             (:inv,   "Inv S",   isinv,   0.8,  :solid),
             (:block, "split",   issplit, 0.9,  :x))
    for (role, name, sel, alpha, fs) in roles
        xs, ys = _isoblock_regions(ec, filter(sel, data.mvs), r)
        isempty(xs) && continue
        @series begin
            seriestype := :shape
            fillcolor  := col[role]
            fillalpha  := alpha
            if fs != :solid
                fillstyle := fs
            end
            linecolor  := col[role]
            linewidth  := (fs == :solid ? 0 : 1)
            label      := name
            xs, ys
        end
    end

    # --- Exit set, i.e., the closure minus S, drawn as cells ---
    if !isempty(data.set)
        _, mo = lefschetz_clomo_pair(ec, data.set)
        ex, ey = Float64[], Float64[]
        for k in mo
            ec.dimensions[k] == 1 || continue
            p, q = ec.coords[k]
            push!(ex, p[1], q[1], NaN)
            push!(ey, p[2], q[2], NaN)
        end
        vx = [ec.coords[k][1][1] for k in mo if ec.dimensions[k] == 0]
        vy = [ec.coords[k][1][2] for k in mo if ec.dimensions[k] == 0]
        if !isempty(ex)
            @series begin
                seriestype := :path
                linecolor  := col[:exit]
                linewidth  := 2.5
                label      := "exit set"
                ex, ey
            end
        end
        if !isempty(vx)
            @series begin
                seriestype        := :scatter
                markercolor       := col[:exit]
                markersize        := 3.5
                markerstrokewidth := 0
                label             := isempty(ex) ? "exit set" : ""
                vx, vy
            end
        end
    end

    # --- Multivectors which meet A (outlined, so that the colors of the
    # block stay visible) or B (outlined and hatched) ---
    for (role, cells) in ((:A, data.A), (:B, data.B))
        isempty(cells) && continue
        hit = falses(n)
        hit[cells] .= true
        xs, ys = _isoblock_regions(ec, filter(mv -> any(c -> hit[c], mv), data.mvs), 1.4*r)
        @series begin
            seriestype := :shape
            fillcolor  := col[role]
            if role == :B
                fillstyle := :/
                fillalpha := 0.9
            else
                fillalpha := 0.0
            end
            linecolor  := col[role]
            linewidth  := 1.5
            label      := string(role)
            xs, ys
        end
    end
end

# -----------------------------------------------------------------------
# Convenience functions
# -----------------------------------------------------------------------

function _isoblock_plotdata(ec::EuclideanComplex, S::AbstractVector,
                            A::AbstractVector, B::AbstractVector,
                            mvf::AbstractVector, inv, tubefac::Real)
    #
    # Collect the data of an isolating block plot
    #
    fname = "plot_isoblock"
    ConleyDynamics._check_coords2d(ec, fname)
    SI = ConleyDynamics.isoblock_cells(ec, S, fname)
    mvfI = ConleyDynamics.isoblock_cellsubsets(ec, mvf, fname)
    mvs, _ = ConleyDynamics.isoblock_partition(ec, mvfI, fname)
    if inv === :auto
        invI = invariant_part(ec, mvfI, SI)
    elseif inv === nothing
        invI = Vector{Int}()
    else
        invI = ConleyDynamics.isoblock_cells(ec, inv, fname)
    end
    AI = ConleyDynamics.isoblock_cells(ec, A, fname)
    BI = ConleyDynamics.isoblock_cells(ec, B, fname)
    return IsoblockPlot(ec, SI, invI, AI, BI, mvs, Float64(tubefac))
end

function ConleyDynamics.plot_isoblock(ec::EuclideanComplex, S::AbstractVector;
                                      mvf::AbstractVector=Vector{Int}[],
                                      A::AbstractVector=Int[],
                                      B::AbstractVector=Int[],
                                      inv=:auto,
                                      tubefac::Real=0.08,
                                      kwargs...)
    data = _isoblock_plotdata(ec, S, A, B, mvf, inv, tubefac)
    return Plots.plot(data; kwargs...)
end

function ConleyDynamics.plot_isoblock!(p::Union{Plots.Plot,Plots.Subplot},
                                       ec::EuclideanComplex, S::AbstractVector;
                                       mvf::AbstractVector=Vector{Int}[],
                                       A::AbstractVector=Int[],
                                       B::AbstractVector=Int[],
                                       inv=:auto,
                                       tubefac::Real=0.08,
                                       kwargs...)
    data = _isoblock_plotdata(ec, S, A, B, mvf, inv, tubefac)
    return Plots.plot!(p, data; kwargs...)
end

function ConleyDynamics.plot_isoblock!(ec::EuclideanComplex, S::AbstractVector; kwargs...)
    return ConleyDynamics.plot_isoblock!(Plots.current(), ec, S; kwargs...)
end
