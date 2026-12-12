# Two-dimensional Landau collision plotting and animation methods for `VlasovMethodsMakieExt`.

function _landau_fmt(x::Real; digits::Int = 3)
    return string(round(Float64(x); digits))
end

function _landau_runs_tuple(runs)
    if runs isa NamedTuple
        return (runs,)
    end
    t = Tuple(runs)
    isempty(t) && throw(ArgumentError("no Landau run to plot"))
    return t
end

function _landau_label(run, idx::Int)
    return hasproperty(run, :label) ? string(getproperty(run, :label)) : "Run $idx"
end

function _landau_time_span(runs)
    t_lo = minimum(r -> Float64(first(r.t)), runs)
    t_hi = maximum(r -> Float64(last(r.t)), runs)
    t_hi > t_lo || (t_hi = t_lo + 1.0)
    return t_lo, t_hi
end

function _landau_validate_conservation(run)
    n = length(run.t)
    n ≥ 2 || throw(ArgumentError("a Landau run holds at least two times, got $n"))
    length(run.mass) == n || throw(DimensionMismatch(
        "mass holds $(length(run.mass)) values; t holds $n"))
    length(run.energy) == n || throw(DimensionMismatch(
        "energy holds $(length(run.energy)) values; t holds $n"))
    size(run.momentum, 1) == 2 || throw(DimensionMismatch(
        "momentum must have 2 rows, got $(size(run.momentum, 1))"))
    size(run.momentum, 2) == n || throw(DimensionMismatch(
        "momentum holds $(size(run.momentum, 2)) columns; t holds $n"))
    m0 = Float64(run.mass[1])
    e0 = Float64(run.energy[1])
    isfinite(m0) && m0 != 0 ||
        throw(ArgumentError("initial mass must be finite and non-zero, got $m0"))
    isfinite(e0) && e0 != 0 ||
        throw(ArgumentError("initial energy must be finite and non-zero, got $e0"))
    return nothing
end

function _landau_validate_full_run(run)
    _landau_validate_conservation(run)
    n = length(run.t)
    length(run.entropy) == n ||
        throw(DimensionMismatch("entropy holds $(length(run.entropy)) values; t holds $n"))
    length(run.T11) == n ||
        throw(DimensionMismatch("T11 holds $(length(run.T11)); t holds $n"))
    length(run.T22) == n ||
        throw(DimensionMismatch("T22 holds $(length(run.T22)); t holds $n"))
    length(run.M4) == n ||
        throw(DimensionMismatch("M4 holds $(length(run.M4)); t holds $n"))
    dom = Float64(run.domain)
    isfinite(dom) && dom > 0 ||
        throw(ArgumentError("domain must be positive and finite, got $dom"))
    length(run.grid_v) ≥ 2 || throw(ArgumentError("grid_v must hold at least two points"))
    length(run.edges) ≥ 2 || throw(ArgumentError("edges must hold at least two points"))
    return nothing
end

function _landau_drifts(run)
    m0 = Float64(run.mass[1])
    e0 = Float64(run.energy[1])
    p01 = Float64(run.momentum[1, 1])
    p02 = Float64(run.momentum[2, 1])
    dm = [abs(Float64(m) - m0) / abs(m0) for m in run.mass]
    de = [abs(Float64(e) - e0) / abs(e0) for e in run.energy]
    dp = [hypot(Float64(run.momentum[1, k]) - p01, Float64(run.momentum[2, k]) - p02)
          for k in eachindex(run.t)]
    return dm, dp, de
end

function _landau_drift_floor(series_list)
    pos = Float64[]
    for s in series_list
        for x in s
            isfinite(x) && x > 0 && push!(pos, x)
        end
    end
    return isempty(pos) ? 1e-17 : max(1e-17, minimum(pos) / 10.0)
end

function _landau_clip_log(v::AbstractVector{<:Real}, floor_val::Float64)
    return [isfinite(Float64(x)) ? max(Float64(x), floor_val) : NaN for x in v]
end

function _landau_log_limits(series_list, floor_val::Float64)
    vals = Float64[]
    for s in series_list
        for x in s
            xf = Float64(x)
            isfinite(xf) && push!(vals, max(xf, floor_val))
        end
    end
    isempty(vals) && return (floor_val / 2, floor_val * 20)
    lo, hi = extrema(vals)
    hi ≤ lo && return (lo / 10, lo * 10)
    return (lo * 0.5, hi * 3.0)
end

function _landau_contour_levels(fmax::Real, nlevels::Integer)
    fm = Float64(fmax)
    fm > 0 || return Float64[]
    return collect(range(0.08 * fm, 0.92 * fm; length = Int(nlevels)))
end

function _landau_interp_common(t1, y1, t2, y2)
    t_start = max(Float64(first(t1)), Float64(first(t2)))
    t_end = min(Float64(last(t1)), Float64(last(t2)))
    idx1 = findall(x -> t_start - 1e-12 ≤ Float64(x) ≤ t_end + 1e-12, t1)
    idx2 = findall(x -> t_start - 1e-12 ≤ Float64(x) ≤ t_end + 1e-12, t2)
    !isempty(idx1) && !isempty(idx2) ||
        throw(ArgumentError("the two Landau runs share no overlapping time interval"))
    t_sub = Float64.(t1[idx1])
    y1_sub = Float64.(y1[idx1])
    t2_sub = Float64.(t2[idx2])
    y2_sub = Float64.(y2[idx2])
    n2 = length(t2_sub)
    y2_interp = similar(y1_sub)
    j = 1
    for i in eachindex(t_sub)
        ti = t_sub[i]
        while j < n2 && t2_sub[j + 1] < ti
            j += 1
        end
        if j ≥ n2 || t2_sub[j + 1] == t2_sub[j]
            y2_interp[i] = y2_sub[min(j, n2)]
        else
            α = clamp((ti - t2_sub[j]) / (t2_sub[j + 1] - t2_sub[j]), 0.0, 1.0)
            y2_interp[i] = (1.0 - α) * y2_sub[j] + α * y2_sub[j + 1]
        end
    end
    return t_sub, y1_sub .- y2_interp
end

function VlasovMethods.plot_landau_distribution(
        v_init::AbstractMatrix{<:Real}, v_final::AbstractMatrix{<:Real},
        w::AbstractVector{<:Real}, f_init::AbstractMatrix{<:Real},
        f_final::AbstractMatrix{<:Real}, grid_v::AbstractVector{<:Real},
        edges::AbstractVector{<:Real};
        domain::Real, title::AbstractString = "",
        subtitle_init::AbstractString = "Initial",
        subtitle_final::AbstractString = "Final",
        ref_init::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        ref_final::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        ref_label::AbstractString = "eq. Maxwellian",
        nlevels::Integer = 6)
    isfinite(domain) && domain > 0 ||
        throw(ArgumentError("domain must be positive and finite, got $domain"))
    nlevels ≥ 1 || throw(ArgumentError("nlevels must be at least 1, got $nlevels"))
    length(grid_v) ≥ 2 || throw(ArgumentError("grid_v must hold at least two points"))
    length(edges) ≥ 2 || throw(ArgumentError("edges must hold at least two points"))
    ng = length(grid_v)
    size(f_init) == (ng, ng) || throw(DimensionMismatch(
        "f_init has size $(size(f_init)); expected ($ng, $ng)"))
    size(f_final) == (ng, ng) || throw(DimensionMismatch(
        "f_final has size $(size(f_final)); expected ($ng, $ng)"))
    ref_init === nothing || size(ref_init) == (ng, ng) ||
        throw(DimensionMismatch(
            "ref_init has size $(size(ref_init)); expected ($ng, $ng)"))
    ref_final === nothing || size(ref_final) == (ng, ng) ||
        throw(DimensionMismatch(
            "ref_final has size $(size(ref_final)); expected ($ng, $ng)"))

    H_init = weighted_histogram_2d(v_init, w, edges, edges)
    H_final = weighted_histogram_2d(v_final, w, edges, edges)
    cmax = max(Float64(maximum(H_init)), Float64(maximum(H_final)),
        Float64(maximum(f_init)), Float64(maximum(f_final)), 1e-12)
    fmax = max(Float64(maximum(f_init)), Float64(maximum(f_final)), 1e-12)
    levels = _landau_contour_levels(fmax, nlevels)

    dom = Float64(domain)
    gv = Float64.(grid_v)
    ed = Float64.(edges)

    fig = Figure(size = (1020, 470), fontsize = 13)
    if !isempty(title)
        Label(fig[0, 1:3], String(title); fontsize = 15, font = :bold)
    end

    ax1 = Axis(fig[1, 1]; xlabel = "v₁", ylabel = "v₂", title = String(subtitle_init),
        aspect = 1, limits = (-dom, dom, -dom, dom))
    ax2 = Axis(fig[1, 2]; xlabel = "v₁", ylabel = "v₂", title = String(subtitle_final),
        aspect = 1, limits = (-dom, dom, -dom, dom))

    hm = heatmap!(
        ax1, ed, ed, Float64.(H_init); colormap = :viridis, colorrange = (0.0, cmax))
    heatmap!(ax2, ed, ed, Float64.(H_final); colormap = :viridis, colorrange = (0.0, cmax))

    if !isempty(levels)
        contour!(ax1, gv, gv, Float64.(f_init); levels, color = :white, linewidth = 1.3)
        contour!(ax2, gv, gv, Float64.(f_final); levels, color = :white, linewidth = 1.3)
        if ref_init !== nothing
            contour!(ax1, gv, gv, Float64.(ref_init); levels, color = :orange,
                linestyle = :dot, linewidth = 1.8)
        end
        if ref_final !== nothing
            contour!(ax2, gv, gv, Float64.(ref_final); levels, color = :orange,
                linestyle = :dot, linewidth = 1.8)
        end
    end
    if minimum(f_init) < 0 < maximum(f_init)
        contour!(ax1, gv, gv, Float64.(f_init); levels = [0.0], color = :magenta,
            linestyle = :dash, linewidth = 1.5)
    end
    if minimum(f_final) < 0 < maximum(f_final)
        contour!(ax2, gv, gv, Float64.(f_final); levels = [0.0], color = :magenta,
            linestyle = :dash, linewidth = 1.5)
    end

    elems = [
        LineElement(color = :white, linewidth = 1.5),
        LineElement(color = :magenta, linestyle = :dash, linewidth = 1.5)
    ]
    labels = ["fₛ contours", "fₛ = 0"]
    if ref_init !== nothing || ref_final !== nothing
        push!(elems, LineElement(color = :orange, linestyle = :dot, linewidth = 2.0))
        push!(labels, String(ref_label))
    end
    axislegend(ax1, elems, labels; position = :rt,
        backgroundcolor = (:black, 0.55), labelcolor = :white, framecolor = :white,
        labelsize = 11)

    Colorbar(fig[1, 3], hm; label = "Density f(v₁, v₂)")
    return fig
end

function VlasovMethods.plot_landau_conservation(runs; title::AbstractString = "")
    run_list = _landau_runs_tuple(runs)
    for r in run_list
        _landau_validate_conservation(r)
    end

    drifts = [_landau_drifts(r) for r in run_list]
    all_series = Vector{Float64}[]
    for (dm, dp, de) in drifts
        push!(all_series, dm, dp, de)
    end
    floor_val = _landau_drift_floor(all_series)
    ylo, yhi = _landau_log_limits(all_series, floor_val)
    t_lo, t_hi = _landau_time_span(run_list)

    fig = Figure(size = (820, 420), fontsize = 13)
    ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "Drift (log₁₀)", yscale = log10,
        title = String(title), xautolimitmargin = (0.0f0, 0.0f0))

    if length(run_list) == 1
        t = Float64.(run_list[1].t)
        dm, dp, de = drifts[1]
        lines!(ax, t, _landau_clip_log(de, floor_val); color = :steelblue, linewidth = 2.0,
            label = "Energy |ΔE|/E₀")
        lines!(
            ax, t, _landau_clip_log(dp, floor_val); color = :darkorange, linewidth = 1.8,
            linestyle = :dash, label = "Momentum ‖ΔP‖₂")
        lines!(ax, t, _landau_clip_log(dm, floor_val); color = :seagreen, linewidth = 1.5,
            linestyle = :dot, label = "Mass |ΔM|/M₀")
    else
        palette = (:steelblue, :darkorange, :purple, :crimson)
        for (i, (r, (dm, dp, de))) in enumerate(zip(run_list, drifts))
            col = palette[mod1(i, length(palette))]
            lbl = _landau_label(r, i)
            t = Float64.(r.t)
            lines!(ax, t, _landau_clip_log(de, floor_val); color = col, linewidth = 1.9,
                label = "$(lbl) energy |ΔE|/E₀")
            lines!(ax, t, _landau_clip_log(dp, floor_val); color = col, linewidth = 1.4,
                linestyle = :dash, label = "$(lbl) momentum ‖ΔP‖₂")
        end
        lines!(ax, Float64.(run_list[1].t), _landau_clip_log(drifts[1][1], floor_val);
            color = :seagreen, linewidth = 1.3, linestyle = :dot, label = "Mass |ΔM|/M₀")
    end

    xlims!(ax, t_lo, t_hi)
    ylims!(ax, ylo, yhi)
    axislegend(ax; position = :rb, labelsize = 11)
    return fig
end

function VlasovMethods.plot_landau_entropy(runs; title::AbstractString = "")
    run_list = _landau_runs_tuple(runs)
    for r in run_list
        n = length(r.t)
        n ≥ 2 || throw(ArgumentError("a Landau run holds at least two times, got $n"))
        length(r.entropy) == n || throw(DimensionMismatch(
            "entropy holds $(length(r.entropy)) values; t holds $n"))
    end
    t_lo, t_hi = _landau_time_span(run_list)

    fig = Figure(size = (980, 400), fontsize = 13)
    ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "S_h(t)", title = String(title),
        xautolimitmargin = (0.0f0, 0.0f0))

    if length(run_list) == 1
        t = Float64.(run_list[1].t)
        S = Float64.(run_list[1].entropy)
        lines!(ax1, t, S; color = :steelblue, linewidth = 2.0)
        xlims!(ax1, t_lo, t_hi)

        dS = diff(S)
        ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "ΔS_h = S_h(t_k) − S_h(t_{k−1})",
            title = "Per-step entropy change", xautolimitmargin = (0.0f0, 0.0f0))
        lines!(ax2, t[2:end], dS; color = :firebrick, linewidth = 1.6)
        hlines!(ax2, [0.0]; color = :black, linestyle = :dot, linewidth = 1.0)
        xlims!(ax2, t_lo, t_hi)
    else
        palette = (:steelblue, :darkorange, :purple, :crimson)
        styles = (:solid, :dash, :dot, :dashdot)
        for (i, r) in enumerate(run_list)
            lines!(ax1, Float64.(r.t), Float64.(r.entropy);
                color = palette[mod1(i, length(palette))],
                linestyle = styles[mod1(i, length(styles))],
                linewidth = 2.0, label = _landau_label(r, i))
        end
        xlims!(ax1, t_lo, t_hi)
        axislegend(ax1; position = :rt, labelsize = 11)

        t_common, diff_S = _landau_interp_common(
            run_list[1].t, run_list[1].entropy, run_list[2].t, run_list[2].entropy)
        l1 = _landau_label(run_list[1], 1)
        l2 = _landau_label(run_list[2], 2)
        ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "S_h($(l1)) − S_h($(l2))",
            title = "Entropy difference", xautolimitmargin = (0.0f0, 0.0f0))
        lines!(ax2, t_common, diff_S; color = :purple, linewidth = 1.8)
        hlines!(ax2, [0.0]; color = :black, linestyle = :dot, linewidth = 1.0)
        c_lo, c_hi = first(t_common), last(t_common)
        xlims!(ax2, c_lo, c_hi > c_lo ? c_hi : c_lo + 1.0)
    end
    return fig
end

function VlasovMethods.plot_landau_moments(runs; case::AbstractString,
        gamma::Real = 0.0, nu::Real = 1.0, bkw_t0::Real = 0.2,
        title::AbstractString = "")
    run_list = _landau_runs_tuple(runs)
    for r in run_list
        n = length(r.t)
        n ≥ 2 || throw(ArgumentError("a Landau run holds at least two times, got $n"))
        length(r.T11) == n ||
            throw(DimensionMismatch("T11 holds $(length(r.T11)); t holds $n"))
        length(r.T22) == n ||
            throw(DimensionMismatch("T22 holds $(length(r.T22)); t holds $n"))
        length(r.M4) == n ||
            throw(DimensionMismatch("M4 holds $(length(r.M4)); t holds $n"))
    end
    t_lo, t_hi = _landau_time_span(run_list)
    is_maxwell = Float64(gamma) == 0.0
    νf = Float64(nu)
    t0f = Float64(bkw_t0)
    palette = (:steelblue, :darkorange, :purple, :crimson)
    styles = (:solid, :dash, :dot, :dashdot)

    fig = Figure(size = (980, 400), fontsize = 13)

    if case == "bkw"
        ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "M₄(t)", title = String(title),
            xautolimitmargin = (0.0f0, 0.0f0))
        for (i, r) in enumerate(run_list)
            lines!(ax1, Float64.(r.t), Float64.(r.M4);
                color = palette[mod1(i, length(palette))],
                linestyle = styles[mod1(i, length(styles))],
                linewidth = 2.0, label = _landau_label(r, i))
        end
        if is_maxwell
            t_ref = collect(range(t_lo, t_hi; length = 200))
            m4_ex = [bkw_fourth_moment(τ; t0 = t0f, ν = νf) for τ in t_ref]
            lines!(ax1, t_ref, m4_ex; color = :black, linestyle = :dot, linewidth = 1.6,
                label = "exact 8K(2−K)")
        end
        T_eq = 0.5 * (Float64(run_list[1].T11[1]) + Float64(run_list[1].T22[1]))
        hlines!(
            ax1, [8.0 * T_eq^2]; color = :gray45, linestyle = :dashdot, linewidth = 1.2,
            label = "Maxwellian 8T_eq²")
        xlims!(ax1, t_lo, t_hi)
        axislegend(ax1; position = :rb, labelsize = 11)

        if is_maxwell
            ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "Relative error vs. exact",
                yscale = log10, title = "Fourth moment relative error",
                xautolimitmargin = (0.0f0, 0.0f0))
            err_series = Vector{Float64}[]
            for (i, r) in enumerate(run_list)
                t = Float64.(r.t)
                ex = [bkw_fourth_moment(τ; t0 = t0f, ν = νf) for τ in t]
                err = abs.(Float64.(r.M4) .- ex) ./ ex
                push!(err_series, err)
            end
            efloor = _landau_drift_floor(err_series)
            for (i, (r, err)) in enumerate(zip(run_list, err_series))
                lines!(ax2, Float64.(r.t), _landau_clip_log(err, efloor);
                    color = palette[mod1(i, length(palette))],
                    linestyle = styles[mod1(i, length(styles))],
                    linewidth = 1.8, label = _landau_label(r, i))
            end
            xlims!(ax2, t_lo, t_hi)
            length(run_list) > 1 && axislegend(ax2; position = :rb, labelsize = 11)
        elseif length(run_list) ≥ 2
            t_common, diff_m4 = _landau_interp_common(
                run_list[1].t, run_list[1].M4, run_list[2].t, run_list[2].M4)
            l1 = _landau_label(run_list[1], 1)
            l2 = _landau_label(run_list[2], 2)
            ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "M₄($(l1)) − M₄($(l2))",
                title = "Fourth moment difference", xautolimitmargin = (0.0f0, 0.0f0))
            lines!(ax2, t_common, diff_m4; color = :purple, linewidth = 1.8)
            hlines!(ax2, [0.0]; color = :black, linestyle = :dot, linewidth = 1.0)
            c_lo, c_hi = first(t_common), last(t_common)
            xlims!(ax2, c_lo, c_hi > c_lo ? c_hi : c_lo + 1.0)
        else
            r = run_list[1]
            ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "Temperature",
                title = "Isotropic second moments", xautolimitmargin = (0.0f0, 0.0f0))
            lines!(
                ax2, Float64.(r.t), Float64.(r.T11); color = :steelblue, linewidth = 2.0,
                label = "T₁₁")
            lines!(
                ax2, Float64.(r.t), Float64.(r.T22); color = :darkorange, linewidth = 2.0,
                linestyle = :dash, label = "T₂₂")
            xlims!(ax2, t_lo, t_hi)
            axislegend(ax2; position = :rt, labelsize = 11)
        end
    else
        ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "Temperature", title = String(title),
            xautolimitmargin = (0.0f0, 0.0f0))
        if length(run_list) == 1
            r = run_list[1]
            t = Float64.(r.t)
            lines!(
                ax1, t, Float64.(r.T11); color = :steelblue, linewidth = 2.0, label = "T₁₁")
            lines!(ax1, t, Float64.(r.T22); color = :darkorange,
                linewidth = 2.0, label = "T₂₂")
            T_eq = 0.5 * (Float64(r.T11[1]) + Float64(r.T22[1]))
            hlines!(ax1, [T_eq]; color = :gray45, linestyle = :dashdot, linewidth = 1.2,
                label = "T_eq = $(_landau_fmt(T_eq))")
        else
            for (i, r) in enumerate(run_list)
                col = palette[mod1(i, length(palette))]
                lbl = _landau_label(r, i)
                t = Float64.(r.t)
                lines!(ax1, t, Float64.(r.T11); color = col, linewidth = 1.9,
                    linestyle = i == 1 ? :solid : :dash, label = "$(lbl) T₁₁")
                lines!(ax1, t, Float64.(r.T22); color = col, linewidth = 1.6,
                    linestyle = i == 1 ? :dot : :dashdot, label = "$(lbl) T₂₂")
            end
        end
        if is_maxwell
            r0 = run_list[1]
            T_eq = 0.5 * (Float64(r0.T11[1]) + Float64(r0.T22[1]))
            Δ0 = 0.5 * (Float64(r0.T11[1]) - Float64(r0.T22[1]))
            t_ref = collect(range(t_lo, t_hi; length = 200))
            decay = exp.(-8.0 * νf .* (t_ref .- Float64(r0.t[1])))
            lines!(ax1, t_ref, T_eq .+ Δ0 .* decay; color = :black,
                linestyle = :solid, linewidth = 1.1,
                label = "exact (λ = $(_landau_fmt(8.0 * νf; digits = 1)))")
            lines!(ax1, t_ref, T_eq .- Δ0 .* decay; color = :black,
                linestyle = :solid, linewidth = 1.1)
        end
        xlims!(ax1, t_lo, t_hi)
        axislegend(ax1; position = :rt, labelsize = 10)

        ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "|T₁₁ − T₂₂|", yscale = log10,
            title = length(run_list) == 1 ? "Temperature anisotropy decay" :
                    "Anisotropy decay comparison",
            xautolimitmargin = (0.0f0, 0.0f0))
        gap_series = [abs.(Float64.(r.T11) .- Float64.(r.T22)) for r in run_list]
        gfloor = _landau_drift_floor(gap_series)
        for (i, (r, gap)) in enumerate(zip(run_list, gap_series))
            λ_fit = anisotropy_decay_rate(r.t, r.T11, r.T22)
            lbl = _landau_label(r, i)
            fit_tag = isfinite(λ_fit) ? " (λ = $(_landau_fmt(λ_fit)))" : ""
            lines!(ax2, Float64.(r.t), _landau_clip_log(gap, gfloor);
                color = palette[mod1(i, length(palette))],
                linestyle = styles[mod1(i, length(styles))],
                linewidth = 2.0, label = "$(lbl)$(fit_tag)")
        end
        if is_maxwell
            gap0 = max(gap_series[1][1], gfloor)
            t_ref = collect(range(t_lo, t_hi; length = 200))
            λ_ex = 8.0 * νf
            lines!(ax2, t_ref,
                max.(gap0 .* exp.(-λ_ex .* (t_ref .- Float64(run_list[1].t[1]))), gfloor);
                color = :black, linestyle = :dot, linewidth = 1.6,
                label = "exact exp(−$(_landau_fmt(λ_ex; digits = 1))t)")
        end
        xlims!(ax2, t_lo, t_hi)
        axislegend(ax2; position = :rt, labelsize = 10)
    end
    return fig
end

function VlasovMethods.animate_landau_evolution(
        path::AbstractString, run::NamedTuple, frames;
        case::AbstractString, gamma::Real = 0.0, nu::Real = 1.0, bkw_t0::Real = 0.2,
        title::AbstractString = "", ref_label::AbstractString = "eq. Maxwellian",
        framerate::Integer = 12)
    isempty(frames) && throw(ArgumentError("`frames` holds no frame"))
    framerate ≥ 1 || throw(ArgumentError("framerate must be at least 1, got $framerate"))
    _landau_validate_full_run(run)
    dom = Float64(run.domain)
    gv = Float64.(run.grid_v)
    ed = Float64.(run.edges)
    ng = length(gv)

    frame_vec = collect(frames)
    H_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    fs_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    ref_frames = Vector{Union{Nothing, Matrix{Float64}}}(undef, length(frame_vec))
    for (k, fr) in enumerate(frame_vec)
        size(fr.fs) == (ng, ng) || throw(DimensionMismatch(
            "frame $k fs has size $(size(fr.fs)); expected ($ng, $ng)"))
        H_frames[k] = Float64.(weighted_histogram_2d(fr.v, fr.w, ed, ed))
        fs_frames[k] = Float64.(fr.fs)
        ref_val = hasproperty(fr, :ref) ? fr.ref : nothing
        if ref_val !== nothing
            size(ref_val) == (ng, ng) || throw(DimensionMismatch(
                "frame $k ref has size $(size(ref_val)); expected ($ng, $ng)"))
            ref_frames[k] = Float64.(ref_val)
        else
            ref_frames[k] = nothing
        end
    end

    cmax = max(maximum(maximum, H_frames), maximum(maximum, fs_frames), 1e-12)
    fmax = max(maximum(maximum, fs_frames), 1e-12)
    levels = _landau_contour_levels(fmax, 6)

    t_all = Float64.(run.t)
    t_lo, t_hi = first(t_all), last(t_all)
    t_hi > t_lo || (t_hi = t_lo + 1.0)
    dm, dp, de = _landau_drifts(run)
    floor_val = _landau_drift_floor((dm, dp, de))
    d_lo, d_hi = _landau_log_limits((dm, dp, de), floor_val)
    de_c = _landau_clip_log(de, floor_val)
    dp_c = _landau_clip_log(dp, floor_val)
    dm_c = _landau_clip_log(dm, floor_val)

    S_all = Float64.(run.entropy)
    S_lo, S_hi = extrema(S_all)
    S_pad = max(0.08 * (S_hi - S_lo), 1e-6)
    T11_all = Float64.(run.T11)
    T22_all = Float64.(run.T22)
    M4_all = Float64.(run.M4)
    is_maxwell = Float64(gamma) == 0.0
    νf = Float64(nu)
    t0f = Float64(bkw_t0)

    k_obs = Observable(1)
    idx_obs = lift(k -> clamp(Int(frame_vec[k].index), 1, length(t_all)), k_obs)
    t_cur = lift(k -> Float64(frame_vec[k].t), k_obs)
    H_obs = lift(k -> H_frames[k], k_obs)
    fs_obs = lift(k -> fs_frames[k], k_obs)
    has_ref = any(!isnothing, ref_frames)
    ref_obs = has_ref ? lift(k -> something(ref_frames[k], zeros(ng, ng)), k_obs) : nothing

    fig = Figure(size = (1120, 820), fontsize = 12)
    title_prefix = isempty(title) ? _landau_label(run, 1) : String(title)
    Label(fig[0, 1:3],
        lift(t -> "$(title_prefix)  |  t = $(_landau_fmt(t; digits = 4))", t_cur);
        fontsize = 14, font = :bold)

    ax_dist = Axis(fig[1, 1]; xlabel = "v₁", ylabel = "v₂",
        title = "2D velocity distribution & fₛ contours",
        aspect = 1, limits = (-dom, dom, -dom, dom))
    hm = heatmap!(ax_dist, ed, ed, H_obs; colormap = :viridis, colorrange = (0.0, cmax))
    if !isempty(levels)
        contour!(ax_dist, gv, gv, fs_obs; levels, color = :white, linewidth = 1.2)
        if ref_obs !== nothing
            contour!(ax_dist, gv, gv, ref_obs; levels, color = :orange,
                linestyle = :dot, linewidth = 1.7)
        end
    end
    contour!(ax_dist, gv, gv, fs_obs; levels = [0.0], color = :magenta,
        linestyle = :dash, linewidth = 1.5)
    Colorbar(fig[1, 2], hm; label = "Density f(v₁, v₂)", width = 14)

    elems = [
        LineElement(color = :white, linewidth = 1.4),
        LineElement(color = :magenta, linestyle = :dash, linewidth = 1.4)
    ]
    labels = ["fₛ", "fₛ = 0"]
    if has_ref
        push!(elems, LineElement(color = :orange, linestyle = :dot, linewidth = 1.8))
        push!(labels, String(ref_label))
    end
    axislegend(ax_dist, elems, labels; position = :rt,
        backgroundcolor = (:black, 0.55), labelcolor = :white, framecolor = :white, labelsize = 10)

    ax_cons = Axis(fig[1, 3]; xlabel = "t", ylabel = "Drift (log₁₀)", yscale = log10,
        title = "Conservation drifts", limits = (t_lo, t_hi, d_lo, d_hi),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_cons, t_all, de_c; color = (:steelblue, 0.25), linewidth = 1.0)
    lines!(ax_cons, lift(i -> t_all[1:i], idx_obs), lift(i -> de_c[1:i], idx_obs);
        color = :steelblue, linewidth = 2.0, label = "|ΔE|/E₀")
    lines!(ax_cons, lift(i -> t_all[1:i], idx_obs), lift(i -> dp_c[1:i], idx_obs);
        color = :darkorange, linewidth = 1.6, linestyle = :dash, label = "‖ΔP‖₂")
    lines!(ax_cons, lift(i -> t_all[1:i], idx_obs), lift(i -> dm_c[1:i], idx_obs);
        color = :seagreen, linewidth = 1.4, linestyle = :dot, label = "|ΔM|/M₀")
    vlines!(ax_cons, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
    axislegend(ax_cons; position = :rb, labelsize = 10)

    ax_ent = Axis(fig[2, 1]; xlabel = "t", ylabel = "S_h(t)",
        title = "Discrete collision entropy",
        limits = (t_lo, t_hi, S_lo - S_pad, S_hi + S_pad),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_ent, t_all, S_all; color = (:steelblue, 0.25), linewidth = 1.2)
    lines!(ax_ent, lift(i -> t_all[1:i], idx_obs), lift(i -> S_all[1:i], idx_obs);
        color = :steelblue, linewidth = 2.2)
    scatter!(ax_ent, lift(i -> [t_all[i]], idx_obs), lift(i -> [S_all[i]], idx_obs);
        color = :firebrick, markersize = 7)
    vlines!(ax_ent, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)

    if case == "bkw"
        t_ref = collect(range(t_lo, t_hi; length = 200))
        m4_ex = is_maxwell ? [bkw_fourth_moment(τ; t0 = t0f, ν = νf) for τ in t_ref] :
                M4_all
        T_eq = 0.5 * (T11_all[1] + T22_all[1])
        m4_lo = min(minimum(M4_all), minimum(m4_ex))
        m4_hi = max(maximum(M4_all), maximum(m4_ex), 8.0 * T_eq^2)
        m4_pad = max(0.08 * (m4_hi - m4_lo), 0.05)
        ax_mom = Axis(fig[2, 3]; xlabel = "t", ylabel = "M₄(t)",
            title = "BKW fourth moment",
            limits = (t_lo, t_hi, m4_lo - m4_pad, m4_hi + m4_pad),
            xautolimitmargin = (0.0f0, 0.0f0))
        if is_maxwell
            lines!(ax_mom, t_ref, m4_ex; color = :black, linestyle = :dot, linewidth = 1.5,
                label = "exact 8K(2−K)")
        end
        hlines!(
            ax_mom, [8.0 * T_eq^2]; color = :gray45, linestyle = :dashdot, linewidth = 1.1,
            label = "8T_eq²")
        lines!(ax_mom, t_all, M4_all; color = (:steelblue, 0.25), linewidth = 1.2)
        lines!(ax_mom, lift(i -> t_all[1:i], idx_obs), lift(i -> M4_all[1:i], idx_obs);
            color = :steelblue, linewidth = 2.2, label = "M₄(t)")
        scatter!(ax_mom, lift(i -> [t_all[i]], idx_obs), lift(i -> [M4_all[i]], idx_obs);
            color = :firebrick, markersize = 7)
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rb, labelsize = 10)
    else
        T_lo = min(minimum(T11_all), minimum(T22_all))
        T_hi = max(maximum(T11_all), maximum(T22_all))
        T_pad = max(0.08 * (T_hi - T_lo), 0.02)
        ax_mom = Axis(fig[2, 3]; xlabel = "t", ylabel = "Temperature",
            title = "Second moments T₁₁, T₂₂",
            limits = (t_lo, t_hi, T_lo - T_pad, T_hi + T_pad),
            xautolimitmargin = (0.0f0, 0.0f0))
        if is_maxwell
            T_eq = 0.5 * (T11_all[1] + T22_all[1])
            Δ0 = 0.5 * (T11_all[1] - T22_all[1])
            t_ref = collect(range(t_lo, t_hi; length = 200))
            decay = exp.(-8.0 * νf .* (t_ref .- t_lo))
            lines!(ax_mom, t_ref, T_eq .+ Δ0 .* decay;
                color = :black, linestyle = :dot, linewidth = 1.3, label = "exact")
            lines!(ax_mom, t_ref, T_eq .- Δ0 .* decay;
                color = :black, linestyle = :dot, linewidth = 1.3)
        end
        lines!(ax_mom, t_all, T11_all; color = (:steelblue, 0.25), linewidth = 1.1)
        lines!(ax_mom, t_all, T22_all; color = (:darkorange, 0.25), linewidth = 1.1)
        lines!(ax_mom, lift(i -> t_all[1:i], idx_obs), lift(i -> T11_all[1:i], idx_obs);
            color = :steelblue, linewidth = 2.2, label = "T₁₁")
        lines!(ax_mom, lift(i -> t_all[1:i], idx_obs), lift(i -> T22_all[1:i], idx_obs);
            color = :darkorange, linewidth = 2.2, label = "T₂₂")
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rt, labelsize = 10)
    end

    record(fig, path, eachindex(frame_vec); framerate = Int(framerate)) do k
        k_obs[] = k
    end
    return path
end

function VlasovMethods.animate_landau_comparison(path::AbstractString,
        run1::NamedTuple, run2::NamedTuple, frames;
        case::AbstractString, gamma::Real = 0.0, nu::Real = 1.0, bkw_t0::Real = 0.2,
        title::AbstractString = "", ref_label::AbstractString = "eq. Maxwellian",
        framerate::Integer = 12)
    isempty(frames) && throw(ArgumentError("`frames` holds no frame"))
    framerate ≥ 1 || throw(ArgumentError("framerate must be at least 1, got $framerate"))
    _landau_validate_full_run(run1)
    _landau_validate_full_run(run2)
    dom = Float64(run1.domain)
    gv = Float64.(run1.grid_v)
    ed = Float64.(run1.edges)
    ng = length(gv)

    frame_vec = collect(frames)
    H1_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    H2_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    fs1_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    fs2_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    diff_frames = Vector{Matrix{Float64}}(undef, length(frame_vec))
    ref_frames = Vector{Union{Nothing, Matrix{Float64}}}(undef, length(frame_vec))
    for (k, fr) in enumerate(frame_vec)
        size(fr.fs1) == (ng, ng) || throw(DimensionMismatch(
            "frame $k fs1 has size $(size(fr.fs1)); expected ($ng, $ng)"))
        size(fr.fs2) == (ng, ng) || throw(DimensionMismatch(
            "frame $k fs2 has size $(size(fr.fs2)); expected ($ng, $ng)"))
        H1_frames[k] = Float64.(weighted_histogram_2d(fr.v1, fr.w1, ed, ed))
        H2_frames[k] = Float64.(weighted_histogram_2d(fr.v2, fr.w2, ed, ed))
        fs1_frames[k] = Float64.(fr.fs1)
        fs2_frames[k] = Float64.(fr.fs2)
        diff_frames[k] = fs1_frames[k] .- fs2_frames[k]
        ref_val = hasproperty(fr, :ref) ? fr.ref : nothing
        if ref_val !== nothing
            size(ref_val) == (ng, ng) || throw(DimensionMismatch(
                "frame $k ref has size $(size(ref_val)); expected ($ng, $ng)"))
            ref_frames[k] = Float64.(ref_val)
        else
            ref_frames[k] = nothing
        end
    end

    cmax = max(maximum(maximum, H1_frames), maximum(maximum, H2_frames),
        maximum(maximum, fs1_frames), maximum(maximum, fs2_frames), 1e-12)
    fmax = max(maximum(maximum, fs1_frames), maximum(maximum, fs2_frames), 1e-12)
    levels = _landau_contour_levels(fmax, 6)
    dmax = max(maximum(d -> maximum(abs, d), diff_frames), 1e-8)

    t1 = Float64.(run1.t)
    t2 = Float64.(run2.t)
    t_lo = min(first(t1), first(t2))
    t_hi = max(last(t1), last(t2))
    t_hi > t_lo || (t_hi = t_lo + 1.0)

    dm1, dp1, de1 = _landau_drifts(run1)
    dm2, dp2, de2 = _landau_drifts(run2)
    floor_val = _landau_drift_floor((dm1, dp1, de1, dm2, dp2, de2))
    d_lo, d_hi = _landau_log_limits((dm1, dp1, de1, dm2, dp2, de2), floor_val)
    de1_c = _landau_clip_log(de1, floor_val)
    de2_c = _landau_clip_log(de2, floor_val)
    dp1_c = _landau_clip_log(dp1, floor_val)
    dp2_c = _landau_clip_log(dp2, floor_val)

    S1 = Float64.(run1.entropy)
    S2 = Float64.(run2.entropy)
    S_lo = min(minimum(S1), minimum(S2))
    S_hi = max(maximum(S1), maximum(S2))
    S_pad = max(0.08 * (S_hi - S_lo), 1e-6)
    T11_1, T22_1, M4_1 = Float64.(run1.T11), Float64.(run1.T22), Float64.(run1.M4)
    T11_2, T22_2, M4_2 = Float64.(run2.T11), Float64.(run2.T22), Float64.(run2.M4)
    l1 = _landau_label(run1, 1)
    l2 = _landau_label(run2, 2)
    is_maxwell = Float64(gamma) == 0.0
    νf = Float64(nu)
    t0f = Float64(bkw_t0)

    k_obs = Observable(1)
    i1_obs = lift(k -> clamp(Int(frame_vec[k].idx1), 1, length(t1)), k_obs)
    i2_obs = lift(k -> clamp(Int(frame_vec[k].idx2), 1, length(t2)), k_obs)
    t_cur = lift(k -> Float64(frame_vec[k].t), k_obs)
    H1_obs = lift(k -> H1_frames[k], k_obs)
    H2_obs = lift(k -> H2_frames[k], k_obs)
    fs1_obs = lift(k -> fs1_frames[k], k_obs)
    fs2_obs = lift(k -> fs2_frames[k], k_obs)
    diff_obs = lift(k -> diff_frames[k], k_obs)
    has_ref = any(!isnothing, ref_frames)
    ref_obs = has_ref ? lift(k -> something(ref_frames[k], zeros(ng, ng)), k_obs) : nothing

    fig = Figure(size = (1480, 820), fontsize = 12)
    title_prefix = isempty(title) ? "$(l1) vs. $(l2)" : String(title)
    Label(fig[0, 1:5],
        lift(t -> "$(title_prefix)  |  t = $(_landau_fmt(t; digits = 4))", t_cur);
        fontsize = 14, font = :bold)

    ax1 = Axis(fig[1, 1]; xlabel = "v₁", ylabel = "v₂", title = l1,
        aspect = 1, limits = (-dom, dom, -dom, dom))
    ax2 = Axis(fig[1, 2]; xlabel = "v₁", ylabel = "v₂", title = l2,
        aspect = 1, limits = (-dom, dom, -dom, dom))
    hm = heatmap!(ax1, ed, ed, H1_obs; colormap = :viridis, colorrange = (0.0, cmax))
    heatmap!(ax2, ed, ed, H2_obs; colormap = :viridis, colorrange = (0.0, cmax))
    if !isempty(levels)
        contour!(ax1, gv, gv, fs1_obs; levels, color = :white, linewidth = 1.2)
        contour!(ax2, gv, gv, fs2_obs; levels, color = :white, linewidth = 1.2)
        if ref_obs !== nothing
            contour!(ax1, gv, gv, ref_obs; levels, color = :orange,
                linestyle = :dot, linewidth = 1.6)
            contour!(ax2, gv, gv, ref_obs; levels, color = :orange,
                linestyle = :dot, linewidth = 1.6)
        end
    end
    contour!(ax1, gv, gv, fs1_obs; levels = [0.0],
        color = :magenta, linestyle = :dash, linewidth = 1.4)
    contour!(ax2, gv, gv, fs2_obs; levels = [0.0],
        color = :magenta, linestyle = :dash, linewidth = 1.4)
    Colorbar(fig[1, 3], hm; label = "Density f(v₁, v₂)", width = 14)

    ax_diff = Axis(fig[1, 4]; xlabel = "v₁", ylabel = "v₂",
        title = "fₛ($(l1)) − fₛ($(l2))",
        aspect = 1, limits = (-dom, dom, -dom, dom))
    hm_d = heatmap!(ax_diff, gv, gv, diff_obs; colormap = :RdBu, colorrange = (-dmax, dmax))
    Colorbar(fig[1, 5], hm_d; label = "Δfₛ", width = 14)

    ax_cons = Axis(fig[2, 1]; xlabel = "t", ylabel = "Drift (log₁₀)", yscale = log10,
        title = "Conservation drifts", limits = (t_lo, t_hi, d_lo, d_hi),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_cons, lift(i -> t1[1:i], i1_obs), lift(i -> de1_c[1:i], i1_obs);
        color = :steelblue, linewidth = 1.9, label = "$(l1) |ΔE|/E₀")
    lines!(ax_cons, lift(i -> t2[1:i], i2_obs), lift(i -> de2_c[1:i], i2_obs);
        color = :darkorange, linewidth = 1.9, linestyle = :dash, label = "$(l2) |ΔE|/E₀")
    lines!(ax_cons, lift(i -> t1[1:i], i1_obs), lift(i -> dp1_c[1:i], i1_obs);
        color = (:steelblue, 0.7), linewidth = 1.2, linestyle = :dot, label = "$(l1) ‖ΔP‖₂")
    lines!(ax_cons, lift(i -> t2[1:i], i2_obs), lift(i -> dp2_c[1:i], i2_obs);
        color = (:darkorange, 0.7), linewidth = 1.2, linestyle = :dashdot, label = "$(l2) ‖ΔP‖₂")
    vlines!(ax_cons, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
    axislegend(ax_cons; position = :rb, labelsize = 9)

    ax_ent = Axis(fig[2, 2]; xlabel = "t", ylabel = "S_h(t)",
        title = "Discrete collision entropy",
        limits = (t_lo, t_hi, S_lo - S_pad, S_hi + S_pad),
        xautolimitmargin = (0.0f0, 0.0f0))
    lines!(ax_ent, t1, S1; color = (:steelblue, 0.25), linewidth = 1.0)
    lines!(ax_ent, t2, S2; color = (:darkorange, 0.25), linewidth = 1.0)
    lines!(ax_ent, lift(i -> t1[1:i], i1_obs), lift(i -> S1[1:i], i1_obs);
        color = :steelblue, linewidth = 2.0, label = l1)
    lines!(ax_ent, lift(i -> t2[1:i], i2_obs), lift(i -> S2[1:i], i2_obs);
        color = :darkorange, linewidth = 2.0, linestyle = :dash, label = l2)
    vlines!(ax_ent, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
    axislegend(ax_ent; position = :rt, labelsize = 10)

    if case == "bkw"
        t_ref = collect(range(t_lo, t_hi; length = 200))
        m4_ex = is_maxwell ? [bkw_fourth_moment(τ; t0 = t0f, ν = νf) for τ in t_ref] : M4_1
        T_eq = 0.5 * (T11_1[1] + T22_1[1])
        m4_lo = min(minimum(M4_1), minimum(M4_2), minimum(m4_ex))
        m4_hi = max(maximum(M4_1), maximum(M4_2), maximum(m4_ex), 8.0 * T_eq^2)
        m4_pad = max(0.08 * (m4_hi - m4_lo), 0.05)
        ax_mom = Axis(fig[2, 4]; xlabel = "t", ylabel = "M₄(t)",
            title = "BKW fourth moment",
            limits = (t_lo, t_hi, m4_lo - m4_pad, m4_hi + m4_pad),
            xautolimitmargin = (0.0f0, 0.0f0))
        if is_maxwell
            lines!(ax_mom, t_ref, m4_ex; color = :black, linestyle = :dot, linewidth = 1.5,
                label = "exact")
        end
        lines!(ax_mom, lift(i -> t1[1:i], i1_obs), lift(i -> M4_1[1:i], i1_obs);
            color = :steelblue, linewidth = 2.0, label = l1)
        lines!(ax_mom, lift(i -> t2[1:i], i2_obs), lift(i -> M4_2[1:i], i2_obs);
            color = :darkorange, linewidth = 2.0, linestyle = :dash, label = l2)
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rb, labelsize = 10)
    else
        T_lo = min(minimum(T11_1), minimum(T22_1), minimum(T11_2), minimum(T22_2))
        T_hi = max(maximum(T11_1), maximum(T22_1), maximum(T11_2), maximum(T22_2))
        T_pad = max(0.08 * (T_hi - T_lo), 0.02)
        ax_mom = Axis(fig[2, 4]; xlabel = "t", ylabel = "Temperature",
            title = "Second moments T₁₁, T₂₂",
            limits = (t_lo, t_hi, T_lo - T_pad, T_hi + T_pad),
            xautolimitmargin = (0.0f0, 0.0f0))
        lines!(ax_mom, lift(i -> t1[1:i], i1_obs), lift(i -> T11_1[1:i], i1_obs);
            color = :steelblue, linewidth = 2.0, label = "$(l1) T₁₁")
        lines!(ax_mom, lift(i -> t1[1:i], i1_obs), lift(i -> T22_1[1:i], i1_obs);
            color = :steelblue, linewidth = 1.5, linestyle = :dot, label = "$(l1) T₂₂")
        lines!(ax_mom, lift(i -> t2[1:i], i2_obs), lift(i -> T11_2[1:i], i2_obs);
            color = :darkorange, linewidth = 2.0, linestyle = :dash, label = "$(l2) T₁₁")
        lines!(ax_mom, lift(i -> t2[1:i], i2_obs), lift(i -> T22_2[1:i], i2_obs);
            color = :darkorange, linewidth = 1.5, linestyle = :dashdot, label = "$(l2) T₂₂")
        vlines!(ax_mom, lift(t -> [t], t_cur); color = (:gray30, 0.6), linestyle = :dash)
        axislegend(ax_mom; position = :rt, labelsize = 9)
    end

    record(fig, path, eachindex(frame_vec); framerate = Int(framerate)) do k
        k_obs[] = k
    end
    return path
end
