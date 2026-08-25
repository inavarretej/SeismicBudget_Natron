### A Pluto.jl notebook ###
# v0.20.24

using Markdown
using InteractiveUtils

# ╔═╡ 0eea06d4-f12f-11f0-3178-05f6c9ae4614
begin
    include("src/data_catalog.jl")
    include("src/plot_utils.jl")
    include("src/SeismicBudget.jl")

    using Dates
    using CSV
    using DataFrames
    using DataFramesMeta
    using JSON
    using Chain
    using GMT
    using Statistics
    using Printf
    using Plots
    using Contour
    using Distributions
    using MagnitudeDistributions
    using SpecialFunctions
    using XLSX
    using .DataLoader
    using .PlotUtils
    using .SeismicBudget
end

# ╔═╡ e3e53ac6-37fb-11f1-93c2-3d875fd6a6f2
md"""
# Seismic Budget Analysis — Natron Basin, East African Rift

$$\chi = \frac{\dot{M}_{\rm seismic}}{\dot{M}_{\rm geodetic}}$$

| Catalog | Used for |
|---------|----------|
| **NEICC** (ISC/USGS, post-1967) | All budget calculations |
| **Reiss (2021)** | Spatial / along-profile plots only |

> **GPS extension rate:** 2.0 mm/yr — Saria et al. (2014), Eastern Branch EARS.
"""

# ╔═╡ e3e53cec-37fb-11f1-8566-15f0922891b2
md"""
## 1 · Seismic Catalogs

| Catalog | Source | Period | Mmax | Role |
|---------|--------|--------|------|------|
| **NEICC** | ISC / USGS global | 1964–present | Mw 5.9 | Budget |
| **Reiss (2021)** | Regional relocation | 2013–2020 | Mw 3.77 | Spatial only |

Reiss (2021) is excluded from the budget: Mmax = 3.77 is too small for a
basin-scale moment rate and `maxcurv` cannot estimate a meaningful Mc.
"""

# ╔═╡ e3e54124-37fb-11f1-bca7-670d9c0975ee
md"""
## 2 · Spatial Corridor Along the Rift Axis

| Parameter | Value |
|-----------|-------|
| Start (N) | 35.0° E, −2.04° N |
| End (S) | 37.7° E, −3.64° N |
| Total corridor width | 1.5° (≈ 166 km) |
| Half-width | 0.75° (≈ 83 km) |
"""

# ╔═╡ e3e547fa-37fb-11f1-ba54-851755d9ea09
md"""
## 3 · Seismicity Map — Natron Basin Corridor
"""

# ╔═╡ e3e55754-37fb-11f1-851e-e5ffb2a97993
md"""
## 4 · Temporal Seismicity Analysis (NEICC)
"""

# ╔═╡ e3d1adc0-55d2-4a63-91bf-92716cc74b4f


# ╔═╡ e3e55bd0-37fb-11f1-9512-8b1e340037fb
md"""
## 5 · Gutenberg-Richter Law and Completeness Magnitude *Mᶜ*

Events before 1967 excluded (`filtered_catalog`). The `mc` and `mmax_neicc`
derived here are used throughout all budget calculations.
"""

# ╔═╡ e3e562bc-37fb-11f1-a432-df34ed16a156
md"""
## 6 · Swarm Identification and Catalog Splitting

A 1-month sliding window on `filtered_catalog` identifies the dominant swarm.
All subsequent analyses run on **both** catalogs so the impact of swarm
contamination on each method is directly visible.
"""

# ╔═╡ e3e565e8-37fb-11f1-abd7-3d3309dccbb6
md"""
## 7 · Geodetic Moment Rate and Fault Dip Correction

### Standard formula (vertical fault)

$$\dot{M}_{\rm geo} = \mu \cdot L \cdot T_s \cdot v$$

For a fault dipping at δ, GPS measures horizontal extension v but the fault
accommodates slip rate u = v/(sin δ · cos δ):

$$\dot{M}_{\rm geo}^{\rm corr} = \frac{\mu \cdot L \cdot T_s \cdot v}{\sin\delta \cdot \cos\delta}$$

| Fault dip δ | sin δ · cos δ | Correction factor |
|-------------|--------------|-------------------|
| 90° (vertical) | 0 → standard formula | 1.0 |
| 60° | 0.433 | **2.31×** |
| 45° | 0.500 | 2.00× |

This correction **increases** Ṁ_geo, which **decreases** χ for all methods.
"""

# ╔═╡ e3e57036-37fb-11f1-977c-b9b249a33e6c
md"""
### 8a · Temporal Clustering Diagnostics
"""

# ╔═╡ e3e57130-37fb-11f1-9bb6-55f2e21e0590
md"""
## 9 · Along-Profile Seismicity vs. Basin Topography

> Requires `ETOPO_2022_v1_60s_N90W180_bed.nc` in the project root.
> Download once from https://www.ncei.noaa.gov/products/etopo-global-relief-model
"""

# ╔═╡ e3e586ca-37fb-11f1-bb6b-59a581f2a84d
md"""
### 10a · TGR MLE Fits — Both Catalogs, Both Methods
"""

# ╔═╡ e3e59156-37fb-11f1-a4e2-a55a61e0ce2d
md"""
### 10b · Survivor Function Plots — Full and Swarm-Free Catalogs

Crimson solid = joint TGR MLE. Gray dashed = pure G-R reference (Mcm → ∞).
"""

# ╔═╡ e3e595f4-37fb-11f1-b026-e37a64febc26
md"""
### 10c · Budget Runs — TGR Joint MLE (Full and Swarm-Free)
"""

# ╔═╡ 8ec631f1-8409-44db-9f4a-c3e6ab821f4e
# section-loglik-intro
md"""
## 10d · Log-Likelihood Surface in (β, Mcm) Space

Following Kagan (2002a) eq. 37, the TGR log-likelihood is:

$$\ell = n\beta\log M_t + \frac{1}{M_{cm}}\!\left(nM_t - \sum M_i\right)
       - \beta\sum\log M_i + \sum\log\!\left(\frac{\beta}{M_i} + \frac{1}{M_{cm}}\right)$$

Equivalently, substituting γ = 1/Mcm:

$$\ell = n\beta\log M_t + \sum\log(\beta + \gamma M_i) - (\beta+1)\sum\log M_i - \gamma\sum(M_i - M_t)$$

**Normalization (Kagan 2002a, adapted):** $\ell_{\rm norm} = \ell - \ell_{\max} + \chi^2_2(0.99)/2$,
so the maximum ≈ 4.61 and the **99% CI corresponds to contour value 0.0**.
Following Wilks (1962, ch. 13.8), $-2\Delta\ell \sim \chi^2(2)$:

| Contour | CI | Style |
|---------|-----|-------|
| +3.46 | 68.3% | dotted |
| +2.30 | 90.0% | dashed |
| +1.61 | 95.0% | solid thick |
| **0.00** | **99.0%** | **solid ← coupling χ range** |
| −2.30 | 99.9% | dashed |

"H" marks the MLE. Open ridges toward large Mcm indicate an unconstrained corner moment.
"""

# ╔═╡ 58e73842-83e6-460f-9dc1-926a52eefa62
4e18/10e3

# ╔═╡ a1b2c3d4-0000-4000-8000-000000000001
md"""
## Study Parameters

All tunable constants for the Natron Basin study are defined in the cell below.
Edit here to run sensitivity analyses or to adapt the workflow to a different study area.
"""

# ╔═╡ a1b2c3d4-0000-4000-8000-000000000002
begin
    # ── Data paths ──────────────────────────────────────────────────────────────
    filename               = "data/NEICC-catalog.csv"   # NEICC (ISC/USGS)
    reiss_catalog_filename = "data/Reiss2021.XLSX"      # Reiss (2021) regional

    # ── Catalog completeness filter ─────────────────────────────────────────────
    catalog_start_year = 1967    # exclude events before this year (network completeness)

    # ── Spatial corridor ────────────────────────────────────────────────────────
    line_x             = [35.0, 37.7]        # corridor endpoints, longitude (°E)
    line_y             = [-2.0357, -3.6357]  # corridor endpoints, latitude (°N)
    corridor_width_deg = 1.5                  # total corridor width (°)

    # ── Geodetic parameters ─────────────────────────────────────────────────────
    gps_rate_mmyr    = 2.0    # horizontal extension rate, mm/yr — Saria et al. (2014)
    seismogenic_T_km = 15.0   # seismogenic thickness, km
    fault_dip_natron = 60.0   # representative border fault dip, degrees

    # ── Magnitude-frequency ─────────────────────────────────────────────────────
    mbin = 0.1    # bin width for G-R fit and Mc estimation (maxcurv)

    # ── 2007 Dike Intrusion — Calais et al. (2008, Nature 456, 783-787) ────────
    # Phase 1 (3 Apr–17 Jul): aseismic fault slip M₀ = 2.7e18 N·m; seismic = 6.5e16 (~2%, in catalog).
    # Phase 2 (17 Jul–21 Aug): total geodetic M₀ = 4.0e18 N·m (fault slip + dyke).
    #   Dyke (aseismic):        M₀ = 2.6e18 N·m (65% of Phase 2 geodetic total), L = 12 km.
    #   Seismic (in catalog):   M₀ = 1.4e18 N·m — already counted; do NOT add again.
    calais_dike_M0_Nm  = 2.6e18    # N·m — Calais et al. (2008), p. 785; aseismic dyke opening
    calais_slip_M0_Nm  = 2.7e18    # N·m — Calais et al. (2008), p. 784; Phase 1 aseismic fault slip

    # ── Fault & dike geometry for Kostrov tensor summation ──────────────────────
    # Catalog: representative normal fault mechanism on the Natron border fault.
    fault_strike_deg = 20.0    # strike, °CW from N — NNE rift escarpment
    fault_rake_deg   = -90.0   # pure normal fault (hanging wall down)
    fault_length_km  = 60.0    # active seismogenic segment reference (not used for per-km normalization)
    # Dike: vertical tensile crack, rift-parallel (Calais 2008)
    dike_strike_deg  = 20.0    # parallel to rift axis
    dike_dip_deg     = 90.0    # vertical intrusion
    dike_length_km   = 12.0    # along-strike rupture extent, Calais et al. (2008)

    mkpath("figs/png")
	mkpath("figs/svg")# ensure output folder exists
end

# ╔═╡ 64f35cae-1360-4b6d-bf01-764eb153e2ba
begin
    master_catalog = get_natron_seismicity(filename)
    master_catalog.time = DateTime.(master_catalog.time)
end

# ╔═╡ 56be08c4-a717-42c0-975f-ff910b3d67df
begin
    df2 = DataFrame(XLSX.readtable(reiss_catalog_filename, "Sheet1"))
    df2.time = DateTime.(df2.year, df2.month, df2.day, df2.hour, df2.min) .+
               Second.(floor.(Int, df2.secs)) .+
               Millisecond.(round.(Int, (df2.secs .- floor.(df2.secs)) .* 1000))
    println("Reiss catalog: $(nrow(df2)) events  |  Mw $(round(minimum(df2.mag),digits=1))–$(round(maximum(df2.mag),digits=1))")
end

# ╔═╡ 560e5ac2-e718-4c7e-aec8-b5b33874fc71
begin
    marker_scale = 1
    dx = line_x[2] - line_x[1];  dy = line_y[2] - line_y[1]
    line_length_deg = sqrt(dx^2 + dy^2)
    perp_x = -dy / line_length_deg;  perp_y = dx / line_length_deg
    half_width = corridor_width_deg / 2
end

# ╔═╡ 4900dd9a-3b0a-42ab-bb66-d6598bed52c3
begin
    df = @chain master_catalog begin
        @transform(:ms_scaled = ((1.5 .^ :mw_final) ./ 20) .* marker_scale)
        @transform(:result_tuple = [
            point_in_rectangle(lon, lat, line_x, line_y; offset=half_width)
            for (lon, lat) in zip(:longitude, :latitude)])
        @transform begin :inside = first.(:result_tuple); :offset_used = last.(:result_tuple) end
        @select!(Not(:result_tuple))
        @subset(:inside)
        @select(:time, :longitude, :latitude, :ms_scaled, :mw_final, :depth, :offset_used)
    end
end

# ╔═╡ 458f4b06-e829-4510-a0e7-ee26ef961bbe
begin
    df_reiss = @chain df2 begin
        @rename(:longitude = :lon, :latitude = :lat, :mw_final = :mag)
        @transform(:ms_scaled = ((1.5 .^ :mw_final) ./ 20) .* marker_scale)
        @transform(:result_tuple = [
            point_in_rectangle(lon, lat, line_x, line_y; offset=half_width)
            for (lon, lat) in zip(:longitude, :latitude)])
        @transform begin :inside = first.(:result_tuple); :offset_used = last.(:result_tuple) end
        @select!(Not(:result_tuple))
        @subset(:inside)
        @select(:time, :longitude, :latitude, :ms_scaled, :mw_final, :depth, :offset_used)
    end
    println("NEICC corridor (all years):  $(nrow(df))")
    println("Reiss corridor events:       $(nrow(df_reiss))")
end

# ╔═╡ e3e54868-37fb-11f1-9b65-4f2c4253ba8e
begin
    # ── Corridor polygon ──────────────────────────────────────────────────────
    p1_lon = line_x[1] + perp_x * half_width;  p1_lat = line_y[1] + perp_y * half_width
    p2_lon = line_x[2] + perp_x * half_width;  p2_lat = line_y[2] + perp_y * half_width
    p3_lon = line_x[2] - perp_x * half_width;  p3_lat = line_y[2] - perp_y * half_width
    p4_lon = line_x[1] - perp_x * half_width;  p4_lat = line_y[1] - perp_y * half_width
    corridor_poly = [p1_lon p1_lat; p2_lon p2_lat; p3_lon p3_lat; p4_lon p4_lat; p1_lon p1_lat]

    df_map = @chain df begin @subset(:time .>= DateTime(catalog_start_year, 1, 1)) end
    lons   = Float64.(df_map.longitude)
    lats   = Float64.(df_map.latitude)
    mags   = Float64.(df_map.mw_final)
    depths = Float64.(df_map.depth)

    R_map = (34.5, 38.3, -4.5, -1)
    J_map = "M12c"
    mag_to_size_map(m) = 0.09 * 10.0^(0.35 * (m - minimum(mags)))

    # ── Background ────────────────────────────────────────────────────────────
  	gmtset(MAP_FRAME_TYPE="plain", FONT_ANNOT_PRIMARY="9p,Helvetica",
           FONT_LABEL="10p,Helvetica-Bold")

    # Step 1: natural-color satellite base (no CPT needed)
    GMT.grdimage("@earth_day_01m", region=R_map, proj=J_map,
                 frame=(axes=:WSen, annot=1.0, grid=1.0))

    # Step 2: semi-transparent hillshade on top for topographic relief context
    C_shade = makecpt(color=:gray, range=(-3000, 3000), continuous=true)
    GMT.grdimage!("@earth_relief_15s", region=R_map, proj=J_map,
                  cmap=C_shade, shading="+nt0.6", transparency=55)
    GMT.coast!(region=R_map, proj=J_map,
               shorelines="0.5p,gray30", lakes="lightcyan", borders="1/0.5p,gray50")

    # ── Corridor rectangle and profile axis ───────────────────────────────────
    GMT.plot!(corridor_poly, pen="1.5p,white,8_4:0p", close=true)
    GMT.plot!([line_x[1] line_y[1]; line_x[2] line_y[2]],
              pen="1.5p,white", straight_line=true)

    # ── Reiss events — draw FIRST (under NEICC) as faint gray dots ───────────
    if nrow(df_reiss) > 0
        GMT.plot!(hcat(Float64.(df_reiss.longitude), Float64.(df_reiss.latitude)),
                  symbol="c0.04c", fill="gray80", pen="", transparency=70)
    end

    # ── Earthquakes coloured by depth ─────────────────────────────────────────
    depth_bins = [
        (0,   15,  "firebrick",  "0-15 km"),
        (15,  35,  "darkorange", "15-35 km"),
        (35, 999,  "royalblue",  ">35 km"),
    ]
    for (dmin, dmax, color, lbl) in depth_bins
        idx_vals = findall((depths .>= dmin) .& (depths .< dmax))
        isempty(idx_vals) && continue
        for j in idx_vals
            sz = mag_to_size_map(mags[j])
            GMT.plot!([lons[j] lats[j]], symbol="c$(sz)c",
                      fill=color, pen="0.4p,black", transparency=15)
        end
    end
    # ── Depth legend ──────────────────────────────────────────────────────────
    # Display labels: replace the ASCII placeholder with the real label text.
    depth_display = ["0-15 km", "15-35 km", "35+ km"]
    lx_leg = 37.65;  ly_leg = -1.8;  ystep = 0.28
    for (i, (_, _, color, _)) in enumerate(depth_bins)
        ly = ly_leg - (i-1)*ystep
        GMT.plot!([lx_leg], [ly], symbol="c0.22c", fill=color, pen="0.3p,black")
        GMT.text!([lx_leg+0.17 ly 0.0], text=depth_display[i],
                  font="7p,Helvetica,white", justify=:ML)
    end
    GMT.text!([lx_leg ly_leg+0.28 0.0], text="Depth",
              font="8p,Helvetica-Bold,white", justify=:ML)

    # ── Magnitude legend ──────────────────────────────────────────────────────
    ref_mags = [4.0, 5.0, 5.9]
    lx_mleg = 34.65;  ly_mleg = -3.95;  ystep_m = 0.35
    for (i, m) in enumerate(ref_mags)
        sz = mag_to_size_map(m)
        ly = ly_mleg + (i-1)*ystep_m
        # Scalar size → can use symbol="c$(sz)c" string form, which is fine
        GMT.plot!([lx_mleg], [ly], symbol="c$(sz)c", fill="white", pen="0.3p,black")
        GMT.text!([lx_mleg+sz/2+0.08 ly 0.0], text="Mw $m",
                  font="7p,Helvetica,white", justify=:ML)
    end
    GMT.text!([lx_mleg ly_mleg-0.30 0.0], text="Magnitude",
              font="8p,Helvetica-Bold,white", justify=:ML)

    # ── Feature labels — ASCII only ───────────────────────────────────────────
    GMT.text!([36.05 -2.35 0.0], text="Lake Natron",
              font="8p,Helvetica-Oblique,white", justify=:CM, angle=0)
    GMT.text!([line_x[1]-0.15 line_y[1] 0.0], text="N",
              font="9p,Helvetica-Bold,white", justify=:RM)
    GMT.text!([line_x[2]+0.10 line_y[2] 0.0], text="S",
              font="9p,Helvetica-Bold,white", justify=:LM)

    # ── Title — no em-dash ────────────────────────────────────────────────────
    n_plotted = nrow(df_map)
    GMT.text!([36.5 -1.2 0.0],
              text="NEICC Catalog - Natron Basin (post-1967, n=$n_plotted)",
              font="11p,Helvetica-Bold,black", justify=:CB)
	GMT.showfig(savefig="figs/fig00_seismicity_map.png")
	
end

# ╔═╡ a876f2fe-8040-40a4-aadf-898f424f00db
begin
    filtered_catalog = @chain df begin @subset(:time .>= DateTime(catalog_start_year, 1, 1)) end
    println("NEICC corridor (all years):  $(nrow(df))")
    println("NEICC corridor (post-1967):  $(nrow(filtered_catalog))")
end

# ╔═╡ 2182af32-151e-40b5-9bd0-744d046a0c58
begin
    df_sorted   = @orderby(filtered_catalog, :time)
    window_size = Month(1)
    window_counts = map(1:nrow(df_sorted)) do i
        t_s = df_sorted.time[i]; t_e = t_s + window_size
        (start_time=t_s, end_time=t_e,
         count=sum(df_sorted.time .>= t_s .&& df_sorted.time .< t_e))
    end
    best_window = window_counts[argmax([w.count for w in window_counts])]
    df_without_biggest = @subset(filtered_catalog,
        :time .< best_window.start_time .|| :time .>= best_window.end_time)
    println("Dominant swarm window:")
    println("  Start:          $(best_window.start_time)")
    println("  End:            $(best_window.end_time)")
    println("  Events removed: $(nrow(filtered_catalog) - nrow(df_without_biggest)) / $(nrow(filtered_catalog))")
    println()
    println("Catalogs for budget:")
    println("  filtered_catalog    — $(nrow(filtered_catalog)) events  (post-1967, full)")
    println("  df_without_biggest  — $(nrow(df_without_biggest)) events  (post-1967, swarm-free)")
end

# ╔═╡ 4413f6ba-0022-4023-8ef2-410f200a0285
begin
    mc        = maxcurv(filtered_catalog.mw_final, mbin)
    GR_params = fit_gutenberg_richter(filtered_catalog.mw_final; mbin=mbin, mc=mc, method=:maxlik)
    a_val = GR_params[:a];  b_val = GR_params[:b]
    unique_m     = sort(unique(filtered_catalog.mw_final))
    cumulative_n = [count(x -> x >= m, filtered_catalog.mw_final) for m in unique_m]
    line_m_gr    = collect(mc:mbin:maximum(filtered_catalog.mw_final))
    line_n_gr    = 10 .^ (a_val .- b_val .* line_m_gr)
    fig02 = Plots.scatter(unique_m, cumulative_n; yaxis=:log10, label="Observed N(≥Mw)",
                  xlabel="Magnitude Mw", ylabel="Cumulative count",
                  title="Figure 2 — Gutenberg-Richter — Natron Basin (NEICC post-1967)",
                  markersize=5, color=:black, markerstrokewidth=0,
                  framestyle=:box, legend=:topright, legendfontsize=9, size=(700,420))
    Plots.plot!(line_m_gr, line_n_gr; label="MLE fit  b = $(round(b_val, digits=2))",
                lw=2.5, color=:crimson, linestyle=:dash)
    Plots.vline!([mc]; label="Mᶜ = $(round(mc, digits=1))", color=:royalblue, linestyle=:dot, lw=2)
    savefig(fig02, "figs/png/fig02_gutenberg_richter.png")
    fig02
end

# ╔═╡ 72a7afc1-d946-4169-8174-026573133043
begin
    mmax_neicc = maximum(filtered_catalog.mw_final)
    println("Events (post-1967):  $(nrow(filtered_catalog))")
    println("Maximum Mw:          $mmax_neicc")
    println("Events ≥ Mc ($(round(mc,digits=1))): $(sum(filtered_catalog.mw_final .>= mc))")
    println("Events ≥ 5.0:        $(sum(filtered_catalog.mw_final .>= 5.0))")
    println("Events ≥ 6.0:        $(sum(filtered_catalog.mw_final .>= 6.0))")
end

# ╔═╡ 8deec71d-602b-4a34-9b9e-f38351d98d12
temporal_results = analyze_temporal_clustering(df; mc=mc)

# ╔═╡ bb86c097-1c60-448c-afed-5172fc4de420
display(temporal_results.plots)

# ╔═╡ e3e56ad2-37fb-11f1-b49d-310c100ff87f
md"""
## 8 · Direct-Sum Seismic Budget

Methods B (direct sum full) and C (direct sum swarm-free).
All use the dip-corrected geodetic rate (δ = $(Int(fault_dip_natron))°).
"""

# ╔═╡ 603a983c-0cd3-446f-8036-be5dc5f03b61
begin
    topo_file    = "data/ETOPO_2022_v1_60s_N90W180_bed.nc"
    topo_region  = grdcut(topo_file, region=[34.5, 38.5, -4.0, -1.2])
    n_pts        = 500
    profile_lons = range(line_x[1], line_x[2], length=n_pts)
    profile_lats = range(line_y[1], line_y[2], length=n_pts)
    topo_profile = grdtrack([profile_lons profile_lats], grid=topo_region)
    elevations_km = topo_profile[:, 3] ./ 1000
    distances_topo = zeros(n_pts)
    for i in 2:n_pts
        distances_topo[i] = distances_topo[i-1] +
            sqrt(((profile_lons[i]-profile_lons[i-1])*111.32*cosd(profile_lats[i]))^2 +
                 ((profile_lats[i]-profile_lats[i-1])*111.32)^2)
    end
end

# ╔═╡ 40983ddc-a0cb-417a-8e57-9913c9c0c05d
begin
    mean_lat_val = (line_y[1]+line_y[2])/2
    line_length_km = sqrt(((line_x[2]-line_x[1])*111.32*cosd(mean_lat_val))^2 +
                          ((line_y[2]-line_y[1])*111.32)^2)
    bin_size_km = 5
    df_moment_by_position = @chain df_without_biggest begin
        @transform(:seismic_moment = 10 .^ (1.5 .* :mw_final .+ 9.1))
        @transform(:along_line_distance_km = :offset_used .* line_length_km)
        @transform(:position_bin_km = floor.(:along_line_distance_km ./ bin_size_km) .* bin_size_km)
        @by(:position_bin_km,
            :total_moment = sum(:seismic_moment), :count = length(:seismic_moment),
            :mean_magnitude = mean(:mw_final), :mean_depth = mean(:depth))
        @orderby(:position_bin_km)
        @transform(:log10_moment = log10.(:total_moment))
    end
end

# ╔═╡ cac72fa9-823a-4d19-a570-dd4651ce6088
begin
	width_km = rectangle_width_km(line_x, line_y, corridor_width_deg)

    # Length — great-circle distance between the two profile endpoints
    mean_lat  = (line_y[1] + line_y[2]) / 2
	
	years_difference = @chain filtered_catalog.time begin
        maximum(_) - minimum(_)
        Dates.value(_) / (1000 * 60 * 60 * 24 * 365.25)
    end

    println(@sprintf("Corridor width:  %.1f km", width_km))
    println(@sprintf("Corridor length: %.1f km", line_length_km))
    println(@sprintf("NEICC post-1967 span: %.1f yr", years_difference))
end

# ╔═╡ 035d5721-d19a-4efc-8f63-b7a81b48af78
begin
    df_3month = @chain df begin
        @transform(:bin = floor.(:time, Month(3)))
        @by(:bin, :count = length(:time)); @orderby(:bin)
        @aside largest_bin_row = @orderby(_, -:count) |> first
        @subset(:bin .!= largest_bin_row.bin)
    end
    df_6month = @chain df begin
        @transform(:bin = floor.(:time, Month(6)))
        @by(:bin, :count = length(:time)); @orderby(:bin)
        @aside largest_bin_row = @orderby(_, -:count) |> first
        @subset(:bin .!= largest_bin_row.bin)
    end
    df_1year = @chain df begin
        @transform(:bin = floor.(:time, Year(1)))
        @by(:bin, :count = length(:time)); @orderby(:bin)
    end
    df_individual_cum = @chain filtered_catalog begin
        @orderby(:time)
        @transform(:moment = calculate_seismic_moment.(:mw_final))
        @transform(:cum_count = cumsum(:moment))
        @transform(:cum_per_km = :cum_count ./ width_km)
    end
end

# ╔═╡ e3e56820-37fb-11f1-8d41-2be9ae330471
begin
    geo_vertical = calculate_geodetic_moment_rate(
        gps_rate_mmyr, width_km, seismogenic_T_km; fault_dip_deg=90.0)
    geo_dip      = calculate_geodetic_moment_rate(
        gps_rate_mmyr, width_km, seismogenic_T_km; fault_dip_deg=fault_dip_natron)

    # L-independent per-km rate: μ × Ts × v / (sinδ cosδ)
    Ṁ_geo_per_km = geo_dip[:moment_rate_per_km]   # N·m/yr/km

    println("─"^60)
    println("GEODETIC MOMENT RATES")
    println("─"^60)
    println(@sprintf("  Vertical fault (δ = 90°):   Ṁ_geo = %.2e N·m/yr", geo_vertical[:moment_rate]))
    println(@sprintf("  Dip-corrected  (δ = %.0f°):   Ṁ_geo = %.2e N·m/yr",
                     fault_dip_natron, geo_dip[:moment_rate]))
    println(@sprintf("  Correction factor:           ×%.2f",
                     geo_dip[:moment_rate] / geo_vertical[:moment_rate]))
    println(@sprintf("  Per-km rate (L-independent): Ṁ_geo/km = %.2e N·m/yr/km", Ṁ_geo_per_km))
    println("─"^60)
end

# ╔═╡ f158000f-1980-4f74-a4c8-4a37fcb87cbd
begin
    _bkw = (legend=false, grid=:y, framestyle=:box, titlefontsize=10, bottom_margin=2Plots.mm)
    p1 = Plots.bar(df_3month.bin, df_3month.count; title="3-month bins (swarm bin removed)", ylabel="N events", color=:teal, _bkw...)
    p2 = Plots.bar(df_6month.bin, df_6month.count; title="6-month bins (swarm bin removed)", ylabel="N events", color=:darkorange, _bkw...)
    p3 = Plots.bar(df_1year.bin, df_1year.count; title="Annual bins", ylabel="N events", color=:steelblue, _bkw...)

    # ── Time axis limits ──────────────────────────────────────────────────────
    t_min = minimum(df_individual_cum.time)
    t_max = maximum(df_individual_cum.time)

    # ── Swarm split ───────────────────────────────────────────────────────────
    pre_swarm  = @subset(df_individual_cum, :time .< best_window.start_time)
    post_swarm = @subset(df_individual_cum, :time .>= best_window.end_time)

    # ── Total moment released at 2007 (catalog + aseismic slip + dike) ────────
    # All three contributions normalised consistently by corridor width (width_km).
    seismic_at_2007 = isempty(post_swarm) ? last(df_individual_cum.cum_per_km) :
                                             first(post_swarm.cum_per_km)
    total_sum = seismic_at_2007 + calais_slip_M0_Nm / fault_length_km + sqrt(11/18)*calais_dike_M0_Nm / dike_length_km

    # Years needed to accumulate total_sum at the geodetic rate → line starts that
    # many years before the 2007 event and ends exactly at 2007.
    T_years      = total_sum / Ṁ_geo_per_km
    t_2007       = best_window.end_time
    t_geo_start  = t_2007 - Millisecond(round(Int64, T_years * 365.25 * 24 * 3600 * 1000))
	t_elapsed_to_tmin = (t_min - t_geo_start).value / (1000 * 3600 * 24 * 365.25)
    M_geo_at_catalog_start = Ṁ_geo_per_km * t_elapsed_to_tmin
    t_geo        = [t_min, t_2007]
    M_geo_cum    = [M_geo_at_catalog_start, total_sum]
	
    p4 = Plots.plot(df_individual_cum.time, df_individual_cum.cum_per_km;
                    title="Cumulative Seismic Moment per km (N·m / km)",
                    xlabel="Time", ylabel="Cumulative Moment (N·m/km)",label="Cumulative seismic /km (NEICC)",
                    linetype=:steppre, lw=2, color=:darkblue, legend=:left, framestyle=:box, titlefontsize=10)

    # ── Geodetic budget rectangle (per km) ────────────────────────────────────
    geo_rect_x = [t_min, t_2007, t_2007, t_min, t_min]
    geo_rect_y = [M_geo_at_catalog_start, M_geo_at_catalog_start, total_sum, total_sum, M_geo_at_catalog_start]
    Plots.plot!(p4, geo_rect_x, geo_rect_y;
                color=:steelblue2, lw=0, linestyle=:solid,
                fillalpha=0.08, fillcolor=:steelblue2, fill=true, label="")

    Plots.plot!(p4, t_geo, M_geo_cum;
                color=:steelblue2, lw=2, linestyle=:dash,
                label="Cumulative geodetic / km (GPS)")

    # ── Geodetic moment already accumulated at catalog start ──────────────────

    Plots.scatter!(p4, [t_min], [M_geo_at_catalog_start];
                   color=:steelblue2, markersize=5, markershape=:circle,
                   markerstrokecolor=:steelblue2, label="")
    Plots.annotate!(p4, t_min + Day(180), M_geo_at_catalog_start * 1.08,
        Plots.text("$(round(M_geo_at_catalog_start, sigdigits=2)) N·m/km", 12, :left, :steelblue2,rotation=20))

    Plots.annotate!(p4, t_2007 - Day(365), total_sum * 1.03,
        Plots.text("", 8, :right, :steelblue2))

    # ── Rectangle around 2007 swarm ───────────────────────────────────────────
    rect_t1 = best_window.start_time - Month(6)
    rect_t2 = best_window.end_time   + Month(6)
    rect_y1 = isempty(pre_swarm) ? 0.0 : last(pre_swarm.cum_per_km)
    rect_y2 = seismic_at_2007
    rect_x = [rect_t1, rect_t2, rect_t2, rect_t1, rect_t1]
    rect_y  = [rect_y1, rect_y1, rect_y2, rect_y2, rect_y1]
    Plots.plot!(p4, rect_x, rect_y;
                color=:crimson, lw=2, linestyle=:dash,
                fillalpha=0.10, fillcolor=:crimson, fill=true,
                label="2007 swarm")
	Plots.annotate!(p4, rect_t2 + Day(90), (rect_y1 + rect_y2) / 2,
        Plots.text("2007 swarm",12, :left, :crimson))

	# ── Reference mw5 magnitude ────────────────────────.
    slip_base  = seismic_at_2007
    slip_top   = slip_base + calculate_seismic_moment(6.0) / fault_length_km
    slip_t1    = best_window.start_time-Year(7)-Month(7)
    slip_t2    = best_window.end_time-Year(7)-Month(7)	
    slip_bar_x = [slip_t1, slip_t2, slip_t2, slip_t1, slip_t1]
    slip_bar_y = [slip_base, slip_base, slip_top, slip_top, slip_base]
    Plots.plot!(p4, slip_bar_x, slip_bar_y;
                color=:gray, lw=2, linestyle=:solid,
                fillalpha=0.55, fillcolor=:gray, fill=true,)
	Plots.annotate!(p4, slip_t2 + Day(90), (slip_base + slip_top) / 2,
        Plots.text("6Mw",12, :left, :gray))

	
	# ── 2007 aseismic fault slip (Calais et al. 2008) ────────────────────────
    # Stacked from the actual catalog value at end of swarm (physically correct).
    slip_base  = seismic_at_2007
    slip_top   = slip_base + calais_slip_M0_Nm / fault_length_km
    slip_t1    = best_window.start_time
    slip_t2    = best_window.end_time
    slip_bar_x = [slip_t1, slip_t2, slip_t2, slip_t1, slip_t1]
    slip_bar_y = [slip_base, slip_base, slip_top, slip_top, slip_base]
    Plots.plot!(p4, slip_bar_x, slip_bar_y;
                color=:darkolivegreen4, lw=2, linestyle=:solid,
                fillalpha=0.55, fillcolor=:darkolivegreen4, fill=true,
                label="Aseismic Slip M₀/corridor km (Calais 2008)")
	Plots.annotate!(p4, slip_t2 + Day(90), (slip_base + slip_top) / 2,
        Plots.text("aseismic slip\n$(round(calais_slip_M0_Nm/fault_length_km, sigdigits=2)) N·m/km",12, :left, :darkolivegreen4))
	
    # ── 2007 dike aseismic moment (Calais et al. 2008) ───────────────────────
    # Normalised by corridor km to match the catalog curve denominator.
    dike_base  = slip_top
    dike_top   = dike_base + sqrt(11/18)*calais_dike_M0_Nm / dike_length_km
    dike_t1    = best_window.start_time
    dike_t2    = best_window.end_time
    dike_bar_x = [dike_t1, dike_t2, dike_t2, dike_t1, dike_t1]
    dike_bar_y = [dike_base, dike_base, dike_top, dike_top, dike_base]
    Plots.plot!(p4, dike_bar_x, dike_bar_y;
                color=:darkorange, lw=2, linestyle=:solid,
                fillalpha=0.55, fillcolor=:darkorange, fill=true,
                label="Aseismic dike M₀/corridor km (Calais 2008)")
    Plots.annotate!(p4, dike_t2 + Day(90), (dike_base + dike_top) / 2,
        Plots.text("aseismic dike\n$(round(calais_dike_M0_Nm/dike_length_km, sigdigits=2)) N·m/km",
                   12, :left, :darkorange))

    fig01 = Plots.plot(p4; layout=(1,1), size=(900,600), left_margin=8Plots.mm, top_margin=4Plots.mm)
    savefig(fig01, "figs/png/fig01_temporal_analysis.png")
	savefig(fig01, "figs/svg/fig01_temporal_analysis.svg")
    fig01
end

# ╔═╡ 1a9b8338-79bb-40d2-a57a-377d5d278b5d
begin
T_years
end

# ╔═╡ b99f7779-5027-4f53-9a62-101616cd224d
geo_dip[:fault_length]

# ╔═╡ e881c6be-1ad9-4332-b29c-b3e818ac9cb9
(2e18/10e3)/(geo_dip[:moment_rate]/(geo_dip[:fault_length]*1e3))

# ╔═╡ 96ec4606-193b-4f6f-a4fd-d718f39e69d2
results_no_swarm = seismic_budget_analysis(df_without_biggest, years_difference,
                                           gps_rate_mmyr, width_km;
                                           method=:simple,
                                           seismogenic_thickness=seismogenic_T_km,
                                           fault_dip_deg=fault_dip_natron)

# ╔═╡ 42627a7e-2665-492a-90f4-57ee3f0fdd05
results_full_direct = seismic_budget_analysis(filtered_catalog, years_difference,
                                              gps_rate_mmyr, width_km;
                                              method=:simple,
                                              seismogenic_thickness=seismogenic_T_km,
                                              fault_dip_deg=fault_dip_natron)

# ╔═╡ e3e582e2-37fb-11f1-9b82-157cda25ec42
begin
    Mt_natron = SeismicBudget.calculate_seismic_moment(mc)

    mags_full      = filter(m -> m >= mc, filtered_catalog.mw_final)
    moments_full   = SeismicBudget.calculate_seismic_moment.(mags_full)
    n_full         = length(moments_full)
    α0_full        = n_full / years_difference

    mags_noswarm    = filter(m -> m >= mc, df_without_biggest.mw_final)
    moments_noswarm = SeismicBudget.calculate_seismic_moment.(mags_noswarm)
    n_noswarm       = length(moments_noswarm)
    α0_noswarm      = n_noswarm / years_difference

    println("─"^60)
    println("TGR INPUT SUMMARY")
    println("─"^60)
    println(@sprintf("  Mt (threshold) = %.2e N·m  (Mc = %.1f)", Mt_natron, mc))
    println()
    println(@sprintf("  Full catalog:       n = %d above Mc  α₀ = %.2f ev/yr", n_full,    α0_full))
    println(@sprintf("  Swarm-free catalog: n = %d above Mc  α₀ = %.2f ev/yr", n_noswarm, α0_noswarm))
    println()
    println(@sprintf("  M̄_full     = %.2e N·m   (M̄−Mt = %.2e)", mean(moments_full),    mean(moments_full)-Mt_natron))
    println(@sprintf("  M̄_noswarm  = %.2e N·m   (M̄−Mt = %.2e)", mean(moments_noswarm), mean(moments_noswarm)-Mt_natron))
    println("─"^60)
end

# ╔═╡ e3e58744-37fb-11f1-97be-050f6a00fa1e
begin
    tgr_full_joint = fit_tgr_joint(moments_full, Mt_natron)

    println("═"^60)
    println("FULL CATALOG — Joint MLE  (n_above_Mc = $n_full)")
    println("═"^60)
    println("  β̂ = $(@sprintf("%.4f",tgr_full_joint[:beta])) ± $(@sprintf("%.4f",tgr_full_joint[:sigma_beta]))" *
            "   b = $(@sprintf("%.4f",beta_to_b(tgr_full_joint[:beta])))")
    if isfinite(tgr_full_joint[:mcm])
        println("  Mcm = $(@sprintf("%.3e",tgr_full_joint[:Mcm])) N·m   mcm = $(@sprintf("%.2f",tgr_full_joint[:mcm])) ± $(@sprintf("%.2f",tgr_full_joint[:sigma_mcm])) Mw")
        println("  Cov(β̂, γ̂) = $(@sprintf("%.3e",tgr_full_joint[:cov_beta_gamma]))")
    else
        println("  Mcm: unconstrained (pure G-R not rejected at this sample size)")
    end
end

# ╔═╡ e3e58b2a-37fb-11f1-aaf9-4ba38ce56880
begin
    tgr_ns_joint = fit_tgr_joint(moments_noswarm, Mt_natron)

    println("═"^60)
    println("SWARM-FREE CATALOG — Joint MLE  (n_above_Mc = $n_noswarm)")
    println("═"^60)
    println("  β̂ = $(@sprintf("%.4f",tgr_ns_joint[:beta])) ± $(@sprintf("%.4f",tgr_ns_joint[:sigma_beta]))" *
            "   b = $(@sprintf("%.4f",beta_to_b(tgr_ns_joint[:beta])))")
    if isfinite(tgr_ns_joint[:mcm])
        println("  Mcm = $(@sprintf("%.3e",tgr_ns_joint[:Mcm])) N·m   mcm = $(@sprintf("%.2f",tgr_ns_joint[:mcm])) ± $(@sprintf("%.2f",tgr_ns_joint[:sigma_mcm])) Mw")
        println("  Cov(β̂, γ̂) = $(@sprintf("%.3e",tgr_ns_joint[:cov_beta_gamma]))")
    else
        println("  Mcm: unconstrained (pure G-R not rejected at this sample size)")
    end
    println()
    println("═"^60)
    println("SWARM REMOVAL EFFECT ON β  (joint MLE)")
    println("═"^60)
    Δβ_swarm_joint = tgr_ns_joint[:beta] - tgr_full_joint[:beta]
    println("  Δβ(full→swarm-free) = $(@sprintf("%+.4f", Δβ_swarm_joint))")
    if abs(Δβ_swarm_joint) > 0.01
        msg = Δβ_swarm_joint < 0 ?
            "Swarm inflated β (many small events steepened the slope)" :
            "Swarm depressed β (swarm events had higher relative magnitudes)"
        println("  → $msg")
    else
        println("  → Swarm removal has negligible effect on β")
    end
end

# ╔═╡ d1dc618e-1163-4e81-964c-23a32d020f45

begin
    # ── Log-likelihood: Kagan (2002a) eq. 37 ─────────────────────────────────
    # f(M) = (β + γM)/M · (Mt/M)^β · exp(−γ(M−Mt)),  γ = 1/Mcm
    #
    # ℓ = n·β·log(Mt) + Σlog(β+γMᵢ) − (β+1)·Σlog(Mᵢ) − γ·Σ(Mᵢ−Mt)
    #
    # Normalization: ℓ_norm = ℓ − ℓ_max + χ²₂(0.99)/2  → max ≈ 4.61
    # 99% CI boundary at contour value 0.0  (Wilks 1962, ch. 13.8: −2Δℓ ~ χ²(2))
    #   68.3% → 3.46  |  90% → 2.30  |  95% → 1.61  |  99% → 0.00  |  99.9% → −2.30

    function tgr_loglik_eq37(β, γ, moments, Mt)
        β  > 0  || return -Inf
        γ  >= 0 || return -Inf
        arg = β .+ γ .* moments
        any(arg .<= 0) && return -Inf
        n = length(moments)
        return (n * β * log(Mt)
                + sum(log.(arg))
                - (β + 1) * sum(log.(moments))
                - γ * sum(moments .- Mt))
    end

    # ── Grid ─────────────────────────────────────────────────────────────────
    β_lo, β_hi   = 0.00001, 1.20
    n_β           = 250
    log_Mcm_lo    = log10(Mt_natron) + 0.3
    log_Mcm_hi    = log10(Mt_natron) + 8.5
    n_Mcm         = 250
    β_mle         = tgr_full_joint[:beta]

    β_grid        = range(β_lo,       β_hi,       length=n_β)
    log_Mcm_grid  = range(log_Mcm_lo, log_Mcm_hi, length=n_Mcm)

    # ── Evaluate normalised likelihood for both catalogs ─────────────────────
    # ℓ_norm = ℓ − ℓ_max + χ²₂(0.99)/2  → maximum ≈ 4.61, 99% CI at 0.0
    function compute_DLL(moments, Mt)
        LL = [tgr_loglik_eq37(β, 1.0/10^lMcm, moments, Mt)
              for lMcm in log_Mcm_grid, β in β_grid]
        LL_max = maximum(filter(isfinite, LL))
        return LL .- LL_max .+ quantile(Chisq(2), 0.95) / 2, LL_max
    end

    ΔLL_full,    LL_max_full    = compute_DLL(moments_full,    Mt_natron)
    ΔLL_noswarm, LL_max_noswarm = compute_DLL(moments_noswarm, Mt_natron)

    # ── MLE location (maximum of ℓ_norm, i.e. ≈ 4.61) ───────────────────────
    function mle_location(ΔLL)
        idx      = argmax(ΔLL)
        β̂        = β_grid[idx[2]]
        lMcm_hat = log_Mcm_grid[idx[1]]
        mcm_mw   = moment_to_magnitude(10^lMcm_hat)
        return β̂, lMcm_hat, mcm_mw
    end

    β_full,    lMcm_full,    mcm_full     = mle_location(ΔLL_full)
    β_noswarm, lMcm_noswarm, mcm_noswarm  = mle_location(ΔLL_noswarm)

    # ── CI levels: ℓ_norm(p) = χ²₂(0.95)/2 − χ²₂(p)/2  (Wilks 1962) ────────
    # Tuple: (contour level, label, linestyle, linewidth)
    # 99% CI sits exactly at 0.0; values > 0 are inside, < 0 are outside.
    ci_level(p) = quantile(Chisq(2), 0.95) / 2 - quantile(Chisq(2), p) / 2
    ci_levels = [
        (ci_level(0.683), "68.3%", :dot,   1.0),   # ≈ +3.46
        (ci_level(0.90),  "90.0%", :dash,  1.5),   # ≈ +2.30
        (ci_level(0.95),  "95.0%", :solid, 2.5),   # ≈ +1.61
        (ci_level(0.99),  "99.0%", :solid, 1.8),   # =  0.00  ← coupling CI
        (ci_level(0.999), "99.9%", :dash,  1.2),   # ≈ −2.30
    ]
    levels      = [cl[1] for cl in ci_levels]

    # ── Mw right-axis ticks ───────────────────────────────────────────────────
    # log10(Mcm [N·m]) = 9.1 + 1.5·Mw
    mw_tick_vals   = [5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0]
    lMcm_tick_vals = [9.1 + 1.5*mw for mw in mw_tick_vals]
    in_range       = (lMcm_tick_vals .>= log_Mcm_lo) .& (lMcm_tick_vals .<= log_Mcm_hi)
    mw_tick_vals   = mw_tick_vals[in_range]
    lMcm_tick_vals = lMcm_tick_vals[in_range]
    mw_tick_labels = [@sprintf("%.1f", mw) for mw in mw_tick_vals]
	
    Mt = calculate_seismic_moment(mc)

    ci_95_level = ci_level(0.90)   # ≈ +1.61 — kept for reference
    ci_99_level = ci_level(0.99)   # =  0.00 — used for seismic coupling χ range

    # ── Ṁs range along the 99% CI contour ───────────────────────────────────
    # The 99% CI contour is closed (β > 0 is a hard physical wall).
    # Collect all moment-rate values along the contour and return min/max.
    function _ms_ci_range(ΔLL, α0)
        ms_all = Float64[]
        for cl in Contour.lines(Contour.contour(collect(β_grid), collect(log_Mcm_grid), ΔLL', ci_95_level))
            xs, ys = Contour.coordinates(cl)
            for (bv, lMv) in zip(xs, ys)
                v = moment_rate_tgr(α0, Mt, bv, 10^lMv)
                isfinite(v) && v > 0 && push!(ms_all, v)
            end
        end
        isempty(ms_all) && return (NaN, NaN)
        return minimum(ms_all), maximum(ms_all)
    end

    Ms_ci_full_lo, Ms_ci_full_hi = _ms_ci_range(ΔLL_full,    α0_full)
    Ms_ci_ns_lo,   Ms_ci_ns_hi   = _ms_ci_range(ΔLL_noswarm, α0_noswarm)

    # ── Global moment-rate range (shared clims for both panels) ──────────────
    _Mr_grid(α0) = [begin
                        v = moment_rate_tgr(α0, Mt, β, 10^lMcm)
                        (isfinite(v) && v > 0) ? log10(v) : NaN
                    end for lMcm in log_Mcm_grid, β in β_grid]

    _all_valid   = filter(isfinite, vcat(vec(_Mr_grid(α0_full)), vec(_Mr_grid(α0_noswarm))))
    global_clims = isempty(_all_valid) ? (0.0, 1.0) : (minimum(_all_valid), maximum(_all_valid))

    # ── Plot builder ──────────────────────────────────────────────────────────
    function make_ll_plot(ΔLL, LL_max, β̂, lMcm_hat, mcm_hat, n_ev, title_str, α0)

        # ── Moment-rate surface (log₁₀) — same grid orientation as ΔLL ───────
        # rows = lMcm_grid index, cols = β_grid index
        Mr_log = [begin
                      v = moment_rate_tgr(α0, Mt, β, 10^lMcm)
                      (isfinite(v) && v > 0) ? log10(v) : NaN
                  end
                  for lMcm in log_Mcm_grid, β in β_grid]

        valid    = filter(isfinite, Mr_log)
        mr_lo    = isempty(valid) ? global_clims[1] : minimum(valid)
        mr_hi    = isempty(valid) ? global_clims[2] : maximum(valid)

        # ── Base layer: heatmap of log₁₀(Ṁs) — shared color scale ───────────
        p = Plots.heatmap(
            collect(β_grid), collect(log_Mcm_grid), Mr_log;
            color         = :batlow,
            clims         = global_clims,   # same scale on both panels
            colorbar      = false,          # shared colorbar lives between panels
            xlabel        = "β",
            ylabel        = "log₁₀ Mcm  (N·m)",
            title         = title_str,
            framestyle    = :box,
            titlefontsize = 9,
            guidefontsize = 9,
            tickfontsize  = 8,
            ylims         = (log_Mcm_lo, log_Mcm_hi),
            xlims         = (β_lo, β_hi),
            size          = (720, 520))

        # ── Overlay: log-likelihood contours (manual via Contour.jl) ────────
        # Each level styled by CI: dotted=68.3%, dashed=90%/99.9%, solid=95%/99%.
        β_vec    = collect(β_grid)
        lMcm_vec = collect(log_Mcm_grid)
        for (lev, _, ci_style, ci_lw) in ci_levels
            for cl in Contour.lines(Contour.contour(β_vec, lMcm_vec, ΔLL', lev))
                xs, ys = Contour.coordinates(cl)
                Plots.plot!(xs, ys; color=:white, lw=ci_lw, linestyle=ci_style, label="")
            end
        end

        # ── MLE marker ────────────────────────────────────────────────────────
        Plots.scatter!([β̂], [lMcm_hat];
            color=:white, markersize=6, markerstrokewidth=1.5,
            markerstrokecolor=:black, label="")
        Plots.annotate!(β̂, lMcm_hat + (log_Mcm_hi - log_Mcm_lo) * 0.04,
            Plots.text("H", 13, :center, :white))

        # ── Stats box — top left ──────────────────────────────────────────────
        step_ann = (log_Mcm_hi - log_Mcm_lo) * 0.07
        stats = [
            @sprintf("Lmax       = %.2f",  LL_max),
            @sprintf("N events   = %d",    n_ev),
            @sprintf("Norm: 95%% CI at 0.0"),
            isfinite(mcm_hat) && mcm_hat < 11.5 ?
                @sprintf("Beta MLE   = %.4f", β̂) :
                @sprintf("Beta MLE   = %.4f", β̂),
            isfinite(mcm_hat) && mcm_hat < 11.5 ?
                @sprintf("Mcm MLE    = %.2f Mw", mcm_hat) :
                "Mcm MLE    = unconstrained",
        ]
        if !isempty(valid)
            push!(stats, @sprintf("Ms(95%%CI lo) = %.2e", 10^mr_lo))
            push!(stats, @sprintf("Ms(95%%CI hi) = %.2e", 10^mr_hi))
        end
       for (k, txt) in enumerate(stats)
				    Plots.annotate!(
				        β_lo + 0.01,
				        log_Mcm_hi - 2 - (k-1) * step_ann,
				        Plots.text(
				            txt,
				            6,
				            :white,
				            :left,
				            "Courier"
				        )
				    )
end

        # ── CI legend — bottom right ───────────────────────────────────────────
        leg_step = (log_Mcm_hi - log_Mcm_lo) * 0.068
        leg_x    = β_hi - 0.015
        leg_y0   = log_Mcm_lo + (log_Mcm_hi - log_Mcm_lo) * 0.03
        Plots.annotate!(leg_x, leg_y0 + length(ci_levels) * leg_step,
            Plots.text("D=−2Δℓ  |  CI", 6, :right, :white, "Courier"))
        for (k, (lev, ci_lbl, _, _)) in enumerate(ci_levels)
            Plots.annotate!(leg_x, leg_y0 + (k - 1) * leg_step,
                Plots.text(@sprintf("%+6.2f   |  %s", lev, ci_lbl), 6, :right, :white, "Courier"))
        end

        # ── Right axis — corner magnitude Mw ──────────────────────────────────
        p2 = twinx(p)
        Plots.plot!(p2, [NaN], [NaN];
            ylims          = (log_Mcm_lo, log_Mcm_hi),
            yticks         = (lMcm_tick_vals, mw_tick_labels),
            ylabel         = "Corner Magnitude  Mw",
            yguidefontsize = 9,
            ytickfontsize  = 8,
            framestyle     = :box,
            legend         = false,cbar=true)

        return p
    end

    # ── Build both panels ─────────────────────────────────────────────────────
    p_ll_full = make_ll_plot(
        ΔLL_full, LL_max_full, β_full, lMcm_full, mcm_full,
        length(moments_full),
        "ΔlnL  Full catalog  (n=$(length(moments_full)))5% CI at contour 0.0", α0_full)

    p_ll_ns = make_ll_plot(
        ΔLL_noswarm, LL_max_noswarm, β_noswarm, lMcm_noswarm, mcm_noswarm,
        length(moments_noswarm),
        "ΔlnL  Swarm-free  (n=$(length(moments_noswarm))) 95% CI at contour 0.0", α0_noswarm)

    # ── Shared colorbar panel (narrow strip between the two main panels) ──────
    _n   = 256
    _cby = collect(range(global_clims[1], global_clims[2], length=_n))
    _cbz = reshape(_cby, _n, 1)
    p_cbar = Plots.heatmap(
        [0.0], _cby, _cbz;
        color         = :batlow,
        clims         = global_clims,
        colorbar      = false,
        xticks        = false,
        yticks        = :auto,
        ylabel        = "log₁₀ Ṁs  (N·m/yr)",
        yguidefontsize = 9,
        ytickfontsize  = 8,
        xlabel        = "",
        title         = "",
        framestyle    = :box)

    # ── Print summary ─────────────────────────────────────────────────────────
    println("─"^60)
    println("LOG-LIKELIHOOD MAP  (Kagan 2002a eq. 37)")
    println("Normalization: ℓ_norm = ℓ − ℓ_max + χ²₂(0.99)/2  →  max ≈ 4.61, 99% CI = 0.0")
    println("CI contour levels  [ℓ_norm(p) = χ²₂(0.99)/2 − χ²₂(p)/2]:")
    println("  68.3% → $(round(ci_level(0.683), digits=2))")
    println("  90.0% → $(round(ci_level(0.90),  digits=2))")
    println("  95.0% → $(round(ci_level(0.95),  digits=2))  ← reference")
    println("  99.0% → $(round(ci_level(0.99),  digits=2))  ← coupling CI (= 0.0)")
    println("  99.9% → $(round(ci_level(0.999), digits=2))")
    println("─"^60)
    println("Full catalog:")
    println(@sprintf("  β̂   = %.4f", β_full))
    isfinite(mcm_full) && mcm_full < 11.5 ?
        println(@sprintf("  mcm = %.2f Mw", mcm_full)) :
        println("  Mcm: unconstrained (ridge extends to large Mcm)")
    println()
    println("Swarm-free catalog:")
    println(@sprintf("  β̂   = %.4f", β_noswarm))
    isfinite(mcm_noswarm) && mcm_noswarm < 11.5 ?
        println(@sprintf("  mcm = %.2f Mw", mcm_noswarm)) :
        println("  Mcm: unconstrained (ridge extends to large Mcm)")
    println("─"^60)

    # ── Combine and save ──────────────────────────────────────────────────────
    fig_ll = Plots.plot(p_ll_full, p_cbar, p_ll_ns;
        layout        = @layout([a{0.455w} b{0.01w} c{0.455w}]),
        size          = (1480, 520),
        left_margin   = 8Plots.mm,
        right_margin  = 8Plots.mm,
        bottom_margin = 6Plots.mm,
        top_margin    = 4Plots.mm)

    savefig(fig_ll, "figs/png/fig05_loglik_map_tgr.png")
    fig_ll
end

# ╔═╡ aa8d41ea-c8c4-4cbb-9f08-c3572e9f25b8
begin
    _topo_kw = (fillrange=minimum(elevations_km), fillalpha=0.25,
                fillcolor=:lightgray, linecolor=:gray60, linewidth=1,
                ylabel="Elevation (km)", label=false, legend=:bottomright, grid=false)
x_rift_km = 135.4  
	    # Draw vspan last so it sits on top of the twinx layer
ylo, yhi = extrema(df_moment_by_position.log10_moment)
pad = 0.5
p5 = Plots.plot(Shape([x_rift_km-50, x_rift_km+50, x_rift_km+50, x_rift_km-50],
                      [ylo-pad, ylo-pad, yhi+pad, yhi+pad]);
            fillcolor=:darkgoldenrod1, fillalpha=0.25, linewidth=0, label="",fontsize=12, size=(700, 350))
    Plots.plot!(p5,df_moment_by_position.position_bin_km, df_moment_by_position.log10_moment;
                    marker=:circle, markersize=5, markerstrokewidth=0, linewidth=0,
                    label="Total M₀ (no swarm)", color=:royalblue,
                    xlabel="Distance along rift axis (km)", ylabel="log₁₀(M₀)  [N·m]",
                    title="Moment Release Along Profile", legend=:topright,
                    framestyle=:box, legendfontsize=12)

    Plots.plot!(twinx(p5), distances_topo, elevations_km; _topo_kw...)

    savefig(p5, "figs/png/fig06_seismic_profiles.png")
	savefig(p5, "figs/svg/fig06_seismic_profiles.svg")
    p5
end

# ╔═╡ e3e57f66-37fb-11f1-b90c-f14641cb36db
md"""
## 10 · Tapered Gutenberg-Richter Analysis (Kagan 2002a/b)

### The TGR distribution

$$\Phi(M) = \left(\frac{M_t}{M}\right)^{\!\beta}
            \exp\!\left(\frac{M_t - M}{M_{cm}}\right), \quad M \geq M_t$$

Probability density: $f(M) = (\beta + \gamma M)/M \cdot \Phi(M)$, where **γ = 1/M_cm**.

---

β is the **moment-space exponent** (β = b · 2/3). Universal tectonic value: β ≈ 0.60–0.67 (b ≈ 0.9–1.0).

| Symptom | Effect on β |
|---------|------------|
| Swarm inflation (many small events) | β overestimated |
| Incomplete catalog below Mc | β underestimated |
| Short catalog (n < 100 above Mc) | σ_β large; Mcm unconstrained |

---

γ = 1/Mcm is the **reciprocal of the corner moment**. At the joint MLE, β and γ
satisfy β·S₁ + γ·S₂ = n, making them **anti-correlated**: a smaller Mcm (larger γ)
forces a larger β because the model attributes fewer large-moment events to the
power-law body. When γ → 0 (Mcm → ∞, pure G-R): β(0) = n/B = β̂_seq exactly,
so **Δβ = 0 is the correct result** when Mcm is unconstrained.

---

### Analysis scenarios

| ID | Catalog | MLE method |
|----|---------|-----------|
| E′ | Full (post-$(catalog_start_year)) | Joint |
| F′ | Swarm-free | Joint |
"""

# ╔═╡ e3e5932c-37fb-11f1-a160-9f344bd85265
begin fig04 = plot_tgr_comparison(moments_full, Mt_natron, tgr_full_joint, tgr_full_joint;
                    title="TGR Joint MLE — Full catalog (post-$(catalog_start_year), n=$(n_full))",
                    catalog_label="full")

	fig03 = plot_tgr_comparison(moments_noswarm, Mt_natron, tgr_ns_joint, tgr_ns_joint;
                    title="TGR Joint MLE — Swarm-free catalog (n=$(n_noswarm))",
                    catalog_label="swarm-free")
	
    fig_tgr_joint = Plots.plot(fig04, fig03;
        layout        = @layout([a{0.455w} c{0.455w}]),
        size          = (1480, 520),
        left_margin   = 8Plots.mm,
        right_margin  = 8Plots.mm,
        bottom_margin = 6Plots.mm,
        top_margin    = 4Plots.mm)

    savefig(fig_tgr_joint, "figs/png/fig03_tgr_joint_mle.png")
    fig_tgr_joint
end

# ╔═╡ 94f61a30-e7af-41da-9d30-228455407cdf
begin
	fig_combined = Plots.plot(
    fig_tgr_joint,            # top row
    fig_ll;  # bottom row
    layout = [1,1],
    size          = (1480, 1040),   # double the height
    left_margin   = 8Plots.mm,
    right_margin  = 8Plots.mm,
    bottom_margin = 6Plots.mm,
    top_margin    = 4Plots.mm)

savefig(fig_combined, "figs/png/fig_combined.png")
savefig(fig_combined, "figs/svg/fig_combined.svg")
fig_combined
end

# ╔═╡ e3e5970a-37fb-11f1-8572-e70d22f00cfd
results_tgr_full_joint = seismic_budget_analysis(
    filtered_catalog, years_difference, gps_rate_mmyr, width_km;
    method=:tgr_joint, mc=mc,
    seismogenic_thickness=seismogenic_T_km, fault_dip_deg=fault_dip_natron)

# ╔═╡ e3e59b4c-37fb-11f1-9a25-69b27740f261
begin
    Ṁ_geo_ref = results_tgr_full_joint[:geodetic_moment_rate]
    for (label, fit, α0) in [
            ("Full,       joint", tgr_full_joint, α0_full),
            ("Swarm-free, joint", tgr_ns_joint,  α0_noswarm)]
        cons = corner_moment_conservation(Ṁ_geo_ref, α0, Mt_natron, fit[:beta]; χ=1.0)
        σ_m  = corner_moment_std_error(α0, fit[:beta])
        println("$label:  mcm_cons = $(@sprintf("%.2f",cons[:mcm])) Mw" *
                "  σ_m = $(@sprintf("%.2f",σ_m))" *
                "  95% CI [$(@sprintf("%.1f",cons[:mcm]-1.96σ_m)), $(@sprintf("%.1f",cons[:mcm]+1.96σ_m))]")
    end
end

# ╔═╡ e3e5996c-37fb-11f1-867a-83fd9bfe72b6
results_tgr_ns_joint = seismic_budget_analysis(
    df_without_biggest, years_difference, gps_rate_mmyr, width_km;
    method=:tgr_joint, mc=mc,
    seismogenic_thickness=seismogenic_T_km, fault_dip_deg=fault_dip_natron)

# ╔═╡ e3e59f0c-37fb-11f1-b572-8df9ea168683
md"""
## 11 · Final Synthesis

Geodetic reference: **dip-corrected** (δ = $(Int(fault_dip_natron))°).
When E = E′ or F = F′, Mcm is unconstrained and both TGR methods reduce to G-R integration.
"""

# ╔═╡ a9b8c7d6-0000-4000-8000-111122223333
md"""
### 11b · Kostrov Tensor Summation — Method

Seismic moment is a **tensor** quantity. Simply adding the scalar M₀ of the 2007 dike to
the catalog total would ignore that the two sources have fundamentally different geometries:
the catalog events are shear failures (double-couple, DC) on the Natron border fault, while
the dike is a tensile crack that opened nearly vertically. Kostrov (1974) showed that the
correct way to combine incoherent seismic sources is element-wise summation of their 3×3
moment tensors, then extraction of an equivalent scalar moment from the result.

#### Step 1 — Per-km normalization

Before building tensors, each source's moment is divided by its own along-strike length so
that both are expressed in **N·m km⁻¹** and can be placed on a common axis:

$$m_{\rm cat} = \frac{M_0^{\rm cat}}{L_{\rm corridor}}, \qquad
  m_{\rm dike} = \frac{M_0^{\rm dike}}{L_{\rm dike}}$$

with $L_{\rm corridor} \approx$ $(round(width_km, digits=0)) km (catalog selection corridor) and
$L_{\rm dike} =$ $(Int(dike_length_km)) km (Calais et al. 2008).

#### Step 2 — Build the 3×3 moment tensors (NED frame)

**Catalog (double-couple)** — Aki & Richards (2002, eq. 4.29), normal fault
mechanism φ = $(Int(fault_strike_deg))°, δ = $(Int(fault_dip_natron))°, λ = $(Int(fault_rake_deg))°:

$$\mathbf{M}^{\rm DC}_{ij} = m_{\rm cat}\begin{pmatrix}
M_{xx} & M_{xy} & M_{xz} \\
M_{xy} & M_{yy} & M_{yz} \\
M_{xz} & M_{yz} & M_{zz}
\end{pmatrix}$$

where the six independent components are trigonometric functions of (φ, δ, λ). This tensor
is trace-free (no volume change) with eigenvalues $+m_{\rm cat},\, 0,\, -m_{\rm cat}$.

**Dike (tensile crack)** — Aki & Richards (2002, Box 3.4), vertical intrusion
φ = $(Int(dike_strike_deg))°, δ = $(Int(dike_dip_deg))°:

$$\mathbf{M}^{\rm tens}_{ij} = m_{\rm dike}\!\left[\frac{\lambda}{\lambda+2\mu}\,\delta_{ij}
  + \frac{2\mu}{\lambda+2\mu}\,n_i n_j\right]$$

where **n** = (−sin δ sin φ, sin δ cos φ, −cos δ) is the crack normal in NED and λ, μ are
the Lamé parameters. For a Poisson solid (λ = μ = $(round(SeismicBudget.SHEAR_MODULUS/1e9, digits=0))$ GPa),
the factor reduces to ⅓ δᵢⱼ + ⅔ nᵢnⱼ, giving eigenvalues $m_{\rm dike},\, m_{\rm dike}/3,\,
m_{\rm dike}/3$: predominantly isotropic (volume increase) with a CLVD component and **no
double-couple**.

#### Step 3 — Element-wise tensor sum

$$\mathbf{M}^{\rm comb} = \mathbf{M}^{\rm DC} + \mathbf{M}^{\rm tens}$$

#### Step 4 — Scalar moment from the combined tensor

The equivalent scalar moment follows the Frobenius-norm definition (Bowers & Hudson 1999):

$$M_0^{\rm comb} = \frac{1}{\sqrt{2}}\,\|\mathbf{M}^{\rm comb}\|_F
  = \sqrt{\frac{1}{2}\sum_{i,j} (M^{\rm comb}_{ij})^2}$$

For a pure DC tensor this recovers exactly M₀; for a tensile crack it returns ≈ 0.78 M₀.

#### Step 5 — Deviatoric decomposition

To isolate the **shear-equivalent** component (comparable to catalog events), the
isotropic part is removed:

$$\mathbf{M}^{\rm dev} = \mathbf{M}^{\rm comb} - \frac{\operatorname{tr}(\mathbf{M}^{\rm comb})}{3}\,\mathbf{I}$$

$M_0^{\rm dev}$ is then extracted the same way. Both scalars are reported in the coupling table.

#### Coupling ratio

Both the combined seismic term and the geodetic term are expressed per km before forming χ:

$$\chi = \frac{M_0^{\rm comb}/\rm km}{\dot{M}_{\rm geo}/\rm km} \times 100\%$$

The geodetic rate per km reduces to μ T_s v / (sin δ cos δ), which is independent of the
fault length assumed — making the comparison purely kinematic.
"""

# ╔═╡ e3e5a09c-37fb-11f1-a215-99c4504b6dc3
begin
    # ── Per-km seismic moment rates from each method ──────────────────────────
    Ṁ_B_per_km  = results_full_direct[:seismic_moment_rate]     / width_km
    Ṁ_C_per_km  = results_no_swarm[:seismic_moment_rate]        / width_km
    Ṁ_Ep_per_km = results_tgr_full_joint[:seismic_moment_rate]  / width_km
    Ṁ_Fp_per_km = results_tgr_ns_joint[:seismic_moment_rate]    / width_km

    # ── Seismic-only χ/km ─────────────────────────────────────────────────────
    chi_B  = Ṁ_B_per_km  / Ṁ_geo_per_km * 100
    chi_C  = Ṁ_C_per_km  / Ṁ_geo_per_km * 100
    chi_Ep = Ṁ_Ep_per_km / Ṁ_geo_per_km * 100
    chi_Fp = Ṁ_Fp_per_km / Ṁ_geo_per_km * 100

    # ── CI range (TGR joint 99% contour) normalised to per-km ────────────────
    chi_Ep_lo = isfinite(Ms_ci_full_lo) ? Ms_ci_full_lo / width_km / Ṁ_geo_per_km * 100 : NaN
    chi_Ep_hi = isfinite(Ms_ci_full_hi) ? Ms_ci_full_hi / width_km / Ṁ_geo_per_km * 100 : NaN
    chi_Fp_lo = isfinite(Ms_ci_ns_lo)   ? Ms_ci_ns_lo   / width_km / Ṁ_geo_per_km * 100 : NaN
    chi_Fp_hi = isfinite(Ms_ci_ns_hi)   ? Ms_ci_ns_hi   / width_km / Ṁ_geo_per_km * 100 : NaN

	Ṁ_dike_corridor_km = sqrt(11.0/18.0) * calais_dike_M0_Nm / (years_difference *
   width_km)     


    # ── Seismic + dike χ/km  (Kostrov √(11/18) applied consistently) ──────────
    chi_B_dike  = ( Ṁ_B_per_km  + Ṁ_dike_corridor_km ) / Ṁ_geo_per_km * 100
    chi_C_dike  = ( Ṁ_C_per_km  + Ṁ_dike_corridor_km ) / Ṁ_geo_per_km * 100
    chi_Ep_dike = ( Ṁ_Ep_per_km + Ṁ_dike_corridor_km ) / Ṁ_geo_per_km * 100
    chi_Fp_dike = ( Ṁ_Fp_per_km + Ṁ_dike_corridor_km ) / Ṁ_geo_per_km * 100

    chi_Ep_dike_lo = isfinite(Ms_ci_full_lo) ? ((Ms_ci_full_lo / width_km)+Ṁ_dike_corridor_km)/ Ṁ_geo_per_km * 100 : NaN
	
    chi_Ep_dike_hi = isfinite(Ms_ci_full_hi) ? ((Ms_ci_full_hi / width_km)+Ṁ_dike_corridor_km)/ Ṁ_geo_per_km * 100 : NaN
    chi_Fp_dike_lo = isfinite(Ms_ci_ns_lo)   ? ((Ms_ci_ns_lo / width_km)+Ṁ_dike_corridor_km )/ Ṁ_geo_per_km * 100 : NaN
    chi_Fp_dike_hi = isfinite(Ms_ci_ns_hi)   ? ((Ms_ci_ns_hi / width_km)+Ṁ_dike_corridor_km)/ Ṁ_geo_per_km * 100 : NaN

    # ── Seismic + dike + aseismic slip χ/km ──────────────────────────────────
    chi_B_all  = ( Ṁ_B_per_km + Ṁ_dike_corridor_km + calais_slip_M0_Nm /(years_difference*width_km) ) / Ṁ_geo_per_km * 100
    chi_C_all  = ( Ṁ_C_per_km + Ṁ_dike_corridor_km  + calais_slip_M0_Nm /(years_difference*width_km)  ) / Ṁ_geo_per_km * 100
    chi_Ep_all = ( Ṁ_Ep_per_km + Ṁ_dike_corridor_km  + calais_slip_M0_Nm /(years_difference*width_km)  ) / Ṁ_geo_per_km * 100
    chi_Fp_all = ( Ṁ_Fp_per_km + Ṁ_dike_corridor_km  + calais_slip_M0_Nm /(years_difference*width_km)  ) / Ṁ_geo_per_km * 100

    chi_Ep_all_lo =  isfinite(Ms_ci_full_lo) ? ((Ms_ci_full_lo / width_km)+Ṁ_dike_corridor_km+ calais_slip_M0_Nm /(years_difference*width_km) )/ Ṁ_geo_per_km * 100 : NaN
    chi_Ep_all_hi =  isfinite(Ms_ci_full_hi) ? ((Ms_ci_full_hi / width_km)+Ṁ_dike_corridor_km+ calais_slip_M0_Nm /(years_difference*width_km) )/ Ṁ_geo_per_km * 100 : NaN
    chi_Fp_all_lo = isfinite(Ms_ci_ns_lo)   ? ((Ms_ci_ns_lo / width_km)+Ṁ_dike_corridor_km+ calais_slip_M0_Nm /(years_difference*width_km) )/ Ṁ_geo_per_km * 100 : NaN
    chi_Fp_all_hi = isfinite(Ms_ci_ns_hi)   ? ((Ms_ci_ns_hi / width_km)+Ṁ_dike_corridor_km+ calais_slip_M0_Nm /(years_difference*width_km) )/ Ṁ_geo_per_km * 100 : NaN


    labels = [
        "A: Direct sum / km  (full)",
        "B: Direct sum / km  (no swarm)",
        "C′: TGR joint / km  (full)",
        "D′: TGR joint / km  (no swarm)",
        "A+dike:  (full)",
        "B+dike:  (no swarm)",
        "C′+dike:  (full)",
        "D′+dike:  (no swarm)",
        "A+dike+slip:  (full)",
        "B+dike+slip:  (no swarm)",
        "C′+dike+slip:   (full)",
        "D′+dike+slip:   (no swarm)"]

    chi_vals    = [chi_B, chi_C, chi_Ep, chi_Fp,
                   chi_B_dike, chi_C_dike, chi_Ep_dike, chi_Fp_dike,
                   chi_B_all,  chi_C_all,  chi_Ep_all,  chi_Fp_all]
    chi_lo_vals = [NaN, NaN, chi_Ep_lo, chi_Fp_lo,
                   NaN, NaN, chi_Ep_dike_lo, chi_Fp_dike_lo,
                   NaN, NaN, chi_Ep_all_lo,  chi_Fp_all_lo]
    chi_hi_vals = [NaN, NaN, chi_Ep_hi, chi_Fp_hi,
                   NaN, NaN, chi_Ep_dike_hi, chi_Fp_dike_hi,
                   NaN, NaN, chi_Ep_all_hi,  chi_Fp_all_hi]

    summary_df = DataFrame(
        ID      = ["A","B","C′","D′",
                   "A+dike","B+dike","C′+dike","D′+dike",
                   "A+all","B+all","C′+all","D′+all"],
        Catalog = ["Full","No-swarm","Full","No-swarm",
                   "Full","No-swarm","Full","No-swarm",
                   "Full","No-swarm","Full","No-swarm"],
        Method  = ["Direct/km","Direct/km","TGR/km","TGR/km",
                   "Kostrov","Kostrov","Kostrov","Kostrov",
                   "Kostrov","Kostrov","Kostrov","Kostrov"],
        beta    = [NaN, NaN,
                   round(tgr_full_joint[:beta], digits=4),
                   round(tgr_ns_joint[:beta],  digits=4),
                   NaN, NaN,
                   round(tgr_full_joint[:beta], digits=4),
                   round(tgr_ns_joint[:beta],  digits=4),
                   NaN, NaN,
                   round(tgr_full_joint[:beta], digits=4),
                   round(tgr_ns_joint[:beta],  digits=4)],
        chi_pct  = round.(chi_vals,    digits=1),
        chi_lo   = round.(chi_lo_vals, digits=1),
        chi_hi   = round.(chi_hi_vals, digits=1))
    rename!(summary_df, :chi_pct => "χ/km (%)", :chi_lo => "χ_lo (%)", :chi_hi => "χ_hi (%)")
    summary_df
end

# ╔═╡ e3e5a6a2-37fb-11f1-b3ac-bfb27c3c06ea
begin
    # Group 1 (rows 1–4):  seismic only         steelblue=direct, crimson=TGR
    # Group 2 (rows 5–8):  seismic + dike        teal=direct, darkorange=TGR
    # Group 3 (rows 9–12): seismic + dike + slip  royalblue=direct, purple=TGR
    point_colors = [:steelblue, :steelblue, :crimson,    :crimson,
                    :teal,      :teal,      :darkorange, :darkorange,
                    :royalblue, :royalblue, :purple,     :purple]
    n_pts2  = length(chi_vals)
    all_hi  = filter(isfinite, chi_hi_vals)
    x_max   = max(isempty(all_hi) ? maximum(filter(isfinite, chi_vals)) : maximum(all_hi),
                  maximum(filter(isfinite, chi_vals))) * 1.22
    x_max   = max(x_max, 80.0)
    y_pos   = [(i-1)*15 + 10 for i in 1:n_pts2]

    fig_chi = Plots.plot(;
        size=(1600, 1020),
        title="Seismic Coupling χ — Natron Basin\n(dip-corrected geodetic rate, δ = $(Int(fault_dip_natron))°)",
        xlabel="χ  (%)", ylabel="",
        xlim=(0, x_max), ylim=(0, n_pts2*15 + 15),
        yticks=(y_pos, labels), yflip=true,
        framestyle=:box, left_margin=10Plots.mm,
        top_margin=6Plots.mm, titlefontsize=12, ytickfontsize=15,legend=:topright,legendfontsize=11)

    # Separator: seismic-only | seismic+dike
    sep1_y = (y_pos[4] + y_pos[5]) / 2
    Plots.hline!([sep1_y]; color=:gray60, lw=1, linestyle=:dash, label="")
    Plots.annotate!(x_max * 0.99, sep1_y - 4,
        Plots.text("seismic only", 7, :right, :gray50))
    Plots.annotate!(x_max * 0.99, sep1_y + 4,
        Plots.text("+ aseismic dike (Calais 2008)", 12, :right, :gray50))

    # Separator: seismic+dike | seismic+dike+slip
    sep2_y = (y_pos[8] + y_pos[9]) / 2
    Plots.hline!([sep2_y]; color=:gray60, lw=1, linestyle=:dash, label="")
    Plots.annotate!(x_max * 0.99, sep2_y + 4,
        Plots.text("+ aseismic dike + fault slip (Calais 2008)", 12, :right, :gray50))

    for (i, (χ, χlo, χhi, c)) in enumerate(zip(chi_vals, chi_lo_vals, chi_hi_vals, point_colors))
        yp  = y_pos[i]
        lbl = i == 1  ? "Direct sum (seismic only)" :
              i == 3  ? "TGR joint (seismic only, 95% CI)" :
              i == 5  ? "Direct sum + dike" :
              i == 7  ? "TGR joint + dike (95% CI)" :
              i == 9  ? "Direct sum + dike + slip" :
              i == 11 ? "TGR joint + dike + slip (95% CI)" : ""
        if isfinite(χlo) && isfinite(χhi)
            Plots.plot!([χlo, χhi], [yp, yp]; lw=10, color=c, alpha=0.30, label="")
            Plots.scatter!([χlo, χhi], [yp, yp]; markersize=5, color=c,
                          markerstrokewidth=0, label="")
            Plots.annotate!(χlo - 0.8, yp - 2.5,
                Plots.text("$(round(χlo, digits=1))%", 12, :right, c))
            Plots.annotate!(χhi + 0.8, yp - 2.5,
                Plots.text("$(round(χhi, digits=1))%", 12, :left, c))
        elseif isfinite(χlo) && !isfinite(χhi)
            Plots.plot!([χlo, χlo + (x_max - χlo) * 0.25], [yp, yp];
                        lw=10, color=c, alpha=0.18, label="")
            Plots.scatter!([χlo], [yp]; markersize=5, color=c,
                          markerstrokewidth=0, label="")
            Plots.annotate!(χlo - 0.8, yp - 2.5,
                Plots.text("$(round(χlo, digits=1))%", 12, :right, c))
            Plots.annotate!(χlo + (x_max - χlo) * 0.27, yp - 2.5,
                Plots.text("unbounded →", 12, :left, c))
        end
        mshape = i <= 4 ? :circle : i <= 8 ? :diamond : :star5
        Plots.scatter!([χ], [yp]; markersize=10, color=c, markershape=mshape,
                      markerstrokecolor=:white, markerstrokewidth=1.5, label=lbl)
        Plots.annotate!(χ, yp + 3.5,
            Plots.text("$(round(χ, digits=1)) %", 12, :center, :black))
    end

    savefig(fig_chi, "figs/png/fig07_seismic_coupling.png")
	savefig(fig_chi, "figs/svg/fig07_seismic_coupling.svg")
    fig_chi
end

# ╔═╡ e3e5ad78-37fb-11f1-9e6b-ad37ef61ffb3
md"""
### 11a · Key Findings

All coupling ratios are expressed **per unit fault length** (N·m yr⁻¹ km⁻¹), removing
the fault-length assumption from the comparison. The geodetic rate per km reduces to
μ·T\_s·v / (sinδ cosδ) — a pure material/kinematic quantity independent of L.

**Dip correction:** using δ = $(Int(fault_dip_natron))° multiplies Ṁ\_geo by
$(round(geo_dip[:moment_rate]/geo_vertical[:moment_rate],digits=2))
relative to the vertical-fault assumption, reducing χ for all methods by the same factor.

**Swarm removal effect on β (joint MLE):**
Δβ(full → swarm-free) = $(@sprintf("%+.4f", tgr_ns_joint[:beta]-tgr_full_joint[:beta])).

**Best estimate (seismic only): Method D′** (TGR joint, swarm-free, dip-corrected) —
χ ≈ **$(round(chi_Fp, digits=1))%** (per km) →
**$(chi_Fp < 30 ? "aseismic" : chi_Fp < 60 ? "mixed" : "seismic")** deformation.

**Including 2007 dike intrusion (Calais et al. 2008, M₀ ≈ $(round(calais_dike_M0_Nm, sigdigits=2)) N·m, L = $(Int(dike_length_km)) km):**
The dike (tensile crack, δ = $(Int(dike_dip_deg))°) and catalog (DC, δ = $(Int(fault_dip_natron))°, λ = $(Int(fault_rake_deg))°)
are combined via **Kostrov (1974) tensor summation** before comparing to the geodetic rate.
D′+dike: χ ≈ **$(round(chi_Fp_dike, digits=1))%** (per km) →
**$(chi_Fp_dike < 30 ? "aseismic" : chi_Fp_dike < 60 ? "mixed" : "seismic")** deformation.
The dike alone contributes Δχ ≈ **$(round(chi_Fp_dike - chi_Fp, digits=1))%** of the geodetic budget per km.

---

**References:** Anderson & Luco (1983) · Calais et al. (2008, Nature) · Déprez et al. (2013) ·
Kagan (2002a, 2002b) · Kagan & Jackson (2000) · Kostrov (1974) ·
Saria et al. (2014) · Scordilis (2006)
"""

# ╔═╡ f0e1d2c3-b4a5-4966-8877-aabbccdd0001
begin
    mw_dike_equiv  = moment_to_magnitude(calais_dike_M0_Nm)
    Ṁ_dike_per_km = calais_dike_M0_Nm / (years_difference * dike_length_km)  # N·m/yr/km (per dike km)
    Ṁ_slip_per_km = calais_slip_M0_Nm / (years_difference * width_km)        # N·m/yr/km (per corridor km)

    println("─"^70)
    println("2007 DIKE INTRUSION — Calais et al. (2008, Nature 456, 783–787)")
    println("─"^70)
    println(@sprintf("  M₀_dike            = %.2e N·m  (Mw equiv. = %.2f)", calais_dike_M0_Nm, mw_dike_equiv))
    println(@sprintf("  Dike length        = %.0f km  |  M₀/L = %.2e N·m/km", dike_length_km, calais_dike_M0_Nm/dike_length_km))
    println(@sprintf("  Ṁ_dike / km        = %.2e N·m/yr/km  (spread over %.1f yr)", Ṁ_dike_per_km, years_difference))
    println(@sprintf("  M₀_slip (Phase 1)  = %.2e N·m  |  Ṁ_slip / km = %.2e N·m/yr/km", calais_slip_M0_Nm, Ṁ_slip_per_km))
    println()
    println("  The dike released aseismic moment not in the seismicity catalog.")
    println("  Phase 1 aseismic fault slip also aseismic (DC geometry, same fault).")
    println("  Combined with catalog via Kostrov tensor summation in Section 11.")
    println("─"^70)
end

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
CSV = "336ed68f-0bac-5ca0-87d4-7b16caf5d00b"
Chain = "8be319e6-bccf-4806-a6f7-6fae938471bc"
Contour = "d38c429a-6771-53c6-b99e-75d170b6e991"
DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
DataFramesMeta = "1313f7d8-7da2-5740-9ea0-a2ca25f37964"
Dates = "ade2ca70-3891-5945-98fb-dc099432e06a"
Distributions = "31c24e10-a181-5473-b8eb-7969acd0382f"
GMT = "5752ebe1-31b9-557e-87aa-f909b540aa54"
JSON = "682c06a0-de6a-54ab-a142-c8b1cf79cde6"
MagnitudeDistributions = "159377fa-0e0e-4acb-ad92-1ebbdec31067"
Plots = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
Printf = "de0858da-6303-5e67-8744-51eddeeeb8d7"
SpecialFunctions = "276daf66-3868-5448-9aa4-cd146d93841b"
Statistics = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
XLSX = "fdbf4ff8-1666-58a4-91e7-1b58723a45e0"

[compat]
CSV = "~0.10.16"
Chain = "~1.0.0"
Contour = "~0.6.3"
DataFrames = "~1.8.1"
DataFramesMeta = "~0.15.6"
Distributions = "~0.25.123"
GMT = "~1.38.0"
JSON = "~1.5.0"
MagnitudeDistributions = "~0.1.0"
Plots = "~1.41.6"
SpecialFunctions = "~2.7.2"
XLSX = "~0.10.4"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.12.5"
manifest_format = "2.0"
project_hash = "1200e7d4738553316f162fa7478c4934511b451d"

[[deps.Accessors]]
deps = ["CompositionsBase", "ConstructionBase", "Dates", "InverseFunctions", "MacroTools"]
git-tree-sha1 = "7063ad1083578215c7c4bf410368150abe8d5524"
uuid = "7d9f7c33-5ae7-4f3b-8dc6-eff91059b697"
version = "0.1.45"

    [deps.Accessors.extensions]
    AxisKeysExt = "AxisKeys"
    IntervalSetsExt = "IntervalSets"
    LinearAlgebraExt = "LinearAlgebra"
    StaticArraysExt = "StaticArrays"
    StructArraysExt = "StructArrays"
    TestExt = "Test"
    UnitfulExt = "Unitful"

    [deps.Accessors.weakdeps]
    AxisKeys = "94b1ba4f-4ee9-5380-92f1-94cde586c3c5"
    IntervalSets = "8197267c-284f-5f27-9208-e0e47529a953"
    LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"
    StructArrays = "09ab397b-f2b6-538f-b94a-2f83cf4a842a"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.AliasTables]]
deps = ["PtrArrays", "Random"]
git-tree-sha1 = "9876e1e164b144ca45e9e3198d0b689cadfed9ff"
uuid = "66dad0bd-aa9a-41b7-9441-69ab47430ed8"
version = "1.1.3"

[[deps.ArgCheck]]
git-tree-sha1 = "f9e9a66c9b7be1ad7372bbd9b062d9230c30c5ce"
uuid = "dce04be8-c92d-5529-be00-80e4d2c0e197"
version = "2.5.0"

[[deps.ArgTools]]
uuid = "0dad84c5-d112-42e6-8d28-ef12dabb789f"
version = "1.1.2"

[[deps.Arrow_jll]]
deps = ["Artifacts", "Bzip2_jll", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl", "Lz4_jll", "Thrift_jll", "Zlib_jll", "Zstd_jll", "boost_jll", "brotli_jll", "snappy_jll"]
git-tree-sha1 = "55ecf3d16295c26e96d2f0b65386d1a8414e2283"
uuid = "8ce61222-c28f-5041-a97a-c2198fb817bf"
version = "19.0.1+0"

[[deps.Artifacts]]
uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
version = "1.11.0"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"

[[deps.Blosc_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Lz4_jll", "Zlib_jll", "Zstd_jll"]
git-tree-sha1 = "535c80f1c0847a4c967ea945fca21becc9de1522"
uuid = "0b7ba130-8d10-5ba8-a3d6-c5182647fed9"
version = "1.21.7+0"

[[deps.Bzip2_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "1b96ea4a01afe0ea4090c5c8039690672dd13f2e"
uuid = "6e34b625-4abd-537c-b88f-471c36dfa7a0"
version = "1.0.9+0"

[[deps.CSV]]
deps = ["CodecZlib", "Dates", "FilePathsBase", "InlineStrings", "Mmap", "Parsers", "PooledArrays", "PrecompileTools", "SentinelArrays", "Tables", "Unicode", "WeakRefStrings", "WorkerUtilities"]
git-tree-sha1 = "8d8e0b0f350b8e1c91420b5e64e5de774c2f0f4d"
uuid = "336ed68f-0bac-5ca0-87d4-7b16caf5d00b"
version = "0.10.16"

[[deps.Cairo_jll]]
deps = ["Artifacts", "Bzip2_jll", "CompilerSupportLibraries_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "JLLWrappers", "Libdl", "Pixman_jll", "Xorg_libXext_jll", "Xorg_libXrender_jll", "Zlib_jll", "libpng_jll"]
git-tree-sha1 = "1fa950ebc3e37eccd51c6a8fe1f92f7d86263522"
uuid = "83423d85-b0ee-5818-9007-b63ccbeb887a"
version = "1.18.7+0"

[[deps.Chain]]
git-tree-sha1 = "765487f32aeece2cf28aa7038e29c31060cb5a69"
uuid = "8be319e6-bccf-4806-a6f7-6fae938471bc"
version = "1.0.0"

[[deps.CodecInflate64]]
deps = ["TranscodingStreams"]
git-tree-sha1 = "d981a6e8656b1e363a2731716f46851a2257deb7"
uuid = "6309b1aa-fc58-479c-8956-599a07234577"
version = "0.1.3"

[[deps.CodecZlib]]
deps = ["TranscodingStreams", "Zlib_jll"]
git-tree-sha1 = "970758a3d591a2a5c2a907c53f2e2f8c1b1d3537"
uuid = "944b1d66-785c-5afd-91f1-9de20f533193"
version = "0.7.9"

[[deps.ColorSchemes]]
deps = ["ColorTypes", "ColorVectorSpace", "Colors", "FixedPointNumbers", "PrecompileTools", "Random"]
git-tree-sha1 = "b0fd3f56fa442f81e0a47815c92245acfaaa4e34"
uuid = "35d6a980-a343-548e-a6ea-1d62b119f2f4"
version = "3.31.0"

[[deps.ColorTypes]]
deps = ["FixedPointNumbers", "Random"]
git-tree-sha1 = "67e11ee83a43eb71ddc950302c53bf33f0690dfe"
uuid = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
version = "0.12.1"
weakdeps = ["StyledStrings"]

    [deps.ColorTypes.extensions]
    StyledStringsExt = "StyledStrings"

[[deps.ColorVectorSpace]]
deps = ["ColorTypes", "FixedPointNumbers", "LinearAlgebra", "Requires", "Statistics", "TensorCore"]
git-tree-sha1 = "8b3b6f87ce8f65a2b4f857528fd8d70086cd72b1"
uuid = "c3611d14-8923-5661-9e6a-0046d554d3a4"
version = "0.11.0"
weakdeps = ["SpecialFunctions"]

    [deps.ColorVectorSpace.extensions]
    SpecialFunctionsExt = "SpecialFunctions"

[[deps.Colors]]
deps = ["ColorTypes", "FixedPointNumbers", "Reexport"]
git-tree-sha1 = "37ea44092930b1811e666c3bc38065d7d87fcc74"
uuid = "5ae59095-9a9b-59fe-a467-6f913c188581"
version = "0.13.1"

[[deps.Combinatorics]]
git-tree-sha1 = "c761b00e7755700f9cdf5b02039939d1359330e1"
uuid = "861a8166-3701-5b0c-9a16-15d98fcdc6aa"
version = "1.1.0"

[[deps.CommonSolve]]
deps = ["PrecompileTools"]
git-tree-sha1 = "6c389fa857f6ca5a95474b52a52023fd77f24cb7"
uuid = "38540f10-b2f7-11e9-35d8-d573e4eb0ff2"
version = "0.2.14"

[[deps.Compat]]
deps = ["TOML", "UUIDs"]
git-tree-sha1 = "9d8a54ce4b17aa5bdce0ea5c34bc5e7c340d16ad"
uuid = "34da2185-b29b-5c13-b0c7-acf172513d20"
version = "4.18.1"
weakdeps = ["Dates", "LinearAlgebra"]

    [deps.Compat.extensions]
    CompatLinearAlgebraExt = "LinearAlgebra"

[[deps.CompilerSupportLibraries_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "e66e0078-7015-5450-92f7-15fbd957f2ae"
version = "1.3.0+1"

[[deps.CompositionsBase]]
git-tree-sha1 = "802bb88cd69dfd1509f6670416bd4434015693ad"
uuid = "a33af91c-f02d-484b-be07-31d278c5ca2b"
version = "0.1.2"
weakdeps = ["InverseFunctions"]

    [deps.CompositionsBase.extensions]
    CompositionsBaseInverseFunctionsExt = "InverseFunctions"

[[deps.ConstructionBase]]
git-tree-sha1 = "b4b092499347b18a015186eae3042f72267106cb"
uuid = "187b0558-2788-49d3-abe0-74a17ed4e7c9"
version = "1.6.0"

    [deps.ConstructionBase.extensions]
    ConstructionBaseIntervalSetsExt = "IntervalSets"
    ConstructionBaseLinearAlgebraExt = "LinearAlgebra"
    ConstructionBaseStaticArraysExt = "StaticArrays"

    [deps.ConstructionBase.weakdeps]
    IntervalSets = "8197267c-284f-5f27-9208-e0e47529a953"
    LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"

[[deps.Contour]]
git-tree-sha1 = "439e35b0b36e2e5881738abc8857bd92ad6ff9a8"
uuid = "d38c429a-6771-53c6-b99e-75d170b6e991"
version = "0.6.3"

[[deps.Crayons]]
git-tree-sha1 = "54b76cbb40d9a0f5368c880725b2f141da77c94f"
uuid = "a8cc5b0e-0ffa-5ad4-8c14-923d3ee1735f"
version = "4.2.0"

[[deps.DataAPI]]
git-tree-sha1 = "abe83f3a2f1b857aac70ef8b269080af17764bbe"
uuid = "9a962f9c-6df0-11e9-0e5d-c546b8b5ee8a"
version = "1.16.0"

[[deps.DataFrames]]
deps = ["Compat", "DataAPI", "DataStructures", "Future", "InlineStrings", "InvertedIndices", "IteratorInterfaceExtensions", "LinearAlgebra", "Markdown", "Missings", "PooledArrays", "PrecompileTools", "PrettyTables", "Printf", "Random", "Reexport", "SentinelArrays", "SortingAlgorithms", "Statistics", "TableTraits", "Tables", "Unicode"]
git-tree-sha1 = "5fab31e2e01e70ad66e3e24c968c264d1cf166d6"
uuid = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
version = "1.8.2"

[[deps.DataFramesMeta]]
deps = ["Chain", "DataFrames", "MacroTools", "OrderedCollections", "PrettyTables", "Reexport", "TableMetadataTools"]
git-tree-sha1 = "b0652fb7f3c094cf453bf22e699712a0bed9fc83"
uuid = "1313f7d8-7da2-5740-9ea0-a2ca25f37964"
version = "0.15.6"

[[deps.DataStructures]]
deps = ["Compat", "InteractiveUtils", "OrderedCollections"]
git-tree-sha1 = "4e1fe97fdaed23e9dc21d4d664bea76b65fc50a0"
uuid = "864edb3b-99cc-5e75-8d2d-829cb0a9cfe8"
version = "0.18.22"

[[deps.DataValueInterfaces]]
git-tree-sha1 = "bfc1187b79289637fa0ef6d4436ebdfe6905cbd6"
uuid = "e2d170a0-9d28-54be-80f0-106bbe20a464"
version = "1.0.0"

[[deps.Dates]]
deps = ["Printf"]
uuid = "ade2ca70-3891-5945-98fb-dc099432e06a"
version = "1.11.0"

[[deps.Dbus_jll]]
deps = ["Artifacts", "Expat_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "473e9afc9cf30814eb67ffa5f2db7df82c3ad9fd"
uuid = "ee1fde0b-3d02-5ea6-8484-8dfef6360eab"
version = "1.16.2+0"

[[deps.DelimitedFiles]]
deps = ["Mmap"]
git-tree-sha1 = "9e2f36d3c96a820c678f2f1f1782582fcf685bae"
uuid = "8bb1440f-4735-579b-a4ab-409b98df4dab"
version = "1.9.1"

[[deps.Distributions]]
deps = ["AliasTables", "FillArrays", "LinearAlgebra", "PDMats", "Printf", "QuadGK", "Random", "SpecialFunctions", "Statistics", "StatsAPI", "StatsBase", "StatsFuns"]
git-tree-sha1 = "fbcc7610f6d8348428f722ecbe0e6cfe22e672c6"
uuid = "31c24e10-a181-5473-b8eb-7969acd0382f"
version = "0.25.123"

    [deps.Distributions.extensions]
    DistributionsChainRulesCoreExt = "ChainRulesCore"
    DistributionsDensityInterfaceExt = "DensityInterface"
    DistributionsTestExt = "Test"

    [deps.Distributions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    DensityInterface = "b429d917-457f-4dbc-8f4c-0cc954292b1d"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"

[[deps.DocStringExtensions]]
git-tree-sha1 = "7442a5dfe1ebb773c29cc2962a8980f47221d76c"
uuid = "ffbed154-4ef7-542d-bbb7-c09d3a79fcae"
version = "0.9.5"

[[deps.Downloads]]
deps = ["ArgTools", "FileWatching", "LibCURL", "NetworkOptions"]
uuid = "f43a241f-c20a-4ad4-852c-f6b1247861c6"
version = "1.7.0"

[[deps.EpollShim_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "8a4be429317c42cfae6a7fc03c31bad1970c310d"
uuid = "2702e6a9-849d-5ed8-8c21-79e8b8f9ee43"
version = "0.0.20230411+1"

[[deps.Expat_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "f4d39eee89f1e58c26bf447f1d4156c0125d6838"
uuid = "2e619515-83b5-522b-bb60-26c02a35a201"
version = "2.8.3+0"

[[deps.EzXML]]
deps = ["Printf", "XML2_jll"]
git-tree-sha1 = "7ea1aa5869e2626ccae84480e4f37185bc6f41d3"
uuid = "8f5d6c58-4d21-5cfd-889c-e3ad7ee6a615"
version = "1.2.3"

[[deps.FFMPEG]]
deps = ["FFMPEG_jll"]
git-tree-sha1 = "95ecf07c2eea562b5adbd0696af6db62c0f52560"
uuid = "c87230d0-a227-11e9-1b43-d7ebe4e7570a"
version = "0.4.5"

[[deps.FFMPEG_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "JLLWrappers", "LAME_jll", "Libdl", "Ogg_jll", "OpenSSL_jll", "Opus_jll", "PCRE2_jll", "Zlib_jll", "libaom_jll", "libass_jll", "libfdk_aac_jll", "libva_jll", "libvorbis_jll", "x264_jll", "x265_jll"]
git-tree-sha1 = "7a58e45171b63ed4782f2d36fdee8713a469e6e0"
uuid = "b22a6f82-2f65-5046-a5b2-351ab43fb4e5"
version = "8.1.2+0"

[[deps.FFTW_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "6866aec60ef98e3164cd8d6855225684207e9dff"
uuid = "f5851436-0d7a-5f13-b9de-f02708fd171a"
version = "3.3.12+0"

[[deps.FilePathsBase]]
deps = ["Compat", "Dates"]
git-tree-sha1 = "3bab2c5aa25e7840a4b065805c0cdfc01f3068d2"
uuid = "48062228-2e41-5def-b9a4-89aafe57970f"
version = "0.9.24"
weakdeps = ["Mmap", "Test"]

    [deps.FilePathsBase.extensions]
    FilePathsBaseMmapExt = "Mmap"
    FilePathsBaseTestExt = "Test"

[[deps.FileWatching]]
uuid = "7b1f6079-737a-58dc-b8bc-7a2ca5c1b5ee"
version = "1.11.0"

[[deps.FillArrays]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "5bad39456d9f0166184fce2248783dd9862645c1"
uuid = "1a297f60-69ca-5386-bcde-b61e274b549b"
version = "1.17.0"

    [deps.FillArrays.extensions]
    FillArraysPDMatsExt = "PDMats"
    FillArraysSparseArraysExt = "SparseArrays"
    FillArraysStaticArraysExt = "StaticArrays"
    FillArraysStatisticsExt = "Statistics"

    [deps.FillArrays.weakdeps]
    PDMats = "90014a1f-27ba-587c-ab20-58faa44d9150"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"
    Statistics = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"

[[deps.FixedPointNumbers]]
deps = ["Random", "Statistics"]
git-tree-sha1 = "59af96b98217c6ef4ae0dfe065ac7c20831d1a84"
uuid = "53c48c17-4a7d-5ca2-90c5-79b7896eea93"
version = "0.8.6"

[[deps.Fontconfig_jll]]
deps = ["Artifacts", "Bzip2_jll", "Expat_jll", "FreeType2_jll", "JLLWrappers", "Libdl", "Libuuid_jll", "Zlib_jll"]
git-tree-sha1 = "f85dac9a96a01087df6e3a749840015a0ca3817d"
uuid = "a3f928ae-7b40-5064-980b-68af3947d34b"
version = "2.17.1+0"

[[deps.Format]]
git-tree-sha1 = "9c68794ef81b08086aeb32eeaf33531668d5f5fc"
uuid = "1fa38f19-a742-5d3f-a2b9-30dd87b9d5f8"
version = "1.3.7"

[[deps.FreeType2_jll]]
deps = ["Artifacts", "Bzip2_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "70329abc09b886fd2c5d94ad2d9527639c421e3e"
uuid = "d7e528f0-a631-5988-bf34-fe36492bcfd7"
version = "2.14.3+1"

[[deps.FriBidi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "7a214fdac5ed5f59a22c2d9a885a16da1c74bbc7"
uuid = "559328eb-81f9-559d-9380-de523a88c83c"
version = "1.0.17+0"

[[deps.Future]]
deps = ["Random"]
uuid = "9fa8497b-333b-5362-9e8d-4d0656e87820"
version = "1.11.0"

[[deps.GDAL_jll]]
deps = ["Arrow_jll", "Artifacts", "Blosc_jll", "Expat_jll", "GEOS_jll", "HDF4_jll", "HDF5_jll", "JLLWrappers", "LERC_jll", "LibCURL_jll", "LibPQ_jll", "Libdl", "Libtiff_jll", "Lz4_jll", "NetCDF_jll", "OpenJpeg_jll", "PCRE2_jll", "PROJ_jll", "Qhull_jll", "SQLite_jll", "XML2_jll", "XZ_jll", "Zlib_jll", "Zstd_jll", "libgeotiff_jll", "libpng_jll", "libwebp_jll", "muparser_jll"]
git-tree-sha1 = "0e4385131431afe4cadb02f2e8b70156c23ac8f0"
uuid = "a7073274-a066-55f0-b90d-d619367d196c"
version = "303.1100.500+0"

[[deps.GEOS_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "fdaf62d2354bb398652ee612d487eb19d74468a6"
uuid = "d604d12d-fa86-5845-992e-78dc15976526"
version = "3.14.1+0"

[[deps.GLFW_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Libglvnd_jll", "Xorg_libXcursor_jll", "Xorg_libXi_jll", "Xorg_libXinerama_jll", "Xorg_libXrandr_jll", "libdecor_jll", "xkbcommon_jll"]
git-tree-sha1 = "9e0fb9e54594c47f278d75063980e43066e26e20"
uuid = "0656b61e-2033-5cc2-a64a-77c0f6c09b89"
version = "3.4.1+1"

[[deps.GMT]]
deps = ["Dates", "Downloads", "GDAL_jll", "GMT_jll", "Ghostscript_jll", "InteractiveUtils", "LASzip_jll", "Leptonica_jll", "LinearAlgebra", "PROJ_jll", "PrecompileTools", "Printf", "SparseArrays", "Statistics", "Tables"]
git-tree-sha1 = "1b17fff2fd05274aaa3b58d79776291ad3f3ac20"
uuid = "5752ebe1-31b9-557e-87aa-f909b540aa54"
version = "1.38.0"

    [deps.GMT.extensions]
    GMTDataFramesExt = "DataFrames"
    GMTExcelExt = "XLSX"
    GMTParkerFFTExt = "FFTW"

    [deps.GMT.weakdeps]
    DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
    FFTW = "7a1cc6ca-52ef-59f5-83cd-3a7055c09341"
    XLSX = "fdbf4ff8-1666-58a4-91e7-1b58723a45e0"

[[deps.GMT_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "FFTW_jll", "GDAL_jll", "Ghostscript_jll", "Glib_jll", "JLLWrappers", "LAPACK32_jll", "LLVMOpenMP_jll", "LibCURL_jll", "Libdl", "NetCDF_jll", "OpenBLAS32_jll", "PCRE_jll", "PROJ_jll"]
git-tree-sha1 = "a63357b5b46c5fd6f48d343b95b245cee4eb2317"
uuid = "b68b8c3f-ed99-5bef-9675-4739d9426b26"
version = "6.6.0+0"

[[deps.GR]]
deps = ["Artifacts", "Base64", "DelimitedFiles", "Downloads", "GR_jll", "JSON", "Libdl", "LinearAlgebra", "Preferences", "Printf", "Qt6Wayland_jll", "Random", "Serialization", "Sockets", "TOML", "Tar", "Test", "p7zip_jll"]
git-tree-sha1 = "4d777f73c46b46b8b5276206059cf8a195499314"
uuid = "28b8d3ca-fb5f-59d9-8090-bfdbd6d07a71"
version = "0.73.27"

    [deps.GR.extensions]
    IJuliaExt = "IJulia"

    [deps.GR.weakdeps]
    IJulia = "7073ff75-c697-5162-941a-fcdaad2a7d2a"

[[deps.GR_jll]]
deps = ["Artifacts", "Bzip2_jll", "Cairo_jll", "FFMPEG_jll", "Fontconfig_jll", "FreeType2_jll", "GLFW_jll", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Libtiff_jll", "Pixman_jll", "Qt6Base_jll", "Zlib_jll", "libpng_jll"]
git-tree-sha1 = "f8eb8f7ba13ea75083531647fc8faeda8d541f07"
uuid = "d2c73de3-f751-5644-a686-071e5b155ba9"
version = "0.73.27+0"

[[deps.Gamma]]
git-tree-sha1 = "86f86b6168a016ed88e4ae4e64577b98c3b59e8e"
uuid = "a0844989-3bd2-4988-8bea-c9407ab0941b"
version = "1.1.0"

[[deps.GettextRuntime_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl", "Libiconv_jll"]
git-tree-sha1 = "45288942190db7c5f760f59c04495064eedf9340"
uuid = "b0724c58-0f36-5564-988d-3bb0596ebc4a"
version = "0.22.4+0"

[[deps.Ghostscript_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Zlib_jll"]
git-tree-sha1 = "38044a04637976140074d0b0621c1edf0eb531fd"
uuid = "61579ee1-b43e-5ca0-a5da-69d92c66a64b"
version = "9.55.1+0"

[[deps.Giflib_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "6570366d757b50fabae9f4315ad74d2e40c0560a"
uuid = "59f7168a-df46-5410-90c8-f2779963d0ec"
version = "5.2.3+0"

[[deps.Glib_jll]]
deps = ["Artifacts", "GettextRuntime_jll", "JLLWrappers", "Libdl", "Libffi_jll", "Libiconv_jll", "Libmount_jll", "PCRE2_jll", "Zlib_jll"]
git-tree-sha1 = "090526e65de8f69648ac156daae153de8b56df62"
uuid = "7746bdde-850d-59dc-9ae8-88ece973131d"
version = "2.88.3+0"

[[deps.Graphite2_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "69ffb934a5c5b7e086a0b4fee3427db2556fba6e"
uuid = "3b182d85-2403-5c21-9c21-1e1f0cc25472"
version = "1.3.16+0"

[[deps.Grisu]]
git-tree-sha1 = "53bb909d1151e57e2484c3d1b53e19552b887fb2"
uuid = "42e2da0e-8278-4e71-bc24-59509adca0fe"
version = "1.0.2"

[[deps.HDF4_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Zlib_jll", "libaec_jll"]
git-tree-sha1 = "ea9eff9cfef5f45b771096e5c2de3de0eab937c3"
uuid = "818ab7a1-5177-5f44-ba99-6e845030c6cb"
version = "4.3.2+0"

[[deps.HDF5_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "LazyArtifacts", "LibCURL_jll", "Libdl", "MPICH_jll", "MPIPreferences", "MPItrampoline_jll", "MicrosoftMPI_jll", "OpenMPI_jll", "OpenSSL_jll", "TOML", "Zlib_jll", "libaec_jll"]
git-tree-sha1 = "e94f84da9af7ce9c6be049e9067e511e17ff89ec"
uuid = "0234f1f7-429e-5d53-9886-15a909be8d59"
version = "1.14.6+0"

[[deps.HarfBuzz_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "Graphite2_jll", "JLLWrappers", "Libdl", "Libffi_jll"]
git-tree-sha1 = "f923f9a774fcf3f5cb761bfa43aeadd689714813"
uuid = "2e76f6c2-a576-52d4-95c1-20adfe4de566"
version = "8.5.1+0"

[[deps.Hwloc_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "XML2_jll", "Xorg_libpciaccess_jll"]
git-tree-sha1 = "c35847ca5b4997fc8418836354a56c459bcf48d8"
uuid = "e33a78d0-f292-5ffc-b300-72abe9b543c8"
version = "2.14.0+0"

[[deps.HypergeometricFunctions]]
deps = ["Gamma", "LinearAlgebra"]
git-tree-sha1 = "31bb6c92405c084617facc1d7ed9eb6c402d061e"
uuid = "34004b35-14d8-5ef3-9330-4cdb6864b03a"
version = "0.3.30"

[[deps.HypothesisTests]]
deps = ["Combinatorics", "Distributions", "LinearAlgebra", "Random", "Rmath", "Roots", "Statistics", "StatsBase"]
git-tree-sha1 = "fee0691e3336a71503dada09ed61bed786b0f59f"
uuid = "09f84164-cd44-5f33-b23f-e6b0d136a0d5"
version = "0.10.13"

[[deps.ICU_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b3d8be712fbf9237935bde0ce9b5a736ae38fc34"
uuid = "a51ab1cf-af8e-5615-a023-bc2c838bba6b"
version = "76.2.0+0"

[[deps.InlineStrings]]
git-tree-sha1 = "8f3d257792a522b4601c24a577954b0a8cd7334d"
uuid = "842dd82b-1e85-43dc-bf29-5d0ee9dffc48"
version = "1.4.5"

    [deps.InlineStrings.extensions]
    ArrowTypesExt = "ArrowTypes"
    ParsersExt = "Parsers"

    [deps.InlineStrings.weakdeps]
    ArrowTypes = "31f734f8-188a-4ce0-8406-c8a06bd891cd"
    Parsers = "69de0a69-1ddd-5017-9359-2bf0b02dc9f0"

[[deps.InputBuffers]]
git-tree-sha1 = "e5392ea00942566b631e991dd896942189937b2f"
uuid = "0c81fc1b-5583-44fc-8770-48be1e1cca08"
version = "1.1.1"

[[deps.InteractiveUtils]]
deps = ["Markdown"]
uuid = "b77e0a4c-d291-57a0-90e8-8db25a27a240"
version = "1.11.0"

[[deps.InverseFunctions]]
git-tree-sha1 = "a779299d77cd080bf77b97535acecd73e1c5e5cb"
uuid = "3587e190-3f89-42d0-90ee-14403ec27112"
version = "0.1.17"
weakdeps = ["Dates", "Test"]

    [deps.InverseFunctions.extensions]
    InverseFunctionsDatesExt = "Dates"
    InverseFunctionsTestExt = "Test"

[[deps.InvertedIndices]]
git-tree-sha1 = "6da3c4316095de0f5ee2ebd875df8721e7e0bdbe"
uuid = "41ab1584-1d38-5bbf-9106-f11c6c58b48f"
version = "1.3.1"

[[deps.IrrationalConstants]]
git-tree-sha1 = "b2d91fe939cae05960e760110b328288867b5758"
uuid = "92d709cd-6900-40b7-9082-c6be49f344b6"
version = "0.2.6"

[[deps.IteratorInterfaceExtensions]]
git-tree-sha1 = "a3f24677c21f5bbe9d2a714f95dcd58337fb2856"
uuid = "82899510-4779-5014-852e-03e436cf321d"
version = "1.0.0"

[[deps.JLFzf]]
deps = ["REPL", "Random", "fzf_jll"]
git-tree-sha1 = "82f7acdc599b65e0f8ccd270ffa1467c21cb647b"
uuid = "1019f520-868f-41f5-a6de-eb00f4b6a39c"
version = "0.1.11"

[[deps.JLLWrappers]]
deps = ["Artifacts", "Preferences"]
git-tree-sha1 = "7204148362dafe5fe6a273f855b8ccbe4df8173e"
uuid = "692b3bcd-3c85-4b1f-b108-f13ce0eb3210"
version = "1.8.0"

[[deps.JSON]]
deps = ["Dates", "Logging", "Parsers", "PrecompileTools", "StructUtils", "UUIDs", "Unicode"]
git-tree-sha1 = "fe23330af47b8ab4e135b2ff65f7398c3a2bfc65"
uuid = "682c06a0-de6a-54ab-a142-c8b1cf79cde6"
version = "1.5.2"

    [deps.JSON.extensions]
    JSONArrowExt = ["ArrowTypes"]

    [deps.JSON.weakdeps]
    ArrowTypes = "31f734f8-188a-4ce0-8406-c8a06bd891cd"

[[deps.JpegTurbo_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "037babc10853eeb8e585418922246cb97b8e5b74"
uuid = "aacddb02-875f-59d6-b918-886e6ef4fbf8"
version = "3.2.0+1"

[[deps.JuliaSyntaxHighlighting]]
deps = ["StyledStrings"]
uuid = "ac6e5ff7-fb65-4e79-a425-ec3bc9c03011"
version = "1.12.0"

[[deps.Kerberos_krb5_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "0f2899fdadaab4b8f57db558ba21bdb4fb52f1f0"
uuid = "b39eb1a6-c29a-53d7-8c32-632cd16f18da"
version = "1.21.3+0"

[[deps.LAME_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "059aabebaa7c82ccb853dd4a0ee9d17796f7e1bc"
uuid = "c1c5ebd0-6772-5130-a774-d5fcae4a789d"
version = "3.100.3+0"

[[deps.LAPACK32_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl", "libblastrampoline_jll"]
git-tree-sha1 = "ff8dd29d35e5cdb26128a590487cad31b829cae3"
uuid = "17f450c3-bd24-55df-bb84-8c51b4b939e3"
version = "3.12.1+1"

[[deps.LASzip_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "be79377cdff896d9e19f5c23795b05b056e8d7cd"
uuid = "8372b9c3-1e34-5cc3-bfab-1a98e101de11"
version = "3.4.4001+0"

[[deps.LERC_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "17b94ecafcfa45e8360a4fc9ca6b583b049e4e37"
uuid = "88015f11-f218-50d7-93a8-a6af411a945d"
version = "4.1.0+0"

[[deps.LLVMOpenMP_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b7970cef8ae1c990ba0c09cd8bdc1145e006632f"
uuid = "1d63c593-3942-5779-bab2-d838dc0a180e"
version = "22.1.7+0"

[[deps.LaTeXStrings]]
git-tree-sha1 = "f88f3ccef05a6a72a0cf0ed417c8fd68530f4ab2"
uuid = "b964fa9f-0449-5b57-a5c2-d3ea65f4040f"
version = "1.4.1"

[[deps.Latexify]]
deps = ["Format", "Ghostscript_jll", "InteractiveUtils", "LaTeXStrings", "MacroTools", "Markdown", "OrderedCollections", "Requires"]
git-tree-sha1 = "df7566479bd64f20bd16b09960145e70160ffb3b"
uuid = "23fbe1c1-3f47-55db-b15f-69d7ec21a316"
version = "0.16.12"

    [deps.Latexify.extensions]
    DataFramesExt = "DataFrames"
    SparseArraysExt = "SparseArrays"
    SymEngineExt = "SymEngine"
    TectonicExt = "tectonic_jll"

    [deps.Latexify.weakdeps]
    DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    SymEngine = "123dc426-2d89-5057-bbad-38513e3affd8"
    tectonic_jll = "d7dd28d6-a5e6-559c-9131-7eb760cdacc5"

[[deps.LazyArtifacts]]
deps = ["Artifacts", "Pkg"]
uuid = "4af54fe1-eca0-43a8-85a7-787d91b784e3"
version = "1.11.0"

[[deps.Leptonica_jll]]
deps = ["Artifacts", "Giflib_jll", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Libtiff_jll", "OpenJpeg_jll", "Zlib_jll", "libpng_jll", "libwebp_jll"]
git-tree-sha1 = "bb37df9f514b5b0b8114d0f42c1ad9792dd29157"
uuid = "6a1430e4-294a-53a5-a485-ec66ef6b843c"
version = "1.87.0+0"

[[deps.LibCURL]]
deps = ["LibCURL_jll", "MozillaCACerts_jll"]
uuid = "b27032c2-a3e7-50c8-80cd-2d36dbcbfd21"
version = "0.6.4"

[[deps.LibCURL_jll]]
deps = ["Artifacts", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "Zlib_jll", "nghttp2_jll"]
uuid = "deac9b47-8bc7-5906-a0fe-35ac56dc84c0"
version = "8.15.0+0"

[[deps.LibGit2]]
deps = ["LibGit2_jll", "NetworkOptions", "Printf", "SHA"]
uuid = "76f85450-5226-5b5a-8eaa-529ad045b433"
version = "1.11.0"

[[deps.LibGit2_jll]]
deps = ["Artifacts", "LibSSH2_jll", "Libdl", "OpenSSL_jll"]
uuid = "e37daf67-58a4-590a-8e99-b0245dd2ffc5"
version = "1.9.0+0"

[[deps.LibPQ_jll]]
deps = ["Artifacts", "ICU_jll", "JLLWrappers", "Kerberos_krb5_jll", "Libdl", "OpenSSL_jll", "Zstd_jll"]
git-tree-sha1 = "c692057e05ba6da348bc45d5dab8c7a2c88da518"
uuid = "08be9ffa-1c94-5ee5-a977-46a84ec9b350"
version = "16.14.0+0"

[[deps.LibSSH2_jll]]
deps = ["Artifacts", "Libdl", "OpenSSL_jll"]
uuid = "29816b5a-b9ab-546f-933c-edad1886dfa8"
version = "1.11.3+1"

[[deps.Libdl]]
uuid = "8f399da3-3557-5675-b5ff-fb832c97cbdb"
version = "1.11.0"

[[deps.Libffi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "c8da7e6a91781c41a863611c7e966098d783c57a"
uuid = "e9f186c6-92d2-5b65-8a66-fee21dc1b490"
version = "3.4.7+0"

[[deps.Libglvnd_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll"]
git-tree-sha1 = "d36c21b9e7c172a44a10484125024495e2625ac0"
uuid = "7e76a0d4-f3c7-5321-8279-8d96eeed0f29"
version = "1.7.1+1"

[[deps.Libiconv_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "be484f5c92fad0bd8acfef35fe017900b0b73809"
uuid = "94ce4f54-9a6c-5748-9c1c-f9c7231a4531"
version = "1.18.0+0"

[[deps.Libmount_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "cc3ad4faf30015a3e8094c9b5b7f19e85bdf2386"
uuid = "4b2f31a3-9ecc-558c-b454-b3730dcb73e9"
version = "2.42.0+0"

[[deps.Libtiff_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "LERC_jll", "Libdl", "XZ_jll", "Zlib_jll", "Zstd_jll"]
git-tree-sha1 = "aebd334d06cee9f24cea70bd19a39749daf73881"
uuid = "89763e89-9b03-5906-acba-b20f662cd828"
version = "4.7.3+0"

[[deps.Libuuid_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "d620582b1f0cbe2c72dd1d5bd195a9ce73370ab1"
uuid = "38a345b3-de98-5d2b-a5d3-14cd9215e700"
version = "2.42.0+0"

[[deps.LinearAlgebra]]
deps = ["Libdl", "OpenBLAS_jll", "libblastrampoline_jll"]
uuid = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
version = "1.12.0"

[[deps.LittleCMS_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Libtiff_jll"]
git-tree-sha1 = "38928f7999753af13d4e13966ae15958ff3a917a"
uuid = "d3a379c0-f9a3-5b72-a4c0-6bf4d2e8af0f"
version = "2.19.1+0"

[[deps.LogExpFunctions]]
deps = ["DocStringExtensions", "IrrationalConstants", "LinearAlgebra"]
git-tree-sha1 = "13ca9e2586b89836fd20cccf56e57e2b9ae7f38f"
uuid = "2ab3a3ac-af41-5b50-aa03-7779005ae688"
version = "0.3.29"

    [deps.LogExpFunctions.extensions]
    LogExpFunctionsChainRulesCoreExt = "ChainRulesCore"
    LogExpFunctionsChangesOfVariablesExt = "ChangesOfVariables"
    LogExpFunctionsInverseFunctionsExt = "InverseFunctions"

    [deps.LogExpFunctions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ChangesOfVariables = "9e997f8a-9a97-42d5-a9f1-ce6bfc15e2c0"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"

[[deps.Logging]]
uuid = "56ddb016-857b-54e1-b83d-db4d58db5568"
version = "1.11.0"

[[deps.Lz4_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "191686b1ac1ea9c89fc52e996ad15d1d241d1e33"
uuid = "5ced341a-0733-55b8-9ab6-a4889d929147"
version = "1.10.1+0"

[[deps.MPICH_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Hwloc_jll", "JLLWrappers", "LazyArtifacts", "Libdl", "MPIPreferences", "TOML"]
git-tree-sha1 = "9341048b9f723f2ae2a72a5269ac2f15f80534dc"
uuid = "7cb0a576-ebde-5e09-9194-50597f1243b4"
version = "4.3.2+0"

[[deps.MPIPreferences]]
deps = ["Libdl", "Preferences"]
git-tree-sha1 = "8e98d5d80b87403c311fd51e8455d4546ba7a5f8"
uuid = "3da0fdf6-3ccc-4f1b-acd9-58baa6c99267"
version = "0.1.12"

[[deps.MPItrampoline_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "LazyArtifacts", "Libdl", "MPIPreferences", "TOML"]
git-tree-sha1 = "675df097f8eeb28998b2cfe3b25655af73d5f7df"
uuid = "f1f71cc9-e9ae-5b93-9b94-4fe0e1ad3748"
version = "5.5.6+0"

[[deps.MacroTools]]
git-tree-sha1 = "1e0228a030642014fe5cfe68c2c0a818f9e3f522"
uuid = "1914dd2f-81c6-5fcd-8719-6d5c9610ff09"
version = "0.5.16"

[[deps.MagnitudeDistributions]]
deps = ["Distributions", "HypothesisTests", "Random", "Statistics", "StatsBase"]
git-tree-sha1 = "dcd4c4232d18c7b866400fb50a4eae23125b901f"
uuid = "159377fa-0e0e-4acb-ad92-1ebbdec31067"
version = "0.1.0"

[[deps.Markdown]]
deps = ["Base64", "JuliaSyntaxHighlighting", "StyledStrings"]
uuid = "d6f4376e-aef5-505a-96c1-9c027394607a"
version = "1.11.0"

[[deps.Measures]]
git-tree-sha1 = "b513cedd20d9c914783d8ad83d08120702bf2c77"
uuid = "442fdcdd-2543-5da2-b0f3-8c86c306513e"
version = "0.3.3"

[[deps.MicrosoftMPI_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Pkg"]
git-tree-sha1 = "bc95bf4149bf535c09602e3acdf950d9b4376227"
uuid = "9237b28f-5490-5468-be7b-bb81f5f5e6cf"
version = "10.1.4+3"

[[deps.Missings]]
deps = ["DataAPI"]
git-tree-sha1 = "ec4f7fbeab05d7747bdf98eb74d130a2a2ed298d"
uuid = "e1d29d7a-bbdc-5cf2-9ac0-f12de2c33e28"
version = "1.2.0"

[[deps.Mmap]]
uuid = "a63ad114-7e13-5084-954f-fe012c677804"
version = "1.11.0"

[[deps.MozillaCACerts_jll]]
uuid = "14a3606d-f60d-562e-9121-12d972cd8159"
version = "2025.11.4"

[[deps.NaNMath]]
deps = ["OpenLibm_jll"]
git-tree-sha1 = "dbd2e8cd2c1c27f0b584f6661b4309609c5a685e"
uuid = "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3"
version = "1.1.4"

[[deps.NetCDF_jll]]
deps = ["Artifacts", "Blosc_jll", "Bzip2_jll", "HDF5_jll", "JLLWrappers", "LazyArtifacts", "LibCURL_jll", "Libdl", "MPICH_jll", "MPIPreferences", "MPItrampoline_jll", "MicrosoftMPI_jll", "OpenMPI_jll", "TOML", "XML2_jll", "Zlib_jll", "Zstd_jll", "libaec_jll", "libzip_jll"]
git-tree-sha1 = "d574803b6055116af212434460adf654ce98e345"
uuid = "7243133f-43d8-5620-bbf4-c2c921802cf3"
version = "401.900.300+0"

[[deps.NetworkOptions]]
uuid = "ca575930-c2e3-43a9-ace4-1e988b2c1908"
version = "1.3.0"

[[deps.Ogg_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b6aa4566bb7ae78498a5e68943863fa8b5231b59"
uuid = "e7412a2a-1a6e-54c0-be00-318e2571c051"
version = "1.3.6+0"

[[deps.OpenBLAS32_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl", "libblastrampoline_jll"]
git-tree-sha1 = "30870d0f2dc0b2dba76b10df1c58c7f018413e56"
uuid = "656ef2d0-ae68-5445-9ca0-591084a874a2"
version = "0.3.34+0"

[[deps.OpenBLAS_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "4536629a-c528-5b80-bd46-f80d51c5b363"
version = "0.3.29+0"

[[deps.OpenJpeg_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Libtiff_jll", "LittleCMS_jll", "libpng_jll"]
git-tree-sha1 = "215a6666fee6d6b3a6e75f2cc22cb767e2dd393a"
uuid = "643b3616-a352-519d-856d-80112ee9badc"
version = "2.5.5+0"

[[deps.OpenLibm_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "05823500-19ac-5b8b-9628-191a04bc5112"
version = "0.8.7+0"

[[deps.OpenMPI_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Hwloc_jll", "JLLWrappers", "LazyArtifacts", "Libdl", "MPIPreferences", "TOML", "Zlib_jll"]
git-tree-sha1 = "6d6c0ca4824268c1a7dca1f4721c535ac63d9074"
uuid = "fe0851c0-eecd-5654-98d4-656369965a5c"
version = "5.0.11+0"

[[deps.OpenSSL_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
version = "3.5.4+0"

[[deps.OpenSpecFun_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "1346c9208249809840c91b26703912dff463d335"
uuid = "efe28fd5-8261-553b-a9e1-b2916fc3738e"
version = "0.5.6+0"

[[deps.Opus_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e2bb57a313a74b8104064b7efd01406c0a50d2ff"
uuid = "91d4177d-7536-5919-b921-800302f37372"
version = "1.6.1+0"

[[deps.OrderedCollections]]
git-tree-sha1 = "94ba93778373a53bfd5a0caaf7d809c445292ff4"
uuid = "bac558e1-5e72-5ebc-8fee-abe8a469f55d"
version = "1.8.2"

[[deps.PCRE2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "efcefdf7-47ab-520b-bdef-62a2eaa19f15"
version = "10.44.0+1"

[[deps.PCRE_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "33398978c16bc2872c3d86affb1290c9658f35ed"
uuid = "2f80f16e-611a-54ab-bc61-aa92de5b98fc"
version = "8.45.1+0"

[[deps.PDMats]]
deps = ["LinearAlgebra", "SparseArrays", "SuiteSparse"]
git-tree-sha1 = "f07c06228a1c670ae4c87d1276b92c7c597fdda0"
uuid = "90014a1f-27ba-587c-ab20-58faa44d9150"
version = "0.11.35"

[[deps.PROJ_jll]]
deps = ["Artifacts", "JLLWrappers", "LibCURL_jll", "Libdl", "Libtiff_jll", "SQLite_jll"]
git-tree-sha1 = "fbfbc14815c5f5375abc971321aa5f468e715a38"
uuid = "58948b4f-47e0-5654-a9ad-f609743f8632"
version = "902.800.100+0"

[[deps.Pango_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "FriBidi_jll", "Glib_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "7126b66b721a605a2fec966a2874c5ed53258eb3"
uuid = "36c8627f-9965-5494-a995-c6b170f724f3"
version = "1.58.0+0"

[[deps.Parsers]]
deps = ["Dates", "PrecompileTools", "UUIDs"]
git-tree-sha1 = "3de8f5e6e90ebfa8d6d1f86997d6cdcd6a912ff3"
uuid = "69de0a69-1ddd-5017-9359-2bf0b02dc9f0"
version = "2.8.7"

[[deps.Pixman_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "LLVMOpenMP_jll", "Libdl"]
git-tree-sha1 = "e4a6721aa89e62e5d4217c0b21bd714263779dda"
uuid = "30392449-352a-5448-841d-b1acce4e97dc"
version = "0.46.4+0"

[[deps.Pkg]]
deps = ["Artifacts", "Dates", "Downloads", "FileWatching", "LibGit2", "Libdl", "Logging", "Markdown", "Printf", "Random", "SHA", "TOML", "Tar", "UUIDs", "p7zip_jll"]
uuid = "44cfe95a-1eb2-52ea-b672-e2afdf69b78f"
version = "1.12.1"
weakdeps = ["REPL"]

    [deps.Pkg.extensions]
    REPLExt = "REPL"

[[deps.PlotThemes]]
deps = ["PlotUtils", "Statistics"]
git-tree-sha1 = "41031ef3a1be6f5bbbf3e8073f210556daeae5ca"
uuid = "ccf2f8ad-2431-5c83-bf29-c5338b663b6a"
version = "3.3.0"

[[deps.PlotUtils]]
deps = ["ColorSchemes", "Colors", "Dates", "PrecompileTools", "Printf", "Random", "Reexport", "StableRNGs", "Statistics"]
git-tree-sha1 = "26ca162858917496748aad52bb5d3be4d26a228a"
uuid = "995b91a9-d308-5afd-9ec6-746e21dbc043"
version = "1.4.4"

[[deps.Plots]]
deps = ["Base64", "Contour", "Dates", "Downloads", "FFMPEG", "FixedPointNumbers", "GR", "JLFzf", "JSON", "LaTeXStrings", "Latexify", "LinearAlgebra", "Measures", "NaNMath", "Pkg", "PlotThemes", "PlotUtils", "PrecompileTools", "Printf", "REPL", "Random", "RecipesBase", "RecipesPipeline", "Reexport", "RelocatableFolders", "Requires", "Scratch", "Showoff", "SparseArrays", "Statistics", "StatsBase", "TOML", "UUIDs", "UnicodeFun", "Unzip"]
git-tree-sha1 = "83bd514e8ff16b5858ac54c53fa0bcf6002a3b00"
uuid = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
version = "1.41.7"

    [deps.Plots.extensions]
    FileIOExt = "FileIO"
    GeometryBasicsExt = "GeometryBasics"
    IJuliaExt = "IJulia"
    ImageInTerminalExt = "ImageInTerminal"
    UnitfulExt = "Unitful"

    [deps.Plots.weakdeps]
    FileIO = "5789e2e9-d7fb-5bc7-8068-2c6fae9b9549"
    GeometryBasics = "5c1252a2-5f33-56bf-86c9-59e7332b4326"
    IJulia = "7073ff75-c697-5162-941a-fcdaad2a7d2a"
    ImageInTerminal = "d8c32880-2388-543b-8c61-d9f865259254"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.PooledArrays]]
deps = ["DataAPI", "Future"]
git-tree-sha1 = "36d8b4b899628fb92c2749eb488d884a926614d3"
uuid = "2dfb63ee-cc39-5dd5-95bd-886bf059d720"
version = "1.4.3"

[[deps.PrecompileTools]]
deps = ["Preferences"]
git-tree-sha1 = "edbeefc7a4889f528644251bdb5fc9ab5348bc2c"
uuid = "aea7be01-6a6a-4083-8856-8a6e6704d82a"
version = "1.3.4"

[[deps.Preferences]]
deps = ["TOML"]
git-tree-sha1 = "8b770b60760d4451834fe79dd483e318eee709c4"
uuid = "21216c6a-2e73-6563-6e65-726566657250"
version = "1.5.2"

[[deps.PrettyTables]]
deps = ["Crayons", "LaTeXStrings", "Markdown", "PrecompileTools", "Printf", "REPL", "Reexport", "StringManipulation", "Tables"]
git-tree-sha1 = "624de6279ab7d94fc9f672f0068107eb6619732c"
uuid = "08abe8d2-0d0c-5749-adfa-8a2ac140af0d"
version = "3.3.2"

    [deps.PrettyTables.extensions]
    PrettyTablesTypstryExt = "Typstry"

    [deps.PrettyTables.weakdeps]
    Typstry = "f0ed7684-a786-439e-b1e3-3b82803b501e"

[[deps.Printf]]
deps = ["Unicode"]
uuid = "de0858da-6303-5e67-8744-51eddeeeb8d7"
version = "1.11.0"

[[deps.PtrArrays]]
git-tree-sha1 = "4fbbafbc6251b883f4d2705356f3641f3652a7fe"
uuid = "43287f4e-b6f4-7ad1-bb20-aadabca52c3d"
version = "1.4.0"

[[deps.Qhull_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "c69da20496799bbdd56c15ecf5d80a5e6cbcc904"
uuid = "784f63db-0788-585a-bace-daefebcd302b"
version = "10008.0.1004+0"

[[deps.Qt6Base_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Fontconfig_jll", "Glib_jll", "JLLWrappers", "Libdl", "Libglvnd_jll", "OpenSSL_jll", "Vulkan_Loader_jll", "Xorg_libSM_jll", "Xorg_libXext_jll", "Xorg_libXrender_jll", "Xorg_libxcb_jll", "Xorg_xcb_util_cursor_jll", "Xorg_xcb_util_image_jll", "Xorg_xcb_util_keysyms_jll", "Xorg_xcb_util_renderutil_jll", "Xorg_xcb_util_wm_jll", "Zlib_jll", "libinput_jll", "xkbcommon_jll"]
git-tree-sha1 = "144895f6166994730ee7ff8113b981fc360638f1"
uuid = "c0090381-4147-56d7-9ebc-da0b1113ec56"
version = "6.10.2+2"

[[deps.Qt6Declarative_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll", "Qt6ShaderTools_jll", "Qt6Svg_jll"]
git-tree-sha1 = "159d253ab126d5b29230cf53521899bea4ef4648"
uuid = "629bc702-f1f5-5709-abd5-49b8460ea067"
version = "6.10.2+2"

[[deps.Qt6ShaderTools_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll"]
git-tree-sha1 = "4d85eedf69d875982c46643f6b4f66919d7e157b"
uuid = "ce943373-25bb-56aa-8eca-768745ed7b5a"
version = "6.10.2+1"

[[deps.Qt6Svg_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll"]
git-tree-sha1 = "81587ff5ff25a4e1115ce191e36285ede0334c9d"
uuid = "6de9746b-f93d-5813-b365-ba18ad4a9cf3"
version = "6.10.2+0"

[[deps.Qt6Wayland_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll", "Qt6Declarative_jll"]
git-tree-sha1 = "672c938b4b4e3e0169a07a5f227029d4905456f2"
uuid = "e99dba38-086e-5de3-a5b1-6e4c66e897c3"
version = "6.10.2+1"

[[deps.QuadGK]]
deps = ["DataStructures", "LinearAlgebra"]
git-tree-sha1 = "5e8e8b0ab68215d7a2b14b9921a946fee794749e"
uuid = "1fd47b50-473d-5c70-9696-f719f8f3bcdc"
version = "2.11.3"

    [deps.QuadGK.extensions]
    QuadGKEnzymeExt = "Enzyme"

    [deps.QuadGK.weakdeps]
    Enzyme = "7da242da-08ed-463a-9acd-ee780be4f1d9"

[[deps.REPL]]
deps = ["InteractiveUtils", "JuliaSyntaxHighlighting", "Markdown", "Sockets", "StyledStrings", "Unicode"]
uuid = "3fa0cd96-eef1-5676-8a61-b3b8758bbffb"
version = "1.11.0"

[[deps.Random]]
deps = ["SHA"]
uuid = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
version = "1.11.0"

[[deps.RecipesBase]]
deps = ["PrecompileTools"]
git-tree-sha1 = "5c3d09cc4f31f5fc6af001c250bf1278733100ff"
uuid = "3cdcf5f2-1ef4-517c-9805-6587b60abb01"
version = "1.3.4"

[[deps.RecipesPipeline]]
deps = ["Dates", "NaNMath", "PlotUtils", "PrecompileTools", "RecipesBase"]
git-tree-sha1 = "45cf9fd0ca5839d06ef333c8201714e888486342"
uuid = "01d81517-befc-4cb6-b9ec-a95719d0359c"
version = "0.6.12"

[[deps.Reexport]]
git-tree-sha1 = "45e428421666073eab6f2da5c9d310d99bb12f9b"
uuid = "189a3867-3050-52da-a836-e630ba90ab69"
version = "1.2.2"

[[deps.RelocatableFolders]]
deps = ["SHA", "Scratch"]
git-tree-sha1 = "ffdaf70d81cf6ff22c2b6e733c900c3321cab864"
uuid = "05181044-ff0b-4ac5-8273-598c1e38db00"
version = "1.0.1"

[[deps.Requires]]
deps = ["UUIDs"]
git-tree-sha1 = "62389eeff14780bfe55195b7204c0d8738436d64"
uuid = "ae029012-a4dd-5104-9daa-d747884805df"
version = "1.3.1"

[[deps.Rmath]]
deps = ["Random", "Rmath_jll"]
git-tree-sha1 = "f65dcb5fa46aee0cf9ed6274ccbd597adc49aa7b"
uuid = "79098fc4-a85e-5d69-aa6a-4863f24498fa"
version = "0.7.1"

[[deps.Rmath_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e60724fd3beea548353984dc61c943ecddb0e29a"
uuid = "f50d1b31-88e8-58de-be2c-1cc44531875f"
version = "0.4.3+0"

[[deps.Roots]]
deps = ["Accessors", "CommonSolve", "Printf"]
git-tree-sha1 = "3eff988b9bd09543783e2e051b0a1eef11f65c2d"
uuid = "f2b01f46-fcfa-551c-844a-d8ac1e96c665"
version = "2.3.0"

    [deps.Roots.extensions]
    RootsChainRulesCoreExt = "ChainRulesCore"
    RootsForwardDiffExt = "ForwardDiff"
    RootsIntervalRootFindingExt = "IntervalRootFinding"
    RootsSymPyExt = "SymPy"
    RootsSymPyPythonCallExt = "SymPyPythonCall"
    RootsUnitfulExt = "Unitful"

    [deps.Roots.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    IntervalRootFinding = "d2bf35a9-74e0-55ec-b149-d360ff49b807"
    SymPy = "24249f21-da20-56a4-8eb1-6a02cf4ae2e6"
    SymPyPythonCall = "bc8888f7-b21e-4b7c-a06a-5d9c9496438c"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.SHA]]
uuid = "ea8e919c-243c-51af-8825-aaa63cd721ce"
version = "0.7.0"

[[deps.SQLite_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll", "dlfcn_win32_jll"]
git-tree-sha1 = "324744e40b84e6dc2cfaa4122ce969a083c40a6f"
uuid = "76ed43ae-9a5d-5a62-8c75-30186b810ce8"
version = "3.53.2+0"

[[deps.Scratch]]
deps = ["Dates"]
git-tree-sha1 = "9b81b8393e50b7d4e6d0a9f14e192294d3b7c109"
uuid = "6c6a2e73-6563-6170-7368-637461726353"
version = "1.3.0"

[[deps.SentinelArrays]]
deps = ["Dates", "Random"]
git-tree-sha1 = "084c47c7c5ce5cfecefa0a98dff69eb3646b5a80"
uuid = "91c51154-3ec4-41a3-a24f-3f23e20d615c"
version = "1.4.10"

[[deps.Serialization]]
uuid = "9e88b42a-f829-5b0c-bbe9-9e923198166b"
version = "1.11.0"

[[deps.Showoff]]
deps = ["Dates", "Grisu"]
git-tree-sha1 = "91eddf657aca81df9ae6ceb20b959ae5653ad1de"
uuid = "992d4aef-0814-514b-bc4d-f2e9a6c4116f"
version = "1.0.3"

[[deps.Sockets]]
uuid = "6462fe0b-24de-5631-8697-dd941f90decc"
version = "1.11.0"

[[deps.SortingAlgorithms]]
deps = ["DataStructures"]
git-tree-sha1 = "13cd91cc9be159e3f4d95b857fa2aa383b53772a"
uuid = "a2af1166-a08f-5f64-846c-94a0d3cef48c"
version = "1.2.3"

[[deps.SparseArrays]]
deps = ["Libdl", "LinearAlgebra", "Random", "Serialization", "SuiteSparse_jll"]
uuid = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
version = "1.12.0"

[[deps.SpecialFunctions]]
deps = ["IrrationalConstants", "LogExpFunctions", "OpenLibm_jll", "OpenSpecFun_jll"]
git-tree-sha1 = "2700b235561b0335d5bef7097a111dc513b8655e"
uuid = "276daf66-3868-5448-9aa4-cd146d93841b"
version = "2.7.2"

    [deps.SpecialFunctions.extensions]
    SpecialFunctionsChainRulesCoreExt = "ChainRulesCore"

    [deps.SpecialFunctions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"

[[deps.StableRNGs]]
deps = ["Random"]
git-tree-sha1 = "4f96c596b8c8258cc7d3b19797854d368f243ddc"
uuid = "860ef19b-820b-49d6-a774-d7a799459cd3"
version = "1.0.4"

[[deps.Statistics]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "ae3bb1eb3bba077cd276bc5cfc337cc65c3075c0"
uuid = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
version = "1.11.1"
weakdeps = ["SparseArrays"]

    [deps.Statistics.extensions]
    SparseArraysExt = ["SparseArrays"]

[[deps.StatsAPI]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "178ed29fd5b2a2cfc3bd31c13375ae925623ff36"
uuid = "82ae8749-77ed-4fe6-ae5f-f523153014b0"
version = "1.8.0"

[[deps.StatsBase]]
deps = ["DataAPI", "DataStructures", "LinearAlgebra", "LogExpFunctions", "Missings", "Printf", "Random", "SortingAlgorithms", "SparseArrays", "Statistics", "StatsAPI"]
git-tree-sha1 = "d1bf48bfcc554a3761a133fe3a9bb01488e06916"
uuid = "2913bbd2-ae8a-5f71-8c99-4fb6c76f3a91"
version = "0.33.21"

[[deps.StatsFuns]]
deps = ["HypergeometricFunctions", "IrrationalConstants", "LogExpFunctions", "Reexport", "Rmath", "SpecialFunctions"]
git-tree-sha1 = "1ec049c79e13fb2638ddbf8793ab2cbbeb266f45"
uuid = "4c63d2b9-4356-54db-8cca-17b64c39e42c"
version = "1.5.1"

    [deps.StatsFuns.extensions]
    StatsFunsChainRulesCoreExt = "ChainRulesCore"
    StatsFunsInverseFunctionsExt = "InverseFunctions"

    [deps.StatsFuns.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"

[[deps.StringManipulation]]
deps = ["PrecompileTools"]
git-tree-sha1 = "8a90c1d77c3277a5d43b83927b3cbe2c70a37484"
uuid = "892a3eda-7b42-436c-8928-eab12a02cf0e"
version = "0.4.7"

[[deps.StructUtils]]
deps = ["Dates", "UUIDs"]
git-tree-sha1 = "2d0fc55c61321ba245c47be599570d11bac50303"
uuid = "ec057cc2-7a8d-4b58-b3b3-92acb9f63b42"
version = "2.8.5"

    [deps.StructUtils.extensions]
    StructUtilsMeasurementsExt = ["Measurements"]
    StructUtilsStaticArraysCoreExt = ["StaticArraysCore"]
    StructUtilsTablesExt = ["Tables"]

    [deps.StructUtils.weakdeps]
    Measurements = "eff96d63-e80a-5855-80a2-b1b0885c5ab7"
    StaticArraysCore = "1e83bf80-4336-4d27-bf5d-d5a4f845583c"
    Tables = "bd369af6-aec1-5ad0-b16a-f7cc5008161c"

[[deps.StyledStrings]]
uuid = "f489334b-da3d-4c2e-b8f0-e476e12c162b"
version = "1.11.0"

[[deps.SuiteSparse]]
deps = ["Libdl", "LinearAlgebra", "Serialization", "SparseArrays"]
uuid = "4607b0f0-06f3-5cda-b6b1-a6196a1729e9"

[[deps.SuiteSparse_jll]]
deps = ["Artifacts", "Libdl", "libblastrampoline_jll"]
uuid = "bea87d4a-7f5b-5778-9afe-8cc45184846c"
version = "7.8.3+2"

[[deps.TOML]]
deps = ["Dates"]
uuid = "fa267f1f-6049-4f14-aa54-33bafae1ed76"
version = "1.0.3"

[[deps.TableMetadataTools]]
deps = ["DataAPI", "Dates", "TOML", "Tables", "Unitful"]
git-tree-sha1 = "c0405d3f8189bb9a9755e429c6ea2138fca7e31f"
uuid = "9ce81f87-eacc-4366-bf80-b621a3098ee2"
version = "0.1.0"

[[deps.TableTraits]]
deps = ["IteratorInterfaceExtensions"]
git-tree-sha1 = "c06b2f539df1c6efa794486abfb6ed2022561a39"
uuid = "3783bdb8-4a98-5b6b-af9a-565f29a5fe9c"
version = "1.0.1"

[[deps.Tables]]
deps = ["DataAPI", "DataValueInterfaces", "IteratorInterfaceExtensions", "OrderedCollections", "TableTraits"]
git-tree-sha1 = "a94d9bdda1b7bed0046cea645639ab3f62196fac"
uuid = "bd369af6-aec1-5ad0-b16a-f7cc5008161c"
version = "1.14.0"

[[deps.Tar]]
deps = ["ArgTools", "SHA"]
uuid = "a4e569a6-e804-4fa4-b0f3-eef7a1d5b13e"
version = "1.10.0"

[[deps.TensorCore]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "1feb45f88d133a655e001435632f019a9a1bcdb6"
uuid = "62fd8b95-f654-4bbd-a8a5-9c27f68ccd50"
version = "0.1.1"

[[deps.Test]]
deps = ["InteractiveUtils", "Logging", "Random", "Serialization"]
uuid = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
version = "1.11.0"

[[deps.Thrift_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "boost_jll"]
git-tree-sha1 = "4d16a4b4eab80099c19342b10d0bdb252c39bea6"
uuid = "e0b8ae26-5307-5830-91fd-398402328850"
version = "0.21.1+0"

[[deps.TranscodingStreams]]
git-tree-sha1 = "0c45878dcfdcfa8480052b6ab162cdd138781742"
uuid = "3bb67fe8-82b1-5028-8e26-92a6c54297fa"
version = "0.11.3"

[[deps.UUIDs]]
deps = ["Random", "SHA"]
uuid = "cf7118a7-6976-5b1a-9a39-7adc72f591a4"
version = "1.11.0"

[[deps.Unicode]]
uuid = "4ec0a83e-493e-50e2-b9ac-8f72acf5a8f5"
version = "1.11.0"

[[deps.UnicodeFun]]
deps = ["REPL"]
git-tree-sha1 = "53915e50200959667e78a92a418594b428dffddf"
uuid = "1cfade01-22cf-5700-b092-accc4b62d6e1"
version = "0.4.1"

[[deps.Unitful]]
deps = ["Dates", "LinearAlgebra", "Random"]
git-tree-sha1 = "57e1b2c9de4bd6f40ecb9de4ac1797b81970d008"
uuid = "1986cc42-f94f-5a68-af5c-568840ba703d"
version = "1.28.0"

    [deps.Unitful.extensions]
    ConstructionBaseUnitfulExt = "ConstructionBase"
    ForwardDiffExt = "ForwardDiff"
    InverseFunctionsUnitfulExt = "InverseFunctions"
    LatexifyExt = ["Latexify", "LaTeXStrings"]
    NaNMathExt = "NaNMath"
    PrintfExt = "Printf"

    [deps.Unitful.weakdeps]
    ConstructionBase = "187b0558-2788-49d3-abe0-74a17ed4e7c9"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"
    LaTeXStrings = "b964fa9f-0449-5b57-a5c2-d3ea65f4040f"
    Latexify = "23fbe1c1-3f47-55db-b15f-69d7ec21a316"
    NaNMath = "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3"
    Printf = "de0858da-6303-5e67-8744-51eddeeeb8d7"

[[deps.Unzip]]
git-tree-sha1 = "ca0969166a028236229f63514992fc073799bb78"
uuid = "41fe7b60-77ed-43a1-b4f0-825fd5a5650d"
version = "0.2.0"

[[deps.Vulkan_Loader_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Wayland_jll", "Xorg_libX11_jll", "Xorg_libXrandr_jll", "xkbcommon_jll"]
git-tree-sha1 = "2f0486047a07670caad3a81a075d2e518acc5c59"
uuid = "a44049a8-05dd-5a78-86c9-5fde0876e88c"
version = "1.3.243+0"

[[deps.Wayland_jll]]
deps = ["Artifacts", "EpollShim_jll", "Expat_jll", "JLLWrappers", "Libdl", "Libffi_jll"]
git-tree-sha1 = "96478df35bbc2f3e1e791bc7a3d0eeee559e60e9"
uuid = "a2964d1f-97da-50d4-b82a-358c7fce9d89"
version = "1.24.0+0"

[[deps.WeakRefStrings]]
deps = ["DataAPI", "InlineStrings", "Parsers"]
git-tree-sha1 = "0716e01c3b40413de5dedbc9c5c69f27cddfddfc"
uuid = "ea10d353-3f73-51f8-a26c-33c1cb351aa5"
version = "1.4.3"

[[deps.WorkerUtilities]]
git-tree-sha1 = "cd1659ba0d57b71a464a29e64dbc67cfe83d54e7"
uuid = "76eceee3-57b5-4d4a-8e66-0e911cebbf60"
version = "1.6.1"

[[deps.XLSX]]
deps = ["Artifacts", "Dates", "EzXML", "Printf", "Tables", "ZipArchives", "ZipFile"]
git-tree-sha1 = "7fca49e6dbb35b7b7471956c2a9d3d921360a00f"
uuid = "fdbf4ff8-1666-58a4-91e7-1b58723a45e0"
version = "0.10.4"

[[deps.XML2_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Libiconv_jll", "Zlib_jll"]
git-tree-sha1 = "80d3930c6347cfce7ccf96bd3bafdf079d9c0390"
uuid = "02c8fc9c-b97f-50b9-bbe4-9be30ff0a78a"
version = "2.13.9+0"

[[deps.XZ_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b29c22e245d092b8b4e8d3c09ad7baa586d9f573"
uuid = "ffd25f8a-64ca-5728-b0f7-c24cf3aae800"
version = "5.8.3+0"

[[deps.Xorg_libICE_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a3ea76ee3f4facd7a64684f9af25310825ee3668"
uuid = "f67eecfb-183a-506d-b269-f58e52b52d7c"
version = "1.1.2+0"

[[deps.Xorg_libSM_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libICE_jll"]
git-tree-sha1 = "9c7ad99c629a44f81e7799eb05ec2746abb5d588"
uuid = "c834827a-8449-5923-a945-d239c165b7dd"
version = "1.2.6+0"

[[deps.Xorg_libX11_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll", "Xorg_xtrans_jll"]
git-tree-sha1 = "808090ede1d41644447dd5cbafced4731c56bd2f"
uuid = "4f6342f7-b3d2-589e-9d20-edeb45f2b2bc"
version = "1.8.13+0"

[[deps.Xorg_libXau_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "aa1261ebbac3ccc8d16558ae6799524c450ed16b"
uuid = "0c0b7dd1-d40b-584c-a123-a41640f87eec"
version = "1.0.13+0"

[[deps.Xorg_libXcursor_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXfixes_jll", "Xorg_libXrender_jll"]
git-tree-sha1 = "6c74ca84bbabc18c4547014765d194ff0b4dc9da"
uuid = "935fb764-8cf2-53bf-bb30-45bb1f8bf724"
version = "1.2.4+0"

[[deps.Xorg_libXdmcp_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "52858d64353db33a56e13c341d7bf44cd0d7b309"
uuid = "a3789734-cfe1-5b06-b2d0-1dd0d9d62d05"
version = "1.1.6+0"

[[deps.Xorg_libXext_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "1a4a26870bf1e5d26cd585e38038d399d7e65706"
uuid = "1082639a-0dae-5f34-9b06-72781eeb8cb3"
version = "1.3.8+0"

[[deps.Xorg_libXfixes_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "75e00946e43621e09d431d9b95818ee751e6b2ef"
uuid = "d091e8ba-531a-589c-9de9-94069b037ed8"
version = "6.0.2+0"

[[deps.Xorg_libXi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll", "Xorg_libXfixes_jll"]
git-tree-sha1 = "dcb316b3ce0941f195537dda56bea4517fcd3ff5"
uuid = "a51aa0fd-4e3c-5386-b890-e753decda492"
version = "1.8.4+0"

[[deps.Xorg_libXinerama_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll"]
git-tree-sha1 = "0ba01bc7396896a4ace8aab67db31403c71628f4"
uuid = "d1454406-59df-5ea1-beac-c340f2130bc3"
version = "1.1.7+0"

[[deps.Xorg_libXrandr_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll", "Xorg_libXrender_jll"]
git-tree-sha1 = "6c174ef70c96c76f4c3f4d3cfbe09d018bcd1b53"
uuid = "ec84b674-ba8e-5d96-8ba1-2a689ba10484"
version = "1.5.6+0"

[[deps.Xorg_libXrender_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "7ed9347888fac59a618302ee38216dd0379c480d"
uuid = "ea2f1a96-1ddc-540d-b46f-429655e07cfa"
version = "0.9.12+0"

[[deps.Xorg_libpciaccess_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "58972370b81423fc546c56a60ed1a009450177c3"
uuid = "a65dc6b1-eb27-53a1-bb3e-dea574b5389e"
version = "0.19.0+0"

[[deps.Xorg_libxcb_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXau_jll", "Xorg_libXdmcp_jll"]
git-tree-sha1 = "bfcaf7ec088eaba362093393fe11aa141fa15422"
uuid = "c7cfdc94-dc32-55de-ac96-5a1b8d977c5b"
version = "1.17.1+0"

[[deps.Xorg_libxkbfile_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "ed756a03e95fff88d8f738ebc2849431bdd4fd1a"
uuid = "cc61e674-0454-545c-8b26-ed2c68acab7a"
version = "1.2.0+0"

[[deps.Xorg_xcb_util_cursor_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_image_jll", "Xorg_xcb_util_jll", "Xorg_xcb_util_renderutil_jll"]
git-tree-sha1 = "9750dc53819eba4e9a20be42349a6d3b86c7cdf8"
uuid = "e920d4aa-a673-5f3a-b3d7-f755a4d47c43"
version = "0.1.6+0"

[[deps.Xorg_xcb_util_image_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "f4fc02e384b74418679983a97385644b67e1263b"
uuid = "12413925-8142-5f55-bb0e-6d7ca50bb09b"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll"]
git-tree-sha1 = "68da27247e7d8d8dafd1fcf0c3654ad6506f5f97"
uuid = "2def613f-5ad1-5310-b15b-b15d46f528f5"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_keysyms_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "44ec54b0e2acd408b0fb361e1e9244c60c9c3dd4"
uuid = "975044d2-76e6-5fbe-bf08-97ce7c6574c7"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_renderutil_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "5b0263b6d080716a02544c55fdff2c8d7f9a16a0"
uuid = "0d47668e-0667-5a69-a72c-f761630bfb7e"
version = "0.3.10+0"

[[deps.Xorg_xcb_util_wm_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "f233c83cad1fa0e70b7771e0e21b061a116f2763"
uuid = "c22f9ab0-d5fe-5066-847c-f4bb1cd4e361"
version = "0.4.2+0"

[[deps.Xorg_xkbcomp_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxkbfile_jll"]
git-tree-sha1 = "801a858fc9fb90c11ffddee1801bb06a738bda9b"
uuid = "35661453-b289-5fab-8a00-3d9160c6a3a4"
version = "1.4.7+0"

[[deps.Xorg_xkeyboard_config_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xkbcomp_jll"]
git-tree-sha1 = "2e59214e017a55cb87474a00fa76035c82ac0e17"
uuid = "33bec58e-1273-512f-9401-5d533626f822"
version = "2.47.0+2"

[[deps.Xorg_xtrans_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a63799ff68005991f9d9491b6e95bd3478d783cb"
uuid = "c5fb5394-a638-5e4d-96e5-b29de1b5cf10"
version = "1.6.0+0"

[[deps.ZipArchives]]
deps = ["ArgCheck", "CodecInflate64", "CodecZlib", "InputBuffers", "PrecompileTools", "TranscodingStreams", "Zlib_jll"]
git-tree-sha1 = "83f728ecb873c58b794964f8b4bed811814d4b0d"
uuid = "49080126-0e18-4c2a-b176-c102e4b3760c"
version = "2.6.0"

[[deps.ZipFile]]
deps = ["Libdl", "Printf", "Zlib_jll"]
git-tree-sha1 = "f492b7fe1698e623024e873244f10d89c95c340a"
uuid = "a5390f91-8eb1-5f08-bee0-b1d1ffed6cea"
version = "0.10.1"

[[deps.Zlib_jll]]
deps = ["Libdl"]
uuid = "83775a58-1f1d-513f-b197-d71354ab007a"
version = "1.3.1+2"

[[deps.Zstd_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "446b23e73536f84e8037f5dce465e92275f6a308"
uuid = "3161d3a3-bdf6-5164-811a-617609db77b4"
version = "1.5.7+1"

[[deps.boost_jll]]
deps = ["Artifacts", "Bzip2_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "25fb6ecbb784a45f8ea74584fa631a9e85393dd0"
uuid = "28df3c45-c428-5900-9ff8-a3135698ca75"
version = "1.87.0+0"

[[deps.brotli_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "46fda47f4215c957bc92fd5fbb5ad04fee1e3743"
uuid = "4611771a-a7d2-5e23-8d00-b1becdba1aae"
version = "1.2.0+0"

[[deps.dlfcn_win32_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e141d67ffe550eadfb5af1bdbdaf138031e4805f"
uuid = "c4b69c83-5512-53e3-94e6-de98773c479f"
version = "1.4.2+0"

[[deps.eudev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "c3b0e6196d50eab0c5ed34021aaa0bb463489510"
uuid = "35ca27e7-8b34-5b7f-bca9-bdc33f59eb06"
version = "3.2.14+0"

[[deps.fzf_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b6a34e0e0960190ac2a4363a1bd003504772d631"
uuid = "214eeab7-80f7-51ab-84ad-2988db7cef09"
version = "0.61.1+0"

[[deps.libaec_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "60f4792734488db6f42e2c7699f1d4594780bd03"
uuid = "477f73a3-ac25-53e9-8cc3-50b2fa2566f0"
version = "1.1.7+0"

[[deps.libaom_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "ef17c47d22224aaecc76e597ab21a072e025cf7b"
uuid = "a4ae2306-e953-59d6-aa16-d00cac43593b"
version = "3.14.1+0"

[[deps.libass_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "125eedcb0a4a0bba65b657251ce1d27c8714e9d6"
uuid = "0ac62f75-1d6f-5e53-bd7c-93b484bb37c0"
version = "0.17.4+0"

[[deps.libblastrampoline_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850b90-86db-534c-a0d3-1478176c7d93"
version = "5.15.0+0"

[[deps.libdecor_jll]]
deps = ["Artifacts", "Dbus_jll", "JLLWrappers", "Libdl", "Libglvnd_jll", "Pango_jll", "Wayland_jll", "xkbcommon_jll"]
git-tree-sha1 = "9bf7903af251d2050b467f76bdbe57ce541f7f4f"
uuid = "1183f4f0-6f2a-5f1a-908b-139f9cdfea6f"
version = "0.2.2+0"

[[deps.libdrm_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libpciaccess_jll"]
git-tree-sha1 = "28e57478e8a160d346a19c28b3fffb9273bcc9c2"
uuid = "8e53e030-5e6c-5a89-a30b-be5b7263a166"
version = "2.4.134+0"

[[deps.libevdev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "56d643b57b188d30cccc25e331d416d3d358e557"
uuid = "2db6ffa8-e38f-5e21-84af-90c45d0032cc"
version = "1.13.4+0"

[[deps.libfdk_aac_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "646634dd19587a56ee2f1199563ec056c5f228df"
uuid = "f638f0a6-7fb0-5443-88ba-1cc74229b280"
version = "2.0.4+0"

[[deps.libgeotiff_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "LibCURL_jll", "Libdl", "Libtiff_jll", "PROJ_jll", "Zlib_jll"]
git-tree-sha1 = "cbdbc9ae1127f81cb653a4f7545d89f8db2a17a7"
uuid = "06c338fa-64ff-565b-ac2f-249532af990e"
version = "100.702.400+0"

[[deps.libinput_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "eudev_jll", "libevdev_jll", "mtdev_jll"]
git-tree-sha1 = "91d05d7f4a9f67205bd6cf395e488009fe85b499"
uuid = "36db933b-70db-51c0-b978-0f229ee0e533"
version = "1.28.1+0"

[[deps.libpng_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "e51150d5ab85cee6fc36726850f0e627ad2e4aba"
uuid = "b53b4c65-9356-5827-b1ea-8c7a1a84506f"
version = "1.6.58+0"

[[deps.libva_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll", "Xorg_libXfixes_jll", "libdrm_jll"]
git-tree-sha1 = "7dbf96baae3310fe2fa0df0ccbb3c6288d5816c9"
uuid = "9a156e7d-b971-5f62-b2c9-67348b8fb97c"
version = "2.23.0+0"

[[deps.libvorbis_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Ogg_jll"]
git-tree-sha1 = "11e1772e7f3cc987e9d3de991dd4f6b2602663a5"
uuid = "f27f6e37-5d2b-51aa-960f-b287f2bc3b7a"
version = "1.3.8+0"

[[deps.libwebp_jll]]
deps = ["Artifacts", "Giflib_jll", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Libglvnd_jll", "Libtiff_jll", "libpng_jll"]
git-tree-sha1 = "4e4282c4d846e11dce56d74fa8040130b7a95cb3"
uuid = "c5f90fcd-3b7e-5836-afba-fc50a0988cb2"
version = "1.6.0+0"

[[deps.libzip_jll]]
deps = ["Artifacts", "Bzip2_jll", "JLLWrappers", "Libdl", "OpenSSL_jll", "XZ_jll", "Zlib_jll", "Zstd_jll"]
git-tree-sha1 = "86addc139bca85fdf9e7741e10977c45785727b7"
uuid = "337d8026-41b4-5cde-a456-74a10e5b31d1"
version = "1.11.3+0"

[[deps.mtdev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b4d631fd51f2e9cdd93724ae25b2efc198b059b1"
uuid = "009596ad-96f7-51b1-9f1b-5ce2d5e8a71e"
version = "1.1.7+0"

[[deps.muparser_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "LLVMOpenMP_jll", "Libdl"]
git-tree-sha1 = "70ee0f42a44ef6e16298e5bfc8b6e311d08e49bb"
uuid = "888e69b1-873b-5047-a2fc-24c07cbe9dc8"
version = "2.3.5+0"

[[deps.nghttp2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850ede-7688-5339-a07c-302acd2aaf8d"
version = "1.64.0+1"

[[deps.p7zip_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "3f19e933-33d8-53b3-aaab-bd5110c3b7a0"
version = "17.7.0+0"

[[deps.snappy_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "ca88363dd41d2547f52118287dd34dbbc14f3eb7"
uuid = "fe1e1685-f7be-5f59-ac9f-4ca204017dfd"
version = "1.2.3+0"

[[deps.x264_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "14cc7083fc6dff3cc44f2bc435ee96d06ed79aa7"
uuid = "1270edf5-f2f9-52d2-97e9-ab00b5d0237a"
version = "10164.0.1+0"

[[deps.x265_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e7b67590c14d487e734dcb925924c5dc43ec85f3"
uuid = "dfaa095f-4041-5dcd-9319-2fabd8486b76"
version = "4.1.0+0"

[[deps.xkbcommon_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll", "Xorg_xkeyboard_config_jll"]
git-tree-sha1 = "a1fc6507a40bf504527d0d4067d718f8e179b2b8"
uuid = "d8fb68d0-12a3-5cfd-a85a-d49703b185fd"
version = "1.13.0+0"
"""

# ╔═╡ Cell order:
# ╠═0eea06d4-f12f-11f0-3178-05f6c9ae4614
# ╟─e3e53ac6-37fb-11f1-93c2-3d875fd6a6f2
# ╟─e3e53cec-37fb-11f1-8566-15f0922891b2
# ╠═64f35cae-1360-4b6d-bf01-764eb153e2ba
# ╠═56be08c4-a717-42c0-975f-ff910b3d67df
# ╟─e3e54124-37fb-11f1-bca7-670d9c0975ee
# ╠═560e5ac2-e718-4c7e-aec8-b5b33874fc71
# ╠═4900dd9a-3b0a-42ab-bb66-d6598bed52c3
# ╠═458f4b06-e829-4510-a0e7-ee26ef961bbe
# ╠═e3e547fa-37fb-11f1-ba54-851755d9ea09
# ╠═e3e54868-37fb-11f1-9b65-4f2c4253ba8e
# ╠═e3e55754-37fb-11f1-851e-e5ffb2a97993
# ╠═035d5721-d19a-4efc-8f63-b7a81b48af78
# ╠═1a9b8338-79bb-40d2-a57a-377d5d278b5d
# ╠═f158000f-1980-4f74-a4c8-4a37fcb87cbd
# ╠═e3d1adc0-55d2-4a63-91bf-92716cc74b4f
# ╠═e3e55bd0-37fb-11f1-9512-8b1e340037fb
# ╠═a876f2fe-8040-40a4-aadf-898f424f00db
# ╠═4413f6ba-0022-4023-8ef2-410f200a0285
# ╠═72a7afc1-d946-4169-8174-026573133043
# ╠═cac72fa9-823a-4d19-a570-dd4651ce6088
# ╟─e3e562bc-37fb-11f1-a432-df34ed16a156
# ╠═2182af32-151e-40b5-9bd0-744d046a0c58
# ╠═e3e565e8-37fb-11f1-abd7-3d3309dccbb6
# ╠═e3e56820-37fb-11f1-8d41-2be9ae330471
# ╠═b99f7779-5027-4f53-9a62-101616cd224d
# ╟─e3e56ad2-37fb-11f1-b49d-310c100ff87f
# ╠═96ec4606-193b-4f6f-a4fd-d718f39e69d2
# ╠═42627a7e-2665-492a-90f4-57ee3f0fdd05
# ╟─e3e57036-37fb-11f1-977c-b9b249a33e6c
# ╠═8deec71d-602b-4a34-9b9e-f38351d98d12
# ╠═bb86c097-1c60-448c-afed-5172fc4de420
# ╠═e3e57130-37fb-11f1-9bb6-55f2e21e0590
# ╠═603a983c-0cd3-446f-8036-be5dc5f03b61
# ╠═40983ddc-a0cb-417a-8e57-9913c9c0c05d
# ╠═aa8d41ea-c8c4-4cbb-9f08-c3572e9f25b8
# ╠═e3e57f66-37fb-11f1-b90c-f14641cb36db
# ╟─e3e582e2-37fb-11f1-9b82-157cda25ec42
# ╟─e3e586ca-37fb-11f1-bb6b-59a581f2a84d
# ╟─e3e58744-37fb-11f1-97be-050f6a00fa1e
# ╟─e3e58b2a-37fb-11f1-aaf9-4ba38ce56880
# ╟─e3e59156-37fb-11f1-a4e2-a55a61e0ce2d
# ╠═e3e5932c-37fb-11f1-a160-9f344bd85265
# ╟─e3e595f4-37fb-11f1-b026-e37a64febc26
# ╠═e3e5970a-37fb-11f1-8572-e70d22f00cfd
# ╠═e3e5996c-37fb-11f1-867a-83fd9bfe72b6
# ╠═e3e59b4c-37fb-11f1-9a25-69b27740f261
# ╟─8ec631f1-8409-44db-9f4a-c3e6ab821f4e
# ╠═d1dc618e-1163-4e81-964c-23a32d020f45
# ╠═94f61a30-e7af-41da-9d30-228455407cdf
# ╟─e3e59f0c-37fb-11f1-b572-8df9ea168683
# ╠═a9b8c7d6-0000-4000-8000-111122223333
# ╠═e3e5a6a2-37fb-11f1-b3ac-bfb27c3c06ea
# ╠═e3e5a09c-37fb-11f1-a215-99c4504b6dc3
# ╠═e881c6be-1ad9-4332-b29c-b3e818ac9cb9
# ╠═58e73842-83e6-460f-9dc1-926a52eefa62
# ╟─e3e5ad78-37fb-11f1-9e6b-ad37ef61ffb3
# ╟─a1b2c3d4-0000-4000-8000-000000000001
# ╠═a1b2c3d4-0000-4000-8000-000000000002
# ╠═f0e1d2c3-b4a5-4966-8877-aabbccdd0001
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
