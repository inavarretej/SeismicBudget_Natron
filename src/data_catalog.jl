"""
Data loader module for loading seismicity data from external sources.
Can be imported as a module or run as a standalone script.
"""

module DataLoader

using CSV
using DataFrames
using DataFramesMeta
using JSON
using Chain
using LinearAlgebra
using Printf
using Dates
using Distributions
using Plots

export get_natron_seismicity,point_in_rectangle,rectangle_width_km,analyze_temporal_clustering

"""
    get_mw_from_mb(df)

Applies Scordilis (2006) conversion to convert mb to Mw with error propagation.
"""
function get_mw_from_mb(df)
    # Statistical constants from Scordilis (2006)
    SLOPE, INTERCEPT = 0.85, 1.03
    SLOPE_ERR, INTERCEPT_ERR = 0.04, 0.23
    
    return @chain df begin
        @transform(
            # Handle potential missing/non-string magType safely
            :is_converted = coalesce.(:magType .== "mb", false),
            :mw_estimated = ifelse.(coalesce.(:magType .== "mb", false), 
                                    SLOPE .* :mag .+ INTERCEPT, 
                                    :mag),
            :mw_error = ifelse.(coalesce.(:magType .== "mb", false), 
                                sqrt.((:mag .* SLOPE_ERR).^2 .+ INTERCEPT_ERR^2), 
                                0.0)
        )
    end
end

"""
    get_natron_seismicity(filename)

Load and process seismicity data from a CSV file.

# Arguments
- `filename`: Path to the CSV file containing seismicity data

# Returns
- DataFrame with processed seismicity catalog
"""
function get_natron_seismicity(filename)
    # 1. Load data
    df = CSV.read(filename, DataFrame, 
                  missingstring="", 
                  dateformat="yyyy-mm-ddTHH:MM:SS.sZ")
    
    # 2. Clean data
    # Clean quotes and parse types
    transform!(df, names(df, String) .=> (x -> replace.(string.(x), "\"" => "")) .=> names(df, String))
    transform!(df, [:mag, :latitude, :longitude, :depth] .=> 
                      (x -> passmissing(parse).(Float64, string.(x))) .=> 
                      [:mag, :latitude, :longitude, :depth])
    
    # 3. Filter and Convert
    clean_df = @chain df begin
        dropmissing([:latitude, :longitude, :mag, :magType])
        get_mw_from_mb()
    end
    
    # 4. Split and Join 
    df_calculated = @chain clean_df begin
        @subset(:is_converted .== true)
        @select(:time, :latitude, :longitude, :depth, :place, :mw_final = :mw_estimated, :mw_error)
    end
    
    df_original_mw = @chain clean_df begin
        @subset(coalesce.(startswith.(lowercase.(string.(:magType)), "mw"), false))
        @select(:time, :latitude, :longitude, :depth, :place, :mw_final = :mag)
        @transform(:mw_error = 0.0) 
    end
    
    master_catalog = vcat(df_calculated, df_original_mw)
    
    master_catalog = @chain master_catalog begin
        @subset(isfinite.(:mw_final), isfinite.(:depth))
    end
    
    return master_catalog
end

"""Main function when script is run directly."""
function main()
    println("Running seismicity data loader...")
    
    # Example usage - replace with your actual filename
    if length(ARGS) > 0
        filename = ARGS[1]
        println("Loading data from: $filename")
        catalog = get_natron_seismicity(filename)
        println("Loaded $(nrow(catalog)) seismic events")
    else
        println("Usage: julia data_loader.jl <filename>")
        println("Or import as module: include(\"data_loader.jl\"); using .DataLoader")
    end
end

function point_in_rectangle(px, py, lx, ly; offset=1.5/2)
            # Vector from line start to point
            vx = px - lx[1]
            vy = py - ly[1]
            
            # Vector along the line
            dx = lx[2] - lx[1]
            dy = ly[2] - ly[1]
            
            # Perpendicular vector
            perpx = -dy
            perpy = dx
            
            # Project point onto line direction
            line_length_sq = dx^2 + dy^2
            t = (vx * dx + vy * dy) / line_length_sq
            
            # Check if projection is within line segment
            if t < 0 || t > 1
                return false,0.0
            end
            
            # Check perpendicular distance
            perp_dist = abs(vx * perpx + vy * perpy) / sqrt(perpx^2 + perpy^2)

            return perp_dist <= offset, t
        end



"""
    rectangle_width_km(line_x::Vector{Float64}, line_y::Vector{Float64}, L_deg::Float64; R=6371.0)

Compute the physical width (short side) of a rotated rectangle on the sphere in kilometers.

# Arguments
- `line_x`: longitudes of the two points defining the central line (degrees)
- `line_y`: latitudes of the two points defining the central line (degrees)
- `L_deg`: rectangle width in degrees (short side)
- `R`: Earth radius in km (default 6371)

# Returns
- `L_km`: short side length in kilometers
"""
function rectangle_width_km(line_x::Vector{Float64}, line_y::Vector{Float64}, L_deg::Float64; R=6371.0)

    # Differences along the central line
    dlon = line_x[2] - line_x[1]
    dlat = line_y[2] - line_y[1]

    # Length of the line vector (degrees)
    length = sqrt(dlon^2 + dlat^2)

    # Unit perpendicular vector (short axis)
    v_lon = -dlat / length
    v_lat =  dlon / length

    # Latitude of rectangle center
    lat_c = 0.5 * (line_y[1] + line_y[2])
    lat_c_rad = deg2rad(lat_c)

    # Exact metric factor
    metric = sqrt(v_lat^2 + (cos(lat_c_rad)^2) * v_lon^2)

    # Convert degrees → km
    L_km = R * (pi/180.0) * L_deg * metric

    return L_km
end

function analyze_temporal_clustering(catalog_df; mc=mc)
    
    println("="^70)
    println("TEMPORAL CLUSTERING ANALYSIS - NATRON BASIN")
    println("="^70)
    
    # Filter catalog
    filtered = filter(row -> row.mw_final >= mc, catalog_df)
    n_events = nrow(filtered)
    
    println("\nCatalog Summary:")
    println("  Total events (M ≥ $mc): $n_events")
    println("  Time range: $(minimum(filtered.time)) to $(maximum(filtered.time))")
    
    # Calculate time span
    time_span_days = (maximum(filtered.time) - minimum(filtered.time)).value / (1000 * 86400)
    time_span_years = time_span_days / 365.25
    
    println("  Time span: $(round(time_span_years, digits=1)) years")
    println("  Average rate: $(round(n_events/time_span_years, digits=2)) events/year")
    
    # Calculate moment for each event
    filtered.moment = [10.0^(1.5 * m + 9.1) for m in filtered.mw_final]
    total_moment = sum(filtered.moment)
    
    println("\n" * "="^70)
    println("MOMENT RELEASE ANALYSIS")
    println("="^70)
    
    # Top 5 events by moment
    sorted_by_moment = sort(filtered, :moment, rev=true)
    top5_moment = sum(sorted_by_moment[1:min(5,n_events), :moment])
    top10_moment = sum(sorted_by_moment[1:min(10,n_events), :moment])
    
    println("\nMoment concentration:")
    println("  Total moment: $((@sprintf "%.2e" total_moment)) N⋅m")
    println("  Top 1 event: $(round(sorted_by_moment[1,:moment]/total_moment*100, digits=1))%")
    println("  Top 5 events: $(round(top5_moment/total_moment*100, digits=1))%")
    println("  Top 10 events: $(round(top10_moment/total_moment*100, digits=1))%")
    
    println("\nLargest events:")
    for i in 1:min(5, nrow(sorted_by_moment))
        row = sorted_by_moment[i,:]
        println(@sprintf("  %d. M%.2f on %s (%.1e N⋅m, %.1f%% of total)", 
                        i, row.mw_final, 
                        Dates.format(row.time, "yyyy-mm-dd"),
                        row.moment,
                        row.moment/total_moment*100))
    end
    
    # Check for temporal clustering
    println("\n" * "="^70)
    println("TEMPORAL CLUSTERING TEST")
    println("="^70)
    
    # Group by year - FIX: Use DataFrames.groupby explicitly
    filtered.year = Dates.year.(filtered.time)
    yearly_stats = combine(DataFrames.groupby(filtered, :year)) do df
        (n_events = nrow(df),
         total_moment = sum(df.moment),
         max_mag = maximum(df.mw_final))
    end
    
    sort!(yearly_stats, :year)
    
    println("\nAnnual seismicity:")
    println(@sprintf("%-6s %-10s %-15s %-10s", "Year", "Events", "Moment (N⋅m)", "Max Mw"))
    println("-"^45)
    
    for row in eachrow(yearly_stats)
        println(@sprintf("%-6d %-10d %-15.2e %-10.2f", 
                        row.year, row.n_events, row.total_moment, row.max_mag))
    end
    
    # Calculate coefficient of variation
    mean_events = mean(yearly_stats.n_events)
    std_events = std(yearly_stats.n_events)
    cv_events = std_events / mean_events
    
    mean_moment = mean(yearly_stats.total_moment)
    std_moment = std(yearly_stats.total_moment)
    cv_moment = std_moment / mean_moment
    
    println("\nClustering metrics:")
    println("  Mean events/year: $(round(mean_events, digits=2))")
    println("  Std dev events/year: $(round(std_events, digits=2))")
    println("  Coefficient of variation (events): $(round(cv_events, digits=2))")
    println("  Coefficient of variation (moment): $(round(cv_moment, digits=2))")
    
    if cv_moment > 2.0
        println("\n  ⚠️  HIGH CLUSTERING (CV > 2.0)")
        println("  → Moment release is NOT steady-state")
        println("  → Catalog likely captures earthquake swarm(s)")
        println("  → Seismic budget ratio will be artificially high")
    elseif cv_moment > 1.0
        println("\n  ⚙️  MODERATE CLUSTERING (CV > 1.0)")
        println("  → Some temporal variability in moment release")
        println("  → Consider longer time window for steady-state rates")
    else
        println("\n  ✓ RELATIVELY UNIFORM (CV < 1.0)")
        println("  → Moment release is fairly steady")
    end
    
    # Identify peak years
    peak_years = sort(yearly_stats, :total_moment, rev=true)[1:min(3,nrow(yearly_stats)),:]
    
    println("\nPeak activity years:")
    for row in eachrow(peak_years)
        pct = row.total_moment / total_moment * 100
        println("  $(row.year): $(round(pct, digits=1))% of total moment")
    end
    
    # Plot (without @df macro)
    p1 = Plots.scatter(filtered.time, filtered.mw_final,
                 xlabel="Time", ylabel="Magnitude",
                 title="Temporal Distribution",
                 legend=false, markersize=4,
                 markerstrokewidth=0)
    
    p2 = Plots.bar(yearly_stats.year, yearly_stats.n_events,
             xlabel="Year", ylabel="Number of Events",
             title="Annual Event Count",
             legend=false, color=:steelblue)
    
    p3 = Plots.bar(yearly_stats.year, yearly_stats.total_moment,
             xlabel="Year", ylabel="Moment Release (N⋅m)",
             title="Annual Moment Release",
             legend=false, color=:coral, yscale=:log10)
    
    combined_plot = Plots.plot(p1, p2, p3, layout=(3,1), size=(800,900))
    
    println("\n" * "="^70)
    println("INTERPRETATION FOR SEISMIC BUDGET")
    println("="^70)
    

    
    return (stats = yearly_stats, plots = combined_plot, cv_moment = cv_moment)
end



end # module DataLoader

# Only run main() if script is executed directly
if abspath(PROGRAM_FILE) == @__FILE__
    DataLoader.main()
end