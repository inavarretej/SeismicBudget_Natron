module PlotUtils

using CSV
using DataFrames
using GMT
using Printf

export plot_natron_background, load_isc_data, extract_focal_params,
       create_gmt_data, plot_focal_mechanisms_integrated,
       plot_focal_mechanisms_simple, plot_focal_mechanisms_depth, print_summary

# Focal Mechanism Plotter with Beautiful Topography Background
function plot_natron_background(R, J)
    # Set cleaner defaults
    gmtset(MAP_FRAME_TYPE="plain", FONT_ANNOT_PRIMARY="10p", FONT_LABEL="12p")
    
    # Color palette for topography
    C = makecpt(color=:etopo1, range=(-1000, 3000), continuous=true)
    
    # Plot high-resolution topography with hillshade
    grdimage("@earth_relief_15s", region=R, proj=J, cmap=C, 
             shading="+nt0.5", frame=(axes=:WSen, annot=1.0))
    
    # Optional tilted box (if file exists)
    if isfile("natron_box.txt")
        plot!("natron_box.txt", pen="1.5p,black")
    end
end

# Read and clean the ISC data
function load_isc_data(filename)
    df = CSV.read(filename, DataFrame, 
                  stringtype=String,
                  missingstring=["", "NA", "N/A"],
                  stripwhitespace=true)
    
    rename!(df, strip.(names(df)))
    
    df_clean = filter(row -> begin
        !ismissing(row.MRR) && 
        !ismissing(row.MTT) && 
        !ismissing(row.MPP) &&
        !ismissing(row.EX) &&
        strip(string(row.MRR)) != "" &&
        strip(string(row.AUTHOR)) == "GCMT"
    end, df)
    
    println("Loaded $(nrow(df)) total events")
    println("Found $(nrow(df_clean)) events with complete GCMT moment tensors")
    
    return df_clean
end

# Extract focal mechanism parameters
function extract_focal_params(df)
    results = DataFrame(
        event_id = String[],
        date = String[],
        lon = Float64[],
        lat = Float64[],
        depth = Float64[],
        mw = Float64[],
        strike1 = Float64[],
        dip1 = Float64[],
        rake1 = Float64[],
        strike2 = Float64[],
        dip2 = Float64[],
        rake2 = Float64[],
        mrr = Float64[],
        mtt = Float64[],
        mpp = Float64[],
        mrt = Float64[],
        mtp = Float64[],
        mpr = Float64[]
    )
    
    colnames = names(df)
    
    for row in eachrow(df)
        try
            strike_cols = findall(x -> occursin("STRIKE", string(x)), colnames)
            dip_cols = findall(x -> occursin("DIP", string(x)), colnames)
            rake_cols = findall(x -> occursin("RAKE", string(x)), colnames)
            
            # Parse moment tensor components
            ex = parse(Int, strip(string(row.EX)))
            mrr = parse(Float64, strip(string(row.MRR))) * 10.0^ex
            mtt = parse(Float64, strip(string(row.MTT))) * 10.0^ex
            mpp = parse(Float64, strip(string(row.MPP))) * 10.0^ex
            mrt = parse(Float64, strip(string(row.MRT))) * 10.0^ex
            mtp = parse(Float64, strip(string(row.MTP))) * 10.0^ex
            mpr = parse(Float64, strip(string(row.MPR))) * 10.0^ex
            
            push!(results, (
                string(row.EVENT_ID),
                string(row.DATE),
                parse(Float64, strip(string(row.LON))),
                parse(Float64, strip(string(row.LAT))),
                strip(string(row.DEPTH)) == "" ? 15.0 : parse(Float64, strip(string(row.DEPTH))),
                strip(string(row.MW)) == "" ? 5.0 : parse(Float64, strip(string(row.MW))),
                parse(Float64, strip(string(row.STRIKE))),
                parse(Float64, strip(string(row.DIP))),
                parse(Float64, strip(string(row.RAKE))),
                parse(Float64, strip(string(row[strike_cols[2]]))),
                parse(Float64, strip(string(row[dip_cols[2]]))),
                parse(Float64, strip(string(row[rake_cols[2]]))),
                mrr, mtt, mpp, mrt, mtp, mpr
            ))
        catch e
            println("Skipping event $(row.EVENT_ID): $e")
        end
    end
    
    return results
end

# Create GMT-format focal mechanism data
function create_gmt_data(focal_data; use_aki_richards=true)
    if use_aki_richards
        # Aki-Richards format: lon lat depth strike dip rake magnitude
        gmt_data = hcat(
            focal_data.lon,
            focal_data.lat,
            focal_data.depth,
            focal_data.strike1,
            focal_data.dip1,
            focal_data.rake1,
            focal_data.mw
        )
    else
        # CMT format: lon lat depth mrr mtt mpp mrt mrp mtp exp magnitude
        exponents = zeros(nrow(focal_data))
        mrr_norm = zeros(nrow(focal_data))
        mtt_norm = zeros(nrow(focal_data))
        mpp_norm = zeros(nrow(focal_data))
        mrt_norm = zeros(nrow(focal_data))
        mtp_norm = zeros(nrow(focal_data))
        mpr_norm = zeros(nrow(focal_data))
        
        for i in 1:nrow(focal_data)
            row = focal_data[i, :]
            max_val = maximum(abs.([row.mrr, row.mtt, row.mpp, row.mrt, row.mtp, row.mpr]))
            exp = floor(Int, log10(max_val))
            exponents[i] = exp
            
            factor = 10.0^(-exp)
            mrr_norm[i] = row.mrr * factor
            mtt_norm[i] = row.mtt * factor
            mpp_norm[i] = row.mpp * factor
            mrt_norm[i] = row.mrt * factor
            mtp_norm[i] = row.mtp * factor
            mpr_norm[i] = row.mpr * factor
        end
        
        gmt_data = hcat(
            focal_data.lon,
            focal_data.lat,
            focal_data.depth,
            mrr_norm,
            mtt_norm,
            mpp_norm,
            mrt_norm,
            mpr_norm,
            mtp_norm,
            exponents,
            focal_data.mw
        )
    end
    
    return gmt_data
end

# Main plotting function - INTEGRATED VERSION
function plot_focal_mechanisms_integrated(focal_data; 
                                          title="Focal Mechanisms - Tanzania/East African Rift",
                                          output_file="focal_mechanisms_beautiful.png",
                                          scale=0.5,
                                          use_depth_colors=false)
    
    # Calculate region from data
    lon_pad, lat_pad = 0.5, 0.5
    lon_min, lon_max = extrema(focal_data.lon)
    lat_min, lat_max = extrema(focal_data.lat)
    
    R = (lon_min - lon_pad, lon_max + lon_pad, 
         lat_min - lat_pad, lat_max + lat_pad)
    J = :Mercator  # or specify width like "M15c"
    
    # Plot the beautiful topography background using your function
    plot_natron_background(R, J)
    
    if use_depth_colors
        # Plot focal mechanisms colored by depth
        depth_ranges = [(0, 15, :red, "0-15 km"), 
                       (15, 30, :orange, "15-30 km"), 
                       (30, 100, :blue, ">30 km")]
        
        for (d_min, d_max, color, label) in depth_ranges
            focal_subset = filter(row -> d_min <= row.depth < d_max, focal_data)
            
            if nrow(focal_subset) > 0
                gmt_data = create_gmt_data(focal_subset, use_aki_richards=true)
                
                meca!(gmt_data,
                      convention=:aki,
                      scale="$(scale)c",
                      compressionfill=color,
                      pen=(0.5, :black),
                      offset=false)
            end
        end
        
        # Add a simple legend for depth
        legend_x = lon_max - 0.8
        legend_y_start = lat_max - 0.3
        
        # Plot legend circles
        for (i, (d_min, d_max, color, label)) in enumerate(depth_ranges)
            legend_y = legend_y_start - (i-1) * 0.15
            
            # Plot a small circle for legend
            plot!([legend_x], [legend_y], 
                  symbol="c0.15c", 
                  fill=color, 
                  pen=(0.5, :black))
            
            # Add text label
            text!([legend_x + 0.25], [legend_y], 
                  [label], 
                  font="8p,Helvetica,black",
                  justify=:ML,
                  clearance="0.1c")
        end
        
    else
        # Plot all focal mechanisms with default black/white
        gmt_data = create_gmt_data(focal_data, use_aki_richards=true)
        
        meca!(gmt_data,
              convention=:aki,
              scale="$(scale)c",
              compressionfill=:black,
              pen=(0.5, :black),
              offset=false)
    end
    
    # Add title
    text!([mean([lon_min, lon_max])], [lat_max + 0.3],
          [title],
          font="14p,Helvetica-Bold,black",
          justify=:CB)
    
    # Save and show
    savefig(output_file)
    println("\n✓ Plot saved to: $output_file")
    showfig()
end

# Alternative: Simple version without depth colors
function plot_focal_mechanisms_simple(focal_data; 
                                      title="Focal Mechanisms",
                                      scale=0.5)
    
    plot_focal_mechanisms_integrated(focal_data, 
                                     title=title, 
                                     output_file="focal_mechanisms_simple.png",
                                     scale=scale,
                                     use_depth_colors=false)
end

# Version with depth colors
function plot_focal_mechanisms_depth(focal_data; 
                                     title="Focal Mechanisms (Colored by Depth)",
                                     scale=0.5)
    
    plot_focal_mechanisms_integrated(focal_data, 
                                     title=title, 
                                     output_file="focal_mechanisms_depth.png",
                                     scale=scale,
                                     use_depth_colors=true)
end

# Print summary
function print_summary(focal_data)
    println("\n" * "="^60)
    println("FOCAL MECHANISM SUMMARY")
    println("="^60)
    
    println("\nSpatial Coverage:")
    println("  Latitude:  $(round(minimum(focal_data.lat), digits=2))° to $(round(maximum(focal_data.lat), digits=2))°")
    println("  Longitude: $(round(minimum(focal_data.lon), digits=2))° to $(round(maximum(focal_data.lon), digits=2))°")
    println("  Depth:     $(round(minimum(focal_data.depth), digits=1)) to $(round(maximum(focal_data.depth), digits=1)) km")
    
    println("\nMagnitude Range:")
    println("  Mw: $(round(minimum(focal_data.mw), digits=1)) to $(round(maximum(focal_data.mw), digits=1))")
    println("  Total events: $(nrow(focal_data))")
    
    println("\nTemporal Coverage:")
    dates = sort(focal_data.date)
    println("  From: $(first(dates))")
    println("  To:   $(last(dates))")
    
    println("="^60 * "\n")
end

# Main execution
function main(filename="focal_mechanism.csv"; 
              use_depth_colors=true,
              scale=0.5)
    
    println("Loading focal mechanism data from: $filename")
    
    df = load_isc_data(filename)
    
    if nrow(df) == 0
        println("ERROR: No valid focal mechanism data found!")
        return nothing
    end
    
    println("\nExtracting focal mechanism parameters...")
    focal_data = extract_focal_params(df)
    
    print_summary(focal_data)
    
    println("\nCreating focal mechanism plot with beautiful topography...")
    
    try
        if use_depth_colors
            plot_focal_mechanisms_depth(focal_data, 
                                        title="Focal Mechanisms - Tanzania/East African Rift",
                                        scale=scale)
        else
            plot_focal_mechanisms_simple(focal_data,
                                         title="Focal Mechanisms - Tanzania/East African Rift", 
                                         scale=scale)
        end
        
        println("\n✓ Success! Check the output PNG files.")
        
    catch e
        println("Error creating plot: $e")
        println("\nTroubleshooting:")
        println("  1. Make sure GMT.jl is installed: Pkg.add(\"GMT\")")
        println("  2. Check that GMT is properly configured on your system")
        println("  3. Try adjusting the 'scale' parameter (default: 0.5)")
    end
    
    CSV.write("focal_mechanisms_processed.csv", focal_data)
    println("Processed data saved to: focal_mechanisms_processed.csv")
    
    return focal_data
end

end # module PlotUtils