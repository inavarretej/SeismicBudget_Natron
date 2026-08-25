"""
Seismic budget analysis module for comparing seismic and geodetic moment rates.

Based on methods from:
  - Déprez et al. (2013, GJI)
  - Hurman et al. (2025, Tectonophysics)
  - Kagan (2002a, GJI 148) — TGR statistical distributions, one- and two-parameter MLE
  - Kagan (2002b, GJI 149) — moment conservation principle

The Tapered Gutenberg–Richter (TGR) survivor function is:
    Φ(M) = (Mt/M)^β · exp((Mt − M)/Mcm)    for M ≥ Mt

The associated probability density is:
    f(M) = (β + γ·M) / M · (Mt/M)^β · exp((Mt−M)/Mcm)    [γ = 1/Mcm]

TWO MLE STRATEGIES
──────────────────
fit_tgr (sequential):
  1. β̂ = n/Σln(Mᵢ/Mt)  — exact under pure G-R (Mcm → ∞), biased low when Mcm finite
  2. Given β̂, find Mcm by bisection on the γ-score equation.

fit_tgr_joint (true two-parameter joint MLE):
  Uses β(γ) = n(1 − γ·Ā)/B to reduce to 1D bisection in γ.
  KEY CONSTRAINT: β > 0 requires γ < 1/Ā.  The bisection is always capped at
  γ_max = (1 − ε)/Ā so that β(γ) never reaches zero.
  Gives consistent, asymptotically efficient (β̂, γ̂) with full 2×2 covariance.
  When Mcm is unconstrained (catalog cannot reject pure G-R), both methods
  converge to β̂ = n/B and Δβ = 0 exactly — this is mathematically correct.

GEODETIC MOMENT RATE — DIP CORRECTION
──────────────────────────────────────
The standard Kostrov (1974) formula Ṁ_geo = μ·L·T·v assumes a vertical fault.
For a fault dipping at δ, the slip rate u = v/(sin δ · cos δ), so:
    Ṁ_geo = μ·L·T·v / (sin δ · cos δ)
For δ = 60° (typical Natron border fault), this is ~2.3× the vertical estimate.
"""

module SeismicBudget

using DataFrames
using DataFramesMeta
using Chain
using Statistics
using Distributions
using Printf
using Plots
using SpecialFunctions: gamma, gamma_inc

const SHEAR_MODULUS = 3.0e10               # Pa — typical crustal value
const NU_NEG_BINOM  = 0.45                 # negative-binomial ν (Kagan & Jackson 2000)

export seismic_budget_analysis,
       fit_gutenberg_richter,
       fit_tgr,
       fit_tgr_joint,
       beta_mle,
       beta_to_b,
       moment_rate_tgr,
       corner_moment_conservation,
       corner_moment_std_error,
       calculate_seismic_moment,
       moment_to_magnitude,
       calculate_geodetic_moment_rate,
       visualize_gr_fit,
       plot_tgr_comparison,
       calculate_moment_rate_simple,
       calculate_moment_rate_topN,
       normalize_moment_by_length,
       moment_tensor_dc,
       moment_tensor_tensile,
       scalar_moment_from_tensor,
       kostrov_combine

# ─────────────────────────────────────────────────────────────────────────────
# Basic moment ↔ magnitude conversions
# ─────────────────────────────────────────────────────────────────────────────

calculate_seismic_moment(mw) = 10.0^(1.5 * mw + 9.1)
moment_to_magnitude(m0)      = (2.0 / 3.0) * log10(m0) - 6.07
b_to_beta(b)                 = b * (2.0 / 3.0)
beta_to_b(β)                 = β * (3.0 / 2.0)

# ─────────────────────────────────────────────────────────────────────────────
# Section 1 — Classical G-R fit
# ─────────────────────────────────────────────────────────────────────────────

"""
    fit_gutenberg_richter(magnitudes; mbin, mc, method, fixed_b)

Fit G-R parameters log₁₀ N = a − b·M.
Methods: `:maxlik` (Aki 1965 MLE) or `:lsq`.
"""
function fit_gutenberg_richter(magnitudes;
                               mbin=0.1, mc=3.0, method=:maxlik,
                               fixed_b=nothing)
    complete = filter(m -> m >= mc, magnitudes)
    n = length(complete)
    n > 0 || error("No events above mc = $mc")
    mmax = maximum(complete)

    if fixed_b !== nothing
        b = Float64(fixed_b);  a = log10(n) + b * mc;  σ = 0.0
    elseif method == :maxlik
        b = log10(exp(1)) / (mean(complete) - (mc - mbin/2))
        a = log10(n) + b * mc;  σ = b / sqrt(n)
    elseif method == :lsq
        bins = collect(mc:mbin:mmax)
        cnts = [sum(complete .> m) for m in bins]
        lc   = log10.(cnts .+ 1e-10)
        X    = hcat(ones(length(bins)), bins)
        cf   = X \ lc;  a = cf[1];  b = -cf[2];  σ = 0.0
    else
        error("Unknown method: $method. Use :maxlik or :lsq")
    end

    return Dict(:a => a, :b => b, :beta => b_to_beta(b),
                :mc => mc, :mmax => mmax, :n_events => n, :std_err => σ)
end

# ─────────────────────────────────────────────────────────────────────────────
# Section 2 — TGR sequential MLE
# ─────────────────────────────────────────────────────────────────────────────

"""
    beta_mle(moments, Mt)

Pure G-R MLE of β (Kagan 2002a, eq. 22): β̂ = n / Σ log(Mᵢ/Mt).
Exact when Mcm → ∞; underestimates β when Mcm is finite.
"""
function beta_mle(moments::Vector{Float64}, Mt::Float64)
    n  = length(moments)
    n > 0 || error("Empty moment vector")
    β̂  = n / sum(log.(moments ./ Mt))
    return β̂, β̂ / sqrt(n)
end

"""
    fit_tgr(moments, Mt)

Sequential TGR MLE: β from pure G-R first, then Mcm by bisection.
"""
function fit_tgr(moments::Vector{Float64}, Mt::Float64)
    n = length(moments);  n > 0 || error("Empty moment vector")
    β̂, σ_β = beta_mle(moments, Mt)
    Ā = mean(moments) - Mt

    if Ā <= 0
        @warn "fit_tgr: mean(M) ≤ Mt. Returning Mcm = Inf."
        return Dict(:beta => β̂, :sigma_beta => σ_β, :Mcm => Inf, :mcm => Inf,
                    :sigma_mcm => Inf, :gamma => 0.0, :n_events => n,
                    :Mt => Mt, :method => :sequential)
    end

    g(γ) = sum(moments ./ (β̂ .+ γ .* moments)) - n * Ā

    if g(1e-45) < 0
        @warn "fit_tgr: G-R null not rejected. Mcm unconstrained."
        return Dict(:beta => β̂, :sigma_beta => σ_β, :Mcm => Inf, :mcm => Inf,
                    :sigma_mcm => Inf, :gamma => 0.0, :n_events => n,
                    :Mt => Mt, :method => :sequential)
    end

    γ_lo, γ_hi = 1e-45, 1.0 / Mt
    g(γ_hi) > 0 && (γ_hi *= 1e6)
    for _ in 1:200
        γm = (γ_lo + γ_hi) / 2
        g(γm) > 0 ? (γ_lo = γm) : (γ_hi = γm)
        abs(γ_hi - γ_lo) / (γ_hi + γ_lo) < 1e-12 && break
    end

    γ̂    = (γ_lo + γ_hi) / 2
    Mcm  = 1.0 / γ̂
    mcm  = moment_to_magnitude(Mcm)
    d2   = (β̂ .+ γ̂ .* moments) .^ 2
    σ_γ  = 1.0 / sqrt(sum(moments .^ 2 ./ d2))
    σ_mcm = σ_γ / (1.5 * γ̂ * log(10))

    return Dict(:beta => β̂, :sigma_beta => σ_β, :Mcm => Mcm, :mcm => mcm,
                :sigma_mcm => σ_mcm, :gamma => γ̂, :n_events => n,
                :Mt => Mt, :method => :sequential)
end

# ─────────────────────────────────────────────────────────────────────────────
# Section 3 — TGR joint two-parameter MLE
# ─────────────────────────────────────────────────────────────────────────────

"""
    fit_tgr_joint(moments, Mt)

True two-parameter joint MLE of (β, Mcm).

Score equations:
    Σ[1/(β+γMᵢ)] = B ≡ Σln(Mᵢ/Mt)          (β-score)
    Σ[Mᵢ/(β+γMᵢ)] = n·Ā,  Ā = M̄ − Mt       (γ-score)

Analytical reduction: β(γ) = n(1−γĀ)/B reduces to 1D bisection in γ.

CRITICAL CONSTRAINT: β(γ) > 0 requires γ < 1/Ā.  The bisection is capped at
γ_max = (1−1e-9)/Ā.  If the score function g(γ) never crosses zero in the
valid range [0, γ_max], Mcm is unconstrained and pure G-R is returned.

When Mcm is unconstrained, γ → 0 and β(0) = n/B = β̂_seq exactly.
Δβ = 0 is mathematically correct, not an error.
"""
function fit_tgr_joint(moments::Vector{Float64}, Mt::Float64)
    n = length(moments);  n > 0 || error("Empty moment vector")

    B = sum(log.(moments ./ Mt))
    Ā = mean(moments) - Mt

    _unconstrained(β̂) = Dict(
        :beta => β̂, :sigma_beta => β̂/sqrt(n),
        :Mcm => Inf, :mcm => Inf, :sigma_mcm => Inf,
        :gamma => 0.0, :sigma_gamma => Inf, :cov_beta_gamma => 0.0,
        :n_events => n, :Mt => Mt, :method => :joint, :loglik => -Inf)

    (Ā <= 0 || B <= 0) && (@warn "fit_tgr_joint: degenerate input."; return _unconstrained(n/B))

    # β(γ) > 0 strictly requires γ < 1/Ā — cap the search domain here
    γ_max = (1.0 - 1e-9) / Ā

    β_of_γ(γ) = n * (1.0 - γ * Ā) / B
    g(γ) = sum(moments ./ (β_of_γ(γ) .+ γ .* moments)) - n * Ā

    # Check if a solution exists at all in [ε, γ_max]
    if g(1e-50) < 0
        @warn "fit_tgr_joint: G-R null not rejected."
        return _unconstrained(n/B)
    end

    # g must be negative somewhere before γ_max for bisection to work
    if g(γ_max) >= 0
        # g never crosses zero in valid range → Mcm unconstrained
        return _unconstrained(n/B)
    end

    # Safe bisection within (0, γ_max)
    γ_lo = 1e-50
    γ_hi = min(1.0 / Mt, γ_max * 0.999)   # start well inside valid range

    # Expand γ_hi until g turns negative (or we hit γ_max)
    while g(γ_hi) > 0
        γ_hi = min(γ_hi * 10.0, γ_max * 0.9999)
        γ_hi >= γ_max * 0.9999 && break
    end

    # If still positive at the cap, return unconstrained
    if g(γ_hi) >= 0
        return _unconstrained(n/B)
    end

    for _ in 1:300
        γm = (γ_lo + γ_hi) / 2.0
        g(γm) > 0.0 ? (γ_lo = γm) : (γ_hi = γm)
        abs(γ_hi - γ_lo) / (abs(γ_hi) + abs(γ_lo) + 1e-300) < 1e-13 && break
    end

    γ̂ = (γ_lo + γ_hi) / 2.0
    β̂ = β_of_γ(γ̂)

    # Safety check — should never happen with γ_max cap, but guard anyway
    if β̂ <= 0
        @warn "fit_tgr_joint: β̂ ≤ 0 after bisection (numerical edge case)."
        return _unconstrained(n/B)
    end

    Mcm = 1.0 / γ̂;  mcm = moment_to_magnitude(Mcm)

    # 2×2 Fisher information
    denom = β̂ .+ γ̂ .* moments
    d2    = denom .^ 2
    I_ββ  = sum(1.0 ./ d2)
    I_γγ  = sum(moments .^ 2 ./ d2)
    I_βγ  = sum(moments ./ d2)
    det_I = I_ββ * I_γγ - I_βγ^2

    if det_I <= 0
        σ_β = β̂/sqrt(n);  σ_γ = Inf;  σ_mcm = Inf;  cov_βγ = 0.0
    else
        σ_β    = sqrt(I_γγ / det_I)
        σ_γ    = sqrt(I_ββ / det_I)
        cov_βγ = -I_βγ / det_I
        σ_mcm  = (σ_γ / γ̂^2) / (1.5 * Mcm * log(10))
    end

    ll = n*β̂*log(Mt) + sum(log.(β̂ .+ γ̂ .* moments)) -
         (β̂+1)*sum(log.(moments)) - γ̂*sum(moments .- Mt)

    return Dict(
        :beta => β̂, :sigma_beta => σ_β,
        :Mcm => Mcm, :mcm => mcm, :sigma_mcm => σ_mcm,
        :gamma => γ̂, :sigma_gamma => σ_γ,
        :cov_beta_gamma => cov_βγ,
        :n_events => n, :Mt => Mt, :method => :joint, :loglik => ll)
end

# ─────────────────────────────────────────────────────────────────────────────
# Section 4 — Moment rates
# ─────────────────────────────────────────────────────────────────────────────

"""
    moment_rate_tgr(α0, Mt, β, Mcm)

Annual seismic moment rate under TGR (Kagan 2002b, eq. 7c):
    Ṁs = α₀ · Mt^β / (1−β) · Mcm^(1−β) · Γ(2−β) · exp(Mt/Mcm)

Works for any β > 0 (including β > 1) via the recurrence relation
    Γ(a, x) = (Γ(a+1, x) − xᵃ·e⁻ˣ) / a
which extends the upper incomplete gamma to non-positive a.
"""
function moment_rate_tgr(α0::Float64, Mt::Float64, β::Float64, Mcm::Float64)
    β <= 0.0 && return NaN
    x = Mt / Mcm

    # Upper incomplete gamma Γ(a, x) for any real a ≠ 0, -1, -2, ...
    function upper_inc_gamma(a::Float64, x::Float64)::Float64
        if a > 0.0
            return gamma(a) * gamma_inc(a, x, 0)[2]
        else
            # Recurrence: Γ(a, x) = (Γ(a+1, x) − xᵃ·e⁻ˣ) / a
            return (upper_inc_gamma(a + 1.0, x) - x^a * exp(-x)) / a
        end
    end

    G1 = upper_inc_gamma(1.0 - β, x)   # Γ(1-β, Mt/Mcm)
    G2 = upper_inc_gamma(2.0 - β, x)   # Γ(2-β, Mt/Mcm)
    return α0 * Mt^β * exp(Mt / Mcm) * Mcm^(1.0 - β) * (β * G1 + G2)
end

"""
    corner_moment_conservation(Mdot_T, α0, Mt, β; χ=1.0)

Estimate Mcm from moment conservation (Kagan 2002b, eq. 15).
"""
function corner_moment_conservation(Mdot_T::Float64, α0::Float64,
                                    Mt::Float64, β::Float64; χ::Float64=1.0)
    Γ2β = gamma(2.0 - β)
    Mcm = (χ * Mdot_T * (1.0 - β) / (α0 * Mt^β * Γ2β))^(1.0 / (1.0 - β))
    return Dict(:Mcm => Mcm, :mcm => moment_to_magnitude(Mcm))
end

"""
    corner_moment_std_error(α0, β; υ=NU_NEG_BINOM)

σ_m from negative-binomial distribution (Kagan 2002b, eq. 31).
"""
function corner_moment_std_error(α0::Float64, β::Float64; υ::Float64=NU_NEG_BINOM)
    return 2.0 * log10(exp(1)) / (3.0 * sqrt(α0 * υ * (1.0 - β)))
end

# ─────────────────────────────────────────────────────────────────────────────
# Section 5 — Simple moment-rate methods
# ─────────────────────────────────────────────────────────────────────────────

function calculate_moment_rate(catalog_df, T; mc=3.0, mmax=nothing,
                               fixed_b=nothing, method=:maxlik)
    gr = fit_gutenberg_richter(catalog_df.mw_final; mc=mc, method=method, fixed_b=fixed_b)
    # Default mmax to catalog observed maximum — never use arbitrary 8.0 as fallback
    mmax_eff = (mmax === nothing) ? gr[:mmax] : mmax
    a_ann = gr[:a] - log10(T);  b = gr[:b]
    Ṁ = b < 1.5 ?
        b / (1.5 - b) * 10^(a_ann + 9.1 + (1.5 - b) * mmax_eff) :
        (b / (b - 1.5)) * 10^(a_ann + 9.1 + (1.5 - b) * mc)
    return Dict(:moment_rate => Ṁ, :equiv_magnitude => moment_to_magnitude(Ṁ),
                :gr_a => gr[:a], :gr_b => b, :n_events => gr[:n_events], :time_span => T)
end

"""
    calculate_moment_rate_simple(catalog_df, time_span_years)

Direct summation: Ṁs = Σ M₀ / T.
"""
function calculate_moment_rate_simple(catalog_df, T)
    M0s = calculate_seismic_moment.(catalog_df.mw_final)
    tot = sum(M0s);  Ṁ = tot / T
    return Dict(:moment_rate => Ṁ, :equiv_magnitude => moment_to_magnitude(Ṁ),
                :n_events => length(M0s), :time_span => T, :total_moment => tot)
end

"""
    calculate_moment_rate_topN(catalog_df, time_span_years; top_percent)

Direct summation, largest top_percent fraction of events.
"""
function calculate_moment_rate_topN(catalog_df, T; top_percent=0.1)
    mags = sort(catalog_df.mw_final, rev=true)
    n_top = max(1, round(Int, length(mags) * top_percent))
    top_M0 = calculate_seismic_moment.(mags[1:n_top])
    tot = sum(top_M0);  Ṁ = tot / T
    all_M0 = calculate_seismic_moment.(catalog_df.mw_final)
    pct = round(tot / sum(all_M0) * 100, digits=1)
    return Dict(:moment_rate => Ṁ, :equiv_magnitude => moment_to_magnitude(Ṁ),
                :n_events => length(mags), :n_used => n_top,
                :time_span => T, :total_moment => tot, :percent_contribution => pct)
end

# ─────────────────────────────────────────────────────────────────────────────
# Section 6 — Geodetic moment rate (with dip correction)
# ─────────────────────────────────────────────────────────────────────────────

"""
    calculate_geodetic_moment_rate(v_mmyr, L_km, T_km; μ, fault_dip_deg)

Kostrov (1974) scalar moment rate with optional fault dip correction.

Standard formula (vertical fault, dip = 90°):
    Ṁ_geo = μ · L · T · v

With dip correction (fault dipping at δ):
    Ṁ_geo = μ · L · T · v / (sin δ · cos δ)

GPS measures horizontal extension v directly regardless of dip. The dip
correction converts this to the fault-parallel slip rate that enters the
seismic moment calculation.
"""
function calculate_geodetic_moment_rate(v_mmyr, L_km, T_km;
                                        μ = SHEAR_MODULUS,
                                        fault_dip_deg = 90.0)
    v = v_mmyr * 1e-3;  L = L_km * 1e3;  T = T_km * 1e3

    δ = deg2rad(fault_dip_deg)
    dip_factor = sin(δ) * cos(δ)

    if dip_factor < 1e-6
        Ṁ = μ * L * T * v
        dip_correction_applied    = false
        dip_correction_multiplier = 1.0
    else
        Ṁ = μ * L * T * v / dip_factor
        dip_correction_applied    = true
        dip_correction_multiplier = 1.0 / dip_factor
    end

    return Dict(
        :moment_rate               => Ṁ,
        :moment_rate_per_km        => Ṁ / L_km,   # N·m/yr per km of fault (L-independent)
        :extension_rate            => v_mmyr,
        :fault_length              => L_km,
        :thickness                 => T_km,
        :fault_dip                 => fault_dip_deg,
        :dip_factor                => dip_factor,
        :dip_correction_applied    => dip_correction_applied,
        :dip_correction_multiplier => dip_correction_multiplier,
    )
end

# ─────────────────────────────────────────────────────────────────────────────
# Section 7 — Main budget function
# ─────────────────────────────────────────────────────────────────────────────

"""
    seismic_budget_analysis(catalog_df, T, v_mmyr, L_km; ...)

Full seismic budget comparison.
Methods: `:tgr`, `:tgr_joint`, `:gr`, `:simple`, `:topN`.
Optional: fault_dip_deg (default 90.0).
"""
function seismic_budget_analysis(catalog_df, T, v_mmyr, L_km;
                                 method       = :tgr,
                                 fixed_b      = nothing,
                                 mc           = 3.0,
                                 mmax         = nothing,
                                 top_percent  = 0.1,
                                 μ            = SHEAR_MODULUS,
                                 χ            = 1.0,
                                 seismogenic_thickness = 15.0,
                                 fault_dip_deg = 90.0,
                                 method_gr    = :maxlik)

    println("=" ^ 70)
    println("SEISMIC BUDGET ANALYSIS")
    println("=" ^ 70)
    println("\n1. Seismic moment rate from catalog…")

    # Default mmax to catalog observed maximum
    mmax_eff = (mmax === nothing) ? maximum(catalog_df.mw_final) : mmax

    seismic = if method == :tgr
        _budget_tgr(catalog_df, T, mc, mmax_eff; joint=false)
    elseif method == :tgr_joint
        _budget_tgr(catalog_df, T, mc, mmax_eff; joint=true)
    elseif method == :gr
        println("   Method: Truncated G-R (Anderson & Luco 1983)")
        r = calculate_moment_rate(catalog_df, T; mc=mc, mmax=mmax_eff,
                                  fixed_b=fixed_b, method=method_gr)
        println("   Events: $(r[:n_events])  a=$(round(r[:gr_a],digits=2))  b=$(round(r[:gr_b],digits=2))")
        r
    elseif method == :simple
        println("   Method: Direct summation Σ M₀ / T")
        r = calculate_moment_rate_simple(catalog_df, T)
        println("   Events: $(r[:n_events])  Total M₀ = $(@sprintf("%.2e",r[:total_moment])) N·m")
        r
    elseif method == :topN
        println("   Method: Top $(round(top_percent*100,digits=1))% events")
        calculate_moment_rate_topN(catalog_df, T; top_percent=top_percent)
    else
        error("Unknown method: $method")
    end

    println("   Ṁs = $(@sprintf("%.2e",seismic[:moment_rate])) N·m/yr" *
            "  (Mw_eq $(@sprintf("%.2f",seismic[:equiv_magnitude])))")

    println("\n2. Geodetic moment rate…")
    geo = calculate_geodetic_moment_rate(v_mmyr, L_km, seismogenic_thickness;
                                         μ=μ, fault_dip_deg=fault_dip_deg)
    if geo[:dip_correction_applied]
        println("   v=$v_mmyr mm/yr  L=$(round(L_km,digits=0)) km  Ts=$seismogenic_thickness km")
        println("   δ=$(fault_dip_deg)°  dip factor=$(@sprintf("%.3f",geo[:dip_factor]))" *
                "  (×$(@sprintf("%.2f",geo[:dip_correction_multiplier])) vs vertical)")
    else
        println("   v=$v_mmyr mm/yr  L=$(round(L_km,digits=0)) km  Ts=$seismogenic_thickness km  (vertical fault)")
    end
    println("   Ṁ_geo = $(@sprintf("%.2e",geo[:moment_rate])) N·m/yr")

    ratio = seismic[:moment_rate] / geo[:moment_rate]
    println("\n3. Seismic coupling")
    println("   " * "─"^66)
    println("   χ = $(@sprintf("%.1f", ratio*100)) %")
    println("   " * "─"^66)
    _print_interp(ratio)

    return Dict(:seismic_moment_rate  => seismic[:moment_rate],
                :geodetic_moment_rate => geo[:moment_rate],
                :ratio                => ratio,
                :coupling_percentage  => ratio * 100,
                :method               => method,
                :seismic_details      => seismic,
                :geodetic_details     => geo)
end

function _budget_tgr(catalog_df, T, mc, mmax_fallback; joint::Bool)
    label = joint ? "TGR joint two-parameter MLE" : "TGR sequential MLE"
    println("   Method: $label")
    mags = filter(m -> m >= mc, catalog_df.mw_final)
    n = length(mags);  n > 0 || error("No events above mc = $mc")
    moments = calculate_seismic_moment.(mags)
    Mt      = calculate_seismic_moment(mc)
    α0      = n / T

    println("   Events ≥ Mc ($mc): $n  |  α₀ = $(@sprintf("%.2f",α0)) ev/yr")

    tgr = joint ? fit_tgr_joint(moments, Mt) : fit_tgr(moments, Mt)
    β̂   = tgr[:beta];  Mcm = tgr[:Mcm];  mcm = tgr[:mcm]

    println("   β̂ = $(@sprintf("%.4f",β̂)) ± $(@sprintf("%.4f",tgr[:sigma_beta]))" *
            "   (b = $(@sprintf("%.4f",beta_to_b(β̂))))")
    if isfinite(mcm)
        println("   Mcm = $(@sprintf("%.2e",Mcm)) N·m   mcm = $(@sprintf("%.2f",mcm)) ± $(@sprintf("%.2f",tgr[:sigma_mcm])) Mw")
    else
        println("   Mcm: unconstrained — falling back to G-R integration (mmax = $(@sprintf("%.2f",mmax_fallback)))")
    end

    # When Mcm is unconstrained fall back to G-R with the catalog's observed mmax —
    # never use an arbitrary default like 8.0.
    Ṁ = if isfinite(Mcm)
        moment_rate_tgr(α0, Mt, β̂, Mcm)
    else
        calculate_moment_rate(catalog_df, T; mc=mc, mmax=mmax_fallback)[:moment_rate]
    end

    σ_m_nb = corner_moment_std_error(α0, β̂)
    println("   σ_m (neg-binomial) = $(@sprintf("%.2f",σ_m_nb)) mag units")

    return Dict(:moment_rate => Ṁ, :equiv_magnitude => moment_to_magnitude(Ṁ),
                :n_events => n, :time_span => T, :alpha0 => α0,
                :beta => β̂, :Mcm => Mcm, :mcm => mcm,
                :sigma_mcm => tgr[:sigma_mcm], :sigma_m_nb => σ_m_nb,
                :tgr_fit => tgr)
end

function _print_interp(ratio)
    println("\n4. Interpretation")
    if ratio < 0.3
        println("   ⚠  Low coupling (χ < 30 %) — predominantly ASEISMIC")
    elseif ratio < 0.6
        println("   ⚙  Moderate coupling (30–60 %) — mixed seismic/aseismic")
    else
        println("   ⚡ High coupling (χ > 60 %) — predominantly SEISMIC")
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# Section 8 — Visualisation helpers
# ─────────────────────────────────────────────────────────────────────────────

"""
    visualize_gr_fit(catalog_df; mc, title)
"""
function visualize_gr_fit(catalog_df; mc=3.0, title="Gutenberg-Richter Law")
    mags = catalog_df.mw_final
    gr   = fit_gutenberg_richter(mags; mc=mc)
    b_   = gr[:b];  a_ = gr[:a]
    um   = sort(unique(mags))
    cn   = [count(x -> x >= m, mags) for m in um]
    lm   = collect(mc:0.1:maximum(mags))
    ln_  = 10 .^ (a_ .- b_ .* lm)
    p = Plots.scatter(um, cn; yaxis=:log10, label="Observed", color=:black,
                      markersize=4, xlabel="Mw", ylabel="N(≥Mw)", title=title)
    Plots.plot!(lm, ln_; label="b=$(round(b_,digits=2))", lw=2, color=:crimson, linestyle=:dash)
    Plots.vline!([mc]; label="Mc=$mc", color=:royalblue, linestyle=:dot)
    return p
end

"""
    plot_tgr_comparison(moments, Mt, fit_joint; title, catalog_label)

Overlay empirical survivor function with the joint TGR MLE and pure G-R reference.
X-axis is fixed to [Mt/2, 10^18] N·m.
"""
function plot_tgr_comparison(moments::Vector{Float64}, Mt::Float64,
                             fit_joint::Dict;
                             title="TGR Joint MLE",
                             catalog_label="")
    n     = length(moments)
    β_j   = fit_joint[:beta]
    Mcm_j = fit_joint[:Mcm]
    β_gr  = beta_mle(moments, Mt)[1]  # pure G-R MLE (Mcm → ∞)

    M_lo  = Mt * 0.5
    M_hi  = 1e18                      # fixed upper limit
    M_th  = exp10.(range(log10(M_lo), log10(M_hi), length=800))

    N_jnt = isfinite(Mcm_j) ?
        n .* (Mt ./ M_th).^β_j .* exp.((Mt .- M_th) ./ Mcm_j) :
        n .* (Mt ./ M_th).^β_j
    N_gr  = n .* (Mt ./ M_th).^β_gr  # pure G-R (Mcm → ∞)

    lbl_jnt = isfinite(Mcm_j) ?
        "Joint MLE:  β=$(round(β_j,digits=3))  b=$(round(beta_to_b(β_j),digits=3)) " :
        "Joint MLE:  β=$(round(β_j,digits=3))  b=$(round(beta_to_b(β_j),digits=3))  Mcm unconstrained"

    sorted_m = sort(moments)
    N_emp    = Float64.(n:-1:1)

    p = Plots.scatter(sorted_m, N_emp;
        xscale=:log10, yscale=:log10,
        ylims=(0.5, n * 2.0),
        xlims=(M_lo, M_hi),
        label=isempty(catalog_label) ? "Observed N(≥M₀)" : "Observed N(≥M₀) — $catalog_label",
        xlabel="Seismic Moment M₀  (N·m)",
        ylabel="Cumulative count  N(≥M₀)",
        title=title,
        color=:black, markersize=4, markerstrokewidth=0,
        framestyle=:box, legend=:topright, legendfontsize=8, size=(820,520))

    Plots.plot!(M_th, N_gr;
        label="Pure G-R  (β=$(round(β_gr,digits=3))  b=$(round(beta_to_b(β_gr),digits=3)))",
        lw=1.5, color=:gray60, linestyle=:dash)
    Plots.plot!(M_th, N_jnt;
        label=lbl_jnt, lw=2.5, color=:crimson)

    if isfinite(Mcm_j)
        Plots.vline!([Mcm_j];
            label="Mcm = $(round(fit_joint[:mcm],digits=1)) Mw",
            color=:crimson, linestyle=:dot, lw=1.5)
    end
    return p
end

# Backwards-compatible two-argument form (ignores fit_seq, uses fit_joint only)
function plot_tgr_comparison(moments::Vector{Float64}, Mt::Float64,
                             fit_seq::Dict, fit_joint::Dict;
                             title="TGR Joint MLE", catalog_label="")
    plot_tgr_comparison(moments, Mt, fit_joint; title=title, catalog_label=catalog_label)
end

# ─────────────────────────────────────────────────────────────────────────────
# Section 9 — Length-normalised moments & Kostrov tensor summation
# ─────────────────────────────────────────────────────────────────────────────

"""
    normalize_moment_by_length(M0, L_km) -> Float64

Return moment per unit along-strike length (N·m / km).

Use this before comparing or summing catalog and dike moments: both sources
are first expressed as moment density so that differences in fault/dike
length do not bias the comparison.
"""
normalize_moment_by_length(M0::Float64, L_km::Float64) = M0 / L_km

"""
    moment_tensor_dc(M0, strike_deg, dip_deg, rake_deg) -> Matrix{Float64}

3×3 double-couple moment tensor in NED (North, East, Down) coordinates.
Uses the Aki & Richards (2002, eq. 4.29) convention.

Rake: 0° left-lateral, −90° normal fault, +90° reverse.

Verified: scalar_moment_from_tensor applied to this tensor returns exactly M0
for any valid (strike, dip, rake).
"""
function moment_tensor_dc(M0::Float64, strike_deg::Float64,
                           dip_deg::Float64, rake_deg::Float64)
    φ = deg2rad(strike_deg);  δ = deg2rad(dip_deg);  λ = deg2rad(rake_deg)

    sinφ, cosφ = sin(φ), cos(φ)
    sinδ, cosδ = sin(δ), cos(δ)
    sinλ, cosλ = sin(λ), cos(λ)
    sin2φ, cos2φ = sin(2φ), cos(2φ)
    sin2δ, cos2δ = sin(2δ), cos(2δ)

    Mxx = -M0 * (sinδ*cosλ*sin2φ + sin2δ*sinλ*sinφ^2)
    Myy =  M0 * (sinδ*cosλ*sin2φ - sin2δ*sinλ*cosφ^2)
    Mzz =  M0 *  sin2δ*sinλ
    Mxy =  M0 * (sinδ*cosλ*cos2φ + 0.5*sin2δ*sinλ*sin2φ)
    Mxz = -M0 * (cosδ*cosλ*cosφ  + cos2δ*sinλ*sinφ)
    Myz = -M0 * (cosδ*cosλ*sinφ  - cos2δ*sinλ*cosφ)

    return [Mxx Mxy Mxz;
            Mxy Myy Myz;
            Mxz Myz Mzz]
end

"""
    moment_tensor_tensile(M0, strike_deg, dip_deg; λ_lame, μ) -> Matrix{Float64}

3×3 moment tensor for a pure tensile (opening) crack in NED coordinates.

The crack normal in NED, using the Aki & Richards right-hand-rule convention:
    n = (−sinδ sinφ,  sinδ cosφ,  −cosδ)

Tensor (Aki & Richards 2002, Box 3.4):
    M_ij = ΔV · (λ·δᵢⱼ  +  2μ·nᵢnⱼ),    ΔV = M0 / (λ + 2μ)

where M0 is the maximum eigenvalue (= (λ+2μ)·ΔV).

For a Poisson solid (λ = μ) the eigenvalues are M0, M0/3, M0/3, reflecting
a predominantly isotropic + CLVD character with no double-couple component.
The Frobenius scalar_moment_from_tensor returns ≈ 0.782·M0 for this source.
"""
function moment_tensor_tensile(M0::Float64, strike_deg::Float64,
                                dip_deg::Float64;
                                λ_lame::Float64 = SHEAR_MODULUS,
                                μ::Float64      = SHEAR_MODULUS)
    φ = deg2rad(strike_deg);  δ = deg2rad(dip_deg)
    n = [-sin(δ)*sin(φ),  sin(δ)*cos(φ),  -cos(δ)]   # crack normal, NED

    k  = λ_lame / (λ_lame + 2μ)   # isotropic weight  (1/3 for Poisson solid)
    tμ = 2μ     / (λ_lame + 2μ)   # deviatoric weight (2/3 for Poisson solid)

    M = Matrix{Float64}(undef, 3, 3)
    for i in 1:3, j in 1:3
        M[i,j] = M0 * (k*(i==j ? 1.0 : 0.0) + tμ*n[i]*n[j])
    end
    return M
end

"""
    scalar_moment_from_tensor(M) -> Float64

Equivalent scalar seismic moment from a (possibly non-DC) 3×3 moment tensor,
using the Frobenius-norm definition (Bowers & Hudson 1999; Kostrov 1974):

    M₀ = (1/√2) · ‖M‖_F  =  (1/√2) · √(Σᵢⱼ Mᵢⱼ²)

For a pure double-couple this returns exactly the input M0.
For a tensile crack (Poisson solid) it returns ≈ 0.782 × M0_max_eigenvalue.
"""
scalar_moment_from_tensor(M::Matrix{Float64}) = sqrt(0.5 * sum(M .^ 2))

"""
    kostrov_combine(M0_catalog, L_catalog_km,
                    strike_cat, dip_cat, rake_cat,
                    M0_dike, L_dike_km,
                    strike_dike, dip_dike;
                    λ_lame, μ) -> Dict

Combine a catalog seismic moment (shear/DC) and a dike intrusion moment
(tensile) using the Kostrov (1974) moment tensor summation.

Steps
─────
1. Each source is normalised by its along-strike length → N·m / km.
2. A 3×3 moment tensor is built for each source in NED coordinates:
     - catalog → moment_tensor_dc  (representative average mechanism)
     - dike    → moment_tensor_tensile
3. The tensors are summed element-wise (Kostrov 1974).
4. Two scalar moments are extracted from the combined tensor:
     :M0_combined_per_km  — total (isotropic + deviatoric)
     :M0_deviatoric_per_km — shear-equivalent (isotropic removed)

The catalog is characterised by a single representative DC mechanism
(strike, dip, rake). If individual focal mechanisms are available, build
each DC tensor separately, sum them, and pass the pre-summed tensor directly
to scalar_moment_from_tensor.

Return keys
───────────
:M0_catalog_per_km, :M0_dike_per_km,
:tensor_catalog, :tensor_dike, :tensor_combined,
:M0_combined_per_km, :M0_deviatoric_per_km, :equiv_magnitude_per_km
"""
function kostrov_combine(
        M0_catalog::Float64, L_catalog_km::Float64,
        strike_cat::Float64, dip_cat::Float64, rake_cat::Float64,
        M0_dike::Float64,    L_dike_km::Float64,
        strike_dike::Float64, dip_dike::Float64;
        λ_lame::Float64 = SHEAR_MODULUS,
        μ::Float64      = SHEAR_MODULUS,
        verbose::Bool   = true)

    m_cat  = M0_catalog / L_catalog_km   # N·m / km
    m_dike = M0_dike    / L_dike_km      # N·m / km

    T_cat  = moment_tensor_dc(m_cat, strike_cat, dip_cat, rake_cat)
    T_dike = moment_tensor_tensile(m_dike, strike_dike, dip_dike;
                                    λ_lame=λ_lame, μ=μ)
    T_comb = T_cat .+ T_dike

    M0_comb = scalar_moment_from_tensor(T_comb)

    # Deviatoric: strip the isotropic (trace/3 · I) component
    tr_val  = T_comb[1,1] + T_comb[2,2] + T_comb[3,3]
    T_dev   = copy(T_comb)
    T_dev[1,1] -= tr_val/3
    T_dev[2,2] -= tr_val/3
    T_dev[3,3] -= tr_val/3
    M0_dev  = scalar_moment_from_tensor(T_dev)

    if verbose
        println("─"^62)
        println("KOSTROV MOMENT TENSOR COMBINATION")
        println("─"^62)
        @printf("  Catalog  (DC):     %10.3e N·m/km  φ=%.0f° δ=%.0f° λ=%.0f°\n",
                m_cat, strike_cat, dip_cat, rake_cat)
        @printf("  Dike (tensile):    %10.3e N·m/km  φ=%.0f° δ=%.0f°\n",
                m_dike, strike_dike, dip_dike)
        @printf("  Combined (total):  %10.3e N·m/km  Mw_eq=%.2f per km\n",
                M0_comb, moment_to_magnitude(M0_comb))
        @printf("  Deviatoric only:   %10.3e N·m/km  (shear-equivalent)\n", M0_dev)
        println("─"^62)
    end

    return Dict(
        :M0_catalog_per_km      => m_cat,
        :M0_dike_per_km         => m_dike,
        :tensor_catalog         => T_cat,
        :tensor_dike            => T_dike,
        :tensor_combined        => T_comb,
        :M0_combined_per_km     => M0_comb,
        :M0_deviatoric_per_km   => M0_dev,
        :equiv_magnitude_per_km => moment_to_magnitude(M0_comb),
    )
end

# ─────────────────────────────────────────────────────────────────────────────
# Section 10 — Standalone entry point
# ─────────────────────────────────────────────────────────────────────────────

function main()
    println("SeismicBudget.jl")
    println("  fit_tgr(moments, Mt)         — sequential MLE")
    println("  fit_tgr_joint(moments, Mt)   — joint two-parameter MLE")
    println("  seismic_budget_analysis(...; method=:tgr_joint, fault_dip_deg=60.0)")
end

end # module SeismicBudget

if abspath(PROGRAM_FILE) == @__FILE__
    SeismicBudget.main()
end