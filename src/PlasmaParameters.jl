"""
Description: To obtain the plasma parameters.
Author: Bai Wei (baiwei12@mail.ustc.edu.cn, baiweiphys@gmail.com)
Created: 2025-11-07
Changelog:
2026-01-12: Optimizing Plasma Parameters Module Structure. 
"""

using .PhysicalConstants: PlasmaConfig

function PlasmaParameters(B0::Float64, par_data::Matrix{Float64}, phys::PlasmaConfig, J_opt=nothing)
    S = size(par_data, 1)

    # 1. Alias columns with descriptive names (using @views to ensure zero-copy)
    @views begin
        qs_raw = par_data[:, 1]
        ms_raw = par_data[:, 2]
        ns0 = par_data[:, 3]
        Tsz_ev  = par_data[:, 4]  
        Tsx_ev  = par_data[:, 5] 
        u_drft = par_data[:, 6]
        kappas = par_data[:, 7]
        kappas_threshold = par_data[:, 8]
        betas = par_data[:, 9]
        Deltas = par_data[:, 10]
        Ns = par_data[:, 11]
        is_para = (sum(par_data[:, 12]) >= 1.0)
    end

    # 2. Base physical unit conversions (Vectorized)
    qs = qs_raw .* phys.qe
    ms = ms_raw .* phys.me
    Tsz = Tsz_ev .* (phys.qe / phys.kB)
    Tsx = Tsx_ev .* (phys.qe / phys.kB)
    As = @. Tsx_ev / Tsz_ev - 1.0
    us0 = u_drft .* sqrt(phys.c2)


    # 3. Calculate thermal velocities
    vtsz = similar(Tsz)
    vtsx = similar(Tsx)
    for s in 1:S
        if kappas[s] < kappas_threshold[s]
            # Thermal velocity for SK distribution
            vtsz[s] = sqrt((2.0 - 3.0 / kappas[s]) * phys.kB * Tsz[s] / ms[s])
            vtsx[s] = sqrt((2.0 - 3.0 / kappas[s]) * phys.kB * Tsx[s] / ms[s] / (1.0 + betas[s]*(1.0-Deltas[s])))
        else
            # Thermal velocity for SM distribution
            vtsz[s] = sqrt(2.0 * phys.kB * Tsz[s] / ms[s])
            vtsx[s] = sqrt(2.0 * phys.kB * Tsx[s] / ms[s] / (1.0 + betas[s]*(1.0-Deltas[s])))
        end
    end

    # 4. Derived physical quantities
    wps = @. sqrt(ns0 * qs^ 2 / (ms * phys.epsilon0)) # plasma frequency
    wcs = @. B0 * qs / ms # cyclotron frequency
    rhocs = @. vtsx / abs(wcs) # cyclotron radius
    lambdaDs = @. sqrt(phys.epsilon0 * phys.kB * Tsz / (ns0 * qs^ 2)) # Debye length
    # kDs = @. 1.0/lambdaDs
    betasz = @. 2 * phys.mu0 * phys.kB * ns0 * Tsz / B0^2  # Parallel Beta
    betasx = @. 2 * phys.mu0 * phys.kB * ns0 * Tsx / B0^2  # Perpendicular Beta 
    vA =  B0 / sqrt(phys.mu0 * sum(ms .* ns0))  # Alfvén Velocity, where ρ = sum(m_s * n_s).
    cS = sqrt(2 * minimum(phys.kB .* Tsz) / maximum(ms)) # Characteristic Sound Speed 


    # 5. Return a Nested NamedTuple
    return (
        meta = (
            S = Int(S),
            Ns = Int.(Ns), 
            J_opt = J_opt
        ),
        
        flags = (
            # index of SK plasmas for s-th species
            is_sk = kappas .< kappas_threshold, 
            # index of SM plasmas for s-th species
            is_sm  = kappas .>= kappas_threshold,
            # index of parallel propagation (SK or SM) for all species
            is_para = is_para 
        ),
        
        thermo = (
            Tsz = Tsz, 
            Tsx = Tsx, 
            vtsz = vtsz, 
            vtsx = vtsx, 
            As = As,
            us0 = us0
        ),
        
        physics = (
            wps = wps, 
            wcs = wcs, 
            rhocs = rhocs, 
            lambdaDs = lambdaDs,
            ms = ms,
            ns0 = ns0,
            betasz =  betasz,
            betasx = betasx,
            vA = vA,
            cS = cS    
        ),
        
        dist_params=(
            kappas = Int.(kappas),
            betas = betas,
            Deltas = Deltas,
            kappas_threshold = kappas_threshold
        ),
    )
end

# End of PlasmaParameters.jl