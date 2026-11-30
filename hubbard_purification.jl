# Finite-temperature state of the 1D Fermi-Hubbard chain by purification (ancilla method),
# using ITensors.jl + ITensorMPS.jl.

# Model (open chain of L sites, particle-hole symmetric form: mu = 0 is half filling at every T)

#     H = -t Σ_{j,σ} (c†_{j,σ} c_{j+1,σ} + h.c.) + U Σ_j (n_{j↑} - 1/2)(n_{j↓} - 1/2) - mu Σ_j (n_j - 1)

# Ensembles (they differ by O(1/L); e.g. E/L at L = 8, U = 4, β = 1: -1.238 canonical vs -1.124 grand canonical)
#   * ensemble = "canonical" (default): fixed (N↑, N↓) = (Nup, Ndn), by default half filling (⌈L/2⌉, ⌊L/2⌋).
#     This is the Gibbs state reached by number-conserving dynamics from a fixed-N state. mu only adds -mu (N - L).
#     At high T it needs a larger bond dimension than the grand-canonical state (see README.md).
#   * ensemble = "grand": N and Sz fluctuate, and mu sets the density.

# Method (Feiguin & White, PRB 72, 220401(R) (2005))
#   * Physical site j and its ancilla are "Electron" sites at MPS positions 2j-1 and 2j (P1 A1 P2 A2 ...).
#   * β = 0: Tr_A |ψ0⟩⟨ψ0| is the identity on the Hilbert space of the ensemble, divided by its dimension.
#       canonical: |ψ0⟩ ∝ ∏_σ (Σ_j c†_{jσ,P} c†_{jσ,A})^{N_σ} |0⟩, the uniform superposition of all configurations
#         with N↑ up and N↓ down electrons, each ancilla holding a copy of its physical site.
#       grand: |ψ0⟩ = ⊗_j (1/2) Σ_s |s⟩_{P_j} |s̄⟩_{A_j}, the ancilla holding the particle-hole partner s̄ of s
#         (0 ↔ ↑↓, ↑ ↔ ↓): every pair has N = 2, Sz = 0, so the MPS conserves the total (N, Sz) of P+A while
#         the physical N and Sz fluctuate.
#   * |ψ(β)⟩ ∝ exp(-βH/2) |ψ0⟩, hence Tr_A |ψ(β)⟩⟨ψ(β)| = exp(-βH)/Z. Each step dβ applies exp(-dβ H/2) by
#     second-order TEBD. Gate j acts on (P_j, A_j, P_{j+1}): the ancillas are fermionic modes in the same
#     Jordan-Wigner order, so the hopping carries the string F on A_j. Building the gates with OpSum inserts it.
#   * The norm lost at each step gives ln Z(β) = ln Z(0) + ln⟨ψ(β)|ψ(β)⟩, with Z(0) = C(L,N↑) C(L,N↓)
#     (canonical) or 4^L (grand), hence the entropy S = ln Z + βE.

# Usage
#     julia --project=. hubbard_purification.jl L=16 U=4 betas=0.5,1,2,4,8 dbeta=0.05 cutoff=1e-10 maxdim=1000
#     julia --project=. hubbard_purification.jl L=16 U=4 betas=0.1:0.1:8          (cooling curve)
#     julia --project=. hubbard_purification.jl L=16 U=4 Nup=9 Ndn=7             (another sector)
#     julia --project=. hubbard_purification.jl L=16 U=4 ensemble=grand mu=0.5    (grand canonical)
# cools through the inverse temperatures `betas` and prints a row at each of them
# (β, T, E/L, double occupancy, density, ⟨S_j·S_{j+1}⟩, S/L, ln Z/L, bond dimension, time).
# From Julia:
# include("hubbard_purification.jl"); ψ, obs = purify(; L = 8, U = 4.0, betas = [1, 2, 4])


using ITensors, ITensorMPS
using Printf

"""
    hubbard_opsum(pos; t, U, mu, w = ones(length(pos)))

OpSum of `H` for physical sites at chain positions `pos` (`pos[j]` and `pos[j+1]` are nearest
neighbours; OpSum adds the Jordan-Wigner string on every site in between). The on-site term of
`pos[j]` is multiplied by `w[j]`.
"""
function hubbard_opsum(pos; t, U, mu, w = ones(length(pos)))
    os = OpSum()
    for j in 1:(length(pos) - 1), σ in ("up", "dn")
        os += -t, "Cdag$σ", pos[j], "C$σ", pos[j + 1]
        os += -t, "Cdag$σ", pos[j + 1], "C$σ", pos[j]
    end
    # U (n↑ - 1/2)(n↓ - 1/2) - mu (n - 1) = U n↑n↓ - (U/2 + mu) n + U/4 + mu
    for (j, p) in enumerate(pos)
        os += w[j] * U, "Nupdn", p
        os += -w[j] * (U / 2 + mu), "Ntot", p
        os += w[j] * (U / 4 + mu), "Id", p
    end
    return os
end

"""OpSum of Σ_j S_j · S_{j+1} for physical sites at chain positions `pos`."""
function spin_corr_opsum(pos)
    os = OpSum()
    for j in 1:(length(pos) - 1)
        os += "Sz", pos[j], "Sz", pos[j + 1]
        os += 0.5, "S+", pos[j], "S-", pos[j + 1]
        os += 0.5, "S-", pos[j], "S+", pos[j + 1]
    end
    return os
end

"""
    infinite_temperature_state(s)

Grand-canonical β = 0 purification ⊗_j (1/2) Σ_s |s⟩_{P_j} |s̄⟩_{A_j}, made by applying |pair⟩⟨0, ↑↓| to the
product state |0⟩_P |↑↓⟩_A of every pair (all states involved have N = 2, Sz = 0).
"""
function infinite_temperature_state(s)
    ψ = MPS(s, n -> isodd(n) ? "Emp" : "UpDn")
    for j in 1:2:length(s)
        sP, sA = s[j], s[j + 1]
        O = ITensor(sP', sA', dag(sP), dag(sA))
        for (a, b) in (("Emp", "UpDn"), ("Up", "Dn"), ("Dn", "Up"), ("UpDn", "Emp"))
            O[sP' => val(sP, a), sA' => val(sA, b), sP => val(sP, "Emp"), sA => val(sA, "UpDn")] = 1 / 2
        end
        ψ = apply(O, ψ)
    end
    return ψ
end

"""
    canonical_infinite_temperature_state(s, Nup, Ndn)

Canonical β = 0 purification ∝ ∏_σ (Σ_j c†_{jσ,P} c†_{jσ,A})^{N_σ} |0⟩. The pair operators commute and square to
zero, so this is the uniform superposition (up to signs) of all configurations with `Nup` up and `Ndn` down
electrons, each ancilla holding a copy of its physical site.
"""
function canonical_infinite_temperature_state(s, Nup, Ndn)
    ψ = MPS(s, "Emp")
    for (σ, Nσ) in (("up", Nup), ("dn", Ndn))
        os = OpSum()
        for j in 1:2:length(s)
            os += "Cdag$σ", j, "Cdag$σ", j + 1
        end
        pair_creation = MPO(os, s)
        for _ in 1:Nσ
            ψ = normalize(apply(pair_creation, ψ; cutoff = 1.0e-14))
        end
    end
    return ψ
end

"""
    trotter_gates(s, τ; t, U, mu)

Second-order Trotter gates for exp(-τH): exp(-τ h_j / 2) for bonds j = 1, …, L-1 and then back,
where h_j acts on (P_j, A_j, P_{j+1}) and on-site terms are shared between the two bonds of a site.
"""
function trotter_gates(s, τ; t, U, mu)
    L = length(s) ÷ 2
    gates = ITensor[]
    for j in 1:(L - 1)
        w = (j == 1 ? 1.0 : 0.5, j == L - 1 ? 1.0 : 0.5)
        hj = prod(MPO(hubbard_opsum((1, 3); t, U, mu, w), s[(2j - 1):(2j + 1)]))
        push!(gates, exp(-(τ / 2) * hj; ishermitian = true))
    end
    return [gates; reverse(gates)]
end

"""
    purify(; L = 16, t = 1.0, U = 4.0, mu = 0.0, ensemble = "canonical", Nup = L - L ÷ 2, Ndn = L ÷ 2,
             betas = [0.5, 1, 2, 4, 8], dbeta = 0.05, cutoff = 1e-10, maxdim = 1000, verbose = true)

Cool the β = 0 purification through the inverse temperatures `betas` (in increasing order), in steps of at
most `dbeta`, and measure at each of them.
`ensemble = "canonical"` fixes (N↑, N↓) = (`Nup`, `Ndn`); `ensemble = "grand"` ignores `Nup` and `Ndn`.
Returns `(ψ, obs)`: the normalized purified MPS at the largest β (physical sites at odd positions)
and a NamedTuple of vectors with one entry per β: `beta, energy (E/L), docc, density, ss_nn, entropy (S/L),
lnZ (ln Z/L), maxdim`.
The keyword `beta_max` of the first version still works but is deprecated: it replaces `betas` and measures
after every step up to `beta_max`.
"""
function purify(;
        L = 16, t = 1.0, U = 4.0, mu = 0.0, ensemble = "canonical", Nup = L - L ÷ 2, Ndn = L ÷ 2,
        betas = [0.5, 1.0, 2.0, 4.0, 8.0], dbeta = 0.05, cutoff = 1.0e-10, maxdim = 1000, verbose = true,
        beta_max = nothing
    )
    L >= 2 || error("need L >= 2")
    if !isnothing(beta_max)
        @warn "purify: `beta_max` is deprecated, use `betas` (e.g. betas = dbeta:dbeta:beta_max to measure after every step)" maxlog = 1
        n = ceil(Int, beta_max / dbeta - 1.0e-9)
        betas = (1:n) .* (beta_max / n)
    end
    s = siteinds("Electron", 2L; conserve_qns = true)
    if string(ensemble) == "canonical"
        0 <= Nup <= L && 0 <= Ndn <= L || error("need 0 <= Nup, Ndn <= L")
        ψ = canonical_infinite_temperature_state(s, Nup, Ndn)
        lnZ = Float64(log(binomial(big(L), Nup) * binomial(big(L), Ndn)))
        label = "canonical, Nup=$Nup Ndn=$Ndn"
    elseif string(ensemble) == "grand"
        ψ = infinite_temperature_state(s)
        lnZ = L * log(4.0)
        label = "grand canonical"
    else
        error("ensemble must be \"canonical\" or \"grand\", got \"$ensemble\"")
    end
    P = 1:2:(2L)
    H = MPO(hubbard_opsum(P; t, U, mu), s)
    SS = MPO(spin_corr_opsum(P), s)

    obs = (
        beta = Float64[], energy = Float64[], docc = Float64[], density = Float64[],
        ss_nn = Float64[], entropy = Float64[], lnZ = Float64[], maxdim = Int[],
    )
    if verbose
        @printf("# Hubbard chain purification (%s): L=%d t=%g U=%g mu=%g dbeta=%g cutoff=%g maxdim=%d\n",
            label, L, t, U, mu, dbeta, cutoff, maxdim)
        @printf("#%7s %8s %11s %9s %9s %10s %9s %9s %6s %8s\n",
            "beta", "T", "E/L", "docc", "density", "SS_nn", "S/L", "lnZ/L", "maxD", "time(s)")
    end
    t0 = time()
    β = 0.0
    for βk in sort!(vec(collect(Float64, betas)))   # vec: `betas` can also be a single number
        βk >= 0 || error("need betas >= 0")
        nsteps = ceil(Int, (βk - β) / dbeta - 1.0e-9)   # Trotter steps of at most dbeta from β to βk
        if nsteps > 0
            gates = trotter_gates(s, (βk - β) / (2 * nsteps); t, U, mu)   # exp(-δH/2) for a step δ in β
            for _ in 1:nsteps
                ψ = apply(gates, ψ; cutoff, maxdim)
                nrm = norm(ψ)
                ψ /= nrm
                lnZ += 2 * log(nrm)
            end
        end
        β = βk
        E = real(inner(ψ', H, ψ))
        row = (
            beta = β,
            energy = E / L,
            docc = sum(expect(ψ, "Nupdn"; sites = P)) / L,
            density = sum(expect(ψ, "Ntot"; sites = P)) / L,
            ss_nn = real(inner(ψ', SS, ψ)) / (L - 1),
            entropy = (lnZ + β * E) / L,
            lnZ = lnZ / L,
            maxdim = maxlinkdim(ψ),
        )
        foreach(k -> push!(obs[k], row[k]), keys(obs))
        if verbose
            @printf("%8.4f %8.4f %11.7f %9.6f %9.6f %10.6f %9.6f %9.6f %6d %8.1f\n",
                β, 1 / β, row.energy, row.docc, row.density, row.ss_nn, row.entropy, row.lnZ, row.maxdim, time() - t0)
            flush(stdout)
        end
    end
    return ψ, obs
end

"""
Parse command-line arguments `key=value` into keyword arguments. A value is an Int, Float64, Bool or String,
or a vector of numbers written as `a,b,c` or as a range `start:step:stop`.
"""
function parse_args(args)
    return map(args) do a
        occursin("=", a) || error("arguments must look like key=value, got \"$a\"")
        k, v = split(a, "="; limit = 2)
        val = if occursin(",", v)
            parse.(Float64, split(v, ","))
        elseif occursin(":", v)
            (:)(parse.(Float64, split(v, ":"))...)
        else
            something(tryparse(Int, v), tryparse(Float64, v), tryparse(Bool, v), String(v))
        end
        Symbol(k) => val
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    purify(; parse_args(ARGS)...)
end
