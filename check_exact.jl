#=
Compares hubbard_purification.jl with exact diagonalization (ED) at a few temperatures.
Default: L = 8, U = 4, mu = 0, canonical ensemble at half filling, (N↑, N↓) = (4, 4), at β = 0.5, 1, 2, 4, 8
(T = 2, 1, 0.5, 0.25, 0.125). A single purification run cools through all the temperatures. ED diagonalizes H in
the occupation basis of the (N↑, N↓) sector (dimension C(8, 4)² = 4900), or of every sector for ensemble=grand.
Every keyword of `purify` can be changed as key=value, and out=file sets the output file:

    julia --project=. check_exact.jl                                  (about 5 minutes, 2.4 GB)
    julia --project=. check_exact.jl betas=0.25:0.25:8 out=L8_fine.dat   (more temperatures, e.g. for plots)
    julia --project=. check_exact.jl betas=0.25,0.5,1 dbeta=0.025
    julia --project=. check_exact.jl L=4 Nup=2 Ndn=1 mu=0.3           (another sector)
    julia --project=. check_exact.jl L=4 ensemble=grand mu=0.3        (grand canonical)

Output: a data set with one row per β, printed and written to `out` (by default check_exact_L8_N4_4.dat,
check_exact_L4_N2_1.dat, check_exact_L4_grand.dat, … next to this script). The columns are beta, T, then X_purif
and X_ED for each quantity X: E/L, docc (⟨n↑n↓⟩ per site), N/L (grand canonical only; it is fixed in a sector),
SS_nn (⟨S_j·S_{j+1}⟩ per bond), S/L (entropy per site) and lnZ/L. Lines starting with # are comments.

The differences are the Trotter error ∝ dbeta² plus the truncation error (cutoff, maxdim). The errors of ln Z and
S accumulate during the cooling and grow ∝ β.
=#
include("hubbard_purification.jl")
using LinearAlgebra

# PASS if every error is below TOL (at dbeta ≤ 0.05; ∝ dbeta² above). The largest errors at the defaults
# (S/L and ln Z/L at β = 8) are 1.5e-4; they are 3.4e-4 for L = 4, (N↑, N↓) = (2, 1).
const TOL = 5.0e-4

# A term coef * op_1 op_2 ⋯ is (coef, [(m_1, dag_1), (m_2, dag_2), …]), where op_i is c†_m (dag = true) or c_m
# on mode m: modes 1 … L are the up spins and L+1 … 2L the down spins of sites 1 … L. A basis state is the
# integer whose bit m-1 is the occupation of mode m (Jordan-Wigner order 1↑ … L↑ 1↓ … L↓).
const Term = Tuple{Float64, Vector{Tuple{Int, Bool}}}

"""Matrix of the sum of `terms` in the basis states `basis` (which the terms must not leave)."""
function fock_matrix(terms, basis)
    index = Dict(x => i for (i, x) in enumerate(basis))
    M = zeros(length(basis), length(basis))
    for (i, x) in enumerate(basis), (coef, ops) in terms
        y, a = x, coef
        for (m, dag) in Iterators.reverse(ops)   # the rightmost operator acts first
            bit = 1 << (m - 1)
            if ((y & bit) != 0) == dag   # c† on an occupied mode, or c on an empty one
                a = 0.0
                break
            end
            isodd(count_ones(y & (bit - 1))) && (a = -a)   # Jordan-Wigner sign of the modes before m
            y = xor(y, bit)
        end
        a == 0 || (M[index[y], i] += a)
    end
    return M
end

"""
    exact_diag(L, betas; t, U, mu, sectors)

Exact thermal averages of the L-site chain (no ancillas) at each β in `betas`, in the ensemble made of the
(N↑, N↓) `sectors`: one sector is the canonical ensemble, all (L + 1)² of them the grand-canonical one.
"""
function exact_diag(L, betas; t, U, mu, sectors)
    mode(j, σ) = j + L * σ                                   # σ = 0 (↑) or 1 (↓)
    num(j, σ) = [(mode(j, σ), true), (mode(j, σ), false)]    # n_{jσ} = c†_{jσ} c_{jσ}
    H = Term[]
    for j in 1:(L - 1), σ in 0:1
        push!(H, (-t, [(mode(j, σ), true), (mode(j + 1, σ), false)]))
        push!(H, (-t, [(mode(j + 1, σ), true), (mode(j, σ), false)]))
    end
    for j in 1:L   # U (n↑ - 1/2)(n↓ - 1/2) - mu (n - 1) = U n↑n↓ - (U/2 + mu) n + U/4 + mu
        push!(H, (U, [num(j, 0); num(j, 1)]), (-(U / 2 + mu), num(j, 0)), (-(U / 2 + mu), num(j, 1)))
        push!(H, (U / 4 + mu, []))
    end
    SS = Term[]   # Σ_j S_j·S_{j+1} with S^z = (n↑ - n↓)/2, S^+ = c†_↑ c_↓
    for j in 1:(L - 1), σ in 0:1
        for τ in 0:1
            push!(SS, ((1 - 2σ) * (1 - 2τ) / 4, [num(j, σ); num(j + 1, τ)]))
        end
        # S^+_j S^-_{j+1} / 2 (σ = 0) and S^-_j S^+_{j+1} / 2 (σ = 1)
        push!(SS, (1 / 2, [(mode(j, σ), true), (mode(j, 1 - σ), false), (mode(j + 1, 1 - σ), true), (mode(j + 1, σ), false)]))
    end
    λ, dbl, ss, nel = Float64[], Float64[], Float64[], Float64[]   # per eigenstate: E, Σ n↑n↓, Σ S·S, N
    for (Nup, Ndn) in sectors
        ups, dns = ([x for x in 0:(2^L - 1) if count_ones(x) == N] for N in (Nup, Ndn))
        basis = [u | (d << L) for d in dns for u in ups]
        e, V = eigen(Symmetric(fock_matrix(H, basis)))
        append!(λ, e)
        append!(dbl, (V .^ 2)' * [count_ones(x & (x >> L)) for x in basis])
        append!(ss, vec(sum(V .* (fock_matrix(SS, basis) * V); dims = 1)))
        append!(nel, fill(Nup + Ndn, length(e)))
    end
    return map(betas) do β
        p = exp.(-β .* (λ .- minimum(λ)))
        lnZ = -β * minimum(λ) + log(sum(p))
        p ./= sum(p)
        E = dot(p, λ)
        (energy = E / L, docc = dot(p, dbl) / L, density = dot(p, nel) / L, ss_nn = dot(p, ss) / (L - 1),
            entropy = (lnZ + β * E) / L, lnZ = lnZ / L)
    end
end

args = (; parse_args(ARGS)...)
L = get(args, :L, 8)
p = merge((L = L, t = 1.0, U = 4.0, mu = 0.0, ensemble = "canonical", Nup = L - L ÷ 2, Ndn = L ÷ 2,
    betas = [0.5, 1.0, 2.0, 4.0, 8.0], dbeta = 0.05, cutoff = 1.0e-10, maxdim = 1000),
    Base.structdiff(args, NamedTuple{(:out,)}))   # out is the output file, not a keyword of purify
grand = string(p.ensemble) == "grand"
outfile = string(get(args, :out, joinpath(@__DIR__, "check_exact_L$(L)_$(grand ? "grand" : "N$(p.Nup)_$(p.Ndn)").dat")))
sectors = grand ? [(a, b) for a in 0:L for b in 0:L] : [(p.Nup, p.Ndn)]
# the density is fixed in a sector
qs = grand ? (:energy, :docc, :density, :ss_nn, :entropy, :lnZ) : (:energy, :docc, :ss_nn, :entropy, :lnZ)
header = (energy = "E/L", docc = "docc", density = "N/L", ss_nn = "SS_nn", entropy = "S/L", lnZ = "lnZ/L")

_, obs = purify(; p...)   # cools through all the temperatures, printing a row at each
t0 = time()
ex = exact_diag(L, obs.beta; p.t, p.U, p.mu, sectors)
@printf("# ED: %d states in %d sector(s), %.1f s\n",
    sum(binomial(L, a) * binomial(L, b) for (a, b) in sectors), length(sectors), time() - t0)

# the data set: one row per β with β, T and, for each quantity, the purification and the ED value
rows = ["# purification vs exact diagonalization (ED): L=$L t=$(p.t) U=$(p.U) mu=$(p.mu) " *
        (grand ? "grand canonical" : "canonical Nup=$(p.Nup) Ndn=$(p.Ndn)") *
        " dbeta=$(p.dbeta) cutoff=$(p.cutoff) maxdim=$(p.maxdim)",
    @sprintf("#%7s %8s", "beta", "T") * join(@sprintf(" %12s", header[q] * s) for q in qs for s in ("_purif", "_ED"))]
for (i, β) in enumerate(obs.beta)
    push!(rows, @sprintf("%8.4f %8.4f", β, 1 / β) * join(@sprintf(" %12.8f", x) for q in qs for x in (obs[q][i], ex[i][q])))
end
err = [abs(obs[q][i] - ex[i][q]) for i in eachindex(obs.beta), q in qs]
push!(rows, "# max |purif - ED|:" * join(@sprintf("  %s %.1e", header[q], maximum(err[:, k])) for (k, q) in enumerate(qs)))
println()
foreach(println, rows)
write(outfile, join(rows, "\n") * "\n")
println("Data set written to ", outfile)
tol = TOL * max(1, p.dbeta / 0.05)^2
println(maximum(err) < tol ? "PASS" : "FAIL", ": largest error ", @sprintf("%.1e", maximum(err)),
    " (tolerance ", @sprintf("%.1e", tol), ")")
