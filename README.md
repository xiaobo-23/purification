# Finite-temperature 1D Hubbard chain by purification (ITensors.jl)

Thermal state of the open Fermi-Hubbard chain, canonical (fixed N↑, N↓; default) or grand canonical,
with the ancilla (purification) method, using [ITensors.jl](https://github.com/ITensor/ITensors.jl) and [ITensorMPS.jl](https://github.com/ITensor/ITensorMPS.jl):

    H = -t Σ_{j,σ} (c†_{jσ} c_{j+1,σ} + h.c.) + U Σ_j (n_{j↑} - 1/2)(n_{j↓} - 1/2) - μ Σ_j (n_j - 1)

This is the convention of `hubbard()` in `../lindblad/sbprep/models.py`, so μ = 0 is half filling at every T.

## Ensembles

- `ensemble = "canonical"` (default): ρ = P e^{-βH} P / Z, where P projects onto fixed (N↑, N↓) = (`Nup`, `Ndn`).
  The default is half filling, (⌈L/2⌉, ⌊L/2⌋).
  This is the target of number-conserving state preparation, e.g. the `{hop+n}` couplings in the (2, 2) sector of `../lindblad/scripts/s4_thermal.py`.
  μ only adds the constant -μ(N - L).
- `ensemble = "grand"`: ρ = e^{-βH}/Z on the full Fock space. N and Sz fluctuate, and μ sets the density.

The two differ by O(1/L), which is large for short chains. At U = 4, μ = 0 and β = 1:

| L | E/L canonical | E/L grand | docc canonical | docc grand |
|---|---|---|---|---|
| 8 | -1.2376 | -1.1236 | 0.0863 | 0.1045 |
| 16 | -1.2031 | -1.1494 | 0.0994 | 0.1073 |

## Method

- Each physical site j has an ancilla. Both are `"Electron"` sites, interleaved as P1 A1 P2 A2 … (MPS positions 2j-1, 2j).
- β = 0: tracing out the ancillas from |ψ0⟩ leaves the identity on the Hilbert space of the ensemble, divided by its dimension.
  - canonical: |ψ0⟩ ∝ ∏_σ (Σ_j c†_{jσ,P} c†_{jσ,A})^{N_σ} |0⟩, made by applying the pair-creation MPO N↑ + N↓ times.
    It is the uniform superposition (up to signs) of all configurations with N↑ up and N↓ down electrons,
    and each ancilla holds a copy of its physical site.
    It is not a product state: the constraint correlates the particle numbers of the two halves (D = 256 for L = 16).
  - grand: |ψ0⟩ = ⊗_j ½ Σ_s |s⟩_P |s̄⟩_A, where s̄ is the particle-hole partner of s (0 ↔ ↑↓, ↑ ↔ ↓).
    Every P-A pair has N = 2 and Sz = 0, so the MPS conserves the quantum numbers of P+A while the
    physical N and Sz fluctuate.
- |ψ(β)⟩ ∝ e^{-βH/2} |ψ0⟩ is obtained by second-order TEBD with 3-site gates on (P_j, A_j, P_{j+1}).
  The hopping carries the Jordan-Wigner string through the ancilla, and OpSum inserts it.
  The gates conserve the physical N↑ and N↓, so the canonical state stays in its sector.
  Thermal averages are ⟨O⟩_β = ⟨ψ(β)|O|ψ(β)⟩.
- ln Z is accumulated from the norm, starting from ln Z(0) = ln[C(L, N↑) C(L, N↓)] (canonical) or L ln 4 (grand).
  This gives the entropy S = ln Z + βE.

## Files

| File | Contents |
|---|---|
| `hubbard_purification.jl` | `purify(...)` and its parts (Hamiltonian, β = 0 state, Trotter gates). Also runs as a script. |
| `check_exact.jl` | Comparison with exact diagonalization at T = 2, 1, 0.5, 0.25, 0.125 (L = 8, U = 4, canonical (4, 4) by default; other sizes, sectors and the grand-canonical ensemble with `key=value`). It prints a data set (one row per β: β, T, then the purification and ED values of each quantity) and writes it to `check_exact_L8_N4_4.dat`. |
| `figures/purification_schematic.tex` | TikZ slide schematic of the method, drawn for the grand-canonical β = 0 pair state (14 cm wide, for a 16:9 Beamer frame), with the built `.pdf`, `.png` and `.svg`. Build commands are in its header. |
| `figures/purification_schematic_canonical.tex` | The same schematic for the canonical ensemble (fixed N↑, N↓; the default): the β = 0 state from pair creation, with its `.pdf`, `.png` and `.svg`. |
| `purification_derivation_slides.tex` | Beamer slides (16:9, metropolis) with the derivation of the method: why tracing out the ancillas gives the infinite-temperature state, the β = 0 states of both ensembles, cooling and ln Z, TEBD and the fermion strings, and checks against exact results. Built `.pdf` next to it; build command in its header. |
| `Project.toml`, `Manifest.toml` | Julia environment (ITensors 0.9.32, ITensorMPS 0.4.2; Julia ≥ 1.10). |

## Usage

In this folder:

    julia --project=. -e 'using Pkg; Pkg.instantiate()'      # once
    julia --project=. hubbard_purification.jl L=16 U=4 betas=0.5,1,2,4,8 dbeta=0.05 > L16_U4.dat   # canonical, (N↑, N↓) = (8, 8)
    julia --project=. hubbard_purification.jl L=16 U=4 betas=0.1:0.1:8 > L16_U4_curve.dat          # cooling curve
    julia --project=. hubbard_purification.jl L=16 U=4 Nup=9 Ndn=7 > L16_U4_9_7.dat                # another sector
    julia --project=. hubbard_purification.jl L=16 U=4 ensemble=grand mu=0 > L16_U4_gc.dat         # grand canonical

Every keyword of `purify` can be passed as `key=value`: `L, t, U, mu, ensemble, Nup, Ndn, betas, dbeta, cutoff, maxdim`.
`betas` is a list `a,b,c` or a range `start:step:stop`. The default is `0.5,1,2,4,8`.
One run cools through all the `betas` in increasing order.
Each interval is split into equal steps of at most `dbeta`, so every β in `betas` is reached exactly.
The run prints one row per β, with the columns β, T = 1/β, E/L, double occupancy, density, ⟨S_j·S_{j+1}⟩, S/L, ln Z/L, max bond dimension and wall time.
In the canonical ensemble the density is fixed at (N↑ + N↓)/L.

From Julia:

```julia
include("hubbard_purification.jl")
ψ, obs = purify(; L = 8, U = 4.0, betas = [1, 2, 4])    # canonical (4, 4); obs.beta, obs.energy, obs.docc, ...
ψ, obs = purify(; L = 8, U = 4.0, mu = 0.2, ensemble = "grand", betas = 0.25:0.25:4)
```

`obs` has one entry per β.
`ψ` is the state at the largest β, with the physical sites at positions `P = 1:2:2L`.
Other observables can be measured with, for example, `expect(ψ, "Sz"; sites = P)` or `correlation_matrix(ψ, "Cdagup", "Cup"; sites = P)`.
You can also use `inner(ψ', MPO(os, siteinds(ψ)), ψ)` for an OpSum `os` on positions in `P`.
Jordan-Wigner strings through the ancillas are added automatically.

## Accuracy and cost

- The errors are the Trotter error ∝ dβ² and the truncation (`cutoff`, `maxdim`).
  The errors of ln Z and S also grow ∝ β (see [Validation](#validation)).
- The bond dimension grows with β, and much faster at small U (free fermions are the most expensive).
- The canonical state needs a much larger D at high T than the grand-canonical one.
  Its β = 0 number correlations (D = 256 at L = 16) multiply the thermal entanglement.
  The default run reaches D = maxdim = 1000 at β = 0.2 and stays there.
  Its truncation error was measured against the grand-canonical state projected exactly onto the (8, 8) sector.
  It is at most 6e-5 in E/L (around β = 2), below 1e-5 for β ≥ 4, and at most 4e-5 in S/L.
  Increase `maxdim` for higher accuracy; the cost grows ∝ maxdim³.
- Default run (canonical (8, 8), L = 16, U = 4, μ = 0, β = 0.5, 1, 2, 4, 8, dβ = 0.05, cutoff = 1e-10, maxdim = 1000): about 18 min on a shared 12-core machine, 1.5 GB:

      #   beta        T         E/L      docc   density      SS_nn       S/L     lnZ/L   maxD
        0.5000   2.0000  -0.8454108  0.141518  1.000000  -0.040156  0.992663  1.415368   1000
        1.0000   1.0000  -1.2030516  0.099379  1.000000  -0.106278  0.738834  1.941886   1000
        2.0000   0.5000  -1.4310587  0.085136  1.000000  -0.227028  0.421674  3.283792   1000
        4.0000   0.2500  -1.5247258  0.092091  1.000000  -0.312323  0.169754  6.268657   1000
        8.0000   0.1250  -1.5466308  0.095384  1.000000  -0.335013  0.055086 12.428132   1000

- The same run with `ensemble=grand` is not limited by maxdim (D = 758 at β = 8). It takes about 7 min and 1.4 GB:

      #   beta        T         E/L      docc   density      SS_nn       S/L     lnZ/L   maxD
        0.5000   2.0000  -0.7996834  0.147646  1.000000  -0.025637  1.205500  1.605342     50
        1.0000   1.0000  -1.1493829  0.107327  1.000000  -0.084664  0.956934  2.106317     76
        2.0000   0.5000  -1.3847636  0.092751  1.000000  -0.199394  0.626600  3.396128    170
        4.0000   0.2500  -1.5091448  0.093267  1.000000  -0.299049  0.287062  6.323641    406
        8.0000   0.1250  -1.5426514  0.094897  1.000000  -0.330863  0.111425 12.452636    758

## Validation

`julia --project=. check_exact.jl` takes about 5 min and 2.4 GB.
It runs `purify` at L = 8 with U = 4, μ = 0, canonical (4, 4), dβ = 0.05, cutoff = 1e-10 and maxdim = 1000.
At each β it compares with exact diagonalization (ED) of the 4900-dimensional sector.
It prints a data set and writes it to `check_exact_L8_N4_4.dat` (`out=file.dat` sets the file).
The data set has one row per β with the columns `beta T E/L_purif E/L_ED docc_purif docc_ED SS_nn_purif SS_nn_ED S/L_purif S/L_ED lnZ/L_purif lnZ/L_ED`.
The grand-canonical ensemble adds `N/L_purif N/L_ED`.
Lines starting with `#` are comments, so numpy `loadtxt` and gnuplot read the file directly.
`betas=0.25:0.25:8` gives more temperatures.
The table gives the ED values, with |purification - ED| in parentheses:

| T | β | E/L | docc | ⟨S_j·S_{j+1}⟩ | S/L | ln Z/L | D |
|---|---|---|---|---|---|---|---|
| 2 | 0.5 | -0.8752753 (1.1e-5) | 0.1328240 (9.9e-7) | -0.0578107 (3.8e-6) | 0.8653464 (1.2e-5) | 1.3029841 (6.8e-6) | 496 |
| 1 | 1 | -1.2375727 (2.0e-5) | 0.0863213 (5.9e-6) | -0.1340010 (5.5e-6) | 0.6093472 (2.9e-5) | 1.8469199 (9.2e-6) | 766 |
| 0.5 | 2 | -1.4302290 (1.1e-5) | 0.0791534 (1.3e-5) | -0.2556991 (6.8e-6) | 0.3446601 (3.9e-5) | 3.2051181 (1.6e-5) | 960 |
| 0.25 | 4 | -1.5071539 (6.9e-6) | 0.0885860 (1.5e-5) | -0.3371748 (1.2e-5) | 0.1363569 (7.5e-5) | 6.1649726 (4.7e-5) | 999 |
| 0.125 | 8 | -1.5260674 (2.7e-6) | 0.0915993 (1.5e-5) | -0.3588390 (1.7e-5) | 0.0373301 (1.5e-4) | 12.2458693 (1.3e-4) | 997 |

D is the bond dimension of the purified MPS.

- E/L, docc and ⟨S·S⟩ agree to 2e-5. At these settings the Trotter and truncation errors are comparable.
- The errors of ln Z and S accumulate during the cooling and grow ∝ β.
  The Trotterized state is the Gibbs state of H + O(dβ²), so ln Z/L is off by β·O(dβ²).
  With a tight truncation (L = 4, cutoff = 1e-14) every error is a Trotter error.
  The errors then drop by ≈ 4 when dβ is halved (S/L at β = 8: 7.4e-4 → 1.9e-4).
- The script passes if every error is below 5e-4 (scaled ∝ dβ² for dβ > 0.05).
  Every keyword of `purify` can be passed as `key=value`, for example:

      julia --project=. check_exact.jl L=4 Nup=2 Ndn=1 mu=0.3       # another sector: largest error 3.4e-4
      julia --project=. check_exact.jl L=4 ensemble=grand mu=0.3    # grand canonical, ED of all 25 sectors: 9.9e-5

- The ED (`exact_diag`) builds H and Σ_j S_j·S_{j+1} from c† and c, with Jordan-Wigner signs, in the occupation basis and without ITensors.
  At L = 4 it agrees to 1e-14 with ED of the ITensors MPO of H.
  At L = 8 it agrees with `sbprep.models.hubbard` + ED from the Python project (the table in [Ensembles](#ensembles)).

## Notes

- Use the canonical ensemble to compare with state preparation that conserves N↑ and N↓, such as `{hop+n}` in `../lindblad`.
  Use `ensemble=grand` for a system that exchanges particles with a reservoir, such as single-fermion couplings `{c}`,
  or for bulk (L → ∞) properties, where the two ensembles agree.
- The chain has open boundary conditions.
