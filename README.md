# GroundHeatExchangerSizing.jl

[![CI](https://github.com/GHE-jl/GroundHeatExchangerSizing.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/GHE-jl/GroundHeatExchangerSizing.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-blue.svg)](https://GHE-jl.github.io/GroundHeatExchangerSizing.jl/)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPLv3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)

A Julia package to **size vertical ground heat exchangers (GHE)**. It finds the borehole length
that keeps the heat carrier fluid temperature within its operating limits while covering the ground
thermal loads of a building. It provides two sizing families, each at three levels of detail (L2
three-pulse, L3 monthly, L4 hourly): the alternative ASHRAE equation of Ahmadfard & Bernier (2018,
2019), with the finite-line-source g-function of the actual borefield, and the borehole-outlet
g-function method of Dion & Pasquier (2025).

The package is the sizing layer of the GHE.jl ecosystem. Its backend is
[GroundHeatExchanger.jl](https://github.com/GHE-jl/GroundHeatExchanger.jl) (`gfunction`,
`outlet_gfunction`, `convolution`), which re-exports the ground models of
[GroundResponse.jl](https://github.com/GHE-jl/GroundResponse.jl) and the resistances of
[BoreholeResistance.jl](https://github.com/GHE-jl/BoreholeResistance.jl). It sizes on ground loads;
converting building loads through the heat-pump COP belongs to
[GroundSourceHeatPumpDesign.jl](https://github.com/GHE-jl/GroundSourceHeatPumpDesign.jl).

## Installation

```julia
using Pkg
Pkg.add("GroundHeatExchangerSizing")
```

## Example

```julia
using GroundHeatExchangerSizing

t = 1:8760                                                       # one year, hourly
Q = -2000 .* cos.(2π .* t ./ 8760) .+ 1500 .* sin.(2π .* t ./ 24) # ground load [W] (– extraction)
xy = [0.0 0.0]                                                   # one borehole [m]
rb, D, ks, Cs = 0.075, 4.0, 2.25, 2.5e6                          # borehole and ground
s, ro, ri, kg, Cg, kp, Cp = 0.075, 0.0167, 0.013, 1.73, 2.5e6, 0.40, 1.9e6   # U-tube and grout
kf, cf, ρf, μf, V = 0.468, 4019.0, 1026.0, 3.37e-3, 4.9e-4       # fluid, flow per borehole
T0, Tlim = 10.0, [0.0, 35.0]                                     # ground, [low, high] limits [°C]

H_alt = alternative_sizing(Q, xy, rb, D, ks, Cs, s, ro, ri, kg, kp, kf, cf, ρf, μf, V, T0, Tlim)
H_out = outlet_sizing(Q, xy, rb, D, ks, Cs, s, ro, ri, kg, Cg, kp, Cp, kf, cf, ρf, μf, V, T0, Tlim)
```

## Documentation

The [documentation](https://GHE-jl.github.io/GroundHeatExchangerSizing.jl/) has a tutorial, the
sizing theory and the API reference. The `script/` folder (own environment,
`julia --project=script script/<name>.jl`) has runnable, plotted examples, including both families
on the four reference cases of Ahmadfard & Bernier (2019).
