# Changelog

# [2.0.0](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/compare/v1.1.0...v2.0.0) (2026-11-29)


* feat!: predict the frequency of a loop filter and read its frequency rate ([a71dacb](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/a71dacbd18af1c2545b7a25242389780dbc37265))
* feat!: start a loop filter at a given frequency and frequency rate ([daad9c3](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/daad9c305c55dfd86b82c5156b0498e89c5c7ed2))
* fix!: calculate the output of filter_loop from the state before propagating it ([30fdb03](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/30fdb0305265a8c299f341b7c33d0047f1e2e0d3))
* fix!: compute the natural frequencies from Kaplan & Hegarty's noise bandwidths ([f6cd5ce](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/f6cd5ce93461e60ed8bb077410dfb122b0c7d557))
* fix!: integrate the bilinear output of the frequency rate state in the third order bilinear filters ([adfaca5](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/adfaca519b5953d5f1ab1545e90e11182d81e0a1))
* refactor!: require a Tuple bandwidth for the assisted third order filter ([280446d](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/280446ddaa945570905f6cfdaab4f46fecba476e))
* refactor!: stop exporting propagate and get_filtered_output ([396d2f6](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/396d2f619470d823ff1c2fd948c7d5d3ec7aa878))
* refactor!: write the filter equations in terms of the natural frequency ([506d54d](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/506d54d2eff023752640aff18b6a61f50361232d))


### BREAKING CHANGES

* propagate and get_filtered_output are no longer exported. Use filter_loop, or call them as TrackingLoopFilters.propagate and TrackingLoopFilters.get_filtered_output.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* FirstOrderLF has a field x for its constant frequency and a type parameter for it, so FirstOrderLF() is a FirstOrderLF{Quantity{Float64,Hz}}, and its output adds x: a first order filter used without units, e.g. filter_loop(FirstOrderLF(), δθ, 0.001, 18.0), raises a DimensionError. The filters take Unitful quantities; filtering without units is not supported.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* ThirdOrderBilinearLF, ThirdOrderAssistedBilinearLF and ThirdOrderBoxcarLF have a third field Δt and a third type parameter for it. Their constructor with the positional arguments (x1, x2) takes x1 as the frequency at the start of the first integration, which propagate moves to the moment it refers to; it used to take x1 as the frequency at that moment. The filters take Unitful quantities: a third order filter with unitless states, e.g. ThirdOrderBilinearLF(1.0, 2.0), raises a DimensionError, and filtering without units is not supported.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* propagate, get_filtered_output and filter_loop are generic methods on AbstractLoopFilter, and filter_loop calls natural_frequency, propagate_state and filtered_output. A loop filter type defined outside the package must define these three methods instead of propagate and get_filtered_output; otherwise filter_loop raises a MethodError.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* filter_loop calculates the output from the state before propagating it, which changes the output of filter_loop for every second and third order filter except SecondOrderBoxcarLF, and the boxcar filters' get_filtered_output and ThirdOrderBoxcarLF's propagate now include the current δθ. Code that calls propagate and get_filtered_output separately must call get_filtered_output first: called after propagate, as filter_loop used to, it integrates the current δθ twice and returns wrong outputs without an error.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* propagate of ThirdOrderBilinearLF and ThirdOrderAssistedBilinearLF adds Δt²/2·ω₀³·δθ, and for the assisted filter Δt²/2·ω₀f²·δf, to the frequency state, which changes the states and outputs of these filters.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* ThirdOrderAssistedBilinearLF requires a Tuple (bandwidth_high, bandwidth_low); a single bandwidth raises a MethodError. Pass (bandwidth, bandwidth / 0.7845 / 4 * 0.53) for the former tie.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* the third order filters, including the third order loop of the assisted filter, compute ω₀ = bandwidth/0.7845 instead of 1.2·bandwidth, which widens these loops by about 6% for a given bandwidth, and the second order filters compute ω₀ = bandwidth/0.53 instead of 1.89·bandwidth, which narrows them by about 0.17%.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

# [1.1.0](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/compare/v1.0.1...v1.1.0) (2026-10-07)


### Features

* set the assisting loop's bandwidth of the assisted third order filter separately ([0257ab4](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/0257ab49cc5c26a6c89af007fedfe7d62039b187))

## [1.0.1](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/compare/v1.0.0...v1.0.1) (2026-09-30)

No changes to the package. Replaces the accidental 2.0.0 release.

# [0.2.0](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/compare/v0.1.2...v0.2.0) (2025-12-18)


### Features

* assisted third order bilinear loop filter ([d958385](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/d9583858c0bb376465a57cc121107027928f8cb8))
* export new assisted bilinear third order loop filter ([64c9e47](https://github.com/JuliaGNSS/TrackingLoopFilters.jl/commit/64c9e47cb3bdb090eb0a4c48d65d6764cab85cd7))
