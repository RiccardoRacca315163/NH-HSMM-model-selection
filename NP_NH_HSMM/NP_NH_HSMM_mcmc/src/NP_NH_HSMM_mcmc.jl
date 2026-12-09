module NP_NH_HSMM_mcmc

    # Pacchetti
    using Distributions
    using Random
    using LinearAlgebra
    using RCall
    using Dates
    using StatsBase
    using CSV
    using DataFrames
    using KernelDensity
    using Hungarian
    using SpecialFunctions
    using HTTP
    using JSON3
    using PolyaGammaHybridSamplers

    include(joinpath("NP_NH_HSMM_mcmc_struct.jl"))
    include(joinpath("NP_NH_HSMM_mcmc_functions.jl"))
    include(joinpath("NP_NH_HSMM_mcmc_samplers.jl"))
    include(joinpath("NP_NH_HSMM_mcmc_algorithm.jl"))
    include(joinpath("NP_NH_HSMM_mcmc_plot_functions.jl"))
    include(joinpath("NP_NH_HSMM_mcmc_real_eda.jl"))

    # export   # aggiungi qui se necessario

end # module NP_NH_HSMM_mcmc