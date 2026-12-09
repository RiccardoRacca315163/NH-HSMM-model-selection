# ============================================================
# NP_NH_HSMM_setup.jl
# ============================================================
# Installa le dipendenze: da lanciare una sola volta dopo aver scaricato il repository.
# Collega il pacchetto locale NP_NH_HSMM_mcmc all'ambiente degli script con un percorso
# relativo, cosi' il Manifest resta valido su qualsiasi computer.

dir = dirname(@__DIR__)

using Pkg

# ambiente del pacchetto: installa le sue dipendenze
Pkg.activate(joinpath(dir, "NP_NH_HSMM_mcmc"))
Pkg.instantiate()

# ambiente degli script: collega il pacchetto con percorso relativo e installa il resto
cd(joinpath(dir, "NP_NH_HSMM_scripts")) do
    Pkg.activate(".")
    Pkg.develop(path = "../NP_NH_HSMM_mcmc")
    Pkg.instantiate()
end