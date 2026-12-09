# ============================================================
# data_load.jl
# ============================================================
# EDA e preprocessing dei dataset Movebank: per ogni individuo scelto produce
# <nome_dataset>_df_<individuo>.csv in Processed_Data (letto da Load_Data_Real_STAP nel mainReal)
# e <nome_dataset>_standardizzazione_<individuo>.csv (media e deviazione standard originali delle covariate).

dir        = joinpath(@__DIR__, "NP_NH_HSMM")
dir_root   = dirname(dir)
dir_output = joinpath(dir_root, "Processed_Data")
mkpath(dir_output)

using Pkg
Pkg.activate(joinpath(dir, "NP_NH_HSMM_scripts"))

using Revise
using NP_NH_HSMM_mcmc

# ============================================================
# 1. CONFIGURAZIONE COMUNE
# ============================================================

# Colonne standard Movebank, comuni a tutti i dataset sotto
emissione_x            = "location-long"
emissione_y            = "location-lat"
colonna_identificativa = "individual-local-identifier"

# Covariate costruite per tutti i dataset (i nomi devono coincidere con all_covariate_cols del mainReal)
covariate = ["temperature", "wind_speed", "radiation", "cloud_cover", "day_night", "water_dist"]

# Meteo e water_dist anche nelle righe senza posizione, con coordinate interpolate nel tempo (entro max_gap_supporto slot).
# false = comportamento precedente: quelle righe restano NaN e il modello le imputa. day_night è calcolata comunque ovunque.
cov_spaziali_da_supporto = false
max_gap_supporto         = 2

# ============================================================
# 2. DATASET DISPONIBILI
# ============================================================
# flag = colonna Movebank dei record anomali (nothing se il dataset non la usa); individui = ID consigliati

DATASETS = Dict(
    "WildPig"         => (file = "Wild Pig_Boar GPS Study on Rangeland-Sus scrofa-Oklahoma_part.csv",                                  flag = "manually-marked-outlier", individui = ["Y072", "Y048", "Y026", "Y047"]),
    "RedFox"          => (file = "Red Fox (Vulpes vulpes) in UK wet grasslands.csv",                                                     flag = "manually-marked-outlier", individui = ["S19F05", "S18F02", "S19M01", "B17F05", "B16F03", "S19M04", "S19F04", "B17F01"]),
    "Moose"           => (file = "Snowy Range Moose in Wyoming (2019-2020).csv",                                                         flag = nothing,                   individui = ["F11", "F39", "F42", "F21", "F46", "F50", "F36"]),
    "WildPigsFlorida" => (file = "GPS tracking of wild pigs in southern Florida (2019-2021).csv",                                        flag = nothing,                   individui = ["8", "7", "4", "10"]),
    "Cougar"          => (file = "GPS tracking of cougars in Utah by UDWR (2019-2020).csv",                                              flag = "manually-marked-outlier", individui = ["CO20F0010", "CO20F0001", "CO19F0008", "CO18F0002", "CO20F0007"]),
    "Koala"           => (file = "Translocate or manage onsite_ Similar welfare outcomes for koalas during plantation harvest.csv",     flag = "manually-marked-outlier", individui = ["TimTam", "Quik", "Hibbertia", "Millotia", "Xanthorrhoea", "Ranunculus"]),
    "Puma"            => (file = "Olympic Cougar Project.csv",                                                                           flag = "manually-marked-outlier", individui = ["Ranger", "Apollo", "Ike"]),
    "Dogs"            => (file = "Movements of free-ranging Maremma sheepdogs (data from van Bommel and Johnson 2014).csv",               flag = nothing,                   individui = ["Lucy", "Jillie", "Bear", "Anna", "Barny"]),
)

# ============================================================
# 3. SCELTA: dataset e individui da processare
# ============================================================

nome_dataset      = "RedFox"
individui_target  = ["S18F02"]       # oppure DATASETS[nome_dataset].individui per processarli tutti
# individui_target  = DATASETS[nome_dataset].individuic
# individui = ["F11", "F39", "F42", "F21", "F46", "F50", "F36"]

# ============================================================
# 4. EDA DI TUTTI GLI INDIVIDUI E PREPROCESSING DEI SELEZIONATI
# ============================================================

cfg          = DATASETS[nome_dataset]
percorso_csv = joinpath(dir_root, "Raw_Data", cfg.file)

riepilogo, df_raw = NP_NH_HSMM_mcmc.analizza_individui_movimento(
    percorso_csv, emissione_x, emissione_y, colonna_identificativa, covariate;
    nome_dataset = nome_dataset, flag_covariata = cfg.flag)

risultati = Dict{String, Any}()
for individuo in individui_target
    df, path = NP_NH_HSMM_mcmc.preprocess_individuo_movimento(
        df_raw, emissione_x, emissione_y, colonna_identificativa, individuo, covariate, cfg.flag;
        dir_output = dir_output, nome_dataset = nome_dataset,
        cov_spaziali_da_supporto = cov_spaziali_da_supporto, max_gap_supporto = max_gap_supporto)
    risultati[individuo] = (df = df, path = path)
end