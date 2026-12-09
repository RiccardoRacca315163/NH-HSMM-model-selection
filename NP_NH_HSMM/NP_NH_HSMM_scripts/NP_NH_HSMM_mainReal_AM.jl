# ============================================================
# NP_NH_HSMM_mainReal_AM.jl
# ============================================================
dir = dirname(@__DIR__)


using Pkg
Pkg.activate(joinpath(dir, "NP_NH_HSMM_scripts"))

using Revise
using Distributions
using RCall
using JLD2
include(joinpath(@__DIR__, "NP_NH_HSMM_returns_io.jl"))
using NP_NH_HSMM_mcmc

NP_NH_HSMM_mcmc.set_plot_config!(gen_pdf = false, flag_title = true)    # per il paper: gen_pdf = true, flag_title = false

# ============================================================
# 0. DATE
# ============================================================
date_str = NP_NH_HSMM_mcmc.Dates.format(NP_NH_HSMM_mcmc.Dates.now(), "yyyymmddHHMMSS")

# ============================================================
# 1. SEED
# ============================================================
seed_start :: Int64 = 42
NP_NH_HSMM_mcmc.Random.seed!(seed_start)

# ============================================================
# 2. CARICAMENTO DATI REALI E DIMENSIONI
# ============================================================
dataset_name     = "RedFox"
individuo_target = "S18F02"

dir_csv  = joinpath(dirname(dir), "Processed_Data")
path_csv = joinpath(dir_csv, "$(dataset_name)_df_$(individuo_target).csv")

# Covariate:
all_covariate_cols = [:temperature, :wind_speed, :radiation, :cloud_cover, :day_night, :water_dist]
covariate_cols     = [:temperature, :radiation, :day_night, :water_dist]
covariate_string   = join([c in covariate_cols ? "1" : "0" for c in all_covariate_cols])

n_cov          :: Int64          = length(covariate_cols)

# Tag nomi per i plot:
tag = "$(dataset_name) $(individuo_target)"

# Nomi delle componenti di β: j=1 intercetta, j=2 dwell-time, j=3..l covariate esogene
cov_names_β = vcat(["Intercept", "Dwell time"], replace.(string.(covariate_cols), "_" => " "))

# Nomi delle componenti di α: j=1 intercetta, j=2..m covariate esogene
cov_names_α = vcat(["Intercept"], replace.(string.(covariate_cols), "_" => " "))

M       :: Int64 = 12
K_start :: Int64 = rand(2:M)
p       :: Int64 = 2
l       :: Int64 = 2 + n_cov
m       :: Int64 = 1 + n_cov
L_α     :: Int64 = m * M

λ_0_μ   :: Float64 = 100.0
λ_0_η   :: Float64 = 100.0
w0      :: Float64 = 1/3
w1      :: Float64 = 1/3
c0      :: Float64 = 0.025
subsample_step ::Int64 = 1

link_z_to_x :: Vector{Int64} = vcat([0], collect(3:(2 + n_cov)))

Distr_true, Cluster_true, ind_miss_x_true, ind_miss_z_true, e_true = NP_NH_HSMM_mcmc.Load_Data_Real_STAP(path_csv, individuo_target; covariate_cols = covariate_cols, link_z_to_x = link_z_to_x, w0 = w0, w1 = w1, c0 = c0, subsample_step=subsample_step)

T :: Int64 = length(Distr_true.y)

println("T osservazioni: ", T)
println("Osservazioni y mancanti: ", count(Distr_true.idx_miss), " / ", T)
println("Componenti mancanti di x/z: ", length(Cluster_true.ind_miss_x) + length(Cluster_true.ind_miss_z))

# ============================================================
# 3. PUNTO DI PARTENZA DELL'MCMC
# ============================================================
Distr_mcmc, Cluster_mcmc = NP_NH_HSMM_mcmc.Gen_Starting_Data_STAP(T, p, M, K_start, l, m, e_true, Cluster_true.x, Cluster_true.z, Distr_true.idx_miss, Distr_true.D_lower, Distr_true.D_upper; λ_0_μ = λ_0_μ, λ_0_η = λ_0_η, w0 = w0, w1 = w1, c0 = c0, link_z_to_x = link_z_to_x, ind_miss_x = ind_miss_x_true, ind_miss_z = ind_miss_z_true)

println("Componenti mancanti di x/z (covariate esogene): ", length(Cluster_mcmc.ind_miss_x) + length(Cluster_mcmc.ind_miss_z))

# ============================================================
# 4. ALLINEAMENTO DELLE OSSERVAZIONI OSSERVATE
# ============================================================
last_obs_seen = Distr_true.y[1]
for t in 1:T
    if !Distr_mcmc.idx_miss[t]
        Distr_mcmc.y[t] .= Distr_true.y[t]
        global last_obs_seen = Distr_true.y[t]
    else
        Distr_mcmc.y[t] .= last_obs_seen
    end
end

for t in 3:T
    Distr_mcmc.φ_prev[t] = NP_NH_HSMM_mcmc.bearing_angle(Distr_mcmc.y[t-1], Distr_mcmc.y[t-2])
end

# ============================================================
# 5. COSTRUZIONE OGGETTI AlgESS E HorseshoePrior
# ============================================================

prior_su_α_1 :: Float64 = 3.0
prior_su_α   :: Float64 = 1.0
prior_su_β_1 :: Float64 = 5.0
prior_su_β   :: Float64 = 1.0

# --- AlgESS per α ---
α_prop      :: Vector{Float64} = zeros(Float64, L_α)
ι_α         :: Vector{Float64} = zeros(Float64, L_α)
prob_term_α :: Vector{Float64} = zeros(Float64, M)
Matrix_α :: Matrix{Float64} = Matrix(NP_NH_HSMM_mcmc.I, L_α, L_α) * prior_su_α^2
for j_dest in 1:M
    Matrix_α[m*(j_dest-1)+1, m*(j_dest-1)+1] = prior_su_α_1^2   # intercetta di ogni destinazione
end
prior_α     :: ContinuousMultivariateDistribution = MvNormal(zeros(Float64, L_α), Matrix_α)
Alg_α = NP_NH_HSMM_mcmc.AlgESS(α_prop, ι_α, 0.0, 0.0, prob_term_α, prior_α, 0.0, 0.0, 0.0)

# --- PGState_α: stato per il Gibbs PG su α ---
var_int_vec :: Vector{Float64} = fill(prior_su_α_1^2, M)
PG_α = NP_NH_HSMM_mcmc.PGState_α(M, m, T; var_intercept_vec = var_int_vec)

# --- AlgESS per β ---
β_prop      :: Vector{Float64} = zeros(Float64, l)
ι_β         :: Vector{Float64} = zeros(Float64, l)
prob_term_β :: Vector{Float64} = zeros(Float64, M)
Matrix_β    :: Matrix{Float64} = Matrix(NP_NH_HSMM_mcmc.I, l, l) * prior_su_β^2; Matrix_β[1, 1] = prior_su_β_1^2
prior_β     :: ContinuousMultivariateDistribution = MvNormal(zeros(Float64, l), Matrix_β)

Alg_β = NP_NH_HSMM_mcmc.AlgESS(β_prop, ι_β, 0.0, 0.0, prob_term_β, prior_β, 0.0, 0.0, 0.0)

HS = NP_NH_HSMM_mcmc.HorseshoePrior(M, l, m, Cluster_mcmc.E)

# ============================================================
# 6. PARAMETRI MCMC E LANCIO
# ============================================================
iter   :: Int64 = 200_000
burnin :: Int64 = 150_000
thin   :: Int64 = 50
mcmc_par = (iter = iter, burnin = burnin, thin = thin)

# ---- DIAGNOSTICA ALLOCAZIONI PER SAMPLER ----
using InteractiveUtils

# Questi funzionano come dei "puntatori" ai tuoi contatori, sono qua solo per valutare la memoria richiesta dai sampler, quelli veri sono dentro algorithm.jl
u_att = [0]; u_acc = [0]
s_att = [0]; s_acc = [0]; s_imp = [0]
m_att = [0]; m_acc = [0]; m_imp = [0]
b_att = [0]; b_acc = [0]; d_att = [0]; d_acc = [0]
BD = NP_NH_HSMM_mcmc.BDState(Cluster_mcmc.M; var_intercept_vec = PG_α.var_intercept)

# Split-and-Merge di Jain-Neal: iperparametri (i valori scritti sono i default del costruttore)
SMJN = NP_NH_HSMM_mcmc.SMJNState(Distr_mcmc, Cluster_mcmc, Alg_β;
                                 p_s = 0.5, n_att = 3, n_launch = 3, n_init = 2, n_ρ = 5, n_β = 2,
                                 κ_ρ = 1.0, ε_ρ_min = 0.005, π0_ρ = 0.1, κ_β = 1.0,
                                 a_w = 1.0, s_ε = 0.1, s_row = 0.3)
# Warm-up
NP_NH_HSMM_mcmc.Gibbs_Sampler_Σ_STAP!(Distr_mcmc, Cluster_mcmc)
NP_NH_HSMM_mcmc.Gibbs_Sampler_μ_STAP!(Distr_mcmc, Cluster_mcmc)
NP_NH_HSMM_mcmc.Gibbs_Sampler_η_STAP!(Distr_mcmc, Cluster_mcmc)
NP_NH_HSMM_mcmc.Gibbs_Sampler_τ_STAP!(Distr_mcmc, Cluster_mcmc)
NP_NH_HSMM_mcmc.Metropolis_ρ_STAP!(Distr_mcmc, Cluster_mcmc)
NP_NH_HSMM_mcmc.Metropolis_φ0_STAP!(Distr_mcmc, Cluster_mcmc)
NP_NH_HSMM_mcmc.Metropolis_missing_obs!(Distr_mcmc, Cluster_mcmc)
NP_NH_HSMM_mcmc.Metropolis_missing_covariates!(Cluster_mcmc)
NP_NH_HSMM_mcmc.AlgESS_α!(Cluster_mcmc, Alg_α, HS)
NP_NH_HSMM_mcmc.Gibbs_Sampler_PG_α!(Cluster_mcmc, PG_α, HS)
NP_NH_HSMM_mcmc.AlgESS_β!(Cluster_mcmc, Alg_β, HS)
NP_NH_HSMM_mcmc.Gibbs_Sampler_Horseshoe!(Cluster_mcmc, HS)
NP_NH_HSMM_mcmc.Metropolis_d1!(Cluster_mcmc)
NP_NH_HSMM_mcmc.Gibbs_Sampler_u!(Cluster_mcmc, Distr_mcmc)
NP_NH_HSMM_mcmc.Metropolis_u!(Cluster_mcmc, Distr_mcmc, u_acc, u_att)
NP_NH_HSMM_mcmc.Split_and_Merge_JN!(Cluster_mcmc, Distr_mcmc, SMJN, BD, HS, s_att, s_acc, s_imp, m_att, m_acc, m_imp; forza = :split, solo_proposta = true)
NP_NH_HSMM_mcmc.Split_and_Merge_JN!(Cluster_mcmc, Distr_mcmc, SMJN, BD, HS, s_att, s_acc, s_imp, m_att, m_acc, m_imp; forza = :merge, solo_proposta = true)
NP_NH_HSMM_mcmc.Birth_Death_empty!(Cluster_mcmc, BD, b_att, b_acc, d_att, d_acc)

println("\n===== ALLOCAZIONI PER SINGOLA CHIAMATA =====")
println("Gibbs_Σ : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_Σ_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Gibbs_μ : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_μ_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Gibbs_η : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_η_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Gibbs_τ : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_τ_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Metropolis_ρ : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_ρ_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Metropolis_φ0 : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_φ0_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Metropolis_missing obs : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_missing_obs!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Metropolis_missing cov : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_missing_covariates!(Cluster_mcmc)), " bytes")
println("ESS_α   : ", (@allocated NP_NH_HSMM_mcmc.AlgESS_α!(Cluster_mcmc, Alg_α, HS)), " bytes")
println("PG_α   : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_PG_α!(Cluster_mcmc, PG_α, HS)), " bytes")
println("ESS_β   : ", (@allocated NP_NH_HSMM_mcmc.AlgESS_β!(Cluster_mcmc, Alg_β, HS)), " bytes")
println("Gibbs_Sampler_Horseshoe : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_Horseshoe!(Cluster_mcmc, HS)), " bytes")
println("Metroplolis_d1 : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_d1!(Cluster_mcmc)), " bytes")
println("Gibbs_u : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_u!(Cluster_mcmc, Distr_mcmc)), " bytes")
println("Metropolis_u : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_u!(Cluster_mcmc, Distr_mcmc, u_acc, u_att)), " bytes")
println("Split_and_Merge_JN (split) : ", (@allocated NP_NH_HSMM_mcmc.Split_and_Merge_JN!(Cluster_mcmc, Distr_mcmc, SMJN, BD, HS, s_att, s_acc, s_imp, m_att, m_acc, m_imp; forza = :split, solo_proposta = true)), " bytes")
println("Split_and_Merge_JN (merge) : ", (@allocated NP_NH_HSMM_mcmc.Split_and_Merge_JN!(Cluster_mcmc, Distr_mcmc, SMJN, BD, HS, s_att, s_acc, s_imp, m_att, m_acc, m_imp; forza = :merge, solo_proposta = true)), " bytes")
println("Birth_and_Death :", (@allocated NP_NH_HSMM_mcmc.Birth_Death_empty!(Cluster_mcmc, BD, b_att, b_acc, d_att, d_acc)), " bytes")

out = NP_NH_HSMM_mcmc.hsmm_mcmc_model_STAP(Distr_mcmc, Cluster_mcmc, Alg_α, Alg_β, HS, PG_α, mcmc_par; SMJN = SMJN)

# ============================================================
# 8. PLOT
# ============================================================

# OK
# 0. PARAMETRI - START

    # numero di samples
    S :: Int64 = floor((iter-burnin)/thin)

    # Flags
    flag_plot        :: Bool    = true    # false -> calcola tutte le quantità aggregate ma non genera plot né PDF
    flag_delete_pngs :: Bool    = true    # true  -> cancella i PNG dopo aver creato il PDF (ignorato se flag_plot=false)
    bool_filter      :: Bool    = false
    folder_name                 = "REAL_$(dataset_name)$(individuo_target)_$(subsample_step)_$(covariate_string)_s$(seed_start)_Ks$(K_start)_T$(T)_M$(M)_it$(Int(iter/1000))k_$(date_str)"

    # PERCORSO E PDF
    if flag_plot

        base_percorso_pdf   = joinpath(dir, "NP_NH_HSMM_PDFs/")
        pdf_name            = folder_name * ".pdf"
        percorso_pdf        = joinpath(base_percorso_pdf, folder_name)
        mkpath(percorso_pdf)

        # Struttura dei plot per PDF e lista
        plots_per_row       = 2
        plots_per_col       = 2
        plot_width          = 800
        plot_height         = 600

        all_plots           = String[]

    else
        percorso_pdf = mktempdir()
    end

# 0. PARAMETRI - END

# OK
# 1. MinVI - START

    # --- Stack u_0 come riga extra in cima a u per garantire coerenza del mapping ---
    u_chain_stack = vcat(out.u_0', out.u)                    # (T+1) × S matrice

    # --- minVI sulla catena aumentata ---
    minVI_result = NP_NH_HSMM_mcmc.minVI_clustering(u_chain_stack, "PSM.png", percorso=percorso_pdf, u_true=nothing, max_k=M, method="avg")
    u_est_stack = minVI_result.u_est
    if flag_plot
        push!(all_plots, minVI_result.path_psm)
    end

    # --- Separazione u_0 e u ---
    u_0_est = u_est_stack[1]
    u_est   = u_est_stack[2:end]

    K_est  = length(unique(u_est))

    println("K stimato (minVI): $K_est")

    # --- Cluster attivi nel caso Est PRIMA DEL MAPPING ---
    K_used_est = unique(u_est)
    K_est = length(K_used_est)
    K_active_est = zeros(Bool, M)
    for k in K_used_est
        K_active_est[k] = true
    end

    u_est_emit = NP_NH_HSMM_mcmc.emission_states(u_est, u_0_est)

# 1. MinVI - END

# OK
# 3. LABEL SWITCHING - START

    println("\n>>> Inizio label switching su $S campioni...")
    out_ls = NP_NH_HSMM_mcmc.apply_label_switching(out, u_est)
    println(">>> Label switching completato.")

# 3. LABEL SWITCHING - END

# OK
# 00. SAVE RETURNS - START

    base_percorso_out :: String = joinpath(dir, "NP_NH_HSMM_outs/")
    percorso_out = joinpath(base_percorso_out, folder_name)
    mkpath(percorso_out)

    nome_file = joinpath(percorso_out, "returns.jld2")

    out_time_s           = out.time_s
    out_alloc_K          = out.alloc_K
    out_memory_GiB       = out.memory_GiB
    out_r_Split          = out.r_Split
    out_r_Merge          = out.r_Merge
    out_r_u_MH           = out.r_u_MH
    out_r_ρ_MH           = out.r_ρ_MH
    out_r_φ0_MH          = out.r_φ0_MH
    out_r_missing_MH     = out.r_missing_MH
    out_r_missing_cov_MH = out.r_missing_cov_MH

    # Altrimenti non si hanno gli indici mancanti delle osservazioni:
    idx_miss_mcmc        = Distr_mcmc.idx_miss

    @save nome_file date_str seed_start T M K_start iter burnin thin l m S p λ_0_μ λ_0_η w0 w1 c0 link_z_to_x e_true idx_miss_mcmc ind_miss_x_true ind_miss_z_true out_time_s out_alloc_K out_memory_GiB out_r_Split out_r_Merge out_r_u_MH out_r_ρ_MH out_r_φ0_MH out_r_missing_MH out_r_missing_cov_MH Distr_true

    # out_ls compattato senza perdita (ricostruzione verificata identica, altrimenti salvato pieno come prima)
    salva_out_ls!(nome_file, out_ls; verifica = true, comprimi = false)

    println("Salvato in: ", nome_file)

# 00. SAVE RETURNS - END

# OK
# 000. INIZIALIZZAZIONE OGGETTI AGGREGATI - START

    # Oggetti per analisi aggregate:
    SCALARI     = Dict{String, Real}()
    CATENE      = Dict{String, Vector{Float64}}()
    Ess         = Dict{String, Float64}()
    RHAT        = Dict{String, Float64}()   # una sola catena: R-hat non calcolabile, resta NaN (serve perché la sezione 8 è la stessa di concat)

    # Inizializzazione:

    # SCALARI
    SCALARI["K_est"]        = NaN

    # SCALARI - PPC
    for key in ["sl_mean", "sl_sd", "sl_q50", "sl_q95", "sl_acf1", "ta_R", "ta_mean_dir"]
        SCALARI["PPC_pB_$(key)"] = NaN
        SCALARI["PPC_z_$(key)"]  = NaN
    end
    SCALARI["PPC_W1_sl"]  = NaN
    SCALARI["PPC_W1_nsd"] = NaN
    SCALARI["PPC_W1_ta"]  = NaN

    # CATENE, Ess - μ (attrattore BRW)
    for k in 1:K_est
        for j in 1:p
            key = "μ_$(k)_$(j)"
            CATENE[key]    = fill(NaN, S)
            Ess[key]       = NaN
        end
    end

    # CATENE, Ess - η (persistenza direzionale CRW)
    for k in 1:K_est
        for j in 1:p
            key = "η_$(k)_$(j)"
            CATENE[key]    = fill(NaN, S)
            Ess[key]       = NaN
        end
    end

    # CATENE, Ess - Σ (triangolo superiore)
    for k in 1:K_est
        for r in 1:p, c in 1:p
            c < r && continue
            key = "Σ_$(k)_$(r)$(c)"
            CATENE[key]    = fill(NaN, S)
            Ess[key]       = NaN
        end
    end

    # CATENE, Ess - ρ (peso BRW/CRW)
    for k in 1:K_est
        key = "ρ_$(k)"
        CATENE[key]    = fill(NaN, S)
        Ess[key]       = NaN
    end

    # CATENE, Ess - τ (forza di attrazione)
    for k in 1:K_est
        key = "τ_$(k)"
        CATENE[key]    = fill(NaN, S)
        Ess[key]       = NaN
    end

    # CATENE, Ess - β
    for k in 1:K_est
        for j in 1:l
            key = "β_$(k)_$(j)"
            CATENE[key]    = fill(NaN, S)
            Ess[key]       = NaN
        end
    end

    # CATENE, Ess - α
    for k in 1:K_est
        for h in 1:K_est
            h == k && continue
            for j in 1:m
                key = "α_$(k)_$(h)_$(j)"
                CATENE[key]    = fill(NaN, S)
                Ess[key]       = NaN
            end
        end
    end

    # CATENE, Ess - η in coordinate polari: |η| e arg(η)
    for k in 1:K_est, pfx in ("absη", "argη")
        key = "$(pfx)_$(k)"
        CATENE[key] = fill(NaN, S)
        Ess[key]    = NaN
        @isdefined(RHAT) && (RHAT[key] = NaN)
    end

    # CATENE, Ess - prodotti: τμ, (1-ρ)μ, (1-ρ)τ, (1-ρ)τμ, ρη
    for k in 1:K_est
        key = "1mρτ_$(k)"
        CATENE[key] = fill(NaN, S)
        Ess[key]    = NaN
        for j in 1:p
            for pfx in ["τμ", "1mρμ", "1mρτμ", "ρη"]
                key = "$(pfx)_$(k)_$(j)"
                CATENE[key] = fill(NaN, S)
                Ess[key]    = NaN
            end
        end
    end

    # Assegnazione entità inerenti all'efficienza computazionale ed algoritmica:
    SCALARI["time_s"]           = out.time_s
    SCALARI["alloc_K"]          = out.alloc_K
    SCALARI["memory_GiB"]       = out.memory_GiB
    SCALARI["r_Split"]          = out.r_Split
    SCALARI["r_Merge"]          = out.r_Merge
    SCALARI["r_u_MH"]           = out.r_u_MH
    SCALARI["r_ρ_MH"]           = out.r_ρ_MH
    SCALARI["r_φ0_MH"]          = out.r_φ0_MH
    SCALARI["r_missing_MH"]     = out.r_missing_MH
    SCALARI["r_missing_cov_MH"] = out.r_missing_cov_MH

    # Assegnazione sulla qualità della clusterizzazione:
    SCALARI["K_est"]    = K_est

# 000. INIZIALIZZAZIONE OGGETTI AGGREGATI - END

# OK
# 3. DATA PLOTS - START

    # Posizioni a posteriori (media sui campioni): coincidono con i dati osservati, tranne dove y è mancante
    y_est_mean :: Vector{Vector{Float64}} = [ [mean(out_ls.y[j, t, :]) for j in 1:p] for t in 1:T ]

    if flag_plot

        # Scatter delle posizioni (i mancanti sono imputati con la media a posteriori)
        push!(all_plots, NP_NH_HSMM_mcmc.scatter_y_2d(y_est_mean, percorso_pdf, "dati.png"; title_str = "Positions, missing values imputed ($(tag))"))
        push!(all_plots, NP_NH_HSMM_mcmc.scatter_y_2d(y_est_mean, percorso_pdf, "dati_minVI.png"; u = u_est_emit, title_str = "Positions by minVI regime ($(tag))"))

        # Curve di livello della densità
        push!(all_plots, NP_NH_HSMM_mcmc.contour_plot(y_est_mean, percorso_pdf, "contour_scatter.png"; title_str = "Density contours of the positions ($(tag))"))
        push!(all_plots, NP_NH_HSMM_mcmc.contour_plot(y_est_mean, percorso_pdf, "contour_minVI.png"; u = u_est_emit, title_str = "Density contours by minVI regime ($(tag))"))

    end

# 3. DATA PLOTS - END

# OK
# 4. ANIMAL MOVEMENT DIAGNOSTIC PLOTS - START

    # Posterior predictive check (sempre calcolato: alimenta SCALARI anche con flag_plot = false)
    ppc_result = NP_NH_HSMM_mcmc.chain_ppc(out_ls, Distr_true, percorso_pdf, "ppc"; title_str = "Posterior predictive check ($(tag))")

    for key in ["sl_mean", "sl_sd", "sl_q50", "sl_q95", "sl_acf1", "ta_R", "ta_mean_dir"]
        SCALARI["PPC_pB_$(key)"] = ppc_result.p_B[key]
        SCALARI["PPC_z_$(key)"]  = ppc_result.z_scores[key]
    end
    SCALARI["PPC_W1_sl"]  = ppc_result.W1_sl
    SCALARI["PPC_W1_nsd"] = ppc_result.W1_nsd
    SCALARI["PPC_W1_ta"]  = ppc_result.W1_ta

    if flag_plot

        # Step length, turning angle e bearing della traiettoria osservata e di quella media a posteriori
        # (Distr_true contiene qui i dati osservati, non una verità simulata)
        metrics_true = NP_NH_HSMM_mcmc.compute_movement_metrics(Distr_true.y, Distr_true.φ_prev[2])
        metrics_est  = NP_NH_HSMM_mcmc.compute_movement_metrics(y_est_mean, mean(out_ls.φ0))

        # Traiettorie
        push!(all_plots, NP_NH_HSMM_mcmc.trajectory_plot_STAP(Distr_true.y, percorso_pdf, "traiettoria_vera.png"; u = nothing, title_str = "Observed trajectory ($(tag))"))
        push!(all_plots, NP_NH_HSMM_mcmc.trajectory_plot_STAP(y_est_mean, percorso_pdf, "traiettoria_stimata.png"; u = u_est_emit, title_str = "Posterior mean trajectory coloured by minVI regime ($(tag))"))

        # Step length
        push!(all_plots, NP_NH_HSMM_mcmc.step_length_plot_STAP(metrics_true.step, percorso_pdf, "step_length_vero.png"; u = nothing, title_str = "Observed step length ($(tag))"))
        push!(all_plots, NP_NH_HSMM_mcmc.step_length_plot_STAP(metrics_est.step, percorso_pdf, "step_length_stimato.png"; u = u_est_emit, title_str = "Step length by minVI regime ($(tag))"))

        # Turning angle (definito da t = 2: si scarta il primo stato)
        push!(all_plots, NP_NH_HSMM_mcmc.turning_angle_plot_STAP(metrics_true.turn, percorso_pdf, "turning_angle_vero.png"; u = nothing, title_str = "Observed turning angle ($(tag))"))
        push!(all_plots, NP_NH_HSMM_mcmc.turning_angle_plot_STAP(metrics_est.turn, percorso_pdf, "turning_angle_stimato.png"; u = u_est_emit[2:end], title_str = "Turning angle by minVI regime ($(tag))"))

        # Net squared displacement
        push!(all_plots, NP_NH_HSMM_mcmc.net_squared_displacement_plot(Distr_true.y, percorso_pdf, "nsd_vero.png"; u = nothing, title_str = "Observed net squared displacement ($(tag))"))
        push!(all_plots, NP_NH_HSMM_mcmc.net_squared_displacement_plot(y_est_mean, percorso_pdf, "nsd_stimato.png"; u = u_est_emit, title_str = "Net squared displacement by minVI regime ($(tag))"))

        # Medie a posteriori dei parametri STAP (per le ellissi e per il piano (ρ, τ))
        μ_est_mean :: Vector{Vector{Float64}} = [ [mean(out_ls.μ[j, k, :]) for j in 1:p] for k in 1:M ]
        η_est_mean :: Vector{Vector{Float64}} = [ [mean(out_ls.η[j, k, :]) for j in 1:p] for k in 1:M ]
        Σ_est_mean :: Vector{Matrix{Float64}} = [ Matrix{Float64}([mean(out_ls.Σ[r, c, k, :]) for r in 1:p, c in 1:p]) for k in 1:M ]
        ρ_est_mean :: Vector{Float64}         = [ mean(out_ls.ρ[k, :]) for k in 1:M ]
        τ_est_mean :: Vector{Float64}         = [ mean(out_ls.τ[k, :]) for k in 1:M ]

        # Ellissi predittive (qui il label switching usa direttamente u_est: le etichette di out_ls sono quelle minVI)
        push!(all_plots, NP_NH_HSMM_mcmc.attractor_ellipse_plot_STAP(μ_est_mean, η_est_mean, Σ_est_mean, ρ_est_mean, τ_est_mean, K_active_est, percorso_pdf, "ellissi_stimate.png"; title_str = "Predictive displacements and 95% ellipses: posterior means ($(tag))"))

        # Classificazione BRW / CRW / BCRW nel piano (ρ, τ)
        ρ_est_vec  = [ρ_est_mean[k] for k in K_used_est]
        τ_est_vec  = [τ_est_mean[k] for k in K_used_est]
        labels_vec = [string(k) for k in K_used_est]

        push!(all_plots, NP_NH_HSMM_mcmc.rho_tau_behavior_plot(ρ_est_vec, τ_est_vec, labels_vec, percorso_pdf, "classificazione_rho_tau.png"; title_str = "Behavioural classification in the (rho, tau) plane ($(tag))"))

        # Grafici della PPC
        append!(all_plots, ppc_result.paths_png)

    end

# 4. ANIMAL MOVEMENT DIAGNOSTIC PLOTS - END

# OK
# 5. CLUSTER PLOTS - START

    if flag_plot

        # K = componenti attive, C = componenti occupate (N_k > 0): traccia e distribuzione a posteriori
        push!(all_plots, NP_NH_HSMM_mcmc.trace_plot(Int64.(out_ls.K_out), nothing, percorso_pdf, "K_out_trace.png"; title_str = "Number of active components K", ylab = "K", level = nothing))
        push!(all_plots, NP_NH_HSMM_mcmc.posterior_count_plot(Int64.(out_ls.K_out), percorso_pdf, "K_out_density.png"; xlab = "Number of active components K", title_str = "Posterior distribution of K"))

        push!(all_plots, NP_NH_HSMM_mcmc.trace_plot(Int64.(out_ls.C_out), nothing, percorso_pdf, "C_out_trace.png"; title_str = "Number of occupied components C", ylab = "C", level = nothing))
        push!(all_plots, NP_NH_HSMM_mcmc.posterior_count_plot(Int64.(out_ls.C_out), percorso_pdf, "C_out_density.png"; xlab = "Number of occupied components C", title_str = "Posterior distribution of C"))

        push!(all_plots, NP_NH_HSMM_mcmc.occupancy_boxplot(Int64.(out_ls.N_k_out), percorso_pdf, "occupancy_boxplot.png"; u_true = nothing))

    end

# 5. CLUSTER PLOTS - END

# OK
# 6. TRANSITIONS & ALLOCATIONS - START

    if flag_plot

        # Matrice dei conteggi di transizione (diagonale = permanenze, in grigio)
        push!(all_plots, NP_NH_HSMM_mcmc.count_transitions(u_est, M, percorso_pdf, "Transition_Matrix_Est.png"; title_str = "Transition counts: minVI regimes"))

        # Sequenza degli stati nel tempo
        push!(all_plots, NP_NH_HSMM_mcmc.trace_plot(Float64.(u_est), nothing, percorso_pdf, "u_est.png"; xlab = "Time t", ylab = "Regime", title_str = "minVI regime sequence", level = nothing))

        # Heatmap delle occupazioni N_k lungo la catena (dopo il label switching)
        push!(all_plots, NP_NH_HSMM_mcmc.plot_N_k_chain_heatmap(out_ls.N_k_out, percorso_pdf, "heatmap_chain_N_k_postls.png"; title_str = "Occupancy of each component along the chain (after label switching)"))

        # Heatmap delle allocazioni u lungo la catena: prima del label switching, poi ordine naturale e istanti ordinati per stato minVI
        cluster_order_est = sortperm(u_est, alg = MergeSort)
        push!(all_plots, NP_NH_HSMM_mcmc.plot_u_chain_heatmap(out.u, percorso_pdf, "heatmap_chain_u_nat_prels.png"; title_str = "Allocation of each time step along the chain (before label switching)"))
        push!(all_plots, NP_NH_HSMM_mcmc.plot_u_chain_heatmap(out_ls.u, percorso_pdf, "heatmap_chain_u_nat_postls.png"; title_str = "Allocation of each time step along the chain (after label switching)"))
        push!(all_plots, NP_NH_HSMM_mcmc.plot_u_chain_heatmap(out_ls.u, percorso_pdf, "heatmap_chain_u_est_postls.png"; title_str = "Allocation along the chain, time steps sorted by minVI regime", order_idx = cluster_order_est, ylab = "Time index (sorted by minVI regime)"))

    end

    # GINI - START
        # Indice di Gini di ogni istante sulla catena post label switching: 0 = allocazione certa, valori alti = incertezza
        gini_u = zeros(Float64, T)
        for t in 1:T
            freq      = NP_NH_HSMM_mcmc.countmap(out_ls.u[t, :])   # valore => numero di campioni
            vett      = collect(values(freq))
            gini_u[t] = 1 - sum((vett ./ S) .^ 2)
        end

        if flag_plot
            # Scatter delle posizioni evidenziando gli istanti con Gini sopra soglie crescenti
            append!(all_plots, NP_NH_HSMM_mcmc.scatter_gini_threshold(Distr_true.y, gini_u, percorso_pdf, "gini_scatter"; n_subdiv = 10))
        end
    # GINI - END

# 6. TRANSITIONS & ALLOCATIONS - END

# OK
# 7. DWELL TIME - START

    if flag_plot
        push!(all_plots, NP_NH_HSMM_mcmc.plot_dwell_times(u_est, percorso_pdf, "dwell_est.png"; title_str = "Sojourn-time distribution: minVI regimes ($(tag))"))
    end

# 7. DWELL TIME - END

# OK
# 8. COMPONENTS - START

    # Per ogni parametro: catena post label switching ed ESS; con flag_plot anche trace, densità e ACF tramite
    # param_diag_plots (file trace_<stem>.png, density_<stem>.png, acf_<stem>.png). Nessun valore vero sui dati reali.
    # Le etichette k sono quelle minVI (il label switching usa direttamente u_est).

    # μ (attrattore BRW) ed η (persistenza direzionale CRW)
    for (pfx, arr, stem) in (("μ", out_ls.μ, "mu"), ("η", out_ls.η, "eta")), k in K_used_est, j in 1:p
        chain   = arr[j, k, :]
        key     = "$(pfx)_$(k)_$(j)"
        ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

        CATENE[key] = chain
        Ess[key]    = ess_val

        if flag_plot
            append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, nothing, percorso_pdf, "$(stem)_$(k)_$(j)", "$(stem)[$(j)], regime $(k)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
        end
    end

    # η in coordinate polari: modulo |η| e direzione arg(η) nel riferimento dell'animale (0 = avanti, pi/2 = sinistra).
    # arg(η) è srotolato attorno alla media circolare della catena, così media, IC e ESS lineari hanno senso.
    for k in K_used_est

        pol = NP_NH_HSMM_mcmc.eta_polar(out_ls.η[1, k, :], out_ls.η[2, k, :])

        for (pfx, chain, stem, lab) in (("absη", pol.r, "abseta", "|eta|"), ("argη", pol.theta, "argeta", "arg(eta) [rad]"))
            key     = "$(pfx)_$(k)"
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key] = chain
            Ess[key]    = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, nothing, percorso_pdf, "$(stem)_$(k)", "$(lab), regime $(k)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
            end
        end

        if flag_plot
            # Direzione della deriva (rose diagram, solo campioni con ρ > 0)
            push!(all_plots, NP_NH_HSMM_mcmc.eta_rose_plot(out_ls.η[:, k, :], out_ls.ρ[k, :], k, percorso_pdf, "eta_rose_$(k).png"))

            # Se ρ salta tra i modi: densità di ogni parametro di emissione separatamente per BRW / BCRW / CRW
            append!(all_plots, NP_NH_HSMM_mcmc.emission_by_rho_plots(out_ls, k, percorso_pdf))
        end
    end

    # Σ (solo triangolo superiore)
    for k in K_used_est
        for r in 1:p, c in 1:p
            c < r && continue
            chain   = out_ls.Σ[r, c, k, :]
            key     = "Σ_$(k)_$(r)$(c)"
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key] = chain
            Ess[key]    = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, nothing, percorso_pdf, "Sigma_$(k)_$(r)$(c)", "Sigma[$(r),$(c)], regime $(k)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
            end
        end
    end

    # ρ (peso BRW/CRW) e τ (forza di attrazione)
    for (pfx, arr, stem) in (("ρ", out_ls.ρ, "rho"), ("τ", out_ls.τ, "tau")), k in K_used_est
        chain   = arr[k, :]
        key     = "$(pfx)_$(k)"
        ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

        CATENE[key] = chain
        Ess[key]    = ess_val

        if flag_plot
            append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, nothing, percorso_pdf, "$(stem)_$(k)", "$(stem), regime $(k)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
        end
    end

    # Quantità prodotto, identificate anche quando ρ è al bordo: (1-ρ)τ, τμ, (1-ρ)μ, (1-ρ)τμ, ρη
    for k in K_used_est

        chain_ρ   = out_ls.ρ[k, :]
        chain_τ   = out_ls.τ[k, :]
        chain_1mρ = 1 .- chain_ρ

        # (chiave, catena, radice dei file, etichetta del grafico)
        prod_list = Tuple{String, Vector{Float64}, String, String}[]
        push!(prod_list, ("1mρτ_$(k)", chain_1mρ .* chain_τ, "1mrhotau_$(k)", "(1-rho) tau, regime $(k)"))
        for j in 1:p
            chain_μj = out_ls.μ[j, k, :]
            chain_ηj = out_ls.η[j, k, :]
            push!(prod_list, ("τμ_$(k)_$(j)",    chain_τ .* chain_μj,              "taumu_$(k)_$(j)",      "tau mu[$(j)], regime $(k)"))
            push!(prod_list, ("1mρμ_$(k)_$(j)",  chain_1mρ .* chain_μj,            "1mrhomu_$(k)_$(j)",    "(1-rho) mu[$(j)], regime $(k)"))
            push!(prod_list, ("1mρτμ_$(k)_$(j)", chain_1mρ .* chain_τ .* chain_μj, "1mrhotaumu_$(k)_$(j)", "(1-rho) tau mu[$(j)], regime $(k)"))
            push!(prod_list, ("ρη_$(k)_$(j)",    chain_ρ .* chain_ηj,              "rhoeta_$(k)_$(j)",     "rho eta[$(j)], regime $(k)"))
        end

        for (key, chain, stem, lab) in prod_list
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key] = chain
            Ess[key]    = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, nothing, percorso_pdf, stem, lab; ess = ess_val, rhat = get(RHAT, key, NaN)))
            end
        end
    end

    # β (coefficienti della durata): j = 1 intercetta, j = 2 dwell time, j >= 3 covariate esogene
    for k in K_used_est
        for j in 1:l
            chain   = out_ls.β[j, k, :]
            key     = "β_$(k)_$(j)"
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key] = chain
            Ess[key]    = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, nothing, percorso_pdf, "beta_$(k)_$(j)", "beta[$(j)] ($(cov_names_β[j])), regime $(k)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
            end
        end
    end

    # α (coefficienti delle transizioni k -> h). α è identificato solo a meno di una traslazione comune tra le destinazioni
    # (softmax): si leggono i contrasti α[h] - α[ref], con ref data da _alpha_ref sugli stati minVI attivi.
    # Per h = ref il contrasto è identicamente nullo: non è un parametro e si salta (la chiave resta NaN).
    K_used_sorted = sort(K_used_est)

    for k in K_used_est

        ref = NP_NH_HSMM_mcmc._alpha_ref(k, K_used_sorted)
        ref === nothing && continue

        for h in K_used_est
            (h == k || h == ref) && continue

            for j in 1:m
                chain   = out_ls.α[j, h, k, :] .- out_ls.α[j, ref, k, :]
                key     = "α_$(k)_$(h)_$(j)"
                ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

                CATENE[key] = chain
                Ess[key]    = ess_val

                if flag_plot
                    append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, nothing, percorso_pdf, "alpha_$(k)_$(h)_$(j)", "alpha[$(j)] ($(cov_names_α[j])): $(k) to $(h) minus $(ref)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
                end
            end
        end
    end

    # COMPONENT HORSESHOE - START
        # τ² dell'horseshoe per ciascun effetto: nessun IC
        E :: Int64 = Cluster_true.E

        if flag_plot
            for e in 1:E
                chain = out_ls.τ_quadro_out[e, :]
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, nothing, percorso_pdf, "tau_quadro_e$(e)", "Horseshoe tau^2, effect $(e)"; ess = NP_NH_HSMM_mcmc.ess_iact(chain), level = nothing))
            end
        end
    # COMPONENT HORSESHOE - END

# 8. COMPONENTS - END

# OK
# 9. SAVE PDF - START

    # PDF riassuntivo con tutti i PNG in griglia; i PDF singoli (gen_pdf = true) restano nella cartella anche se i PNG vengono cancellati
    if flag_plot
        NP_NH_HSMM_mcmc.save_plots_to_pdf(
            all_plots, pdf_name, percorso_pdf,
            plots_per_row = plots_per_row,
            plots_per_col = plots_per_col,
            plot_width    = plot_width,
            plot_height   = plot_height)

        if flag_delete_pngs
            for f in all_plots
                isfile(f) && rm(f, force=true)
            end
            println("PNG eliminati.")
        end
    end

# 9. SAVE PDF - END

# ============================================================
# 10. RIEPILOGO RISULTATI AGGREGATI
# ============================================================

    # SCALARI :: Dict{String, Real}
    #   "time_s"             :: Float64  - tempo di esecuzione MCMC (secondi)
    #   "alloc_K"            :: Float64  - numero di allocazioni MCMC
    #   "memory_GiB"         :: Float64  - memoria usata dal loop MCMC (GiB)
    #   "r_Split"            :: Float64  - tasso accettazione Split (%)
    #   "r_Merge"            :: Float64  - tasso accettazione Merge (%)
    #   "r_u_MH"             :: Float64  - tasso accettazione MH su u (%)
    #   "r_rho_MH"           :: Float64  - tasso accettazione MH su rho (%)
    #   "r_phi0_MH"          :: Float64  - tasso accettazione MH su phi_prev[2] (%)
    #   "r_missing_MH"       :: Float64  - tasso accettazione MH sulle osservazioni y mancanti (%)
    #   "r_missing_cov_MH"   :: Float64  - tasso accettazione MH sulle covariate x/z mancanti (%)
    #   "K_est"              :: Int64    - numero cluster stimati da minVI
    #   "PPC_pB_sl_mean"     :: Float64  - posterior predictive p-value per la media delle step lengths
    #   "PPC_pB_sl_sd"       :: Float64  - posterior predictive p-value per la SD delle step lengths
    #   "PPC_pB_sl_q50"      :: Float64  - posterior predictive p-value per la mediana delle step lengths
    #   "PPC_pB_sl_q95"      :: Float64  - posterior predictive p-value per il quantile 95% delle step lengths
    #   "PPC_pB_sl_acf1"     :: Float64  - posterior predictive p-value per ACF(1) delle step lengths
    #   "PPC_pB_ta_R"        :: Float64  - posterior predictive p-value per la concentrazione circolare dei turning angles
    #   "PPC_pB_ta_mean_dir" :: Float64  - posterior predictive p-value per la direzione media dei turning angles
    #   "PPC_z_sl_mean"      :: Float64  - standardized discrepancy per la media delle step lengths
    #   "PPC_z_sl_sd"        :: Float64  - standardized discrepancy per la SD delle step lengths
    #   "PPC_z_sl_q50"       :: Float64  - standardized discrepancy per la mediana delle step lengths
    #   "PPC_z_sl_q95"       :: Float64  - standardized discrepancy per il quantile 95% delle step lengths
    #   "PPC_z_sl_acf1"      :: Float64  - standardized discrepancy per ACF(1) delle step lengths
    #   "PPC_z_ta_R"         :: Float64  - standardized discrepancy per la concentrazione circolare dei turning angles
    #   "PPC_z_ta_mean_dir"  :: Float64  - standardized discrepancy per la direzione media dei turning angles
    #   "PPC_W1_sl"          :: Float64  - Wasserstein W1 tra distribuzione SL osservata e replicata
    #   "PPC_W1_nsd"         :: Float64  - Wasserstein W1 tra distribuzione NSD osservata e replicata
    #   "PPC_W1_ta"          :: Float64  - Wasserstein W1 circolare tra distribuzione TA osservata e replicata

    # CATENE :: Dict{String, Vector{Float64}}   - catena MCMC post label-switching (lunghezza S)
    #   "μ_$(k)_$(j)"        :: Vector{Float64}  - k=cluster stimato, j=1:p
    #   "η_$(k)_$(j)"        :: Vector{Float64}  - k=cluster stimato, j=1:p
    #   "Σ_$(k)_$(r)$(c)"    :: Vector{Float64}  - k=cluster stimato, (r,c) triangolo superiore, r,c=1:p
    #   "ρ_$(k)"             :: Vector{Float64}  - k=cluster stimato
    #   "τ_$(k)"             :: Vector{Float64}  - k=cluster stimato
    #   "β_$(k)_$(j)"        :: Vector{Float64}  - k=cluster stimato, j=1:l
    #   "α_$(k)_$(h)_$(j)"   :: Vector{Float64}  - k=stato partenza stimato, h=stato arrivo stimato (h≠k), j=1:m
    #   "τμ_$(k)_$(j)"       :: Vector{Float64}  - τ·μ[j], k=cluster stimato, j=1:p
    #   "1mρμ_$(k)_$(j)"     :: Vector{Float64}  - (1-ρ)·μ[j], k=cluster stimato, j=1:p
    #   "1mρτ_$(k)"          :: Vector{Float64}  - (1-ρ)·τ, k=cluster stimato
    #   "1mρτμ_$(k)_$(j)"    :: Vector{Float64}  - (1-ρ)·τ·μ[j], k=cluster stimato, j=1:p
    #   "ρη_$(k)_$(j)"       :: Vector{Float64}  - ρ·η[j], k=cluster stimato, j=1:p

    # Ess :: Dict{String, Float64}              - Effective Sample Size via IACT
    #   "μ_$(k)_$(j)"        :: Float64
    #   "η_$(k)_$(j)"        :: Float64
    #   "Σ_$(k)_$(r)$(c)"    :: Float64
    #   "ρ_$(k)"             :: Float64
    #   "τ_$(k)"             :: Float64
    #   "β_$(k)_$(j)"        :: Float64
    #   "α_$(k)_$(h)_$(j)"   :: Float64
    #   "τμ_$(k)_$(j)"       :: Float64
    #   "1mρμ_$(k)_$(j)"     :: Float64
    #   "1mρτ_$(k)"          :: Float64
    #   "1mρτμ_$(k)_$(j)"    :: Float64
    #   "ρη_$(k)_$(j)"       :: Float64
# ============================================================

# OK
# 0000. SAVE AGGREGATES - START

    nome_file = joinpath(percorso_out, "returns_agg.jld2")
    
    @save nome_file SCALARI CATENE Ess

    println("Salvato in: ", nome_file)

# 0000. SAVE AGGREGATES - END