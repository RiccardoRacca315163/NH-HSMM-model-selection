# ============================================================
# NP_NH_HSMM_mainGen_AM.jl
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
seed_xz    :: Int64 = 42                    # fisso per TUTTI gli scenari: x e z identiche
seed_dati  :: Int64 = 1                     # seed per y: variabile tra repliche dello stesso scenario
seed_u     :: Int64 = 99 + seed_dati        # fisso per SCENARIO: u determinata da (x,z,β,α) in modo riproducibile

# ============================================================
# 2. DIMENSIONI
# ============================================================
T   :: Int64 = 2000     # numero osservazioni
K   :: Int64 = 4        # numero di cluster veri
M   :: Int64 = 12       # numero di componenti totali possibili
p   :: Int64 = 2        # dimensione dell'emissione (il modello STAP è definito solo nel piano)
l   :: Int64 = 3        # dim. covariate x per β (intercetta, dwell-time, covariata esogena)
m   :: Int64 = 2        # dim. covariate z per α (intercetta, covariata esogena)
L_α :: Int64 = m * M    # # dim. di α[k]: m coefficienti per ognuno dei M regimi

# Varianza prior gaussiane per μ, η
λ_0_μ :: Float64 = 100.0
λ_0_η :: Float64 = 100.0

# Pesi della prior mista di ρ
w0 :: Float64 = 1/3
w1 :: Float64 = 1/3
c0 :: Float64 = 0.025

# Frazioni di osservazioni artificialmente mancanti nei dati sintetici:
frac_missing_personal_obs :: Float64 = 0.0
frac_missing_personal_cov :: Float64 = 0.0
frac_missing_joint        :: Float64 = 0.0

# Legame strutturale tra le colonne di z e di x
link_z_to_x :: Vector{Int64} = [0, 3]

# Parametri di lancio:
difficolta_dwell :: Bool = false
flag_hsmm        :: Bool = true
flag_cov         :: Bool = true

step :: Float64 = 1.00

# ============================================================
# 3. GENERAZIONE DATI SINTETICI
# ============================================================
Distr_true, Cluster_true, mappa, mappa_inv, idx_miss_true, ind_miss_x_true, ind_miss_z_true, e_true = NP_NH_HSMM_mcmc.Gen_Data_Test_STAP(T, M; step = step, flag_hsmm = flag_hsmm, flag_cov = flag_cov, difficolta_dwell = difficolta_dwell, λ_0_μ = λ_0_μ, λ_0_η = λ_0_η, frac_missing_personal_obs = frac_missing_personal_obs, frac_missing_personal_cov = frac_missing_personal_cov, frac_missing_joint = frac_missing_joint, link_z_to_x = link_z_to_x, c0 = c0, seed_xz = seed_xz, seed_u = seed_u, seed_y = seed_dati)

println("N_k (verità): ", Cluster_true.N_k)
n_trans_true = NP_NH_HSMM_mcmc._count_ntrans(Cluster_true.u, M; u_0 = Cluster_true.u_0)
println("Matrice transizioni (verità) [orig x dest]:")
for orig in 1:K
    println(rpad("[$orig]", 6), join(lpad.(n_trans_true[orig, 1:4], 5), ""))
end
println("Osservazioni mancanti (verità): ", count(idx_miss_true), " / ", T)
println("Componenti mancanti di x (verità): ", length(ind_miss_x_true), "   Componenti mancanti SOLO di z (verità): ", length(ind_miss_z_true))

# ============================================================
# 4. PUNTO DI PARTENZA DELL'MCMC
# ============================================================
seed_start :: Int64 = 42
NP_NH_HSMM_mcmc.Random.seed!(seed_start)

K_start :: Int64 = rand(2:M)

Distr_mcmc, Cluster_mcmc = NP_NH_HSMM_mcmc.Gen_Starting_Data_STAP(T, p, M, K_start, l, m, e_true, Cluster_true.x, Cluster_true.z, idx_miss_true, Distr_true.D_lower, Distr_true.D_upper; λ_0_μ = λ_0_μ, λ_0_η = λ_0_η, w0 = w0, w1 = w1, c0 = c0, link_z_to_x = link_z_to_x, ind_miss_x = ind_miss_x_true, ind_miss_z = ind_miss_z_true)

# ============================================================
# 5. BLOCCO ALLINEAMENTO E SETTAGGIO VALORI VERI PER DEBUGGING
# ============================================================

# Allineamento standard delle osservazioni 
last_obs_seen = Distr_true.y[1]
for t in 1:T
    if !Distr_mcmc.idx_miss[t]
        Distr_mcmc.y[t] .= Distr_true.y[t]
        global last_obs_seen = Distr_mcmc.y[t]
    else
        Distr_mcmc.y[t] .= last_obs_seen
    end
end

for t in 3:T
    Distr_mcmc.φ_prev[t] = NP_NH_HSMM_mcmc.bearing_angle(Distr_mcmc.y[t-1], Distr_mcmc.y[t-2])
end

# OK
# FIXING
    
    fix_φ0          :: Bool = false    # Blocca l'angolo pre-campionario φ_prev[2]
    fix_y_missing   :: Bool = false    # Blocca le osservazioni y mancanti
    fix_x_z_missing :: Bool = false    # Blocca le covariate x, z mancanti
    fix_u_states    :: Bool = false    # Blocca gli stati latenti u e u_0
    fix_β_coef      :: Bool = false    # Blocca i coefficienti hazard β
    fix_α_coef      :: Bool = false    # Blocca i coefficienti di transizione α
    fix_Σ           :: Bool = false    # Blocca i parametri dell'emissione Σ
    fix_μ           :: Bool = false    # Blocca i parametri dell'emissione μ
    fix_η           :: Bool = false    # Blocca i parametri dell'emissione η
    fix_τ           :: Bool = false    # Blocca i parametri τ
    fix_ρ           :: Bool = false    # Blocca ρ e la variabile latente ψ

    # OK
    if fix_φ0
        @info "DEBUG: Forzatura dell'intero vettore φ_prev al valore vero."
        Distr_mcmc.φ_prev[2] = Distr_true.φ_prev[2]
        for t in 3:T
            Distr_mcmc.φ_prev[t] = Distr_true.φ_prev[t]
        end
    end

    # OK
    if fix_y_missing
        @info "DEBUG: Forzatura delle osservazioni y mancanti al valore vero."
        for t in Distr_mcmc.ind_miss
            Distr_mcmc.y[t] .= Distr_true.y[t]
        end
        # Ricalcolo φ_prev per i tempi influenzati dalle y mancanti
        for t in 3:T
            Distr_mcmc.φ_prev[t] = NP_NH_HSMM_mcmc.bearing_angle(Distr_mcmc.y[t-1], Distr_mcmc.y[t-2])
        end
    end

    # OK
    if fix_x_z_missing
        @info "DEBUG: Forzatura delle componenti mancanti di x e z al valore vero."
        for (t, j) in Cluster_mcmc.ind_miss_x
            Cluster_mcmc.x[t][j] = Cluster_true.x[t][j]
        end
        for (t, i) in Cluster_mcmc.ind_miss_z
            Cluster_mcmc.z[t][i] = Cluster_true.z[t][i]
        end
        # Aggiornamento dei ranghi
        for (idx, (t, j)) in enumerate(Cluster_mcmc.ind_miss_x)
            Cluster_mcmc.rank_x[idx] = searchsortedfirst(Cluster_mcmc.support_x[j], Cluster_mcmc.x[t][j])
        end
        for (idx, (t, i)) in enumerate(Cluster_mcmc.ind_miss_z)
            Cluster_mcmc.rank_z[idx] = searchsortedfirst(Cluster_mcmc.support_z[i], Cluster_mcmc.z[t][i])
        end
        # Allineamento x_prop e z
        for t in 1:T
            Cluster_mcmc.x_prop[t] .= Cluster_mcmc.x[t]
        end
    end

    # OK
    if fix_u_states
        @info "DEBUG: Forzatura degli stati latenti u, u_0 e relative strutture."
        
        # Sequenza e stato iniziale
        Cluster_mcmc.u    .= Cluster_true.u
        Cluster_mcmc.u_0   = Cluster_true.u_0
        Cluster_mcmc.u_prop .= Cluster_true.u

        # Strutture delle sequenze
        Cluster_mcmc.n_seq_tot  = Cluster_true.n_seq_tot
        Cluster_mcmc.seq_start .= Cluster_true.seq_start
        Cluster_mcmc.seq_end   .= Cluster_true.seq_end
        Cluster_mcmc.seq_state .= Cluster_true.seq_state

        # Cluster attivi
        Cluster_mcmc.K          = Cluster_true.K
        Cluster_mcmc.idx_K     .= Cluster_true.idx_K
        Cluster_mcmc.idx_K_prop .= Cluster_true.idx_K
        Cluster_mcmc.N_k       .= Cluster_true.N_k

        # Covariate (incluso dwell-time) allineate alla sequenza vera
        for t in 1:T
            Cluster_mcmc.x[t]      .= Cluster_true.x[t]
            Cluster_mcmc.z[t]      .= Cluster_true.z[t]
            Cluster_mcmc.x_prop[t] .= Cluster_true.x[t]
        end
    end

    # OK
    if fix_β_coef
        @info "DEBUG: Forzatura dei coefficienti β ai valori veri."
        for k in 1:Cluster_mcmc.M
            Cluster_mcmc.β[k] .= Cluster_true.β[k]
        end
    end

    # OK
    if fix_α_coef
        @info "DEBUG: Forzatura dei coefficienti α ai valori veri."
        for k in 1:Cluster_mcmc.M
            Cluster_mcmc.α[k] .= Cluster_true.α[k]
        end
    end

    # OK
    if fix_Σ
        @info "DEBUG: Forzatura di Σ al valore vero (con aggiornamento Cholesky cache)."
        for k in 1:M
            Distr_mcmc.Σ[k]        .= Distr_true.Σ[k]
            Distr_mcmc.chol_Σ[k]    = NP_NH_HSMM_mcmc.cholesky(NP_NH_HSMM_mcmc.Symmetric(Distr_mcmc.Σ[k]))
            Distr_mcmc.logdet_Σ[k]  = NP_NH_HSMM_mcmc.logdet(Distr_mcmc.chol_Σ[k])
        end
    end

    # OK
    if fix_μ
        @info "DEBUG: Forzatura di μ al valore vero."
        for k in 1:M
            Distr_mcmc.μ[k] .= Distr_true.μ[k]
        end
    end

    # OK
    if fix_η
        @info "DEBUG: Forzatura di η al valore vero."
        for k in 1:M
            Distr_mcmc.η[k] .= Distr_true.η[k]
        end
    end

    # OK
    if fix_τ
        @info "DEBUG: Forzatura di τ al valore vero."
        for k in 1:M
            Distr_mcmc.τ[k] = Distr_true.τ[k]
        end
    end

    # OK
    if fix_ρ
        @info "DEBUG: Forzatura di ρ al valore vero."
        for k in 1:M
            Distr_mcmc.ρ[k] = Distr_true.ρ[k]
        end
    end

# FIXING

# ============================================================
# 6. COSTRUZIONE OGGETTI AlgESS E HorseshoePrior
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
    Matrix_α[m*(j_dest-1)+1, m*(j_dest-1)+1] = prior_su_α_1^2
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
# 7. PARAMETRI MCMC E LANCIO
# ============================================================
iter   :: Int64 = 200_000
burnin :: Int64 = 150_000
thin   :: Int64 = 50
mcmc_par = (iter = iter, burnin = burnin, thin = thin)

# ---- DIAGNOSTICA ALLOCAZIONI PER SAMPLER ----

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
NP_NH_HSMM_mcmc.Metropolis_ρ_mixture_STAP!(Distr_mcmc, Cluster_mcmc)
NP_NH_HSMM_mcmc.Metropolis_φ0_STAP!(Distr_mcmc, Cluster_mcmc)
NP_NH_HSMM_mcmc.Metropolis_missing_obs!(Distr_mcmc, Cluster_mcmc)
NP_NH_HSMM_mcmc.Metropolis_missing_covariates!(Cluster_mcmc)
NP_NH_HSMM_mcmc.AlgESS_α!(Cluster_mcmc, Alg_α, HS)
NP_NH_HSMM_mcmc.Gibbs_Sampler_PG_α!(Cluster_mcmc, PG_α, HS)
NP_NH_HSMM_mcmc.Gibbs_Sampler_livello_intercette_α!(Cluster_mcmc, PG_α)
NP_NH_HSMM_mcmc.AlgESS_β!(Cluster_mcmc, Alg_β, HS)
NP_NH_HSMM_mcmc.Gibbs_Sampler_Horseshoe!(Cluster_mcmc, HS)
NP_NH_HSMM_mcmc.Metropolis_d1!(Cluster_mcmc)
NP_NH_HSMM_mcmc.Gibbs_Sampler_u!(Cluster_mcmc, Distr_mcmc)
NP_NH_HSMM_mcmc.Metropolis_u!(Cluster_mcmc, Distr_mcmc, u_acc, u_att)
NP_NH_HSMM_mcmc.Birth_Death_empty!(Cluster_mcmc, BD, b_att, b_acc, d_att, d_acc)
NP_NH_HSMM_mcmc.Split_and_Merge_JN!(Cluster_mcmc, Distr_mcmc, SMJN, BD, HS, s_att, s_acc, s_imp, m_att, m_acc, m_imp; forza = :split, solo_proposta = true)
NP_NH_HSMM_mcmc.Split_and_Merge_JN!(Cluster_mcmc, Distr_mcmc, SMJN, BD, HS, s_att, s_acc, s_imp, m_att, m_acc, m_imp; forza = :merge, solo_proposta = true)

println("\n===== ALLOCAZIONI PER SINGOLA CHIAMATA =====")
println("Gibbs_Σ : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_Σ_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Gibbs_μ : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_μ_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Gibbs_η : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_η_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Gibbs_τ : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_τ_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Metropolis_ρ : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_ρ_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Metropolis_ρ_mixtures : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_ρ_mixture_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Metropolis_φ0 : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_φ0_STAP!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Metropolis_missing obs : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_missing_obs!(Distr_mcmc, Cluster_mcmc)), " bytes")
println("Metropolis_missing cov : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_missing_covariates!(Cluster_mcmc)), " bytes")
println("ESS_α   : ", (@allocated NP_NH_HSMM_mcmc.AlgESS_α!(Cluster_mcmc, Alg_α, HS)), " bytes")
println("PG_α   : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_PG_α!(Cluster_mcmc, PG_α, HS)), " bytes")
println("Livello intercette α : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_livello_intercette_α!(Cluster_mcmc, PG_α)), " bytes")
println("ESS_β   : ", (@allocated NP_NH_HSMM_mcmc.AlgESS_β!(Cluster_mcmc, Alg_β, HS)), " bytes")
println("Gibbs_Sampler_Horseshoe : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_Horseshoe!(Cluster_mcmc, HS)), " bytes")
println("Metropolis_d1 : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_d1!(Cluster_mcmc)), " bytes")
println("Gibbs_u : ", (@allocated NP_NH_HSMM_mcmc.Gibbs_Sampler_u!(Cluster_mcmc, Distr_mcmc)), " bytes")
println("Metropolis_u : ", (@allocated NP_NH_HSMM_mcmc.Metropolis_u!(Cluster_mcmc, Distr_mcmc, u_acc, u_att)), " bytes")
println("Birth_and_Death :", (@allocated NP_NH_HSMM_mcmc.Birth_Death_empty!(Cluster_mcmc, BD, b_att, b_acc, d_att, d_acc)), " bytes")
println("Split_and_Merge_JN (split) : ", (@allocated NP_NH_HSMM_mcmc.Split_and_Merge_JN!(Cluster_mcmc, Distr_mcmc, SMJN, BD, HS, s_att, s_acc, s_imp, m_att, m_acc, m_imp; forza = :split, solo_proposta = true)), " bytes")
println("Split_and_Merge_JN (merge) : ", (@allocated NP_NH_HSMM_mcmc.Split_and_Merge_JN!(Cluster_mcmc, Distr_mcmc, SMJN, BD, HS, s_att, s_acc, s_imp, m_att, m_acc, m_imp; forza = :merge, solo_proposta = true)), " bytes")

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
    folder_name                 = "s$(seed_dati)_$(seed_start)_Ks$(K_start)_T$(T)_M$(M)_K$(K)_it$(Int(iter/1000))k_$(Int(difficolta_dwell))$(Int(flag_hsmm))$(Int(flag_cov))_$(date_str)"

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
        # Hellinger, log-verosimiglianza e PPC producono comunque i loro PNG: li si manda in una cartella temporanea
        percorso_pdf = mktempdir()
    end

    # Quantità vere
    u_true = Cluster_true.u

# 0. PARAMETRI - END

# OK
# 1. MinVI - START

    # --- Stack u_0 come riga extra in cima a u per garantire coerenza del mapping ---
    u_true_stack = vcat([Cluster_true.u_0], u_true)          # (T+1)-vettore
    u_chain_stack = vcat(out.u_0', out.u)                    # (T+1) × S matrice

    # --- minVI sulla catena aumentata ---
    minVI_result = NP_NH_HSMM_mcmc.minVI_clustering(u_chain_stack, "PSM.png", percorso=percorso_pdf, u_true=u_true_stack, max_k=M, method="avg")
    u_est_stack = minVI_result.u_est
    ari_est     = minVI_result.ari
    if flag_plot
        push!(all_plots, minVI_result.path_psm)
    end

    # --- Separazione u_0 e u ---
    u_0_est = u_est_stack[1]
    u_est   = u_est_stack[2:end]

    K_est  = length(unique(u_est))
    K_true = length(unique(u_true))

    println("K stimato (minVI): $K_est   |   K vero: $K_true")

    # --- Matching u_est -> u_true ---
    match_result                = NP_NH_HSMM_mcmc.cluster_mapping_hungarian(u_est, u_true)
    mapping                     = match_result.mapping
    u_est_sort, full_mapping    = NP_NH_HSMM_mcmc.apply_mapping(u_est, mapping, match_result.unmatched_est, K_true)

    # --- Mapping coerente su u_0_est ---
    u_0_est = full_mapping[u_0_est]

    if K_est > K_true
        println("Stati stimati unmatched: $(match_result.unmatched_est)")
        for k in match_result.unmatched_est
            println("  $k --> $(full_mapping[k])")
        end
        for (k_est, k_tr) in sort(collect(full_mapping))
            println("  k_stim = $k_est  ->  k_vero = $k_tr")
        end
    elseif K_est < K_true
        println("Stati veri scoperti: $(match_result.unmatched_true)")
        for (k_est, k_tr) in sort(collect(full_mapping))
            println("  k_stim = $k_est  ->  k_vero = $k_tr")
        end
    else
        println("\n===== Matching perfetto - full_mapping : stimato -> vero =====")
        for (k_est, k_tr) in sort(collect(full_mapping))
            println("  k_stim = $k_est  ->  k_vero = $k_tr")
        end
    end

    # --- Cluster attivi nel caso True ---
    K_used_true = unique(u_true)
    K_true      = length(K_used_true)
    K_active_true = zeros(Bool, M)
    for k in K_used_true
        K_active_true[k] = true
    end

    # --- Cluster attivi nel caso Est PRIMA DEL MAPPING ---
    K_used_est = unique(u_est)
    K_est = length(K_used_est)
    K_active_est = zeros(Bool, M)
    for k in K_used_est
        K_active_est[k] = true
    end

    u_true_emit     = NP_NH_HSMM_mcmc.emission_states(u_true, Cluster_true.u_0)
    u_est_sort_emit = NP_NH_HSMM_mcmc.emission_states(u_est_sort, u_0_est)

    # --- Co-Clustering Error ---
    # C_true[i,j] = 1 se u_true[i] == u_true[j], 0 altrimenti
    C_true  = Float64.(u_true .== u_true')
    psm     = minVI_result.psm

    diff_sq  = (psm[2:end, 2:end] .- C_true).^2

    # Somma sul triangolo superiore (esclude diagonale)
    CCE = 0.0
    for i in 1:T, j in (i+1):T
        global CCE += diff_sq[i, j]
    end
    CCE = 2 * CCE / (T * (T - 1))

    println("Co-Clustering Error: $(round(CCE, digits=6))")

# 1. MinVI - END

# OK
# 3. LABEL SWITCHING - START

    println("\n>>> Inizio label switching su $S campioni...")
    out_ls = NP_NH_HSMM_mcmc.apply_label_switching(out, u_est_sort)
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

    @save nome_file date_str seed_dati seed_start T M K K_start iter burnin thin l m S p λ_0_μ λ_0_η w0 w1 c0 frac_missing_personal_obs frac_missing_personal_cov frac_missing_joint link_z_to_x difficolta_dwell flag_hsmm flag_cov step Distr_true Cluster_true idx_miss_mcmc ind_miss_x_true ind_miss_z_true K_used_true out_time_s out_alloc_K out_memory_GiB out_r_Split out_r_Merge out_r_u_MH out_r_ρ_MH out_r_φ0_MH out_r_missing_MH out_r_missing_cov_MH mappa mappa_inv

    # out_ls compattato senza perdita (ricostruzione verificata identica, altrimenti salvato pieno come prima)
    salva_out_ls!(nome_file, out_ls; verifica = true, comprimi = false)

    println("Salvato in: ", nome_file)

# 00. SAVE RETURNS - END

# OK
# 000. INIZIALIZZAZIONE OGGETTI AGGREGATI - START

    # Oggetti per analisi aggregate:
    SCALARI     = Dict{String, Real}()
    CATENE      = Dict{String, Vector{Float64}}()
    TRUE_VALS   = Dict{String, Float64}()
    BIAS        = Dict{String, Float64}()
    IC          = Dict{String, Vector{Float64}}()
    Qv          = Dict{String, Float64}()
    Ess         = Dict{String, Float64}()
    RHAT        = Dict{String, Float64}()   # una sola catena: R-hat non calcolabile, resta NaN (serve perché la sezione 8 è la stessa di concat)

    # Inizializzazione:

    # SCALARI
    SCALARI["K_est"]        = NaN
    SCALARI["ARI"]          = NaN
    SCALARI["CCE"]          = NaN

    # SCALARI - Hellinger
    SCALARI["Hellinger_mean"] = NaN
    SCALARI["Hellinger_q025"] = NaN
    SCALARI["Hellinger_q975"] = NaN

    # SCALARI - Log-likelihood
    SCALARI["gap_per_t"]  = NaN

    # SCALARI - PPC
    for key in ["sl_mean", "sl_sd", "sl_q50", "sl_q95", "sl_acf1", "ta_R", "ta_mean_dir"]
        SCALARI["PPC_pB_$(key)"] = NaN
        SCALARI["PPC_z_$(key)"]  = NaN
    end
    SCALARI["PPC_W1_sl"]  = NaN
    SCALARI["PPC_W1_nsd"] = NaN
    SCALARI["PPC_W1_ta"]  = NaN

    for k in 1:K_true
        SCALARI["Precision_$(k)"]   = NaN
        SCALARI["Recall_$(k)"]      = NaN
        SCALARI["F1_$(k)"]          = NaN
        SCALARI["MCC_$(k)"]         = NaN
        SCALARI["Gini_medio_$(k)"]  = NaN
    end

    # SCALARI - qualità di ricostruzione delle osservazioni mancanti (y) e delle covariate mancanti (x, z):
    for j in 1:p
        SCALARI["RMSE_y_$(j)"]     = NaN
        SCALARI["Coverage_y_$(j)"] = NaN
    end
    for j in 3:l   # colonne esogene di x (1=intercetta, 2=dwell-time, mai mancanti)
        SCALARI["RMSE_x_$(j)"]     = NaN
        SCALARI["Coverage_x_$(j)"] = NaN
    end
    for i in 2:m   # colonne esogene indipendenti di z (1=intercetta; le colonne legate a x non hanno missingness propria)
        if link_z_to_x[i] == 0
            SCALARI["RMSE_z_$(i)"]     = NaN
            SCALARI["Coverage_z_$(i)"] = NaN
        end
    end

    # SCALARI - accuratezza classificazione minVI (istanti osservati vs con missingness)
    for lbl in ["Observed", "AnyMissing", "MissY", "MissX", "MissZ"]
        SCALARI["ClassAcc_$(lbl)"] = NaN
    end

    # CATENE, TRUE_VALS, BIAS, IC, Qv, Ess - μ (attrattore BRW)
    for k in 1:K_true
        for j in 1:p
            key = "μ_$(k)_$(j)"
            CATENE[key]    = fill(NaN, S)
            TRUE_VALS[key] = NaN
            BIAS[key]      = NaN
            IC[key]        = [NaN, NaN]
            Qv[key]        = NaN
            Ess[key]       = NaN
        end
    end

    # CATENE, TRUE_VALS, BIAS, IC, Qv, Ess - η (persistenza direzionale CRW)
    for k in 1:K_true
        for j in 1:p
            key = "η_$(k)_$(j)"
            CATENE[key]    = fill(NaN, S)
            TRUE_VALS[key] = NaN
            BIAS[key]      = NaN
            IC[key]        = [NaN, NaN]
            Qv[key]        = NaN
            Ess[key]       = NaN
        end
    end

    # CATENE, TRUE_VALS, BIAS, IC, Qv, Ess - Σ (triangolo superiore)
    for k in 1:K_true
        for r in 1:p, c in 1:p
            c < r && continue
            key = "Σ_$(k)_$(r)$(c)"
            CATENE[key]    = fill(NaN, S)
            TRUE_VALS[key] = NaN
            BIAS[key]      = NaN
            IC[key]        = [NaN, NaN]
            Qv[key]        = NaN
            Ess[key]       = NaN
        end
    end

    # CATENE, TRUE_VALS, BIAS, IC, Qv, Ess - ρ (peso BRW/CRW)
    for k in 1:K_true
        key = "ρ_$(k)"
        CATENE[key]    = fill(NaN, S)
        TRUE_VALS[key] = NaN
        BIAS[key]      = NaN
        IC[key]        = [NaN, NaN]
        Qv[key]        = NaN
        Ess[key]       = NaN
    end

    # CATENE, TRUE_VALS, BIAS, IC, Qv, Ess - τ (forza di attrazione)
    for k in 1:K_true
        key = "τ_$(k)"
        CATENE[key]    = fill(NaN, S)
        TRUE_VALS[key] = NaN
        BIAS[key]      = NaN
        IC[key]        = [NaN, NaN]
        Qv[key]        = NaN
        Ess[key]       = NaN
    end

    # CATENE, TRUE_VALS, BIAS, IC, Qv, Ess - β
    for k in 1:K_true
        for j in 1:l
            key = "β_$(k)_$(j)"
            CATENE[key]    = fill(NaN, S)
            TRUE_VALS[key] = NaN
            BIAS[key]      = NaN
            IC[key]        = [NaN, NaN]
            Qv[key]        = NaN
            Ess[key]       = NaN
        end
    end

    # CATENE, TRUE_VALS, BIAS, IC, Qv, Ess - α
    for k in 1:K_true
        for h in 1:K_true
            h == k && continue
            for j in 1:m
                key = "α_$(k)_$(h)_$(j)"
                CATENE[key]    = fill(NaN, S)
                TRUE_VALS[key] = NaN
                BIAS[key]      = NaN
                IC[key]        = [NaN, NaN]
                Qv[key]        = NaN
                Ess[key]       = NaN
            end
        end
    end

    # CATENE, TRUE_VALS, BIAS, IC, Qv, Ess - η in coordinate polari: |η| e arg(η)
    for k in 1:K_true, pfx in ("absη", "argη")
        key = "$(pfx)_$(k)"
        CATENE[key]    = fill(NaN, S)
        TRUE_VALS[key] = NaN
        BIAS[key]      = NaN
        IC[key]        = [NaN, NaN]
        Qv[key]        = NaN
        Ess[key]       = NaN
        @isdefined(RHAT) && (RHAT[key] = NaN)
    end

    # CATENE, TRUE_VALS, BIAS, IC, Qv, Ess - prodotti: τμ, (1-ρ)μ, (1-ρ)τ, (1-ρ)τμ, ρη
    for k in 1:K_true
        key = "1mρτ_$(k)"
        CATENE[key]    = fill(NaN, S)
        TRUE_VALS[key] = NaN
        BIAS[key]      = NaN
        IC[key]        = [NaN, NaN]
        Qv[key]        = NaN
        Ess[key]       = NaN
        for j in 1:p
            for pfx in ["τμ", "1mρμ", "1mρτμ", "ρη"]
                key = "$(pfx)_$(k)_$(j)"
                CATENE[key]    = fill(NaN, S)
                TRUE_VALS[key] = NaN
                BIAS[key]      = NaN
                IC[key]        = [NaN, NaN]
                Qv[key]        = NaN
                Ess[key]       = NaN
            end
        end
    end

    # Assegnazione entità inerenti all'efficienza computazionale ed algoritmica:
    SCALARI["time_s"]        = out.time_s
    SCALARI["alloc_K"]       = out.alloc_K
    SCALARI["memory_GiB"]    = out.memory_GiB
    SCALARI["r_Split"]       = out.r_Split
    SCALARI["r_Merge"]       = out.r_Merge
    SCALARI["r_u_MH"]        = out.r_u_MH
    SCALARI["r_ρ_MH"]        = out.r_ρ_MH
    SCALARI["r_φ0_MH"]       = out.r_φ0_MH
    SCALARI["r_missing_MH"]  = out.r_missing_MH
    SCALARI["r_missing_cov_MH"] = out.r_missing_cov_MH

    # Assegnazione sulla qualità della clusterizzazione:
    SCALARI["K_est"]    = K_est
    SCALARI["ARI"]      = ari_est

# 000. INIZIALIZZAZIONE OGGETTI AGGREGATI - END

# OK
# 3. DATA PLOTS - START

    # Posizioni a posteriori (media sui campioni): coincidono con i dati osservati, tranne dove y è mancante
    y_est_mean :: Vector{Vector{Float64}} = [ [mean(out_ls.y[j, t, :]) for j in 1:p] for t in 1:T ]

    if flag_plot

        ari_str = ari_est === nothing ? "NA" : string(round(ari_est, digits=3))

        # Corrispondenza etichetta dopo lo shuffle -> etichetta originale (riportata nel titolo dei dati per stato vero)
        map_str = join(["$(k) -> $(mappa_inv[k])" for k in sort(K_used_true)], ", ")

        # Scatter delle posizioni
        push!(all_plots, NP_NH_HSMM_mcmc.scatter_y_2d(Distr_true.y, percorso_pdf, "dati_scatter.png"; title_str = "Observed positions"))
        if u_true !== nothing
            push!(all_plots, NP_NH_HSMM_mcmc.scatter_y_2d(Distr_true.y, percorso_pdf, "dati_stati_veri.png"; u = u_true_emit, title_str = "Observed positions by true regime (relabelled -> original: $(map_str))"))
        end
        push!(all_plots, NP_NH_HSMM_mcmc.scatter_y_2d(y_est_mean, percorso_pdf, "dati_minVI.png"; u = u_est_sort_emit, title_str = "Posterior mean positions by minVI regime (ARI = $(ari_str))"))

        # Curve di livello della densità
        push!(all_plots, NP_NH_HSMM_mcmc.contour_plot(Distr_true.y, percorso_pdf, "contour_scatter.png"; title_str = "Density contours of the observed positions"))
        if u_true !== nothing
            push!(all_plots, NP_NH_HSMM_mcmc.contour_plot(Distr_true.y, percorso_pdf, "contour_stati_veri.png"; u = u_true_emit, title_str = "Density contours by true regime"))
        end
        push!(all_plots, NP_NH_HSMM_mcmc.contour_plot(y_est_mean, percorso_pdf, "contour_minVI.png"; u = u_est_sort_emit, title_str = "Density contours by minVI regime (ARI = $(ari_str))"))

    end

    # QUALITÀ RICOSTRUZIONE DATI MANCANTI (y, x, z) - START

        # RMSE e copertura non vengono salvati in SCALARI: dataset diversi hanno istanti mancanti diversi e quindi
        # i valori non sono confrontabili tra dataset. Si stampano soltanto (le righe di salvataggio restano commentate).

        # --- Osservazioni y mancanti ---
        miss_t_y = findall(idx_miss_mcmc)
        if !isempty(miss_t_y)
            for j in 1:p
                true_vals_y = [Distr_true.y[t][j] for t in miss_t_y]
                chain_y     = out_ls.y[j, miss_t_y, :]
                if flag_plot
                    res_y = NP_NH_HSMM_mcmc.missing_reconstruction_scatter(true_vals_y, chain_y, percorso_pdf, "ricostruzione_y_$(j).png"; label = "y[$(j)]", title_str = "Reconstruction of missing observations y[$(j)] (N = $(length(miss_t_y)))")
                    push!(all_plots, res_y.path_png)

                    # SCALARI["RMSE_y_$(j)"]     = res_y.rmse
                    # SCALARI["Coverage_y_$(j)"] = res_y.coverage * 100

                    println("Ricostruzione y[$(j)]: RMSE=$(round(res_y.rmse, digits=3))  Copertura=$(round(res_y.coverage * 100, digits=1))%")
                else
                    post_mean  = vec(mean(chain_y, dims=2))
                    post_lower = vec(mapslices(v -> quantile(v, 0.025), chain_y, dims=2))
                    post_upper = vec(mapslices(v -> quantile(v, 0.975), chain_y, dims=2))

                    rmse_y     = sqrt(mean((post_mean .- true_vals_y).^2))
                    cov_y      = mean((true_vals_y .>= post_lower) .& (true_vals_y .<= post_upper)) * 100

                    # SCALARI["RMSE_y_$(j)"]     = rmse_y
                    # SCALARI["Coverage_y_$(j)"] = cov_y

                    println("Ricostruzione y[$(j)]: RMSE=$(round(rmse_y, digits=3))  Copertura=$(round(cov_y, digits=1))%")
                end
            end
        else
            println("Nessuna osservazione y mancante nella verità: sezione di ricostruzione y saltata.")
        end

        # --- Covariate x mancanti ---
        x_miss_by_col = Dict{Int64, Vector{Int64}}()
        for (t, j) in ind_miss_x_true
            push!(get!(x_miss_by_col, j, Int64[]), t)
        end

        for (j, ts) in sort(collect(x_miss_by_col))
            true_vals_x = [Cluster_true.x[t][j] for t in ts]
            chain_x     = out_ls.x[j, ts, :]
            if flag_plot
                res_x = NP_NH_HSMM_mcmc.missing_reconstruction_scatter(true_vals_x, chain_x, percorso_pdf, "ricostruzione_x_$(j).png"; label = "x[$(j)]", title_str = "Reconstruction of missing covariates x[$(j)] (N = $(length(ts)))")
                push!(all_plots, res_x.path_png)

                # SCALARI["RMSE_x_$(j)"]     = res_x.rmse
                # SCALARI["Coverage_x_$(j)"] = res_x.coverage * 100

                println("Ricostruzione x[$(j)]: RMSE=$(round(res_x.rmse, digits=3))  Copertura=$(round(res_x.coverage * 100, digits=1))%")
            else
                post_mean  = vec(mean(chain_x, dims=2))
                post_lower = vec(mapslices(v -> quantile(v, 0.025), chain_x, dims=2))
                post_upper = vec(mapslices(v -> quantile(v, 0.975), chain_x, dims=2))

                rmse_x     = sqrt(mean((post_mean .- true_vals_x).^2))
                cov_x      = mean((true_vals_x .>= post_lower) .& (true_vals_x .<= post_upper)) * 100

                # SCALARI["RMSE_x_$(j)"]     = rmse_x
                # SCALARI["Coverage_x_$(j)"] = cov_x

                println("Ricostruzione x[$(j)]: RMSE=$(round(rmse_x, digits=3))  Copertura=$(round(cov_x, digits=1))%")
            end
        end

        if isempty(x_miss_by_col)
            println("Nessuna covariata x mancante nella verità: sezione di ricostruzione x saltata.")
        end

        # --- Covariate z mancanti (solo colonne indipendenti da x) ---
        z_miss_by_col = Dict{Int64, Vector{Int64}}()
        for (t, i) in ind_miss_z_true
            push!(get!(z_miss_by_col, i, Int64[]), t)
        end

        for (i, ts) in sort(collect(z_miss_by_col))
            true_vals_z = [Cluster_true.z[t][i] for t in ts]
            chain_z     = out_ls.z[i, ts, :]
            if flag_plot
                res_z = NP_NH_HSMM_mcmc.missing_reconstruction_scatter(true_vals_z, chain_z, percorso_pdf, "ricostruzione_z_$(i).png"; label = "z[$(i)]", title_str = "Reconstruction of missing covariates z[$(i)] (N = $(length(ts)))")
                push!(all_plots, res_z.path_png)

                # SCALARI["RMSE_z_$(i)"]     = res_z.rmse
                # SCALARI["Coverage_z_$(i)"] = res_z.coverage * 100

                println("Ricostruzione z[$(i)]: RMSE=$(round(res_z.rmse, digits=3))  Copertura=$(round(res_z.coverage * 100, digits=1))%")
            else
                post_mean  = vec(mean(chain_z, dims=2))
                post_lower = vec(mapslices(v -> quantile(v, 0.025), chain_z, dims=2))
                post_upper = vec(mapslices(v -> quantile(v, 0.975), chain_z, dims=2))

                rmse_z     = sqrt(mean((post_mean .- true_vals_z).^2))
                cov_z      = mean((true_vals_z .>= post_lower) .& (true_vals_z .<= post_upper)) * 100

                # SCALARI["RMSE_z_$(i)"]     = rmse_z
                # SCALARI["Coverage_z_$(i)"] = cov_z

                println("Ricostruzione z[$(i)]: RMSE=$(round(rmse_z, digits=3))  Copertura=$(round(cov_z, digits=1))%")
            end
        end

        if isempty(z_miss_by_col)
            println("Nessuna covariata z indipendente mancante nella verità: sezione di ricostruzione z saltata.")
        end

        # --- Accuratezza di classificazione minVI: istanti completamente osservati vs istanti con missingness ---
        correct_cluster = [full_mapping[u_est[t]] == u_true[t] for t in 1:T]

        # miss_t_any: istanti con almeno un dato mancante (y, x o z); obs_t: il complementare
        miss_t_x_all = unique([t for (t, j) in ind_miss_x_true])
        miss_t_z_all = unique([t for (t, i) in ind_miss_z_true])
        miss_t_any   = union(miss_t_y, miss_t_x_all, miss_t_z_all)
        obs_t        = setdiff(1:T, miss_t_any)

        group_labels = ["Fully observed", "Any missing", "y missing", "x missing", "z missing"]
        group_keys   = ["Observed", "AnyMissing", "MissY", "MissX", "MissZ"]
        groups       = [obs_t, miss_t_any, miss_t_y, miss_t_x_all, miss_t_z_all]
        n_correct    = [count(t -> correct_cluster[t], g) for g in groups]
        n_total      = [length(g) for g in groups]

        if flag_plot
            push!(all_plots, NP_NH_HSMM_mcmc.missing_classification_barplot(group_labels, n_correct, n_total, percorso_pdf, "classificazione_missing.png"))
        end

        for (key, nc, nt) in zip(group_keys, n_correct, n_total)
            SCALARI["ClassAcc_$(key)"] = nt > 0 ? 100 * nc / nt : NaN
            println("Classificazione ($(key)): $(nc)/$(nt) corretti" * (nt > 0 ? " ($(round(100*nc/nt, digits=1))%)" : " (N/A)"))
        end

        # --- Salvataggio CCE ---
        SCALARI["CCE"] = CCE

    # QUALITÀ RICOSTRUZIONE DATI MANCANTI (y, x, z) - END

# 3. DATA PLOTS - END

# OK
# 4. ANIMAL MOVEMENT DIAGNOSTIC PLOTS - START

    # Posterior predictive check (sempre calcolato: alimenta SCALARI anche con flag_plot = false)
    ppc_result = NP_NH_HSMM_mcmc.chain_ppc(out_ls, Distr_true, percorso_pdf, "ppc"; title_str = "Posterior predictive check")

    for key in ["sl_mean", "sl_sd", "sl_q50", "sl_q95", "sl_acf1", "ta_R", "ta_mean_dir"]
        SCALARI["PPC_pB_$(key)"] = ppc_result.p_B[key]
        SCALARI["PPC_z_$(key)"]  = ppc_result.z_scores[key]
    end
    SCALARI["PPC_W1_sl"]  = ppc_result.W1_sl
    SCALARI["PPC_W1_nsd"] = ppc_result.W1_nsd
    SCALARI["PPC_W1_ta"]  = ppc_result.W1_ta

    if flag_plot

        # Step length, turning angle e bearing della traiettoria vera e di quella media a posteriori
        metrics_true = NP_NH_HSMM_mcmc.compute_movement_metrics(Distr_true.y, Distr_true.φ_prev[2])
        metrics_est  = NP_NH_HSMM_mcmc.compute_movement_metrics(y_est_mean, mean(out_ls.φ0))

        # Traiettorie
        push!(all_plots, NP_NH_HSMM_mcmc.trajectory_plot_STAP(Distr_true.y, percorso_pdf, "traiettoria_vera.png"; u = u_true_emit, title_str = "Trajectory coloured by true regime"))
        push!(all_plots, NP_NH_HSMM_mcmc.trajectory_plot_STAP(y_est_mean, percorso_pdf, "traiettoria_stimata.png"; u = u_est_sort_emit, title_str = "Posterior mean trajectory coloured by minVI regime"))

        # Step length
        push!(all_plots, NP_NH_HSMM_mcmc.step_length_plot_STAP(metrics_true.step, percorso_pdf, "step_length_vero.png"; u = u_true_emit, title_str = "Step length by true regime"))
        push!(all_plots, NP_NH_HSMM_mcmc.step_length_plot_STAP(metrics_est.step, percorso_pdf, "step_length_stimato.png"; u = u_est_sort_emit, title_str = "Step length by minVI regime"))

        # Turning angle (definito da t = 2: si scarta il primo stato)
        push!(all_plots, NP_NH_HSMM_mcmc.turning_angle_plot_STAP(metrics_true.turn, percorso_pdf, "turning_angle_vero.png"; u = u_true_emit[2:end], title_str = "Turning angle by true regime"))
        push!(all_plots, NP_NH_HSMM_mcmc.turning_angle_plot_STAP(metrics_est.turn, percorso_pdf, "turning_angle_stimato.png"; u = u_est_sort_emit[2:end], title_str = "Turning angle by minVI regime"))

        # Net squared displacement
        push!(all_plots, NP_NH_HSMM_mcmc.net_squared_displacement_plot(Distr_true.y, percorso_pdf, "nsd_vero.png"; u = u_true_emit, title_str = "Net squared displacement by true regime"))
        push!(all_plots, NP_NH_HSMM_mcmc.net_squared_displacement_plot(y_est_mean, percorso_pdf, "nsd_stimato.png"; u = u_est_sort_emit, title_str = "Net squared displacement by minVI regime"))

        # Medie a posteriori dei parametri STAP (per le ellissi e per il piano (ρ, τ))
        μ_est_mean :: Vector{Vector{Float64}} = [ [mean(out_ls.μ[j, k, :]) for j in 1:p] for k in 1:M ]
        η_est_mean :: Vector{Vector{Float64}} = [ [mean(out_ls.η[j, k, :]) for j in 1:p] for k in 1:M ]
        Σ_est_mean :: Vector{Matrix{Float64}} = [ Matrix{Float64}([mean(out_ls.Σ[r, c, k, :]) for r in 1:p, c in 1:p]) for k in 1:M ]
        ρ_est_mean :: Vector{Float64}         = [ mean(out_ls.ρ[k, :]) for k in 1:M ]
        τ_est_mean :: Vector{Float64}         = [ mean(out_ls.τ[k, :]) for k in 1:M ]

        # Ellissi predittive. Dopo il label switching gli indici di out_ls seguono le etichette di u_est_sort (già mappate
        # sulle vere): gli stati attivi vanno quindi presi da u_est_sort, non da K_active_est (etichette minVI prima del mapping).
        K_active_est_sort = [k in u_est_sort for k in 1:M]
        push!(all_plots, NP_NH_HSMM_mcmc.attractor_ellipse_plot_STAP(Distr_true.μ, Distr_true.η, Distr_true.Σ, Distr_true.ρ, Distr_true.τ, K_active_true, percorso_pdf, "ellissi_vere.png"; title_str = "Predictive displacements and 95% ellipses: true parameters"))
        push!(all_plots, NP_NH_HSMM_mcmc.attractor_ellipse_plot_STAP(μ_est_mean, η_est_mean, Σ_est_mean, ρ_est_mean, τ_est_mean, K_active_est_sort, percorso_pdf, "ellissi_stimate.png"; title_str = "Predictive displacements and 95% ellipses: posterior means"))

        # Classificazione BRW / CRW / BCRW nel piano (ρ, τ): solo stati stimati che corrispondono a uno stato vero
        K_matched  = [full_mapping[k] for k in K_used_est if full_mapping[k] ∈ K_used_true]
        ρ_true_vec = [Distr_true.ρ[kt] for kt in K_matched]
        τ_true_vec = [Distr_true.τ[kt] for kt in K_matched]
        ρ_est_vec  = [ρ_est_mean[kt]   for kt in K_matched]
        τ_est_vec  = [τ_est_mean[kt]   for kt in K_matched]
        labels_vec = [string(mappa_inv[kt]) for kt in K_matched]

        push!(all_plots, NP_NH_HSMM_mcmc.rho_tau_behavior_plot(ρ_est_vec, τ_est_vec, labels_vec, percorso_pdf, "classificazione_rho_tau.png"; ρ_true = ρ_true_vec, τ_true = τ_true_vec))

        # Grafici della PPC
        append!(all_plots, ppc_result.paths_png)

    end

# 4. ANIMAL MOVEMENT DIAGNOSTIC PLOTS - END

# OK
# 5. CLUSTER PLOTS - START

    # Hellinger e log-verosimiglianza one-step-ahead (sempre calcolati: alimentano SCALARI)
    helli_result = NP_NH_HSMM_mcmc.chain_hellinger(out_ls, Distr_true, Cluster_true, percorso_pdf, "hellinger_chain.png")

    SCALARI["Hellinger_mean"] = helli_result.H_mean
    SCALARI["Hellinger_q025"] = helli_result.H_q025
    SCALARI["Hellinger_q975"] = helli_result.H_q975
    for (k, v) in helli_result.H_by_K
        SCALARI["Hellinger_mean_K$(k)"] = v
    end

    ll_result = NP_NH_HSMM_mcmc.chain_loglik(out_ls, Distr_true, Cluster_true, percorso_pdf, "loglik_chain.png")

    SCALARI["gap_per_t"] = ll_result.gap_per_t

    if flag_plot

        if u_true !== nothing
            push!(all_plots, NP_NH_HSMM_mcmc.overlap_matrix_chain(u_est_sort, u_true, percorso_pdf, "overlap_minVI.png"))
            push!(all_plots, NP_NH_HSMM_mcmc.cluster_mosaic_plot(u_est_sort, u_true, percorso_pdf, "mosaic_minVI.png"))
            push!(all_plots, NP_NH_HSMM_mcmc.chain_ARI(out_ls.u, u_true, percorso_pdf, "ARI_chain.png"))
        end

        # K = componenti attive, C = componenti occupate (N_k > 0): traccia e distribuzione a posteriori
        push!(all_plots, NP_NH_HSMM_mcmc.trace_plot(Int64.(out_ls.K_out), Int64(K), percorso_pdf, "K_out_trace.png"; title_str = "Number of active components K", ylab = "K", level = nothing))
        push!(all_plots, NP_NH_HSMM_mcmc.posterior_count_plot(Int64.(out_ls.K_out), percorso_pdf, "K_out_density.png"; v_true = Int64(K), xlab = "Number of active components K", title_str = "Posterior distribution of K"))

        push!(all_plots, NP_NH_HSMM_mcmc.trace_plot(Int64.(out_ls.C_out), Int64(K), percorso_pdf, "C_out_trace.png"; title_str = "Number of occupied components C", ylab = "C", level = nothing))
        push!(all_plots, NP_NH_HSMM_mcmc.posterior_count_plot(Int64.(out_ls.C_out), percorso_pdf, "C_out_density.png"; v_true = Int64(K), xlab = "Number of occupied components C", title_str = "Posterior distribution of C"))

        push!(all_plots, NP_NH_HSMM_mcmc.occupancy_boxplot(Int64.(out_ls.N_k_out), percorso_pdf, "occupancy_boxplot.png"; u_true = u_true))

        push!(all_plots, helli_result.path_png)
        push!(all_plots, ll_result.path_png)

    end

# 5. CLUSTER PLOTS - END

# OK
# 6. TRANSITIONS & ALLOCATIONS - START

    if flag_plot

        # Matrici dei conteggi di transizione (diagonale = permanenze, in grigio)
        push!(all_plots, NP_NH_HSMM_mcmc.count_transitions(Cluster_true.u, M, percorso_pdf, "Transition_Matrix_True.png"; title_str = "Transition counts: true regimes"))
        push!(all_plots, NP_NH_HSMM_mcmc.count_transitions(u_est_sort, M, percorso_pdf, "Transition_Matrix_Est.png"; title_str = "Transition counts: minVI regimes"))

        # Sequenze degli stati nel tempo
        push!(all_plots, NP_NH_HSMM_mcmc.trace_plot(Float64.(Cluster_true.u), nothing, percorso_pdf, "u_true.png"; xlab = "Time t", ylab = "Regime", title_str = "True regime sequence", level = nothing))
        push!(all_plots, NP_NH_HSMM_mcmc.trace_plot(Float64.(u_est_sort), nothing, percorso_pdf, "u_est.png"; xlab = "Time t", ylab = "Regime", title_str = "minVI regime sequence", level = nothing))

        # Heatmap delle occupazioni N_k lungo la catena, prima e dopo il label switching
        push!(all_plots, NP_NH_HSMM_mcmc.plot_N_k_chain_heatmap(out.N_k_out, percorso_pdf, "heatmap_chain_N_k_prels.png"; title_str = "Occupancy of each component along the chain (before label switching)"))
        push!(all_plots, NP_NH_HSMM_mcmc.plot_N_k_chain_heatmap(out_ls.N_k_out, percorso_pdf, "heatmap_chain_N_k_postls.png"; title_str = "Occupancy of each component along the chain (after label switching)"))

        # Heatmap delle allocazioni u lungo la catena, prima e dopo il label switching: ordine temporale naturale e istanti ordinati per stato vero
        cluster_order_true = u_true !== nothing ? sortperm(u_true, alg = MergeSort) : sortperm(u_est_sort, alg = MergeSort)
        push!(all_plots, NP_NH_HSMM_mcmc.plot_u_chain_heatmap(out.u, percorso_pdf, "heatmap_chain_u_nat_prels.png"; title_str = "Allocation of each time step along the chain (before label switching)"))
        push!(all_plots, NP_NH_HSMM_mcmc.plot_u_chain_heatmap(out.u, percorso_pdf, "heatmap_chain_u_true_prels.png"; title_str = "Allocation along the chain before label switching, sorted by true regime", order_idx = cluster_order_true, ylab = "Time index (sorted by true regime)"))
        push!(all_plots, NP_NH_HSMM_mcmc.plot_u_chain_heatmap(out_ls.u, percorso_pdf, "heatmap_chain_u_nat_postls.png"; title_str = "Allocation of each time step along the chain (after label switching)"))
        push!(all_plots, NP_NH_HSMM_mcmc.plot_u_chain_heatmap(out_ls.u, percorso_pdf, "heatmap_chain_u_true_postls.png"; title_str = "Allocation along the chain after label switching, sorted by true regime", order_idx = cluster_order_true, ylab = "Time index (sorted by true regime)"))
    end

    # GINI - START
        # Indice di Gini di ogni istante sulla catena post label switching: 0 = allocazione certa, valori alti = incertezza.
        # Sempre calcolato: alimenta SCALARI["Gini_medio_k"] anche con flag_plot = false.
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

    # METRICHE DI CLASSIFICAZIONE PER CLUSTER - START
        if u_true !== nothing
            for k in K_used_est

                # Gli stati stimati senza corrispondente vero non entrano nell'analisi finale
                full_mapping[k] ∉ K_used_true && continue

                # Vettori binari: 1 se l'istante appartiene al cluster, 0 altrimenti
                y_true_bin = Int.(u_true     .== full_mapping[k])
                y_est_bin  = Int.(u_est_sort .== full_mapping[k])

                TP = sum( y_true_bin .== 1 .&& y_est_bin .== 1 )
                FP = sum( y_true_bin .== 0 .&& y_est_bin .== 1 )
                FN = sum( y_true_bin .== 1 .&& y_est_bin .== 0 )
                TN = sum( y_true_bin .== 0 .&& y_est_bin .== 0 )

                precision_k = (TP + FP) > 0 ? TP / (TP + FP) : NaN
                recall_k    = (TP + FN) > 0 ? TP / (TP + FN) : NaN
                f1_k        = (precision_k + recall_k) > 0 ? 2 * precision_k * recall_k / (precision_k + recall_k) : NaN
                mcc_denom   = sqrt((TP+FP)*(TP+FN)*(TN+FP)*(TN+FN))
                mcc_k       = mcc_denom > 0 ? (TP*TN - FP*FN) / mcc_denom : NaN

                println("precision_$k: ", precision_k)
                println("recall_$k: ", recall_k)
                println("f1_$k: ", f1_k)
                println("mcc_$k: ", mcc_k)
                println("")

                SCALARI["Precision_$(mappa_inv[full_mapping[k]])"] = precision_k
                SCALARI["Recall_$(mappa_inv[full_mapping[k]])"]    = recall_k
                SCALARI["F1_$(mappa_inv[full_mapping[k]])"]        = f1_k
                SCALARI["MCC_$(mappa_inv[full_mapping[k]])"]       = mcc_k

                idx_k = findall(u_est_sort .== full_mapping[k])
                SCALARI["Gini_medio_$(mappa_inv[full_mapping[k]])"] = mean(gini_u[idx_k])

            end
        end
    # METRICHE DI CLASSIFICAZIONE PER CLUSTER - END

# 6. TRANSITIONS & ALLOCATIONS - END

# OK
# 7. DWELL TIME - START

    if flag_plot
        push!(all_plots, NP_NH_HSMM_mcmc.plot_dwell_times(Cluster_true.u, percorso_pdf, "dwell_true.png"; title_str = "Sojourn-time distribution: true regimes"))
        push!(all_plots, NP_NH_HSMM_mcmc.plot_dwell_times(u_est_sort, percorso_pdf, "dwell_est.png"; title_str = "Sojourn-time distribution: minVI regimes"))
    end

# 7. DWELL TIME - END

# OK
# 8. COMPONENTS - START

    # Per ogni parametro: catena post label switching, valore vero, bias, IC 95%, PIT, ESS; con flag_plot anche
    # trace, densità e ACF tramite param_diag_plots (file trace_<stem>.png, density_<stem>.png, acf_<stem>.png).
    # Indici: kt = full_mapping[k] è l'etichetta vera dopo lo shuffle (usata in out_ls, nei nomi dei file e nei titoli);
    # mappa_inv[kt] è l'etichetta originale (usata nelle chiavi dei dizionari, confrontabili tra dataset).

    # μ (attrattore BRW)
    for k in K_used_est

        full_mapping[k] ∉ K_used_true && continue
        kt = full_mapping[k]

        for j in 1:p
            chain   = out_ls.μ[j, kt, :]
            key     = "μ_$(mappa_inv[kt])_$(j)"
            v_true  = Distr_true.μ[kt][j]
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key]    = chain
            TRUE_VALS[key] = v_true
            BIAS[key]      = mean(chain) - v_true
            IC[key]        = quantile(chain, [0.025, 0.975])
            Qv[key]        = mean(chain .<= v_true)
            Ess[key]       = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "mu_$(kt)_$(j)", "mu[$(j)], regime $(kt)"; ess = ess_val))
            end
        end
    end

    # η (persistenza direzionale CRW)
    for k in K_used_est

        full_mapping[k] ∉ K_used_true && continue
        kt = full_mapping[k]

        for j in 1:p
            chain   = out_ls.η[j, kt, :]
            key     = "η_$(mappa_inv[kt])_$(j)"
            v_true  = Distr_true.η[kt][j]
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key]    = chain
            TRUE_VALS[key] = v_true
            BIAS[key]      = mean(chain) - v_true
            IC[key]        = quantile(chain, [0.025, 0.975])
            Qv[key]        = mean(chain .<= v_true)
            Ess[key]       = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "eta_$(kt)_$(j)", "eta[$(j)], regime $(kt)"; ess = ess_val))
            end
        end
    end

    # η in coordinate polari: modulo |η| e direzione arg(η) nel riferimento dell'animale (0 = avanti, pi/2 = sinistra).
    # arg(η) è srotolato attorno alla media circolare della catena, così media, IC e PIT lineari hanno senso.
    for k in K_used_est

        full_mapping[k] ∉ K_used_true && continue
        kt      = full_mapping[k]
        k_label = mappa_inv[kt]
        η_true  = Distr_true.η[kt]
        pol     = NP_NH_HSMM_mcmc.eta_polar(out_ls.η[1, kt, :], out_ls.η[2, kt, :])

        # Con η vero nullo (regime BRW del generatore) la direzione vera non è definita: valore vero NaN
        r_true   = hypot(η_true[1], η_true[2])
        arg_true = r_true > 0 ? NP_NH_HSMM_mcmc.unwrap_near(atan(η_true[2], η_true[1]), pol.center) : NaN

        polar_list = (
            ("absη", pol.r,     r_true,   "abseta", "|eta|"),
            ("argη", pol.theta, arg_true, "argeta", "arg(eta) [rad]"),
        )

        for (pfx, chain, v_true, stem, lab) in polar_list
            key     = "$(pfx)_$(k_label)"
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key]    = chain
            TRUE_VALS[key] = v_true
            BIAS[key]      = mean(chain) - v_true
            IC[key]        = quantile(chain, [0.025, 0.975])
            Qv[key]        = isnan(v_true) ? NaN : mean(chain .<= v_true)   # con NaN il confronto darebbe 0, non NaN
            Ess[key]       = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "$(stem)_$(kt)", "$(lab), regime $(kt)"; ess = ess_val))
            end
        end

        if flag_plot
            # Direzione della deriva (rose diagram, solo campioni con ρ > 0); direzione vera solo se η vero non è nullo
            push!(all_plots, NP_NH_HSMM_mcmc.eta_rose_plot(out_ls.η[:, kt, :], out_ls.ρ[kt, :], kt, percorso_pdf, "eta_rose_$(kt).png"; v_true = r_true > 0 ? η_true : nothing))

            # Se ρ salta tra i modi: densità di ogni parametro di emissione separatamente per BRW / BCRW / CRW.
            # Valori veri solo dove sono definiti: niente direzione con η vero nullo, niente μ e τ con ρ vero = 1 (arbitrari nel generatore).
            Σ_true   = Distr_true.Σ[kt]
            true_emi = Dict{String, Float64}("abseta" => r_true, "S11" => Σ_true[1, 1], "S12" => Σ_true[1, 2], "S22" => Σ_true[2, 2])
            r_true > 0 && (true_emi["argeta"] = atan(η_true[2], η_true[1]))
            if Distr_true.ρ[kt] < 1
                true_emi["mu1"] = Distr_true.μ[kt][1]
                true_emi["mu2"] = Distr_true.μ[kt][2]
                true_emi["tau"] = Distr_true.τ[kt]
            end
            append!(all_plots, NP_NH_HSMM_mcmc.emission_by_rho_plots(out_ls, kt, percorso_pdf; true_vals = true_emi))
        end
    end

    # Σ (solo triangolo superiore)
    for k in K_used_est

        full_mapping[k] ∉ K_used_true && continue
        kt = full_mapping[k]

        for r in 1:p, c in 1:p
            c < r && continue
            chain   = out_ls.Σ[r, c, kt, :]
            key     = "Σ_$(mappa_inv[kt])_$(r)$(c)"
            v_true  = Distr_true.Σ[kt][r, c]
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key]    = chain
            TRUE_VALS[key] = v_true
            BIAS[key]      = mean(chain) - v_true
            IC[key]        = quantile(chain, [0.025, 0.975])
            Qv[key]        = mean(chain .<= v_true)
            Ess[key]       = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "Sigma_$(kt)_$(r)$(c)", "Sigma[$(r),$(c)], regime $(kt)"; ess = ess_val))
            end
        end
    end

    # ρ (peso BRW/CRW) e τ (forza di attrazione)
    for k in K_used_est

        full_mapping[k] ∉ K_used_true && continue
        kt = full_mapping[k]

        scalar_list = (
            ("ρ", out_ls.ρ[kt, :], Distr_true.ρ[kt], "rho", "rho"),
            ("τ", out_ls.τ[kt, :], Distr_true.τ[kt], "tau", "tau"),
        )

        for (pfx, chain, v_true, stem, lab) in scalar_list
            key     = "$(pfx)_$(mappa_inv[kt])"
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key]    = chain
            TRUE_VALS[key] = v_true
            BIAS[key]      = mean(chain) - v_true
            IC[key]        = quantile(chain, [0.025, 0.975])
            Qv[key]        = mean(chain .<= v_true)
            Ess[key]       = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "$(stem)_$(kt)", "$(lab), regime $(kt)"; ess = ess_val))
            end
        end
    end

    # Quantità prodotto, identificate anche quando ρ vero è al bordo: (1-ρ)τ, τμ, (1-ρ)μ, (1-ρ)τμ, ρη
    for k in K_used_est

        full_mapping[k] ∉ K_used_true && continue
        kt      = full_mapping[k]
        k_label = mappa_inv[kt]

        chain_ρ   = out_ls.ρ[kt, :]
        chain_τ   = out_ls.τ[kt, :]
        chain_1mρ = 1 .- chain_ρ
        ρ_t, τ_t  = Distr_true.ρ[kt], Distr_true.τ[kt]
        μ_t, η_t  = Distr_true.μ[kt], Distr_true.η[kt]

        # (chiave, catena, valore vero, radice dei file, etichetta del grafico)
        prod_list = Tuple{String, Vector{Float64}, Float64, String, String}[]
        push!(prod_list, ("1mρτ_$(k_label)", chain_1mρ .* chain_τ, (1 - ρ_t) * τ_t, "1mrhotau_$(kt)", "(1-rho) tau, regime $(kt)"))
        for j in 1:p
            chain_μj = out_ls.μ[j, kt, :]
            chain_ηj = out_ls.η[j, kt, :]
            push!(prod_list, ("τμ_$(k_label)_$(j)",    chain_τ .* chain_μj,             τ_t * μ_t[j],             "taumu_$(kt)_$(j)",       "tau mu[$(j)], regime $(kt)"))
            push!(prod_list, ("1mρμ_$(k_label)_$(j)",  chain_1mρ .* chain_μj,           (1 - ρ_t) * μ_t[j],       "1mrhomu_$(kt)_$(j)",     "(1-rho) mu[$(j)], regime $(kt)"))
            push!(prod_list, ("1mρτμ_$(k_label)_$(j)", chain_1mρ .* chain_τ .* chain_μj, (1 - ρ_t) * τ_t * μ_t[j], "1mrhotaumu_$(kt)_$(j)",  "(1-rho) tau mu[$(j)], regime $(kt)"))
            push!(prod_list, ("ρη_$(k_label)_$(j)",    chain_ρ .* chain_ηj,             ρ_t * η_t[j],             "rhoeta_$(kt)_$(j)",      "rho eta[$(j)], regime $(kt)"))
        end

        for (key, chain, v_true, stem, lab) in prod_list
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key]    = chain
            TRUE_VALS[key] = v_true
            BIAS[key]      = mean(chain) - v_true
            IC[key]        = quantile(chain, [0.025, 0.975])
            Qv[key]        = mean(chain .<= v_true)
            Ess[key]       = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, stem, lab; ess = ess_val))
            end
        end
    end

    # β (coefficienti della durata)
    for k in K_used_est

        full_mapping[k] ∉ K_used_true && continue
        kt = full_mapping[k]

        for j in 1:l
            chain   = out_ls.β[j, kt, :]
            key     = "β_$(mappa_inv[kt])_$(j)"
            v_true  = Cluster_true.β[kt][j]
            ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

            CATENE[key]    = chain
            TRUE_VALS[key] = v_true
            BIAS[key]      = mean(chain) - v_true
            IC[key]        = quantile(chain, [0.025, 0.975])
            Qv[key]        = mean(chain .<= v_true)
            Ess[key]       = ess_val

            if flag_plot
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "beta_$(kt)_$(j)", "beta[$(j)], regime $(kt)"; ess = ess_val))
            end
        end
    end

    # α (coefficienti delle transizioni kt -> ht). α è identificato solo a meno di una traslazione comune tra le destinazioni
    # (softmax): si leggono i contrasti α[ht] - α[ref], con ref data da _alpha_ref (4 se kt = 1, altrimenti 1, se attiva).
    # Il valore vero è il contrasto vero. Per ht = ref il contrasto è identicamente nullo: non è un parametro e si salta.
    K_matched = [full_mapping[k] for k in K_used_est if full_mapping[k] ∈ K_used_true]

    for k in K_used_est

        full_mapping[k] ∉ K_used_true && continue
        kt  = full_mapping[k]
        ref = NP_NH_HSMM_mcmc._alpha_ref(kt, K_used_true)

        # Riferimento assente o non stimato: il contrasto non è interpretabile
        (ref === nothing || ref ∉ K_matched) && continue

        for h in K_used_est

            full_mapping[h] ∉ K_used_true && continue
            ht = full_mapping[h]
            (ht == kt || ht == ref) && continue

            for j in 1:m
                chain   = out_ls.α[j, ht, kt, :] .- out_ls.α[j, ref, kt, :]
                key     = "α_$(mappa_inv[kt])_$(mappa_inv[ht])_$(j)"
                v_true  = Cluster_true.α[kt][m*(ht-1)+j] - Cluster_true.α[kt][m*(ref-1)+j]
                ess_val = NP_NH_HSMM_mcmc.ess_iact(chain)

                CATENE[key]    = chain
                TRUE_VALS[key] = v_true
                BIAS[key]      = mean(chain) - v_true
                IC[key]        = quantile(chain, [0.025, 0.975])
                Qv[key]        = mean(chain .<= v_true)
                Ess[key]       = ess_val

                if flag_plot
                    append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "alpha_$(kt)_$(ht)_$(j)", "alpha[$(j)]: $(kt) to $(ht) minus $(ref)"; ess = ess_val))
                end
            end
        end
    end

    # COMPONENT HORSESHOE - START
        # τ² dell'horseshoe per ciascun effetto: nessun valore vero e nessun IC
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
# Extra: α - START

    # Transizioni vere, contando anche u_0 -> u_1
    n_true_mat = NP_NH_HSMM_mcmc._count_ntrans(Cluster_true.u, M; u_0 = Cluster_true.u_0)

    if flag_plot

        # Transizioni lungo la catena, contate con u_0 come n_true_mat (stessa convenzione di plot_alpha_vs_ntrans)
        n_chain_alpha = zeros(Int64, M, M, S)
        for s in 1:S
            n_chain_alpha[:, :, s] = NP_NH_HSMM_mcmc._count_ntrans(out_ls.u[:, s], M; u_0 = out_ls.u_0[s])
        end

        append!(all_plots, NP_NH_HSMM_mcmc.plot_alpha_by_K(out_ls, percorso_pdf; K_used_true = K_used_true, threshold = 0.15, α_true = Cluster_true.α, level = 0.95, n_trans_chain = n_chain_alpha))
        append!(all_plots, NP_NH_HSMM_mcmc.plot_alpha_vs_ntrans(out_ls, percorso_pdf; K_used_true = K_used_true, α_true = Cluster_true.α, n_true = n_true_mat, level = 0.95))

    end

# Extra: α - END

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
    #   "time_s"                     :: Float64   - tempo di esecuzione MCMC (secondi)
    #   "alloc_K"                    :: Float64   - numero di allocazioni MCMC
    #   "memory_GiB"                 :: Float64   - memoria usata dal loop MCMC (GiB)
    #   "r_Split"                    :: Float64   - tasso accettazione Split (%)
    #   "r_Merge"                    :: Float64   - tasso accettazione Merge (%)
    #   "r_u_MH"                     :: Float64   - tasso accettazione MH su u (%)
    #   "r_rho_MH"                   :: Float64   - tasso accettazione MH su rho (%)
    #   "r_phi0_MH"                  :: Float64   - tasso accettazione MH su phi_prev[2] (%)
    #   "r_missing_MH"               :: Float64   - tasso accettazione MH sulle osservazioni y mancanti (%)
    #   "r_missing_cov_MH"           :: Float64   - tasso accettazione MH sulle covariate x/z mancanti (%)
    #   "K_est"                      :: Int64     - numero cluster stimati da minVI
    #   "ARI"                        :: Float64   - Adjusted Rand Index (minVI vs vero)
    #   "CCE"                        :: Float64   - Co-Clustering Error L2 (PSM vs matrice vera)
    #   "Hellinger_mean"             :: Float64   - media posteriore H^2 one-step-ahead
    #   "Hellinger_q025"             :: Float64   - quantile 2.5% di H^2
    #   "Hellinger_q975"             :: Float64   - quantile 97.5% di H^2
    #   "gap_per_t"                  :: Float64   - (ELPD - L_true) / n_obs — gap dal modello vero per osservazione
    #   "Precision_$(k_true)"        :: Float64   - precisione cluster vero k
    #   "Recall_$(k_true)"           :: Float64   - recall cluster vero k
    #   "F1_$(k_true)"               :: Float64   - F1-score cluster vero k
    #   "MCC_$(k_true)"              :: Float64   - Matthews Correlation Coefficient cluster vero k
    #   "Gini_medio_$(k_true)"       :: Float64   - Gini medio delle osservazioni nel cluster vero k
    #   "RMSE_y_$(j)"                :: Float64   - RMSE ricostruzione osservazione mancante y[j], j=1:p (NaN se nessuna y mancante)
    #   "Coverage_y_$(j)"            :: Float64   - copertura IC 95% (%) di y[j] sulle componenti mancanti (NaN se nessuna y mancante)
    #   "RMSE_x_$(j)"                :: Float64   - RMSE ricostruzione covariata mancante x[j], j=3:l (NaN se nessuna x[j] mancante)
    #   "Coverage_x_$(j)"            :: Float64   - copertura IC 95% (%) di x[j] sulle componenti mancanti (NaN se nessuna x[j] mancante)
    #   "RMSE_z_$(i)"                :: Float64   - RMSE ricostruzione covariata mancante z[i], i=2:m, solo colonne indipendenti (NaN se nessuna z[i] mancante)
    #   "Coverage_z_$(i)"            :: Float64   - copertura IC 95% (%) di z[i] sulle componenti mancanti
    #   "PPC_pB_sl_mean"             :: Float64   - posterior predictive p-value per la media delle step lengths
    #   "PPC_pB_sl_sd"               :: Float64   - posterior predictive p-value per la SD delle step lengths
    #   "PPC_pB_sl_q50"              :: Float64   - posterior predictive p-value per la mediana delle step lengths
    #   "PPC_pB_sl_q95"              :: Float64   - posterior predictive p-value per il quantile 95% delle step lengths
    #   "PPC_pB_sl_acf1"             :: Float64   - posterior predictive p-value per ACF(1) delle step lengths
    #   "PPC_pB_ta_R"                :: Float64   - posterior predictive p-value per la concentrazione circolare dei turning angles
    #   "PPC_pB_ta_mean_dir"         :: Float64   - posterior predictive p-value per la direzione media dei turning angles
    #   "PPC_z_sl_mean"              :: Float64   - standardized discrepancy per la media delle step lengths
    #   "PPC_z_sl_sd"                :: Float64   - standardized discrepancy per la SD delle step lengths
    #   "PPC_z_sl_q50"               :: Float64   - standardized discrepancy per la mediana delle step lengths
    #   "PPC_z_sl_q95"               :: Float64   - standardized discrepancy per il quantile 95% delle step lengths
    #   "PPC_z_sl_acf1"              :: Float64   - standardized discrepancy per ACF(1) delle step lengths
    #   "PPC_z_ta_R"                 :: Float64   - standardized discrepancy per la concentrazione circolare dei turning angles
    #   "PPC_z_ta_mean_dir"          :: Float64   - standardized discrepancy per la direzione media dei turning angles
    #   "PPC_W1_sl"                  :: Float64   - Wasserstein W1 tra distribuzione SL osservata e replicata (media su campioni)
    #   "PPC_W1_nsd"                 :: Float64   - Wasserstein W1 tra distribuzione NSD osservata e replicata (media su campioni)
    #   "PPC_W1_ta"                  :: Float64   - Wasserstein W1 circolare tra distribuzione TA osservata e replicata (media su campioni)

    # CATENE :: Dict{String, Vector{Float64}}        - catena MCMC post label-switching (lunghezza S)
    #   "μ_$(k)_$(j)"                :: Vector{Float64}   - k=cluster vero, j=1:p
    #   "η_$(k)_$(j)"                :: Vector{Float64}   - k=cluster vero, j=1:p
    #   "Σ_$(k)_$(r)$(c)"            :: Vector{Float64}   - k=cluster vero, (r,c) triangolo superiore di Σ, r,c=1:p
    #   "ρ_$(k)"                     :: Vector{Float64}   - k=cluster vero
    #   "τ_$(k)"                     :: Vector{Float64}   - k=cluster vero
    #   "β_$(k)_$(j)"                :: Vector{Float64}   - k=cluster vero, j=1:l
    #   "α_$(k)_$(h)_$(j)"           :: Vector{Float64}   - k=stato partenza vero, h=stato arrivo vero (h≠k), j=1:m
    #   "τμ_$(k)_$(j)"               :: Vector{Float64}   - τ·μ[j], k=cluster vero, j=1:p
    #   "1mρμ_$(k)_$(j)"             :: Vector{Float64}   - (1-ρ)·μ[j], k=cluster vero, j=1:p
    #   "1mρτ_$(k)"                  :: Vector{Float64}   - (1-ρ)·τ, k=cluster vero
    #   "1mρτμ_$(k)_$(j)"            :: Vector{Float64}   - (1-ρ)·τ·μ[j], k=cluster vero, j=1:p
    #   "ρη_$(k)_$(j)"               :: Vector{Float64}   - ρ·η[j], k=cluster vero, j=1:p

    # TRUE_VALS :: Dict{String, Float64}
    #   "μ_$(k)_$(j)"                :: Float64   - true value di μ[j] del cluster k
    #   "η_$(k)_$(j)"                :: Float64   - true value di η[j] del cluster k
    #   "Σ_$(k)_$(r)$(c)"            :: Float64   - true value di Σ[r,c] del cluster k
    #   "ρ_$(k)"                     :: Float64   - true value di ρ del cluster k
    #   "τ_$(k)"                     :: Float64   - true value di τ del cluster k
    #   "β_$(k)_$(j)"                :: Float64   - true value di β[j] del cluster k
    #   "α_$(k)_$(h)_$(j)"           :: Float64   - true value di α[k->h][j]

    # BIAS :: Dict{String, Float64}                - media catena - true value
    #   "μ_$(k)_$(j)"                :: Float64
    #   "η_$(k)_$(j)"                :: Float64
    #   "Σ_$(k)_$(r)$(c)"            :: Float64
    #   "ρ_$(k)"                     :: Float64
    #   "τ_$(k)"                     :: Float64
    #   "β_$(k)_$(j)"                :: Float64
    #   "α_$(k)_$(h)_$(j)"           :: Float64

    # IC :: Dict{String, Vector{Float64}}          - intervallo di credibilità al 95% [lower, upper]
    #   "μ_$(k)_$(j)"                :: Vector{Float64}
    #   "η_$(k)_$(j)"                :: Vector{Float64}
    #   "Σ_$(k)_$(r)$(c)"            :: Vector{Float64}
    #   "ρ_$(k)"                     :: Vector{Float64}
    #   "τ_$(k)"                     :: Vector{Float64}
    #   "β_$(k)_$(j)"                :: Vector{Float64}
    #   "α_$(k)_$(h)_$(j)"           :: Vector{Float64}

    # Qv :: Dict{String, Float64}                  - quantile empirico del valore vero nella posteriore (PIT)
    #   "μ_$(k)_$(j)"                :: Float64
    #   "η_$(k)_$(j)"                :: Float64
    #   "Σ_$(k)_$(r)$(c)"            :: Float64
    #   "ρ_$(k)"                     :: Float64
    #   "τ_$(k)"                     :: Float64
    #   "β_$(k)_$(j)"                :: Float64
    #   "α_$(k)_$(h)_$(j)"           :: Float64

    # Ess :: Dict{String, Float64}                  - Effective Sample Size via IACT
    #   "μ_$(k)_$(j)"                :: Float64
    #   "η_$(k)_$(j)"                :: Float64
    #   "Σ_$(k)_$(r)$(c)"            :: Float64
    #   "ρ_$(k)"                     :: Float64
    #   "τ_$(k)"                     :: Float64
    #   "β_$(k)_$(j)"                :: Float64
    #   "α_$(k)_$(h)_$(j)"           :: Float64
# ============================================================

# OK
# 0000. SAVE AGGREGATES - START

    nome_file = joinpath(percorso_out, "returns_agg.jld2")
    
    @save nome_file SCALARI CATENE TRUE_VALS BIAS IC Qv Ess

    println("Salvato in: ", nome_file)

# 0000. SAVE AGGREGATES - END