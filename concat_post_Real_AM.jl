# ============================================================
# concat_post_Real_AM.jl
# ============================================================
dir = joinpath(@__DIR__, "NP_NH_HSMM")

using Pkg
Pkg.activate(joinpath(dir, "NP_NH_HSMM_scripts"))

using Revise
using Distributions
using RCall
using JLD2
include(joinpath(dir, "NP_NH_HSMM_scripts", "NP_NH_HSMM_returns_io.jl"))
using NP_NH_HSMM_mcmc
using Statistics

# Default dei grafici per questo script (ogni chiamata può sovrascriverli con gen_pdf = ..., flag_title = ...)
NP_NH_HSMM_mcmc.set_plot_config!(gen_pdf = false, flag_title = true)

# ============================================================
# A. PARAMETRI DI RICERCA
# ============================================================
    
    dataset_name     = "RedFox"
    individuo_target = "S18F02"
    M                :: Int64 = 12
    iter             :: Int64 = 200000
    subsample_step   :: Int64 = 1

    all_covariate_cols = [:temperature, :wind_speed, :radiation, :cloud_cover, :day_night, :water_dist]
    covariate_cols     = [:temperature, :radiation, :day_night, :water_dist]
    covariate_string   = join([c in covariate_cols ? "1" : "0" for c in all_covariate_cols])

    tag         = "$(dataset_name) $(individuo_target)"
    cov_names_β = vcat(["Intercept", "Dwell time"], replace.(string.(covariate_cols), "_" => " "))   # nomi in inglese: finiscono nei grafici
    cov_names_α = vcat(["Intercept"], replace.(string.(covariate_cols), "_" => " "))

    base_percorso_out = joinpath(dir, "NP_NH_HSMM_outs/")
    base_percorso_pdf = joinpath(dir, "NP_NH_HSMM_PDFs/concat")

# ============================================================
# B. RICERCA CARTELLE CORRISPONDENTI
# ============================================================

    stable_core = "_M$(M)_it$(Int(iter/1000))k_"

    all_folders = sort(filter(
        f -> isdir(joinpath(base_percorso_out, f)) &&
             startswith(f, "REAL_$(dataset_name)$(individuo_target)_$(subsample_step)_$(covariate_string)_") &&
             contains(f, stable_core),
        readdir(base_percorso_out)
    ))

    @assert !isempty(all_folders) "Nessuna cartella trovata per individuo_target=$(individuo_target) con core $(stable_core)"
    println("Run trovati ($(length(all_folders))):")
    for f in all_folders
        println("  ", f)
    end

# ============================================================
# C. CARICAMENTO ENTITA' COMUNI (prese dalla prima run)
# ============================================================

    first_path = joinpath(base_percorso_out, first(all_folders), "returns.jld2")
    @assert isfile(first_path) "returns.jld2 non trovato in $(first(all_folders))"

    @load first_path p l m S burnin thin idx_miss_mcmc ind_miss_x_true ind_miss_z_true link_z_to_x e_true Distr_true

    E      = 2

    println("\nStruttura caricata. M=$(M), p=$(p), l=$(l), m=$(m), E=$(E), S_per_catena=$(S)")

# ============================================================
# D. CARICAMENTO E CONCATENAZIONE DI out_ls E out TRA RUN
# ============================================================

    ls_μ            = Array{Float64,3}[]
    ls_η            = Array{Float64,3}[]
    ls_Σ            = Array{Float64,4}[]
    ls_ρ            = Matrix{Float64}[]
    ls_τ            = Matrix{Float64}[]
    ls_φ0           = Vector{Float64}[]
    ls_y            = Array{Float64,3}[]
    ls_u            = Matrix{Int64}[]
    ls_u_0          = Vector{Int64}[]
    ls_x            = Array{Float64,3}[]
    ls_z            = Array{Float64,3}[]
    ls_β            = Array{Float64,3}[]
    ls_α            = Array{Float64,4}[]
    ls_idx_K_out    = Matrix{Bool}[]
    ls_N_k_out      = Matrix{Int64}[]
    ls_K_out        = Vector{Int64}[]
    ls_C_out        = Vector{Int64}[]
    ls_τ_quadro_out = Matrix{Float64}[]

    # Accumulo scalari computazionali
    scalari_time_s          = Float64[]
    scalari_alloc_K         = Float64[]
    scalari_memory_GiB      = Float64[]
    scalari_r_Split         = Float64[]
    scalari_r_Merge         = Float64[]
    scalari_r_u_MH          = Float64[]
    scalari_r_ρ_MH          = Float64[]
    scalari_r_φ0_MH         = Float64[]
    scalari_r_missing_MH    = Float64[]
    scalari_r_missing_cov_MH = Float64[]

    n_loaded :: Int64 = 0
    for folder in all_folders
        path = joinpath(base_percorso_out, folder, "returns.jld2")
        if !isfile(path)
            @warn "returns.jld2 non trovato in $folder — skip"
            continue
        end

        # out_ls dal formato compatto ("out_ls_c") o pieno ("out_ls", file vecchi): in entrambi i casi lo stesso NamedTuple di prima
        out_ls = carica_out_ls(path)
        @load path out_time_s out_alloc_K out_memory_GiB out_r_Split out_r_Merge out_r_u_MH out_r_ρ_MH out_r_φ0_MH out_r_missing_MH out_r_missing_cov_MH

        push!(ls_μ,            out_ls.μ)
        push!(ls_η,            out_ls.η)
        push!(ls_Σ,            out_ls.Σ)
        push!(ls_ρ,            out_ls.ρ)
        push!(ls_τ,            out_ls.τ)
        push!(ls_φ0,           out_ls.φ0)
        push!(ls_y,            out_ls.y)
        push!(ls_u,            out_ls.u)
        push!(ls_u_0,          out_ls.u_0)
        push!(ls_x,            out_ls.x)
        push!(ls_z,            out_ls.z)
        push!(ls_β,            out_ls.β)
        push!(ls_α,            out_ls.α)
        push!(ls_idx_K_out,    out_ls.idx_K_out)
        push!(ls_N_k_out,      out_ls.N_k_out)
        push!(ls_K_out,        out_ls.K_out)
        push!(ls_C_out,        out_ls.C_out)
        push!(ls_τ_quadro_out, out_ls.τ_quadro_out)

        push!(scalari_time_s,           out_time_s)
        push!(scalari_alloc_K,          out_alloc_K)
        push!(scalari_memory_GiB,       out_memory_GiB)
        push!(scalari_r_Split,          out_r_Split)
        push!(scalari_r_Merge,          out_r_Merge)
        push!(scalari_r_u_MH,           out_r_u_MH)
        push!(scalari_r_ρ_MH,           out_r_ρ_MH)
        push!(scalari_r_φ0_MH,          out_r_φ0_MH)
        push!(scalari_r_missing_MH,     out_r_missing_MH)
        push!(scalari_r_missing_cov_MH, out_r_missing_cov_MH)

        global n_loaded = n_loaded + 1
        println("Caricato: $folder")
    end

    @assert n_loaded > 0 "Nessun run caricato correttamente"

    # Costruzione out_ls concatenato
    out_ls = (
        μ            = cat(ls_μ...,   dims=3),    # (p,     M,    S_tot)
        Σ            = cat(ls_Σ...,   dims=4),    # (p, p,  M,    S_tot)
        η            = cat(ls_η...,   dims=3),    # (p,     M,    S_tot)
        ρ            = hcat(ls_ρ...),             # (M,     S_tot)
        τ            = hcat(ls_τ...),             # (M,     S_tot)
        φ0           = vcat(ls_φ0...),            # (S_tot,)
        y            = cat(ls_y...,   dims=3),    # (p, T, S_tot)
        u            = hcat(ls_u...),             # (T,     S_tot)
        u_0          = vcat(ls_u_0...),           # (S_tot,)
        x            = cat(ls_x...,   dims=3),    # (l, T, S_tot)
        z            = cat(ls_z...,   dims=3),    # (m, T, S_tot)
        β            = cat(ls_β...,   dims=3),    # (l,     M,    S_tot)
        α            = cat(ls_α...,   dims=4),    # (m, M, M, S_tot)
        idx_K_out    = hcat(ls_idx_K_out...),     # (M,     S_tot)
        N_k_out      = hcat(ls_N_k_out...),       # (M,     S_tot)
        K_out        = vcat(ls_K_out...),         # (S_tot,)
        C_out        = vcat(ls_C_out...),         # (S_tot,)
        τ_quadro_out = hcat(ls_τ_quadro_out...),  # (E,     S_tot)
    )

    # Costruzione out (pre-ls)
    # φ0 non è dipendente dallo stato e quindi NON entra nel label switching: vive solo qui.
    out = (
        time_s            = sum(scalari_time_s),
        alloc_K           = mean(scalari_alloc_K),
        memory_GiB        = sum(scalari_memory_GiB),
        r_Split           = mean(scalari_r_Split),
        r_Merge           = mean(scalari_r_Merge),
        r_u_MH            = mean(scalari_r_u_MH),
        r_ρ_MH            = mean(scalari_r_ρ_MH),
        r_φ0_MH           = mean(scalari_r_φ0_MH),
        r_missing_MH      = mean(scalari_r_missing_MH),
        r_missing_cov_MH  = mean(scalari_r_missing_cov_MH),
    )

    S_single = S
    S        = size(out_ls.u, 2)
    println("\nS per catena: $(S_single)  |  S totale: $(S)  |  Catene: $(n_loaded)")

# 0. PARAMETRI E NAMING - START

    T = size(out_ls.u)[1]

    # Flags
    flag_plot        :: Bool    = true    # false -> calcola tutte le quantità aggregate ma non genera plot né PDF
    flag_delete_pngs :: Bool    = true    # true  -> cancella i PNG dopo aver creato il PDF (ignorato se flag_plot=false)
    percorso_pdf     :: String  = ""
    folder_name = "AGG_REAL_$(dataset_name)$(individuo_target)_$(subsample_step)_T$(T)_M$(M)_it$(Int(iter/1000))k"
    
    # PERCORSO E PDF
    if flag_plot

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
        # PPC produce comunque i suoi PNG: li si manda in una cartella temporanea
        percorso_pdf = mktempdir()
    end

# 0. PARAMETRI E NAMING - END

# OK
# 1. MinVI - START

    # --- Stack u_0 come riga extra in cima a u per garantire coerenza del mapping ---
    u_chain_stack = vcat(out_ls.u_0', out_ls.u)                    # (T+1) × S matrice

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
    out_ls = NP_NH_HSMM_mcmc.apply_label_switching(out_ls, u_est)
    println(">>> Label switching completato.")

# 3. LABEL SWITCHING - END

# OK
# 000. INIZIALIZZAZIONE OGGETTI AGGREGATI - START

    # Oggetti per analisi aggregate:
    SCALARI     = Dict{String, Real}()
    CATENE      = Dict{String, Vector{Float64}}()
    Ess         = Dict{String, Float64}()
    RHAT        = Dict{String, Float64}()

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

    # CATENE, Ess, RHAT - μ (attrattore BRW)
    for k in 1:K_est
        for j in 1:p
            key = "μ_$(k)_$(j)"
            CATENE[key]    = fill(NaN, S)
            Ess[key]       = NaN
            RHAT[key]      = NaN
        end
    end

    # CATENE, Ess, RHAT - η (persistenza direzionale CRW)
    for k in 1:K_est
        for j in 1:p
            key = "η_$(k)_$(j)"
            CATENE[key]    = fill(NaN, S)
            Ess[key]       = NaN
            RHAT[key]      = NaN
        end
    end

    # CATENE, Ess, RHAT - Σ (triangolo superiore)
    for k in 1:K_est
        for r in 1:p, c in 1:p
            c < r && continue
            key = "Σ_$(k)_$(r)$(c)"
            CATENE[key]    = fill(NaN, S)
            Ess[key]       = NaN
            RHAT[key]      = NaN
        end
    end

    # CATENE, Ess, RHAT - ρ (peso BRW/CRW)
    for k in 1:K_est
        key = "ρ_$(k)"
        CATENE[key]    = fill(NaN, S)
        Ess[key]       = NaN
        RHAT[key]      = NaN
    end

    # CATENE, Ess, RHAT - τ (forza di attrazione)
    for k in 1:K_est
        key = "τ_$(k)"
        CATENE[key]    = fill(NaN, S)
        Ess[key]       = NaN
        RHAT[key]      = NaN
    end

    # CATENE, Ess, RHAT - β
    for k in 1:K_est
        for j in 1:l
            key = "β_$(k)_$(j)"
            CATENE[key]    = fill(NaN, S)
            Ess[key]       = NaN
            RHAT[key]      = NaN
        end
    end

    # CATENE, Ess, RHAT - α
    for k in 1:K_est
        for h in 1:K_est
            h == k && continue
            for j in 1:m
                key = "α_$(k)_$(h)_$(j)"
                CATENE[key]    = fill(NaN, S)
                Ess[key]       = NaN
                RHAT[key]      = NaN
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

    # CATENE, Ess, RHAT - prodotti: τμ, (1-ρ)μ, (1-ρ)τ, (1-ρ)τμ, ρη
    for k in 1:K_est
        key = "1mρτ_$(k)"
        CATENE[key] = fill(NaN, S)
        Ess[key]    = NaN
        RHAT[key]   = NaN
        for j in 1:p
            for pfx in ["τμ", "1mρμ", "1mρτμ", "ρη"]
                key = "$(pfx)_$(k)_$(j)"
                CATENE[key] = fill(NaN, S)
                Ess[key]    = NaN
                RHAT[key]   = NaN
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

# 000. INIZIALIZZAZIONE OGGETTI AGGREGATI - END

# OK
# 0000. CALCOLO RHAT - START

    # R-hat è l'unica quantità che richiede le catene SEPARATE, si leggono da returns_agg.jld2
    runs_catene = Vector{Dict{String,Vector{Float64}}}()

    for folder in all_folders
        path_agg = joinpath(base_percorso_out, folder, "returns_agg.jld2")
        !isfile(path_agg) && continue

        local CATENE
        @load path_agg CATENE
        push!(runs_catene, CATENE)
    end

    SOGLIA_R_hat = 1.01
    if length(runs_catene) ≥ 2

        # Solo le chiavi presenti in TUTTI i run: se una catena ha perso un cluster, la chiave corrispondente manca e il confronto non avrebbe senso.
        chiavi_comuni = intersect([Set(keys(r)) for r in runs_catene]...)

        for key in chiavi_comuni
            RHAT[key] = NP_NH_HSMM_mcmc.gelman_rubin([r[key] for r in runs_catene])
        end

        println("\n===== GELMAN-RUBIN R-hat (soglia $(SOGLIA_R_hat)) =====")
        println("  Catene confrontate: $(length(runs_catene))  |  Parametri comuni: $(length(chiavi_comuni))")
        global n_warn = 0
        for (key, rhat) in sort(collect(RHAT))
            isnan(rhat) && continue
            flag = rhat > SOGLIA_R_hat ? "  ⚠️  NON CONVERGENTE" : ""
            rhat > SOGLIA_R_hat && (global n_warn += 1)
            println("  $key : $(round(rhat, digits=4))$flag")
        end
        println("Parametri fuori soglia: $n_warn / $(length(chiavi_comuni))")
        n_warn > 0 && println("\n⚠️  Ispezionare manualmente le catene fuori soglia prima di interpretare i risultati.")
    else
        @warn "Meno di 2 run con returns_agg.jld2: R-hat non calcolabile."
    end

# 0000. CALCOLO RHAT - END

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

        # Heatmap delle allocazioni u lungo la catena: ordine temporale naturale e istanti ordinati per stato minVI
        cluster_order_est = sortperm(u_est, alg = MergeSort)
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

    # CRITERIO PREDITTIVO - START
        # Effetto di ciascun coefficiente horseshoe sulle probabilità di transizione (cfr. kl_rimozione_regime! in plot_functions).
        # Per ogni regime stimato h e ogni coefficiente θ, campione per campione, con stati, dwell-time e covariate (anche imputate)
        # del campione stesso:
        #   KL_θ = Σ_{t: u_{t-1}=h} KL(p_t || p_t^(-θ))                                  (perdita attesa, in nat, togliendo θ)
        #   LR_θ = Σ_{t: u_{t-1}=h} [log p_t(h → u_t) - log p_t^(-θ)(h → u_t)]          (perdita realizzata)
        # Chiavi come in CATENE (β_k_j, α_k_h_j) più βcov_k, αcov_k_j, αall_k (famiglie intere), nh_k (covariate in hazard e transizioni), hmm_k (tutto, dwell compreso); NT_RIM["k"]: transizioni da k per campione.
        KL_RIM = Dict{String, Vector{Float64}}()
        LR_RIM = Dict{String, Vector{Float64}}()
        NT_RIM = Dict{String, Vector{Float64}}()

        K_sorted_kl = sort(K_used_est)

        t_kl = time()
        for k in K_sorted_kl

            # Contrasti delle transizioni come in CATENE: riferimento da _alpha_ref sugli stati minVI attivi
            ref_kl       = NP_NH_HSMM_mcmc._alpha_ref(k, K_sorted_kl)
            contrasti_kl = ref_kl === nothing ? Tuple{Int, Int}[] : [(h, h) for h in K_sorted_kl if h != k && h != ref_kl]

            chiavi_kl, specs_kl = NP_NH_HSMM_mcmc.kl_specs_regime(k, l, m, contrasti_kl, ref_kl)
            isempty(specs_kl) && continue

            res_kl = NP_NH_HSMM_mcmc.kl_rimozione_catena(out_ls, k, specs_kl)
            for (c, key) in enumerate(chiavi_kl)
                KL_RIM[key] = res_kl.KL[c, :]
                LR_RIM[key] = res_kl.LR[c, :]
            end
            NT_RIM["$(k)"] = Float64.(res_kl.nT)
        end

        # Sintesi con la regola della Sezione 14 del supplementary: θ rilevante se P(KL_θ >= max{log 100, 0.05 L0} | y) >= 1/2, con la
        # soglia campione per campione e L0 = hmm_k (tutti i coefficienti horseshoe del regime). La soglia relativa vale per il dwell
        # (β_k_2) e le covariate (nh_k), che hanno L0 sulla stessa riga; per gli altri coefficienti si usa solo log 100.
        # Solo stampa: le decisioni ufficiali sono in aggregate_post_AM (simulazioni) e in decision_Real (dati reali).
        D_STAR_KL, EPS_KL, P_RIL_KL = log(100), 0.05, 0.5
        regime_kl(key)  = (mm = match(r"_(\d+)", key); mm === nothing ? 0 : parse(Int, mm[1]))
        soglia_kl_s(L0) = isfinite(L0) ? max(D_STAR_KL, EPS_KL * L0) : D_STAR_KL

        # OK
        function p_ril_kl(c::AbstractVector, c0)::Float64
            """
            P(rilevante | y): quota di campioni (con perdita finita) in cui KL^(s) >= max{log 100, 0.05 L0^(s)} (c0 = nothing: log 100).
            """
            n, ok = 0, 0
            for s in eachindex(c)
                isfinite(c[s]) || continue
                n  += 1
                ok += (c[s] >= (c0 === nothing ? D_STAR_KL : soglia_kl_s(c0[s])))
            end
            return n > 0 ? ok / n : NaN
        end

        # OK
        function media_regimi_kl(chiavi::Vector{String})::Vector{Float64}
            """
            Perdita media per regime, campione per campione: un regime non visitato nel campione (NaN) contribuisce 0.
            """
            t = zeros(length(KL_RIM[chiavi[1]]))
            for key in chiavi, s in eachindex(t)
                c_s = KL_RIM[key][s]
                isfinite(c_s) && (t[s] += c_s)
            end
            return t ./ length(chiavi)
        end

        println("\n===== CRITERIO PREDITTIVO: rilevante se P(KL >= max{log 100, 5% L0} | y) >= 1/2 ($(round(time() - t_kl, digits = 1))s) =====")
        for key in sort(collect(keys(KL_RIM)))
            v = filter(isfinite, KL_RIM[key])
            isempty(v) && continue
            rel = occursin(r"^(β_\d+_2|nh_\d+)$", key)
            P   = p_ril_kl(KL_RIM[key], rel ? get(KL_RIM, "hmm_$(regime_kl(key))", nothing) : nothing)
            println("  $(rpad(key, 14)) E[KL|y] = $(rpad(round(mean(v), sigdigits = 3), 10)) P(ril|y) = $(rpad(round(P, digits = 3), 6)) ",
                    "$(P >= P_RIL_KL ? "rilevante " : "collassato") $(rel ? "(log100 & 5%)" : "(log100)     ")")
        end

        # Modello intero: perdite medie per regime, campione per campione (anche L0); soglia max{log 100, 5% L0 medio} nel campione
        chiavi_l0 = [key for key in keys(KL_RIM) if occursin(r"^hmm_\d+$", key)]
        tot_l0    = isempty(chiavi_l0) ? nothing : media_regimi_kl(chiavi_l0)
        for (nome_q, patt_q) in (("dwell-time (ψ, tutti i regimi)", r"^β_\d+_2$"), ("covariate (nh, tutti i regimi)", r"^nh_\d+$"))
            chiavi_q = [key for key in keys(KL_RIM) if occursin(patt_q, key)]
            isempty(chiavi_q) && continue
            tot_q = media_regimi_kl(chiavi_q)
            P     = p_ril_kl(tot_q, tot_l0)
            println("  MODELLO $(rpad(nome_q, 32)) E[KL|y]/K = $(rpad(round(mean(tot_q), sigdigits = 3), 10)) P(ril|y) = $(rpad(round(P, digits = 3), 6)) ",
                    "$(P >= P_RIL_KL ? "rilevante " : "collassato")")
        end
    # CRITERIO PREDITTIVO - END

    # COMPONENT HORSESHOE - START
        # τ² dell'horseshoe per ciascun effetto: nessun IC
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

    percorso_out = joinpath(base_percorso_out, "concat", folder_name)
    mkpath(percorso_out)

    nome_file = joinpath(percorso_out, "returns_agg.jld2")
    
    MODE = Dict{String, Float64}(key => NP_NH_HSMM_mcmc.posterior_mode(ch) for (key, ch) in CATENE)

    @save nome_file SCALARI CATENE Ess RHAT MODE KL_RIM LR_RIM NT_RIM
    println("Salvato in: ", nome_file)

# 0000. SAVE AGGREGATES - END