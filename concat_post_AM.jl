# ============================================================
# concat_post_AM.jl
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

    seed_dati        :: Int64 = 1
    T                :: Int64 = 2000
    M                :: Int64 = 12
    K                :: Int64 = 4
    iter             :: Int64 = 200000

    difficolta_dwell :: Bool  = false
    flag_hsmm        :: Bool  = false
    flag_cov         :: Bool  = true

    base_percorso_out = joinpath(dir, "NP_NH_HSMM_outs")
    base_percorso_pdf = joinpath(dir, "NP_NH_HSMM_PDFs/concat")

# ============================================================
# B. RICERCA CARTELLE CORRISPONDENTI
# ============================================================

    stable_core = "_T$(T)_M$(M)_K$(K)_it$(Int(iter/1000))k_$(Int(difficolta_dwell))$(Int(flag_hsmm))$(Int(flag_cov))_"

    all_folders = sort(filter(
        f -> isdir(joinpath(base_percorso_out, f)) &&
             startswith(f, "s$(seed_dati)_")       &&
             contains(f, stable_core),
        readdir(base_percorso_out)
    ))

    @assert !isempty(all_folders) "Nessuna cartella trovata per seed_dati=$(seed_dati) con core $(stable_core)"
    println("Run trovati ($(length(all_folders))):")
    for f in all_folders
        println("  ", f)
    end

# ============================================================
# C. CARICAMENTO ENTITA' COMUNI (prese dalla prima run)
# ============================================================

    first_path = joinpath(base_percorso_out, first(all_folders), "returns.jld2")
    @assert isfile(first_path) "returns.jld2 non trovato in $(first(all_folders))"

    @load first_path p l m S burnin thin step Distr_true Cluster_true idx_miss_mcmc ind_miss_x_true ind_miss_z_true link_z_to_x mappa mappa_inv
    
    E      = Cluster_true.E

    println("\nStruttura caricata. T=$(T), M=$(M), K=$(K), p=$(p), l=$(l), m=$(m), E=$(E), S_per_catena=$(S)")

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

    # Costruzione out_ls concatenato, dove con S_tot è la somma delle iterazioni MCMC delle varie inizializzazioni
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

# OK
# 0. PARAMETRI - START

    # Numero di samples
    S_single = S
    S        = size(out_ls.u, 2)
    println("\nS per catena: $(S_single)  |  S totale: $(S)  |  Catene: $(n_loaded)")

    # Flags
    flag_plot        :: Bool    = true    # false -> calcola tutte le quantità aggregate ma non genera plot né PDF
    flag_delete_pngs :: Bool    = true    # true  -> cancella i PNG dopo aver creato il PDF (ignorato se flag_plot=false)
    bool_filter      :: Bool    = false
    folder_name = "AGG_s$(seed_dati)_T$(T)_M$(M)_K$(K)_it$(Int(iter/1000))k_$(n_loaded)chains_$(Int(difficolta_dwell))$(Int(flag_hsmm))$(Int(flag_cov))"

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
        # Hellinger, log-verosimiglianza e PPC producono comunque i loro PNG: li si manda in una cartella temporanea
        percorso_pdf = mktempdir()
    end

    # Quantità vere
    u_true = Cluster_true.u

# 0. PARAMETRI - END

# OK
# 1. MinVI - START

    # --- Stack u_0 come riga extra in cima a u per garantire coerenza del mapping ---
    u_true_stack = vcat([Cluster_true.u_0], u_true)                # (T+1)-vettore
    u_chain_stack = vcat(out_ls.u_0', out_ls.u)                    # (T+1) × S matrice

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
    out_ls = NP_NH_HSMM_mcmc.apply_label_switching(out_ls, u_est_sort)
    println(">>> Label switching completato.")

# 3. LABEL SWITCHING - END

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
    RHAT        = Dict{String, Float64}()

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
            RHAT[key]      = NaN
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
            RHAT[key]      = NaN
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
            RHAT[key]      = NaN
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
        RHAT[key]      = NaN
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
        RHAT[key]      = NaN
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
            RHAT[key]      = NaN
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
                RHAT[key]      = NaN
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
        RHAT[key]      = NaN
        for j in 1:p
            for pfx in ["τμ", "1mρμ", "1mρτμ", "ρη"]
                key = "$(pfx)_$(k)_$(j)"
                CATENE[key]    = fill(NaN, S)
                TRUE_VALS[key] = NaN
                BIAS[key]      = NaN
                IC[key]        = [NaN, NaN]
                Qv[key]        = NaN
                Ess[key]       = NaN
                RHAT[key]      = NaN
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

        # Heatmap delle occupazioni N_k lungo la catena (dopo il label switching)
        push!(all_plots, NP_NH_HSMM_mcmc.plot_N_k_chain_heatmap(out_ls.N_k_out, percorso_pdf, "heatmap_chain_N_k_postls.png"; title_str = "Occupancy of each component along the chain (after label switching)"))

        # Heatmap delle allocazioni u lungo la catena: ordine temporale naturale e istanti ordinati per stato vero
        cluster_order_true = u_true !== nothing ? sortperm(u_true, alg = MergeSort) : sortperm(u_est_sort, alg = MergeSort)
        push!(all_plots, NP_NH_HSMM_mcmc.plot_u_chain_heatmap(out_ls.u, percorso_pdf, "heatmap_chain_u_nat_postls.png"; title_str = "Allocation of each time step along the chain (after label switching)"))
        push!(all_plots, NP_NH_HSMM_mcmc.plot_u_chain_heatmap(out_ls.u, percorso_pdf, "heatmap_chain_u_true_postls.png"; title_str = "Allocation along the chain, time steps sorted by true regime", order_idx = cluster_order_true, ylab = "Time index (sorted by true regime)"))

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
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "mu_$(kt)_$(j)", "mu[$(j)], regime $(kt)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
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
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "eta_$(kt)_$(j)", "eta[$(j)], regime $(kt)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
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
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "$(stem)_$(kt)", "$(lab), regime $(kt)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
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
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "Sigma_$(kt)_$(r)$(c)", "Sigma[$(r),$(c)], regime $(kt)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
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
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "$(stem)_$(kt)", "$(lab), regime $(kt)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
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
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, stem, lab; ess = ess_val, rhat = get(RHAT, key, NaN)))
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
                append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "beta_$(kt)_$(j)", "beta[$(j)], regime $(kt)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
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
                    append!(all_plots, NP_NH_HSMM_mcmc.param_diag_plots(chain, v_true, percorso_pdf, "alpha_$(kt)_$(ht)_$(j)", "alpha[$(j)]: $(kt) to $(ht) minus $(ref)"; ess = ess_val, rhat = get(RHAT, key, NaN)))
                end
            end
        end
    end

    # CRITERIO PREDITTIVO - START
        # Effetto di ciascun coefficiente horseshoe sulle probabilità di transizione (cfr. kl_rimozione_regime! in plot_functions).
        # Per ogni regime vero stimato h e ogni coefficiente θ, campione per campione, con stati, dwell-time e covariate (anche imputate)
        # del campione stesso:
        #   KL_θ = Σ_{t: u_{t-1}=h} KL(p_t || p_t^(-θ))                                  (perdita attesa, in nat, togliendo θ)
        #   LR_θ = Σ_{t: u_{t-1}=h} [log p_t(h → u_t) - log p_t^(-θ)(h → u_t)]          (perdita realizzata)
        # KL_TRUE / LR_TRUE: le stesse quantità con parametri, stati e covariate veri.
        # Chiavi come in CATENE (β_k_j, α_k_h_j) più βcov_k, αcov_k_j, αall_k (famiglie intere), nh_k (covariate in hazard e transizioni), hmm_k (tutto, dwell compreso); NT_RIM["k"]: transizioni da k per campione.
        KL_RIM  = Dict{String, Vector{Float64}}()
        LR_RIM  = Dict{String, Vector{Float64}}()
        NT_RIM  = Dict{String, Vector{Float64}}()
        KL_TRUE = Dict{String, Float64}()
        LR_TRUE = Dict{String, Float64}()

        x_true_mat   = reduce(hcat, Cluster_true.x)        # (l, T)
        z_true_mat   = reduce(hcat, Cluster_true.z)        # (m, T)
        K_matched_kl = sort(unique([full_mapping[k] for k in K_used_est if full_mapping[k] ∈ K_used_true]))
        a_kl, a2_kl  = zeros(M), zeros(M)

        t_kl = time()
        for kt in K_matched_kl

            # Contrasti delle transizioni come in CATENE: riferimento da _alpha_ref, solo destinazioni vere stimate
            ref_kl       = NP_NH_HSMM_mcmc._alpha_ref(kt, K_used_true)
            ref_kl       = (ref_kl === nothing || ref_kl ∉ K_matched_kl) ? nothing : ref_kl
            contrasti_kl = ref_kl === nothing ? Tuple{Int, Int}[] : [(ht, mappa_inv[ht]) for ht in K_matched_kl if ht != kt && ht != ref_kl]

            chiavi_kl, specs_kl = NP_NH_HSMM_mcmc.kl_specs_regime(mappa_inv[kt], l, m, contrasti_kl, ref_kl)
            isempty(specs_kl) && continue

            # Catena
            res_kl = NP_NH_HSMM_mcmc.kl_rimozione_catena(out_ls, kt, specs_kl)
            for (c, key) in enumerate(chiavi_kl)
                KL_RIM[key] = res_kl.KL[c, :]
                LR_RIM[key] = res_kl.LR[c, :]
            end
            NT_RIM["$(mappa_inv[kt])"] = Float64.(res_kl.nT)

            # Valori veri
            kl_v = zeros(length(specs_kl))
            lr_v = zeros(length(specs_kl))
            n_v  = NP_NH_HSMM_mcmc.kl_rimozione_regime!(kl_v, lr_v, specs_kl, kt, Cluster_true.β[kt], reshape(Cluster_true.α[kt], m, M),
                                                        x_true_mat, z_true_mat, Cluster_true.u, Cluster_true.u_0, K_active_true, a_kl, a2_kl)
            for (c, key) in enumerate(chiavi_kl)
                KL_TRUE[key] = n_v > 0 ? kl_v[c] : NaN
                LR_TRUE[key] = n_v > 0 ? lr_v[c] : NaN
            end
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
                    "$(P >= P_RIL_KL ? "rilevante " : "collassato") $(rel ? "(log100 & 5%)" : "(log100)     ")   KL vero = $(round(get(KL_TRUE, key, NaN), sigdigits = 3))")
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
                    "$(P >= P_RIL_KL ? "rilevante " : "collassato")   KL vero = $(round(sum(get(KL_TRUE, key, NaN) for key in chiavi_q) / length(chiavi_q), sigdigits = 3))")
        end
    # CRITERIO PREDITTIVO - END

    # COMPONENT HORSESHOE - START
        # τ² dell'horseshoe per ciascun effetto: nessun valore vero e nessun IC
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

        append!(all_plots, NP_NH_HSMM_mcmc.plot_alpha_by_K(out_ls, percorso_pdf; K_used_true = K_used_true, threshold = 0.10, α_true = Cluster_true.α, level = 0.95, chain_lengths = [length(ls_K_out[i]) for i in 1:n_loaded], chains_α_sep = ls_α, chains_K_sep = ls_K_out, n_trans_chain = n_chain_alpha))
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

    percorso_out = joinpath(base_percorso_out, "concat", folder_name)
    mkpath(percorso_out)
    
    nome_file = joinpath(percorso_out, "returns_agg.jld2")
    
    # Moda a posteriori di ogni catena (KDE con banda nrd0, come in density_plot); NaN per le catene non riempite
    MODE = Dict{String, Float64}(key => NP_NH_HSMM_mcmc.posterior_mode(ch) for (key, ch) in CATENE)

    # Catene di K, C e N_k lette da aggregate_post_AM
    K_out_concat   = Int.(out_ls.K_out)
    C_out_concat   = Int.(out_ls.C_out)
    N_k_out_concat = Matrix{Int64}(out_ls.N_k_out)

    @save nome_file SCALARI CATENE TRUE_VALS BIAS IC Qv Ess RHAT MODE K_out_concat C_out_concat N_k_out_concat KL_RIM LR_RIM NT_RIM KL_TRUE LR_TRUE
    println("Salvato in: ", nome_file)

# 0000. SAVE AGGREGATES - END