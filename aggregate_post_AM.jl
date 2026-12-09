# ============================================================
# aggregate_post_AM.jl
# ============================================================
dir = joinpath(@__DIR__, "NP_NH_HSMM")

using Pkg
Pkg.activate(joinpath(dir, "NP_NH_HSMM_scripts"))

using Revise
using Distributions
using RCall
using JLD2
using NP_NH_HSMM_mcmc
using Statistics

NP_NH_HSMM_mcmc.set_plot_config!(gen_pdf = false, flag_title = true)

base_percorso_out_concat :: String = joinpath(dir, "NP_NH_HSMM_outs/concat/")

# ----------------------------------------------------------------
# REGOLA 1: ROPE SUI COEFFICIENTI (scala dei parametri)
# ----------------------------------------------------------------
# Un coefficiente è collassato se P(|θ| < ε | y) ≥ P_SOGLIA, rilevante se P(|θ| ≥ ε | y) ≥ P_SOGLIA, indeterminato altrimenti.
# ε (Kruschke 2018; Makowski et al. 2019): un effetto è trascurabile se una deviazione standard della covariata sposta la variabile
# latente del link di meno di 0.1 deviazioni standard del suo rumore. Rumore di Gumbel per il cloglog (hazard): sd = π/√6;
# rumore logistico per i contrasti del softmax (transizioni): sd = π/√3. Le covariate simulate sono N(0, 1), già standardizzate.
# Dwell-time: non standardizzato; si giudica Δ = ψ · E[D] (cfr. effetto_dwell), perché la deviazione standard del dwell-time
# trascorso è circa la durata media del soggiorno E[D]; stessa soglia dell'hazard.
EPS_ROPE  = Dict(:psi => 0.1 * π / sqrt(6), :beta => 0.1 * π / sqrt(6), :alpha => 0.1 * π / sqrt(3))
P_SOGLIA  :: Float64 = 0.9      # p = 1 - κ: astenersi costa un decimo di un errore
FAM_ROPE  = (:psi, :beta, :alpha)
NOMI_ROPE = Dict(:psi => "dwell time (psi x E[D])", :beta => "beta (covariates, hazard)", :alpha => "alpha (covariates, transitions)")

# Formattazione delle sintesi ROPE
rope_fmt(x)    = isnan(x) ? "n/d" : string(round(x, sigdigits = 3))
rope_pct(v, c) = isempty(v) ? NaN : 100 * count(==(c), v) / length(v)
rope_q(v)      = isempty(v) ? "n/d" : "$(rope_fmt(quantile(v, 0.5))) [$(rope_fmt(quantile(v, 0.05))), $(rope_fmt(quantile(v, 0.95)))]"
ROPE_EPS_STR   = "eps = $(rope_fmt(EPS_ROPE[:beta])) for beta and for the dwell effect psi x E[D] (0.1 sd of the Gumbel error), $(rope_fmt(EPS_ROPE[:alpha])) for alpha (0.1 sd of the logistic error)"

# ----------------------------------------------------------------
# REGOLA 2: CRITERIO PREDITTIVO, REGOLA DI BERNARDO SULLA KL (scala delle probabilità di transizione)
# ----------------------------------------------------------------
# Perdita intrinseca: KL_θ = Σ_{t: u_{t-1}=h} KL(p_t || p_t senza θ), salvata da concat in KL_RIM (catene per campione).
# Regola di Bayes: θ collassato se E[KL_θ | y] < d* = log R, cioè se il modello completo non rende la sequenza degli stati
# almeno R volte più verosimile. Due soglie di riferimento (Bernardo): R = 10 (evidenza moderata) e R = 100 (evidenza forte).
# Due quantità, come negli scenari: dwell-time ("β_k_2", si toglie ψ_k) e covariate ("nh_k", si tolgono tutte le covariate
# esogene in hazard e transizioni). Modello intero: somma sui regimi campione per campione (ogni istante parte da un solo
# regime; un regime non visitato nel campione contribuisce 0), divisa per il numero di regimi (costo d* per regime).
# Sottomodello di un regime: (dwell rilevante?, covariate rilevanti?) -> HMM, HSMM, NH-HMM, NH-HSMM.
# Gruppo vero: nullo se KL_TRUE = 0 (coefficienti veri nulli), non nullo altrimenti.
#
# Regola (Sezione 14 del supplementary): rilevante se P(L_h(c) >= max{log R, ε L_h(0)} | y) >= P_RIL_KL = 1/2, con la soglia
# valutata campione per campione e L_h(0) la perdita togliendo tutti i coefficienti horseshoe del regime (dwell compreso: chiave
# "hmm_k" di KL_RIM). log R chiede evidenza (comanda con poche transizioni), ε L_h(0) chiede che la componente porti almeno la
# quota ε dell'informazione del regime (comanda con molte transizioni). ε = 0: soglia fissa di Bernardo. P >= 1/2 equivale alla
# mediana a posteriori di L oltre la soglia: robusta alle code della horseshoe, che spostano la media E[L | y].
# Modello intero: perdita media per regime contro max{log R, ε × perdita media per regime di L(0)}, campione per campione.
REGOLE_KL = [("log10",          log(10),  0.0),
             ("log100",         log(100), 0.0),
             ("log10 & 5%",     log(10),  0.05),
             ("log100 & 1%",    log(100), 0.01),
             ("log100 & 2.5%",  log(100), 0.025),
             ("log100 & 5%",    log(100), 0.05),
             ("log100 & 10%",   log(100), 0.10)]
NOMI_D    = Tuple(r[1] for r in REGOLE_KL)
D_LIST    = Tuple(r[2] for r in REGOLE_KL)
CHIAVE_L0 = k -> "hmm_$(k)"
soglia_kl(dR, ε, L0) = (ε > 0 && isfinite(L0)) ? max(dR, ε * L0) : dR     # senza L(0) (file vecchi): soglia fissa
P_RIL_KL  = 0.5                                                              # rilevante se P(L >= soglia | y) >= P_RIL_KL
ID_PRINC  = something(findfirst(r -> r[1] == "log100 & 5%", REGOLE_KL), length(REGOLE_KL))   # regola principale (colonna P)
Q_KL      = (:dwell, :cov)
CHIAVE_KL = Dict(:dwell => k -> "β_$(k)_2", :cov => k -> "nh_$(k)")
NOMI_KL   = Dict(:dwell => "dwell", :cov => "covariates")
NOMI_LIV  = Dict(:regime => "regime", :modello => "model")

# OK
function p_ril_kl(c::AbstractVector, l0::AbstractVector, dR::Float64, ε::Float64)::Float64
    """
    Probabilità a posteriori di rilevanza: quota di campioni (con perdita finita) in cui L^(s) >= max{log R, ε L0^(s)}
    (L0 non finito nel campione, o ε = 0: soglia fissa log R).
    """
    n, ok = 0, 0
    for s in eachindex(c)
        isfinite(c[s]) || continue
        n  += 1
        ok += (c[s] >= soglia_kl(dR, ε, l0[s]))
    end
    return n > 0 ? ok / n : NaN
end
p_ril_tutte(c, l0) = [p_ril_kl(c, l0, dR, ε) for (_, dR, ε) in REGOLE_KL]          # nell'ordine di REGOLE_KL
NOMI_GR   = Dict(:nullo => "null", :non_nullo => "non-null")
SOTTOMODELLI_KL = Dict((false, false) => "HMM", (true, false) => "HSMM", (false, true) => "NH-HMM", (true, true) => "NH-HSMM")   # (dwell, covariate)
kl_gruppo(tv) = isnan(tv) ? :nd : (tv < 1e-10 ? :nullo : :non_nullo)
pct_vec(v)    = isempty(v) ? NaN : 100 * mean(v)
function scenario_info_kl(scenario_key::String)::String
    m = match(r"_(\d)(\d)(\d)$", scenario_key)
    return m === nothing ? scenario_key : "semi-Markov dwell: $(m[2] == "1" ? "on" : "off")  |  covariates: $(m[3] == "1" ? "on" : "off")"
end

# OK
function kl_sintesi(righe)
    """
    INPUT:
    righe : Vettore di NamedTuple (livello, q, g, EKL, EL0, P, tv), una per (dataset, regime) o (dataset, modello);
            P: probabilità di rilevanza per ciascuna regola di REGOLE_KL.

    OUTPUT:
    Una NamedTuple per (livello, quantità, gruppo vero) con: n, % collassati (P < P_RIL_KL) per ciascuna regola di REGOLE_KL,
    mediana [5%, 95%] della probabilità di rilevanza con la regola principale, di E[KL|y], della quota E[KL|y] / E[L(0)|y]
    e del KL vero.
    """
    out = NamedTuple[]
    for lv in (:regime, :modello), q in Q_KL, g in (:nullo, :non_nullo)
        r = filter(x -> x.livello === lv && x.q === q && x.g === g, righe)
        isempty(r) && continue
        EKL = [x.EKL for x in r]
        rho = filter(isfinite, [x.EKL / x.EL0 for x in r])
        push!(out, (livello = lv, q = q, g = g, n = length(r),
                    coll = [100 * mean([!(x.P[id] >= P_RIL_KL) for x in r]) for id in eachindex(REGOLE_KL)],
                    P = rope_q(filter(isfinite, [x.P[ID_PRINC] for x in r])),
                    EKL = rope_q(EKL), rho = rope_q(100 .* rho), tv = rope_q([x.tv for x in r])))
    end
    return out
end

# OK
function kl_stampa(sint, rientro::String)
    """
    Stampa a console la sintesi di kl_sintesi.
    """
    println("$(rientro)livello     | quantità | gruppo    | n     | collassato % ($(join(NOMI_D, ", "))) | P(ril|y) $(NOMI_D[ID_PRINC]) mediana [5%, 95%] | E[KL|y] mediana [5%, 95%]  | E[KL]/E[L0] % mediana [5%, 95%] | KL vero mediana [5%, 95%]")
    for r in sint
        println("$(rientro)$(rpad(String(r.livello), 11)) | $(rpad(String(r.q), 8)) | $(rpad(String(r.g), 9)) | $(rpad(r.n, 5)) | ",
                "$(join(rope_fmt.(r.coll), ", ")) | $(rpad(r.P, 22)) | $(rpad(r.EKL, 26)) | $(rpad(r.rho, 31)) | $(r.tv)")
    end
end

# OK
function kl_tabella(sint, titolo::String, nota::String)
    """
    Tabella per il PDF (multi_dataset_analysis_pdf, kwarg extra_tables) a partire da kl_sintesi.
    """
    return (main   = titolo,
            header = vcat(["Level", "Quantity", "True group", "n"], collect(NOMI_D), ["P(R|y)", "E[KL|y]", "E[KL]/E[L0] (%)"]),
            cols   = vcat(Vector{String}[[NOMI_LIV[r.livello] for r in sint], [NOMI_KL[r.q] for r in sint], [NOMI_GR[r.g] for r in sint],
                                         [string(r.n) for r in sint]],
                          Vector{String}[["$(rope_fmt(r.coll[id]))%" for r in sint] for id in eachindex(REGOLE_KL)],
                          Vector{String}[[r.P for r in sint], [r.EKL for r in sint], [r.rho for r in sint]]),
            sub    = nota)
end

# OK
function kl_tabella_recupero(rec, titolo::String)
    """
    Tabella per il PDF con il recupero dello scenario e del sottomodello (rec: elemento di KL_scenari), una riga per regola.
    """
    mediana(x) = (m = match(r"^(\S+)", x); m === nothing ? x : String(m[1]))     # "a [b, c]" -> "a"
    P = rec.per_d
    return (main   = titolo,
            header = ["Rule", "Model: dwell", "Model: covariates", "Model: sub-model", "P(true | y)", "Each regime", "P(true | y)", "All regimes", "P(true | y)"],
            cols   = [collect(NOMI_D),
                      ["$(rope_fmt(r.mod_dwell))%" for r in P], ["$(rope_fmt(r.mod_cov))%" for r in P], ["$(rope_fmt(r.mod_sm))%" for r in P],
                      [mediana(r.P_mod) for r in P], ["$(rope_fmt(r.reg_sm))%" for r in P], [mediana(r.P_reg) for r in P],
                      ["$(rope_fmt(r.joint_sm))%" for r in P], [mediana(r.P_joint) for r in P]],
            sub    = "True sub-model: $(rec.vero). % of datasets (model), regimes or datasets (all regimes) where the decision matches the truth; P(true | y): median share of draws giving the true sub-model. Rule 'log100 & 5%': relevant if P(L >= max(log 100, 0.05 L0) | y) >= $(P_RIL_KL), threshold draw by draw.")
end

# OK
# ============================================================
# 1. RICERCA CARTELLE AGG_
# ============================================================

    all_agg_folders = filter(
        f -> isdir(joinpath(base_percorso_out_concat, f)) && startswith(f, "AGG_"), readdir(base_percorso_out_concat)
    )

    @assert !isempty(all_agg_folders) "Nessuna cartella AGG_ trovata in $base_percorso_out_concat"
    println("Cartelle AGG_ trovate: $(length(all_agg_folders))")

# OK
# ============================================================
# 2. RAGGRUPPAMENTO PER SCENARIO
# ============================================================

    scenario_groups = Dict{String, Vector{String}}()

    for folder in all_agg_folders
        # AGG_s3_T2000_M12_K4_it1k_2chains_001 → T2000_M12_K4_it1k_2chains_001
        key = NP_NH_HSMM_mcmc.extract_scenario_key_agg(folder)
        if key === nothing
            @warn "Formato non riconosciuto: $folder"
            continue
        end

        push!(get!(scenario_groups, key, String[]), joinpath(base_percorso_out_concat, folder))
    end

    println("Scenari trovati: $(length(scenario_groups))")
    for (key, folders) in sort(collect(scenario_groups))
        println("  $key  ->  $(length(folders)) dataset")
    end

# OK
# ============================================================
# 3. AGGREGAZIONE MULTI-DATASET
# ============================================================

# INIZIALIZZAZIONE POOL COLLASSO HORSESHOE
metriche_pool = ["SNR", "MODE", "ZeroCov", "Width"]
pool_coll_β_dwell     = Dict{String, Vector{Float64}}(k => Float64[] for k in metriche_pool)
pool_non_coll_β_dwell = Dict{String, Vector{Float64}}(k => Float64[] for k in metriche_pool)
pool_coll_β_cov       = Dict{String, Vector{Float64}}(k => Float64[] for k in metriche_pool)
pool_non_coll_β_cov   = Dict{String, Vector{Float64}}(k => Float64[] for k in metriche_pool)
pool_coll_α_cov       = Dict{String, Vector{Float64}}(k => Float64[] for k in metriche_pool)
pool_non_coll_α_cov   = Dict{String, Vector{Float64}}(k => Float64[] for k in metriche_pool)

# INIZIALIZZAZIONE POOL REGOLA ROPE (tutti gli scenari insieme, come la Tabella 5 dell'articolo)
ROPE_tot_cl  = Dict((f, g) => Symbol[]  for f in FAM_ROPE, g in (:nullo, :non_nullo))
ROPE_tot_P0  = Dict((f, g) => Float64[] for f in FAM_ROPE, g in (:nullo, :non_nullo))
ROPE_scenari = NamedTuple[]

# INIZIALIZZAZIONE POOL CRITERIO PREDITTIVO (KL, regola di Bernardo)
KL_tot_righe = NamedTuple[]
KL_scenari   = NamedTuple[]

for (scenario_key, folders) in sort(collect(scenario_groups))

    println("\n===== SCENARIO: $scenario_key =====")

    all_SCALARI   = Dict{String, Real}[]
    all_CATENE    = Dict{String, Vector{Float64}}[]
    all_TRUE_VALS = Dict{String, Float64}[]
    all_BIAS      = Dict{String, Float64}[]
    all_IC        = Dict{String, Vector{Float64}}[]
    all_Qv        = Dict{String, Float64}[]
    all_Ess       = Dict{String, Float64}[]
    all_RHAT      = Dict{String, Float64}[]
    all_MODE      = Dict{String, Float64}[]
    all_KL        = Any[]          # (KL, KLT, NT) dal criterio predittivo di concat; nothing per i file vecchi

    all_K_out_pool = Int[]
    all_C_out_pool = Int[]
    all_N_k_out_pool = Matrix{Int64}[]

    # Caricamento dei returns_agg_concat.jld2
    for folder in folders

        nome_file = joinpath(folder, "returns_agg.jld2")
        if !isfile(nome_file)
            @warn "Nessun returns_agg.jld2 in $(basename(folder))"
            continue
        end

        @load nome_file SCALARI CATENE TRUE_VALS BIAS IC Qv Ess RHAT K_out_concat C_out_concat N_k_out_concat

        # Moda: da returns_agg se presente (concat aggiornato), altrimenti calcolata qui (file vecchi)
        MODE = jldopen(nome_file, "r") do f
            haskey(f, "MODE") ? f["MODE"] : Dict{String, Float64}(k => NP_NH_HSMM_mcmc.posterior_mode(ch) for (k, ch) in CATENE)
        end
        push!(all_MODE, MODE)

        # Criterio predittivo (KL_RIM, KL_TRUE, NT_RIM): presente solo nei returns_agg prodotti dal concat aggiornato
        KLd = jldopen(nome_file, "r") do f
            haskey(f, "KL_RIM") ? (KL  = f["KL_RIM"],
                                   KLT = haskey(f, "KL_TRUE") ? f["KL_TRUE"] : Dict{String, Float64}(),
                                   NT  = f["NT_RIM"]) : nothing
        end
        push!(all_KL, KLd)
        append!(all_K_out_pool, Int.(K_out_concat))
        append!(all_C_out_pool, Int.(C_out_concat))
        push!(all_N_k_out_pool, Matrix{Int64}(N_k_out_concat))
        push!(all_SCALARI,   SCALARI)
        push!(all_CATENE,    CATENE)
        push!(all_TRUE_VALS, TRUE_VALS)
        push!(all_BIAS,      BIAS)
        push!(all_IC,        IC)
        push!(all_Qv,        Qv)
        push!(all_Ess,       Ess)
        push!(all_RHAT,      RHAT)
        println("  Caricato: $(basename(folder))")
    end

    N_dataset = length(all_SCALARI)
    println("  Dataset caricati correttamente: $N_dataset / $(length(folders))")
    if N_dataset == 0 
        continue
    end

    # Estrazione K_true dallo scenario_key:
    m_k = match(r"_K(\d+)_", scenario_key)
    K_true_agg = m_k !== nothing ? parse(Int, m_k[1]) : nothing

    # OK
    # ================================================================
    # A. BIAS -> RMSE, MAE, vettore errori
    # ================================================================
        all_keys_BIAS = union(keys.(all_BIAS)...)

        ERR_agg     = Dict{String, Vector{Float64}}()
        RMSE_agg    = Dict{String, Float64}()
        MAE_agg     = Dict{String, Float64}()
        SNR_agg     = Dict{String, Float64}()
        SNR_vec_agg = Dict{String, Vector{Float64}}()
        MODE_agg    = Dict{String, Float64}()
        MODE_vec_agg = Dict{String, Vector{Float64}}()
        MEAN_agg     = Dict{String, Float64}()
        N_agg_BIAS  = Dict{String, Int}()

        for key in all_keys_BIAS
            errs     = [d[key] for d in all_BIAS if haskey(d, key) && !isnan(d[key])]
            snr_vals = Float64[]
            for i in 1:N_dataset
                haskey(all_BIAS[i],      key) || continue
                haskey(all_CATENE[i],    key) || continue
                haskey(all_TRUE_VALS[i], key) || continue
                b   = all_BIAS[i][key]
                tv  = Float64(all_TRUE_VALS[i][key])
                ch  = all_CATENE[i][key]
                isnan(b) && continue
                isnan(tv) && continue
                length(ch) < 2   && continue
                any(isnan, ch)   && continue
                sdp = std(ch)
                sdp <= 0         && continue
                push!(snr_vals, abs(b + tv) / sdp)
            end
            # Moda a posteriori: letta da returns_agg (calcolata una sola volta in concat)
            mode_vals = filter(isfinite, Float64[get(all_MODE[i], key, NaN) for i in 1:N_dataset])

            # Media a posteriori = bias + valore vero
            mean_vals = Float64[]
            for i in 1:N_dataset
                b  = get(all_BIAS[i], key, NaN)
                tv = Float64(get(all_TRUE_VALS[i], key, NaN))
                (isnan(b) || isnan(tv)) || push!(mean_vals, b + tv)
            end
            ERR_agg[key]      = errs
            RMSE_agg[key]     = length(errs) > 0 ? sqrt(mean(errs .^ 2)) : NaN
            MAE_agg[key]      = length(errs) > 0 ? mean(abs.(errs))      : NaN
            SNR_agg[key]      = length(snr_vals) > 0 ? mean(snr_vals)    : NaN
            SNR_vec_agg[key]  = snr_vals
            MODE_agg[key]     = length(mode_vals) > 0 ? mean(mode_vals)  : NaN
            MODE_vec_agg[key] = mode_vals
            MEAN_agg[key]     = isempty(mean_vals) ? NaN : mean(mean_vals)
            N_agg_BIAS[key]   = length(errs)
        end
    
    # OK
    # ================================================================
    # B. IC -> copertura, larghezza media e quantili della larghezza
    # ================================================================
        all_keys_IC = union(keys.(all_IC)...)

        Coverage_agg  = Dict{String, Float64}()
        Width_agg     = Dict{String, Float64}()
        Width_q05_agg = Dict{String, Float64}()
        Width_q25_agg = Dict{String, Float64}()
        Width_q50_agg = Dict{String, Float64}()
        Width_q75_agg = Dict{String, Float64}()
        Width_q95_agg = Dict{String, Float64}()
        Width_vec_agg = Dict{String, Vector{Float64}}()
        ZeroCov_agg   = Dict{String, Float64}()
        N_agg_IC      = Dict{String, Int}()

        for key in all_keys_IC
            covers = Float64[]
            widths = Float64[]
            for i in 1:N_dataset
                haskey(all_IC[i], key)        || continue
                haskey(all_TRUE_VALS[i], key) || continue
                ic = all_IC[i][key]
                any(isnan.(ic)) && continue
                θ = Float64(all_TRUE_VALS[i][key])
                isnan(θ) && continue
                lo, hi = ic[1], ic[2]
                push!(covers, lo <= θ <= hi ? 1.0 : 0.0)
                push!(widths, hi - lo)
            end
            includes_zero = Float64[]
            for i in 1:N_dataset
                haskey(all_IC[i], key) || continue
                ic = all_IC[i][key]
                any(isnan.(ic)) && continue
                lo, hi = ic[1], ic[2]
                push!(includes_zero, lo <= 0.0 <= hi ? 1.0 : 0.0)
            end
            Coverage_agg[key]  = length(covers) > 0 ? mean(covers)           : NaN
            Width_agg[key]     = length(widths) > 0 ? mean(widths)           : NaN
            Width_q05_agg[key] = length(widths) > 0 ? quantile(widths, 0.05) : NaN
            Width_q25_agg[key] = length(widths) > 0 ? quantile(widths, 0.25) : NaN
            Width_q50_agg[key] = length(widths) > 0 ? quantile(widths, 0.50) : NaN
            Width_q75_agg[key] = length(widths) > 0 ? quantile(widths, 0.75) : NaN
            Width_q95_agg[key] = length(widths) > 0 ? quantile(widths, 0.95) : NaN
            Width_vec_agg[key] = widths
            ZeroCov_agg[key]   = length(includes_zero) > 0 ? mean(includes_zero) : NaN
            N_agg_IC[key]      = length(covers)
        end

    # OK
    # ================================================================
    # C. Qv -> vettore per PIT - Probability Integral Transform (reminder: quantile empirico del valore vero nella posterior)
    # ================================================================
        all_keys_Qv = union(keys.(all_Qv)...)

        QV_agg   = Dict{String, Vector{Float64}}()
        N_agg_Qv = Dict{String, Int}()

        for key in all_keys_Qv
            vals = [d[key] for d in all_Qv if haskey(d, key) && !isnan(d[key])]
            QV_agg[key]   = vals
            N_agg_Qv[key] = length(vals)
        end

    # OK
    # ================================================================
    # D. ESS -> vettore, minimo (i.e. valore peggiore), IC 25%-75% tra dataset
    # ================================================================
        all_keys_Ess = union(keys.(all_Ess)...)

        ESS_vec_agg = Dict{String, Vector{Float64}}()
        ESS_min_agg = Dict{String, Float64}()
        ESS_ic_agg  = Dict{String, Vector{Float64}}()
        N_agg_Ess   = Dict{String, Int}()

        for key in all_keys_Ess
            vals = [d[key] for d in all_Ess if haskey(d, key) && !isnan(d[key])]
            ESS_vec_agg[key] = vals
            ESS_min_agg[key] = length(vals) > 0 ? minimum(vals)                : NaN
            # ESS_ic_agg[key]  = length(vals) > 1 ? quantile(vals, [0.25, 0.75]) : [NaN, NaN]
            ESS_ic_agg[key] = length(vals) > 1 ? quantile(vals, [0.05, 0.25, 0.50, 0.75, 0.95]) : fill(NaN, 5)
            N_agg_Ess[key]   = length(vals)
        end

    # OK
    # ================================================================
    # E. SCALARI -> media, std, vettore
    # ================================================================
        all_keys_SCALARI = union(keys.(all_SCALARI)...)

        SCALARI_vec_agg  = Dict{String, Vector{Float64}}()
        SCALARI_mean_agg = Dict{String, Float64}()
        SCALARI_std_agg  = Dict{String, Float64}()
        N_agg_SCALARI    = Dict{String, Int}()

        for key in all_keys_SCALARI
            vals = Float64[Float64(d[key]) for d in all_SCALARI if haskey(d, key) && !isnan(Float64(d[key]))]
            SCALARI_vec_agg[key]  = vals
            SCALARI_mean_agg[key] = length(vals) > 0 ? mean(vals) : NaN
            SCALARI_std_agg[key]  = length(vals) > 1 ? std(vals)  : NaN
            N_agg_SCALARI[key]    = length(vals)
        end

        K_est_vec         = get(SCALARI_vec_agg, "K_est", Float64[])
        K_est_moda        = argmax(NP_NH_HSMM_mcmc.countmap(Int.(K_est_vec)))
        K_est_pct_correct = mean(Int.(K_est_vec) .== K_true_agg) * 100 

        # Quattro funzioni per println agevole:
        media_o_nan(k) = get(SCALARI_mean_agg, k, NaN)
        std_o_nan(k)   = get(SCALARI_std_agg,  k, NaN)
        r3(v)          = isnan(v) ? "n/d" : string(round(v, digits=3))
        r1(v)          = isnan(v) ? "n/d" : string(round(v, digits=1))
        r4(v)          = isnan(v) ? "n/d" : string(round(v, digits=4))

        println("  Dataset totali: $N_dataset")
        println("  K_true=$K_true_agg | Moda K_est=$K_est_moda | % K_est==K_true = $(r1(K_est_pct_correct))%")
        println("  ARI medio = $(r3(media_o_nan("ARI"))) +/- $(r3(std_o_nan("ARI")))")

        # --- Tassi di accettazione specifici della pipeline AM ---
        println("\n  --- Tassi di accettazione medi (%) ---")
        for (k, lbl) in [("r_Split","Split"), ("r_Merge","Merge"), ("r_u_MH","MH su u"),
                         ("r_ρ_MH","Metropolis su ρ"), ("r_φ0_MH","Metropolis su φ0"),
                         ("r_missing_MH","Osservazioni mancanti"), ("r_missing_cov_MH","Covariate mancanti")]
            haskey(SCALARI_mean_agg, k) || continue
            println("    $(rpad(lbl, 24)) : $(r1(media_o_nan(k))) +/- $(r1(std_o_nan(k)))")
        end

        # --- Ricostruzione dei dati mancanti ---
        chiavi_rmse = sort([k for k in all_keys_SCALARI if startswith(k, "RMSE_")])
        if !isempty(chiavi_rmse)
            println("\n  --- Ricostruzione dati mancanti (RMSE | copertura %) ---")
            for k in chiavi_rmse
                suffisso = replace(k, "RMSE_" => "")
                k_cov    = "Coverage_" * suffisso
                println("    $(rpad(suffisso, 10)) : RMSE=$(r3(media_o_nan(k)))  copertura=$(r1(media_o_nan(k_cov)))%")
            end
        end

        # --- Accuratezza di classificazione per gruppo di missingness ---
        chiavi_class = sort([k for k in all_keys_SCALARI if startswith(k, "ClassAcc_")])
        if !isempty(chiavi_class)
            println("\n  --- Accuratezza di classificazione (%) ---")
            for k in chiavi_class
                println("    $(rpad(replace(k, "ClassAcc_" => ""), 20)) : $(r1(media_o_nan(k))) +/- $(r1(std_o_nan(k)))")
            end
        end

        # --- Hellinger distance ---
        println("\n  --- Hellinger Distance one-step-ahead ---")
        println("    H_mean medio    : $(r4(media_o_nan("Hellinger_mean"))) +/- $(r4(std_o_nan("Hellinger_mean")))")
        println("    H_q025 medio    : $(r4(media_o_nan("Hellinger_q025")))")
        println("    H_q975 medio    : $(r4(media_o_nan("Hellinger_q975")))")

        # Hellinger condizionata a K — tutte le chiavi Hellinger_mean_K*
        chiavi_hell_K = sort([k for k in all_keys_SCALARI if startswith(k, "Hellinger_mean_K")])
        if !isempty(chiavi_hell_K)
            println("    Per K:")
            for k in chiavi_hell_K
                k_label = replace(k, "Hellinger_mean_" => "")
                println("      $(rpad(k_label, 6)) : $(r4(media_o_nan(k))) +/- $(r4(std_o_nan(k)))")
            end
        end

        # --- Log-Likelihood / ELPD ---
        println("\n  --- Log-Likelihood Predittiva ---")
        println("    ELPD/t medio    : $(r4(media_o_nan("ELPD_per_t"))) +/- $(r4(std_o_nan("ELPD_per_t")))")
        println("    gap/t medio     : $(r4(media_o_nan("gap_per_t"))) +/- $(r4(std_o_nan("gap_per_t")))")

        # --- PPC ---
        println("\n  --- Posterior Predictive Checks ---")
        ppc_stats = [
            ("sl_mean",     "Mean Step Length"),
            ("sl_sd",       "SD Step Length"),
            ("sl_q50",      "Median Step Length"),
            ("sl_q95",      "Q95 Step Length"),
            ("sl_acf1",     "ACF(1) Step Length"),
            ("ta_R",        "Circular Concentration TA"),
            ("ta_mean_dir", "Mean Direction TA")
        ]
        println("    $(rpad("Statistica", 28)) | $(rpad("pB medio", 10)) | $(rpad("z medio", 10))")
        println("    " * "-"^52)
        for (key, lbl) in ppc_stats
            pb_key = "PPC_pB_$(key)"
            z_key  = "PPC_z_$(key)"
            println("    $(rpad(lbl, 28)) | $(rpad(r3(media_o_nan(pb_key)), 10)) | $(r3(media_o_nan(z_key)))")
        end
        println("    W1_sl  medio    : $(r4(media_o_nan("PPC_W1_sl"))) +/- $(r4(std_o_nan("PPC_W1_sl")))")
        println("    W1_nsd medio    : $(r4(media_o_nan("PPC_W1_nsd"))) +/- $(r4(std_o_nan("PPC_W1_nsd")))")
        println("    W1_ta  medio    : $(r4(media_o_nan("PPC_W1_ta"))) +/- $(r4(std_o_nan("PPC_W1_ta")))")

    # OK
    # ================================================================
    # F. RHAT -> IC 95%, valore peggiore per parametro
    # ================================================================
        all_keys_RHAT = union(keys.(all_RHAT)...)

        RHAT_ic_agg    = Dict{String, Vector{Float64}}()
        RHAT_worst_agg = Dict{String, Float64}()
        N_agg_RHAT     = Dict{String, Int}()

        for key in all_keys_RHAT
            vals = [d[key] for d in all_RHAT if haskey(d, key) && !isnan(d[key])]
            RHAT_ic_agg[key]    = length(vals) > 1 ? quantile(vals, [0.025, 0.975])  : [NaN, NaN]
            RHAT_worst_agg[key] = length(vals) > 0 ? maximum(vals)                   : NaN
            N_agg_RHAT[key]     = length(vals)
        end

        SOGLIA_R_hat = 1.01
        fuori_soglia = [(k, v) for (k, v) in RHAT_worst_agg if !isnan(v) && v > SOGLIA_R_hat]
        if !isempty(fuori_soglia)
            println("\n  ⚠️  Parametri con R-hat peggiore > $(SOGLIA_R_hat) in almeno un dataset: $(length(fuori_soglia))")
            for (k, v) in sort(fuori_soglia, by = x -> -x[2])[1:min(10, length(fuori_soglia))]
                println("     $(rpad(k, 16)) : R̂_max = $(round(v, digits=4))")
            end
        end
    
    # OK
    # ================================================================
    # G. AGGREGAZIONE PER FAMIGLIA DI PARAMETRI
    # ================================================================
        # Per ogni famiglia si calcolano quattro metriche aggregate:
        #   1. RMS(z-Bias)  : bias sistematico normalizzato per l'incertezza posteriore
        #   2. Coverage media: frequenza empirica di copertura dell'IC 95%, mediata sulle componenti
        #   3. ESS minimo   : campioni effettivi della componente peggiore della famiglia
        #   4. R-hat massimo: convergenza della componente peggiore della famiglia

        famiglie = ["μ", "η", "absη", "argη", "Σ", "ρ", "τ", "β[1]", "β[2]", "β[3]", "α[1]", "α[2]", "τμ[1]", "τμ[2]", "1mρμ[1]", "1mρμ[2]", "1mρτ", "1mρτμ[1]", "1mρτμ[2]", "ρη[1]", "ρη[2]"]

        # Accumulatori per famiglia
        FAM_labels   = String[]
        FAM_ncomp    = Int[]
        FAM_zbias    = Float64[]    # RMS degli z-Bias
        FAM_cov      = Float64[]    # coverage media (%)
        FAM_ess_min  = Float64[]    # ESS minimo
        FAM_rhat_max = Float64[]    # R-hat massimo
        FAM_pit_vals = Vector{Vector{Float64}}()    # PIT impilati (per istogramma nel PDF)
        FAM_zb_lab   = Vector{Vector{String}}()     # etichette componenti (per caterpillar nel PDF)
        FAM_zb_val   = Vector{Vector{Float64}}()    # z-Bias per componente (per caterpillar nel PDF)

        for fam in famiglie

            keys_fam = sort([k for k in all_keys_BIAS if NP_NH_HSMM_mcmc.famiglia_di(k) == fam])
            if isempty(keys_fam) 
                continue
            end

            # --------------------------------------------------------
            # 1. z-Bias per componente = media su dataset di (Bias / sd_post)
            # --------------------------------------------------------
            zbias_comp = Float64[]
            zb_labels  = String[]

            for k in keys_fam
                zb_vals_i = Float64[]
                for i in 1:N_dataset
                    haskey(all_BIAS[i], k)   || continue
                    haskey(all_CATENE[i], k) || continue
                    b   = all_BIAS[i][k]
                    ch  = all_CATENE[i][k]
                    isnan(b)                        && continue
                    length(ch) < 2                  && continue
                    any(isnan, ch)                  && continue
                    sdp = std(ch)
                    sdp <= 0                        && continue
                    push!(zb_vals_i, b / sdp)
                end
                if isempty(zb_vals_i) 
                    continue
                end
                push!(zbias_comp, mean(zb_vals_i))
                push!(zb_labels, k)
            end

            rms_zbias = isempty(zbias_comp) ? NaN : sqrt(mean(zbias_comp .^ 2))

            # --------------------------------------------------------
            # 2. Coverage media tra componenti della famiglia
            # --------------------------------------------------------
            cov_comp = [get(Coverage_agg, k, NaN) for k in keys_fam]
            cov_comp = filter(!isnan, cov_comp)
            cov_mean = isempty(cov_comp) ? NaN : mean(cov_comp) * 100

            # --------------------------------------------------------
            # 3. ESS minimo tra componenti della famiglia
            # --------------------------------------------------------
            ess_comp = [get(ESS_min_agg, k, NaN) for k in keys_fam]
            ess_comp = filter(!isnan, ess_comp)
            ess_min  = isempty(ess_comp) ? NaN : minimum(ess_comp)

            # --------------------------------------------------------
            # 4. R-hat massimo tra componenti della famiglia
            # --------------------------------------------------------
            rhat_comp = [get(RHAT_worst_agg, k, NaN) for k in keys_fam]
            rhat_comp = filter(!isnan, rhat_comp)
            rhat_max  = isempty(rhat_comp) ? NaN : maximum(rhat_comp)

            # --------------------------------------------------------
            # PIT impilato della famiglia
            # --------------------------------------------------------
            pit_stack = Float64[]
            for k in keys_fam
                haskey(QV_agg, k) || continue
                append!(pit_stack, QV_agg[k])
            end

            # Registrazione
            push!(FAM_labels,   fam)
            push!(FAM_ncomp,    length(keys_fam))
            push!(FAM_zbias,    rms_zbias)
            push!(FAM_cov,      cov_mean)
            push!(FAM_ess_min,  ess_min)
            push!(FAM_rhat_max, rhat_max)
            push!(FAM_pit_vals, pit_stack)
            push!(FAM_zb_lab,   zb_labels)
            push!(FAM_zb_val,   zbias_comp)

        end

        # Stampa a console
        println("\n  --- Sintesi per famiglia di parametri ---")
        println("    fam      | ncomp | RMS(z-Bias) | Coverage% | ESS_min | Rhat_max")
        for i in eachindex(FAM_labels)
            println("    $(rpad(FAM_labels[i], 8)) | $(rpad(FAM_ncomp[i], 5)) | ",
                    "$(rpad(r3(FAM_zbias[i]), 11)) | $(rpad(r1(FAM_cov[i]), 9)) | ",
                    "$(rpad(r1(FAM_ess_min[i]), 7)) | $(r3(FAM_rhat_max[i]))")
        end

    # OK
    # ================================================================
    # H. SINTESI SULLE SOLE COMPONENTI IDENTIFICATE + ATOMI DI ρ
    # ================================================================
        # Una coppia (dataset, componente) entra solo se identificata dato il ρ vero di quel dataset
        # (cfr. NP_NH_HSMM_mcmc.is_identified): niente η con ρ = 0, niente μ, τ, τμ con ρ = 1, niente ρ agli estremi.
        ID_labels = String[];  ID_ncomp  = String[]
        ID_rmse   = Float64[]; ID_cov    = Float64[]
        ID_wq05   = Float64[]; ID_wq50   = Float64[]; ID_wq95   = Float64[]
        ID_essmin = Float64[]; ID_essq05 = Float64[]; ID_essq50 = Float64[]
        ID_rhat   = Float64[]

        for fam in famiglie
            keys_fam = [k for k in all_keys_BIAS if NP_NH_HSMM_mcmc.famiglia_di(k) == fam]
            isempty(keys_fam) && continue

            errs = Float64[]; covs = Float64[]; wids = Float64[]; esss = Float64[]; rhats = Float64[]
            n_id  = 0
            n_all = 0
            for i in 1:N_dataset, key in keys_fam
                tv = Float64(get(all_TRUE_VALS[i], key, NaN))
                isnan(tv) && continue
                n_all += 1
                NP_NH_HSMM_mcmc.is_identified(key, all_TRUE_VALS[i]) || continue
                n_id += 1
                b = get(all_BIAS[i], key, NaN)
                isnan(b) || push!(errs, b)
                ic = get(all_IC[i], key, [NaN, NaN])
                if !any(isnan, ic)
                    push!(covs, ic[1] <= tv <= ic[2] ? 1.0 : 0.0)
                    push!(wids, ic[2] - ic[1])
                end
                e = get(all_Ess[i], key, NaN)
                isnan(e) || push!(esss, e)
                r = get(all_RHAT[i], key, NaN)
                isnan(r) || push!(rhats, r)
            end
            n_all == 0 && continue

            push!(ID_labels, fam)
            push!(ID_ncomp,  "$(n_id)/$(n_all)")
            push!(ID_rmse,   isempty(errs)  ? NaN : sqrt(mean(errs .^ 2)))
            push!(ID_cov,    isempty(covs)  ? NaN : 100 * mean(covs))
            push!(ID_wq05,   isempty(wids)  ? NaN : quantile(wids, 0.05))
            push!(ID_wq50,   isempty(wids)  ? NaN : quantile(wids, 0.50))
            push!(ID_wq95,   isempty(wids)  ? NaN : quantile(wids, 0.95))
            push!(ID_essmin, isempty(esss)  ? NaN : minimum(esss))
            push!(ID_essq05, isempty(esss)  ? NaN : quantile(esss, 0.05))
            push!(ID_essq50, isempty(esss)  ? NaN : quantile(esss, 0.50))
            push!(ID_rhat,   isempty(rhats) ? NaN : maximum(rhats))
        end

        id_summary = (labels = ID_labels, ncomp = ID_ncomp, rmse = ID_rmse, cov = ID_cov, wq05 = ID_wq05, wq50 = ID_wq50, wq95 = ID_wq95, essmin = ID_essmin, essq05 = ID_essq05, essq50 = ID_essq50, rhat = ID_rhat)

        # ρ veri agli estremi: probabilità a posteriori dell'atomo corretto, P(ρ = ρ_true)
        ATOM_labels = String[]; ATOM_val = Float64[]; ATOM_prob = Float64[]; ATOM_min = Float64[]; ATOM_n = Int[]
        for key in sort([k for k in all_keys_BIAS if NP_NH_HSMM_mcmc.famiglia_di(k) == "ρ"])
            for atom in (0.0, 1.0)
                probs = Float64[]
                for i in 1:N_dataset
                    Float64(get(all_TRUE_VALS[i], key, NaN)) == atom || continue
                    ch = get(all_CATENE[i], key, Float64[])
                    (isempty(ch) || any(isnan, ch)) && continue
                    push!(probs, mean(ch .== atom))
                end
                isempty(probs) && continue
                push!(ATOM_labels, key); push!(ATOM_val, atom); push!(ATOM_prob, mean(probs)); push!(ATOM_min, minimum(probs)); push!(ATOM_n, length(probs))
            end
        end
        atom_summary = (labels = ATOM_labels, atom = ATOM_val, prob = ATOM_prob, prob_min = ATOM_min, n = ATOM_n)

        println("\n  --- Sintesi sulle componenti identificate ---")
        for i in eachindex(ID_labels)
            println("    $(rpad(ID_labels[i], 9)) | RMSE=$(r3(ID_rmse[i])) | cov=$(r1(ID_cov[i]))% | ESS_min=$(r1(ID_essmin[i])) | Rhat_max=$(r3(ID_rhat[i])) | $(ID_ncomp[i])")
        end
        for i in eachindex(ATOM_labels)
            println("    P($(ATOM_labels[i]) = $(Int(ATOM_val[i]))) media = $(r3(ATOM_prob[i])), min = $(r3(ATOM_min[i])), n = $(ATOM_n[i])")
        end

    # OK
    # ================================================================
    # H2. REGOLA DI IRRILEVANZA PRATICA (ROPE) E SOTTOMODELLI
    # ================================================================
        # Ogni coefficiente horseshoe di ogni dataset è classificato con P(|θ| < ε | y). Il gruppo vero è "nullo" se |θ vero| < ε,
        # con la stessa soglia della regola, così "vero nullo" e "stimato collassato" usano lo stesso confine.
        ROPE_cl = Dict((f, g) => Symbol[]  for f in FAM_ROPE, g in (:nullo, :non_nullo))
        ROPE_P0 = Dict((f, g) => Float64[] for f in FAM_ROPE, g in (:nullo, :non_nullo))

        for i in 1:N_dataset, (key, ch_key) in all_CATENE[i]
            f = NP_NH_HSMM_mcmc.rope_famiglia(key)
            f === nothing && continue
            if f === :psi
                # Dwell-time: catena e valore vero di Δ = ψ · E[D] del regime
                k_reg = parse(Int, match(r"^β_(\d+)_2$", key)[1])
                ch    = NP_NH_HSMM_mcmc.catena_effetto_dwell(all_CATENE[i], k_reg)
                ch === nothing && continue                      # regime non stimato
                tv    = NP_NH_HSMM_mcmc.effetto_dwell_vero(all_TRUE_VALS[i], k_reg)
            else
                ch = ch_key
                any(!isfinite, ch) && continue                 # chiave inizializzata ma non riempita (regime non stimato)
                tv = Float64(get(all_TRUE_VALS[i], key, NaN))
            end
            isnan(tv) && continue
            g  = abs(tv) < EPS_ROPE[f] ? :nullo : :non_nullo
            P0 = NP_NH_HSMM_mcmc.rope_prob(ch, EPS_ROPE[f])
            push!(ROPE_P0[(f, g)], P0)
            push!(ROPE_cl[(f, g)], NP_NH_HSMM_mcmc.rope_classe(P0; p_soglia = P_SOGLIA))
        end

        # Sottomodello di ciascun regime vero (la regola applicata campione per campione): probabilità a posteriori del
        # sottomodello vero e confronto della moda a posteriori con il vero. "Congiunto": tutti i regimi insieme, per dataset.
        SM_P_vero  = Float64[]
        SM_map_ok  = Bool[]
        SM_veri    = String[]
        SMJ_P_vero = Float64[]
        SMJ_map_ok = Bool[]
        for i in 1:N_dataset
            regimi = Int[]
            for (key, v) in all_TRUE_VALS[i]
                mm = match(r"^ρ_(\d+)$", key)
                mm !== nothing && push!(regimi, parse(Int, mm[1]))    # tutti i regimi veri, anche quelli non stimati (ρ vero = NaN)
            end
            sort!(regimi)

            draws_i = Vector{String}[]
            veri_i  = String[]
            for k in regimi
                vero  = NP_NH_HSMM_mcmc.sottomodello_vero(all_TRUE_VALS[i], k, EPS_ROPE)
                draws = NP_NH_HSMM_mcmc.sottomodello_draws(all_CATENE[i], k, EPS_ROPE)
                (vero === nothing || draws === nothing) && continue
                push!(SM_P_vero, mean(draws .== vero))
                push!(SM_map_ok, NP_NH_HSMM_mcmc.moda_stringhe(draws) == vero)
                push!(SM_veri, vero)
                push!(draws_i, draws)
                push!(veri_i, vero)
            end

            # Congiunto: un regime vero non stimato, o non valutabile, rende il dataset un insuccesso
            isempty(regimi) && continue
            if length(draws_i) < length(regimi)
                push!(SMJ_P_vero, 0.0)
                push!(SMJ_map_ok, false)
            else
                S_i  = length(draws_i[1])
                ok_s = [all(draws_i[r][s] == veri_i[r] for r in eachindex(veri_i)) for s in 1:S_i]
                conf = [join((draws_i[r][s] for r in eachindex(veri_i)), "|") for s in 1:S_i]
                push!(SMJ_P_vero, mean(ok_s))
                push!(SMJ_map_ok, NP_NH_HSMM_mcmc.moda_stringhe(conf) == join(veri_i, "|"))
            end
        end

        # Accumulo nei pool di tutti gli scenari
        for f in FAM_ROPE, g in (:nullo, :non_nullo)
            append!(ROPE_tot_cl[(f, g)], ROPE_cl[(f, g)])
            append!(ROPE_tot_P0[(f, g)], ROPE_P0[(f, g)])
        end
        sm_vero_str = join(unique(SM_veri), ", ")
        push!(ROPE_scenari, (scenario = scenario_key, vero = sm_vero_str,
                             n_reg = length(SM_P_vero),  map_ok_reg = isempty(SM_map_ok)  ? NaN : 100 * mean(SM_map_ok),  p_reg = rope_q(SM_P_vero),
                             n_joint = length(SMJ_P_vero), map_ok_joint = isempty(SMJ_map_ok) ? NaN : 100 * mean(SMJ_map_ok), p_joint = rope_q(SMJ_P_vero)))

        # Stampa a console
        println("\n  --- Regola ROPE (ε = $(rope_fmt(EPS_ROPE[:beta])) per β e Δ = ψ·E[D], $(rope_fmt(EPS_ROPE[:alpha])) per α; soglia $(P_SOGLIA)) ---")
        println("    famiglia | gruppo vero | n    | collassato % | rilevante % | indeterminato % | P(|θ|<ε) mediana [5%, 95%]")
        for f in FAM_ROPE, g in (:nullo, :non_nullo)
            v = ROPE_cl[(f, g)]
            isempty(v) && continue
            println("    $(rpad(String(f), 8)) | $(rpad(String(g), 11)) | $(rpad(length(v), 4)) | ",
                    "$(rpad(rope_fmt(rope_pct(v, :collassato)), 12)) | $(rpad(rope_fmt(rope_pct(v, :rilevante)), 11)) | ",
                    "$(rpad(rope_fmt(rope_pct(v, :indeterminato)), 15)) | $(rope_q(ROPE_P0[(f, g)]))")
        end
        println("    Sottomodello vero: $(sm_vero_str)")
        println("    Per regime : moda = vero in $(rope_fmt(ROPE_scenari[end].map_ok_reg))%   | P(vero) mediana [5%, 95%] = $(ROPE_scenari[end].p_reg)   | n = $(length(SM_P_vero))")
        println("    Congiunto  : moda = vero in $(rope_fmt(ROPE_scenari[end].map_ok_joint))%   | P(vero) mediana [5%, 95%] = $(ROPE_scenari[end].p_joint)   | n = $(length(SMJ_P_vero))")

        # Sintesi per il PDF (stringhe ASCII: finiscono in R)
        rp_fam = String[]; rp_grp = String[]; rp_n = Int[]; rp_coll = Float64[]; rp_rel = Float64[]; rp_ind = Float64[]; rp_p0 = String[]
        for f in FAM_ROPE, g in (:nullo, :non_nullo)
            v = ROPE_cl[(f, g)]
            isempty(v) && continue
            push!(rp_fam,  NOMI_ROPE[f])
            push!(rp_grp,  g === :nullo ? "null" : "non-null")
            push!(rp_n,    length(v))
            push!(rp_coll, rope_pct(v, :collassato))
            push!(rp_rel,  rope_pct(v, :rilevante))
            push!(rp_ind,  rope_pct(v, :indeterminato))
            push!(rp_p0,   rope_q(ROPE_P0[(f, g)]))
        end
        rope_summary = (fam = rp_fam, gruppo = rp_grp, n = rp_n, coll = rp_coll, rel = rp_rel, ind = rp_ind, p0 = rp_p0,
                        nota = "$(ROPE_EPS_STR); decision threshold $(P_SOGLIA). True group null if |true value| < eps.")
        sm_summary   = (livello = ["Each regime", "All regimes jointly"], vero = [sm_vero_str, sm_vero_str],
                        n = [length(SM_P_vero), length(SMJ_P_vero)],
                        map_ok = [ROPE_scenari[end].map_ok_reg, ROPE_scenari[end].map_ok_joint],
                        p_vero = [ROPE_scenari[end].p_reg, ROPE_scenari[end].p_joint])

    # OK
    # ================================================================
    # H3. CRITERIO PREDITTIVO: REGOLA DI BERNARDO SULLA KL
    # ================================================================
        # Per ogni dataset, regime e quantità (dwell-time, covariate) la perdita attesa a posteriori E[KL_θ | y] è la media della
        # catena KL_RIM sui campioni in cui il regime è visitato; θ rilevante se P(KL_θ >= max{log R, ε L_h(0)} | y) >= P_RIL_KL, con la
        # soglia campione per campione, per ogni regola di REGOLE_KL (P salvata in KL_righe).
        # Modello intero: catena media per regime, campione per campione. Sottomodello: coppia di decisioni (dwell, covariate),
        # per regime (vero da KL_TRUE), per tutti i regimi insieme e per il modello intero (vero dai flag dello scenario).
        # P(sottomodello vero | y): quota di campioni in cui le decisioni campione per campione danno il sottomodello vero.
        KL_righe = NamedTuple[]
        flag_kl  = match(r"_(\d)(\d)(\d)$", scenario_key)
        vero_kl  = flag_kl === nothing ? nothing : (flag_kl[2] == "1", flag_kl[3] == "1")
        SMK      = [(reg_ok = Bool[], reg_P = Float64[], joint_ok = Bool[], joint_P = Float64[],
                     mod_ok = Bool[], mod_P = Float64[], mod_dwell = Bool[], mod_cov = Bool[]) for _ in D_LIST]

        for i in 1:N_dataset
            kd = all_KL[i]
            kd === nothing && continue
            regimi_kl  = sort(parse.(Int, collect(keys(kd.NT))))
            n_reg_veri = count(key -> occursin(r"^ρ_\d+$", key), keys(all_TRUE_VALS[i]))

            # Catene per (quantità, regime): NaN nei campioni in cui il regime non è visitato
            ch_kl = Dict{Tuple{Symbol, Int}, Vector{Float64}}()
            tv_kl = Dict{Tuple{Symbol, Int}, Float64}()
            for q in Q_KL, k in regimi_kl
                key = CHIAVE_KL[q](k)
                (haskey(kd.KL, key) && any(isfinite, kd.KL[key])) || continue
                ch_kl[(q, k)] = kd.KL[key]
                tv_kl[(q, k)] = Float64(get(kd.KLT, key, NaN))
            end

            # Perdita del modello vuoto del regime, L_h(0) (tutti i coefficienti horseshoe): NaN se assente
            S_kl  = isempty(ch_kl) ? 0 : length(first(values(ch_kl)))
            ch_l0 = Dict(k => (haskey(kd.KL, CHIAVE_L0(k)) ? kd.KL[CHIAVE_L0(k)] : fill(NaN, S_kl)) for k in regimi_kl)
            EL0   = Dict(k => (v = filter(isfinite, ch_l0[k]); isempty(v) ? NaN : mean(v)) for k in regimi_kl)

            # Righe per regime
            for ((q, k), c) in ch_kl
                push!(KL_righe, (livello = :regime, q = q, g = kl_gruppo(tv_kl[(q, k)]), EKL = mean(filter(isfinite, c)), EL0 = EL0[k],
                                 P = p_ril_tutte(c, ch_l0[k]), tv = tv_kl[(q, k)]))
            end

            # Modello intero: catena media per regime, campione per campione (anche per L(0))
            tot_kl = Dict{Symbol, Vector{Float64}}()
            tot_l0 = zeros(S_kl)
            for k in regimi_kl, s in 1:S_kl
                c_s = ch_l0[k][s]
                isfinite(c_s) && (tot_l0[s] += c_s)
            end
            tot_l0 ./= max(length(regimi_kl), 1)
            all(k -> all(!isfinite, ch_l0[k]), regimi_kl) && fill!(tot_l0, NaN)
            EL0_m = isempty(tot_l0) ? NaN : mean(tot_l0)
            for q in Q_KL
                ks = [k for k in regimi_kl if haskey(ch_kl, (q, k))]
                isempty(ks) && continue
                t_q = zeros(length(ch_kl[(q, ks[1])]))
                for k in ks, s in eachindex(t_q)
                    c_s = ch_kl[(q, k)][s]
                    isfinite(c_s) && (t_q[s] += c_s)
                end
                t_q ./= length(ks)
                tot_kl[q] = t_q
                tv_q = isempty(kd.KLT) ? NaN : sum(tv_kl[(q, k)] for k in ks) / length(ks)
                push!(KL_righe, (livello = :modello, q = q, g = kl_gruppo(tv_q), EKL = mean(t_q), EL0 = EL0_m,
                                 P = p_ril_tutte(t_q, tot_l0), tv = tv_q))
            end

            # Sottomodelli
            regimi_sm = [k for k in regimi_kl if haskey(ch_kl, (:dwell, k)) && haskey(ch_kl, (:cov, k)) &&
                                                 !isnan(tv_kl[(:dwell, k)]) && !isnan(tv_kl[(:cov, k)])]
            vero_reg  = Dict(k => (tv_kl[(:dwell, k)] > 1e-10, tv_kl[(:cov, k)] > 1e-10) for k in regimi_sm)
            S_i       = isempty(regimi_sm) ? 0 : length(ch_kl[(:dwell, regimi_sm[1])])

            for (id, (_, dR, ε)) in enumerate(REGOLE_KL)

                # Per regime, e tutti i regimi insieme: decisione con P(L >= max{log R, ε L_h(0)} | y) >= P_RIL_KL; P(vero | y) dai
                # campioni (stessa soglia del campione)
                ok_tutti  = true
                ok_draw   = trues(S_i)
                val_draw  = trues(S_i)
                for k in regimi_sm
                    cψ, cn = ch_kl[(:dwell, k)], ch_kl[(:cov, k)]
                    l0     = ch_l0[k]
                    dec_k  = (p_ril_kl(cψ, l0, dR, ε) >= P_RIL_KL, p_ril_kl(cn, l0, dR, ε) >= P_RIL_KL)
                    ok_k   = dec_k == vero_reg[k]
                    push!(SMK[id].reg_ok, ok_k)
                    ok_tutti = ok_tutti && ok_k
                    n_v, n_ok = 0, 0
                    for s in 1:S_i
                        if isfinite(cψ[s]) && isfinite(cn[s])
                            d_s  = soglia_kl(dR, ε, l0[s])
                            ok_s = (cψ[s] >= d_s, cn[s] >= d_s) == vero_reg[k]
                            n_v  += 1
                            n_ok += ok_s
                            ok_draw[s] = ok_draw[s] && ok_s
                        else
                            val_draw[s] = false
                        end
                    end
                    push!(SMK[id].reg_P, n_v > 0 ? n_ok / n_v : NaN)
                end
                if n_reg_veri > 0
                    completo = length(regimi_sm) == n_reg_veri
                    n_val    = count(val_draw)
                    push!(SMK[id].joint_ok, completo && ok_tutti)
                    push!(SMK[id].joint_P,  (completo && n_val > 0) ? count(ok_draw .& val_draw) / n_val : 0.0)
                end

                # Modello intero (vero dai flag dello scenario)
                if vero_kl !== nothing && haskey(tot_kl, :dwell) && haskey(tot_kl, :cov)
                    dec_m = (p_ril_kl(tot_kl[:dwell], tot_l0, dR, ε) >= P_RIL_KL, p_ril_kl(tot_kl[:cov], tot_l0, dR, ε) >= P_RIL_KL)
                    d_ms  = [soglia_kl(dR, ε, x) for x in tot_l0]
                    push!(SMK[id].mod_dwell, dec_m[1] == vero_kl[1])
                    push!(SMK[id].mod_cov,   dec_m[2] == vero_kl[2])
                    push!(SMK[id].mod_ok,    dec_m == vero_kl)
                    push!(SMK[id].mod_P,     mean(((tot_kl[:dwell] .>= d_ms) .== vero_kl[1]) .& ((tot_kl[:cov] .>= d_ms) .== vero_kl[2])))
                end
            end
        end

        # Sintesi dello scenario
        KL_sint = kl_sintesi(KL_righe)
        append!(KL_tot_righe, [merge(r, (scenario = scenario_key,)) for r in KL_righe])
        sm_vero_kl = vero_kl === nothing ? "n/d" : SOTTOMODELLI_KL[vero_kl]
        push!(KL_scenari, (scenario = scenario_key, vero = sm_vero_kl,
                           per_d = [(mod_dwell = pct_vec(r.mod_dwell), mod_cov = pct_vec(r.mod_cov), mod_sm = pct_vec(r.mod_ok),
                                     reg_sm = pct_vec(r.reg_ok), joint_sm = pct_vec(r.joint_ok),
                                     n_mod = length(r.mod_ok), n_reg = length(r.reg_ok), n_joint = length(r.joint_ok),
                                     P_mod = rope_q(r.mod_P), P_reg = rope_q(filter(!isnan, r.reg_P)), P_joint = rope_q(r.joint_P)) for r in SMK]))

        # Stampa a console
        println("\n  --- Criterio predittivo: rilevante se P(KL >= max{log R, ε L0} | y) >= $(P_RIL_KL), soglia campione per campione (ε = 0: soglia fissa di Bernardo) ---")
        if isempty(KL_righe)
            println("    Nessun KL_RIM nei returns_agg: rilanciare concat_post_AM aggiornato.")
        else
            kl_stampa(KL_sint, "    ")
            println("    Sottomodello vero: $(sm_vero_kl)")
            for (id, nd) in enumerate(NOMI_D)
                r = KL_scenari[end].per_d[id]
                println("    $(rpad(nd, 14)) | modello: dwell $(rope_fmt(r.mod_dwell))%, covariate $(rope_fmt(r.mod_cov))%, sottomodello $(rope_fmt(r.mod_sm))% (P vero $(r.P_mod))",
                        " | per regime $(rope_fmt(r.reg_sm))% (P vero $(r.P_reg)) | tutti i regimi $(rope_fmt(r.joint_sm))% (P vero $(r.P_joint))")
            end
        end

        # Tabelle per il PDF (stringhe ASCII: finiscono in R)
        kl_tabelle = NamedTuple[]
        if !isempty(KL_righe)
            push!(kl_tabelle, kl_tabella(KL_sint, "Predictive criterion: % collapsed by rule  |  $(scenario_info_kl(scenario_key))",
                                         "Relevant if P(L >= max(log R, eps L0) | y) >= $(P_RIL_KL), threshold draw by draw; collapsed otherwise. L0: loss of removing all shrunk coefficients of the regime. " *
                                         "'log100': eps = 0 (Bernardo); 'log100 & 5%': eps = 0.05. P(R|y): posterior probability of relevance with rule '$(NOMI_D[ID_PRINC])'. " *
                                         "Whole model: per-regime averages. True group null if the true KL is 0. Last three columns: median [5%, 95%] over datasets."))
            push!(kl_tabelle, kl_tabella_recupero(KL_scenari[end], "Recovery of the generating scenario and sub-model  |  $(scenario_info_kl(scenario_key))"))
        end

    # OK
    # ================================================================
    # GENERAZIONE PDF
    # ================================================================
    base_percorso_multi = joinpath(dir, "NP_NH_HSMM_multi/")
    percorso_multi = joinpath(base_percorso_multi, scenario_key)
    mkpath(percorso_multi)

    # Matrice N_k poolata su tutti i dataset di questo scenario: (M, S_scenario_totale)
    _M_pool      = isempty(all_N_k_out_pool) ? 12 : size(all_N_k_out_pool[1], 1)
    N_k_out_pool = isempty(all_N_k_out_pool) ? zeros(Int64, _M_pool, 0) : hcat(all_N_k_out_pool...)
    # Descrizione dello scenario dalle tre cifre finali del nome (difficoltà dwell, HSMM, covariate)
    
    m_info = match(r"_(\d)(\d)(\d)$", scenario_key)
    scenario_info = m_info === nothing ? "" :
        "dwell difficulty: $(m_info[1])  |  semi-Markov dwell: $(m_info[2] == "1" ? "on" : "off")  |  covariates: $(m_info[3] == "1" ? "on" : "off")"

    NP_NH_HSMM_mcmc.multi_dataset_analysis_pdf(
        scenario_key, percorso_multi, N_dataset,
        K_true_agg, K_est_moda, K_est_pct_correct, 
        all_K_out_pool, all_C_out_pool,
        N_k_out_pool,
        SCALARI_mean_agg, SCALARI_std_agg, SCALARI_vec_agg, N_agg_SCALARI,
        RMSE_agg, MAE_agg, ERR_agg, SNR_agg, MODE_agg, N_agg_BIAS,
        Coverage_agg, Width_agg, Width_q05_agg, Width_q25_agg, Width_q50_agg, Width_q75_agg, Width_q95_agg, ZeroCov_agg, N_agg_IC,
        QV_agg, N_agg_Qv,
        ESS_min_agg, ESS_ic_agg, ESS_vec_agg, N_agg_Ess,
        RHAT_ic_agg, RHAT_worst_agg, N_agg_RHAT,
        FAM_labels, FAM_ncomp, FAM_zbias, FAM_cov,
        FAM_ess_min, FAM_rhat_max, FAM_pit_vals, FAM_zb_lab, FAM_zb_val;
        MEAN_agg      = MEAN_agg,
        id_summary    = id_summary,
        atom_summary  = atom_summary,
        scenario_info = scenario_info,
        extra_tables  = kl_tabelle
    )

    # Figure singole per il paper (PNG + PDF, senza titolo)
    NP_NH_HSMM_mcmc.posterior_count_plot(all_K_out_pool, percorso_multi, "posterior_K.png"; v_true = K_true_agg, xlab = "Number of active regimes K", title_str = "Posterior distribution of K", gen_pdf = true, flag_title = false)
    NP_NH_HSMM_mcmc.posterior_count_plot(all_C_out_pool, percorso_multi, "posterior_C.png"; v_true = K_true_agg, xlab = "Number of occupied regimes C", title_str = "Posterior distribution of C", gen_pdf = true, flag_title = false)
    if size(N_k_out_pool, 2) > 0
        NP_NH_HSMM_mcmc.occupancy_boxplot(N_k_out_pool, percorso_multi, "occupancy.png"; title_str = "Posterior occupancy per component (pooled)", gen_pdf = true, flag_title = false)
    end

    # ----------------------------------------------------------------
    # ACCUMULO NEI POOL COLLASSO
    # ----------------------------------------------------------------
    m_flag = match(r"_(\d)(\d)(\d)$", scenario_key)
    if m_flag !== nothing
        flag_hsmm_sc = parse(Bool, m_flag[2])
        flag_cov_sc  = parse(Bool, m_flag[3])

        for key in all_keys_BIAS

            # Solo β e α, no intercette (j=1)
            startswith(key, "β_") || startswith(key, "α_") || continue
            endswith(key, "_1")   && continue

            # Identifica il tipo di coefficiente
            is_dwell = startswith(key, "β_") && endswith(key, "_2")
            is_cov_β = startswith(key, "β_") && endswith(key, "_3")
            is_cov_α = startswith(key, "α_") && endswith(key, "_2")

            # Salta se non è nessuno dei tre tipi
            is_dwell || is_cov_β || is_cov_α || continue

            # Determina se collassato in questo scenario
            collapsed = is_dwell ? !flag_hsmm_sc : !flag_cov_sc

            # Sceglie il pool corretto — separato per tipo
            pool = if is_dwell
                collapsed ? pool_coll_β_dwell : pool_non_coll_β_dwell
            elseif is_cov_β
                collapsed ? pool_coll_β_cov : pool_non_coll_β_cov
            else  # is_cov_α
                collapsed ? pool_coll_α_cov : pool_non_coll_α_cov
            end

            # Recupera le metriche vettoriali
            snr_vec  = get(SNR_vec_agg,   key, Float64[])
            mode_vec = get(MODE_vec_agg,   key, Float64[])
            wid_vec  = get(Width_vec_agg,  key, Float64[])
            zcov_val = get(ZeroCov_agg,    key, NaN)

            # Pool marginali: ogni metrica usa tutti i propri valori validi (i tre vettori hanno filtri diversi e non sono appaiati).
            # La moda entra in valore assoluto: il criterio di shrinkage è |moda| ≈ 0, e i coefficienti non collassati hanno segni diversi.
            if !isnan(zcov_val)
                append!(pool["SNR"],   snr_vec)
                append!(pool["MODE"],  abs.(mode_vec))
                append!(pool["Width"], wid_vec)
                push!(pool["ZeroCov"], zcov_val)
            end

        end
    end

    println("  PDF generato in: $(percorso_multi)")

end

println("\n===== ANALISI MULTI-DATASET COMPLETATA =====")

# ================================================================
# REGOLA ROPE: TUTTI GLI SCENARI INSIEME (cfr. Tabella 5 dell'articolo)
# ================================================================
println("\n===== REGOLA ROPE: TUTTI GLI SCENARI (ε = $(rope_fmt(EPS_ROPE[:beta])) per β e Δ = ψ·E[D], $(rope_fmt(EPS_ROPE[:alpha])) per α; soglia $(P_SOGLIA)) =====")
println("  famiglia | gruppo vero | n     | collassato % | rilevante % | indeterminato % | P(|θ|<ε) mediana [5%, 95%]")
for f in FAM_ROPE, g in (:nullo, :non_nullo)
    v = ROPE_tot_cl[(f, g)]
    isempty(v) && continue
    println("  $(rpad(String(f), 8)) | $(rpad(String(g), 11)) | $(rpad(length(v), 5)) | ",
            "$(rpad(rope_fmt(rope_pct(v, :collassato)), 12)) | $(rpad(rope_fmt(rope_pct(v, :rilevante)), 11)) | ",
            "$(rpad(rope_fmt(rope_pct(v, :indeterminato)), 15)) | $(rope_q(ROPE_tot_P0[(f, g)]))")
end
println("\n  Recupero del sottomodello per scenario:")
println("  scenario | vero | per regime: moda = vero % , P(vero) | congiunto: moda = vero % , P(vero)")
for r in ROPE_scenari
    println("  $(r.scenario) | $(r.vero) | $(rope_fmt(r.map_ok_reg))%, $(r.p_reg) | $(rope_fmt(r.map_ok_joint))%, $(r.p_joint)")
end

# Salvataggio delle sintesi ROPE (per le tabelle dell'articolo)
mkpath(joinpath(dir, "NP_NH_HSMM_multi"))
path_rope = joinpath(dir, "NP_NH_HSMM_multi", "rope_summary.jld2")
@save path_rope ROPE_tot_cl ROPE_tot_P0 ROPE_scenari EPS_ROPE P_SOGLIA
println("  Sintesi ROPE salvate in: ", path_rope)

# ================================================================
# CRITERIO PREDITTIVO (REGOLA DI BERNARDO): TUTTI GLI SCENARI INSIEME
# ================================================================
println("\n===== CRITERIO PREDITTIVO: TUTTI GLI SCENARI (rilevante se P(KL >= max{log R, ε L0} | y) >= $(P_RIL_KL)) =====")
if isempty(KL_tot_righe)
    println("  Nessun KL_RIM trovato: rilanciare concat_post_AM aggiornato.")
else
    kl_stampa(kl_sintesi(KL_tot_righe), "  ")
    println("\n  Recupero dello scenario e del sottomodello (% corretti):")
    println("  scenario | vero | regola | modello: dwell, covariate, sottomodello | per regime | tutti i regimi")
    for r in KL_scenari, (id, nd) in enumerate(NOMI_D)
        p = r.per_d[id]
        println("  $(r.scenario) | $(r.vero) | $(nd) | $(rope_fmt(p.mod_dwell)), $(rope_fmt(p.mod_cov)), $(rope_fmt(p.mod_sm)) | $(rope_fmt(p.reg_sm)) | $(rope_fmt(p.joint_sm))")
    end
end

path_kl = joinpath(dir, "NP_NH_HSMM_multi", "kl_summary.jld2")
@save path_kl KL_tot_righe KL_scenari REGOLE_KL P_RIL_KL
println("  Sintesi KL salvate in: ", path_kl)

println("\n===== GENERAZIONE PDF COLLASSO HORSESHOE =====")
println("  Pool β dwell non-collassato: $(length(pool_non_coll_β_dwell["SNR"])) osservazioni")
println("  Pool β dwell collassato    : $(length(pool_coll_β_dwell["SNR"])) osservazioni")
println("  Pool β cov non-collassato  : $(length(pool_non_coll_β_cov["SNR"])) osservazioni")
println("  Pool β cov collassato      : $(length(pool_coll_β_cov["SNR"])) osservazioni")
println("  Pool α cov non-collassato  : $(length(pool_non_coll_α_cov["SNR"])) osservazioni")
println("  Pool α cov collassato      : $(length(pool_coll_α_cov["SNR"])) osservazioni")

any_data = !isempty(pool_non_coll_β_dwell["SNR"]) || 
           !isempty(pool_non_coll_β_cov["SNR"])   || 
           !isempty(pool_non_coll_α_cov["SNR"])

if any_data

    base_percorso_multi = joinpath(dir, "NP_NH_HSMM_multi/")
    mkpath(base_percorso_multi)
    collasso_pdf_path = joinpath(base_percorso_multi, "collasso_horseshoe.pdf")
    collasso_pdf_path = replace(collasso_pdf_path, "\\" => "/")

    # β dwell
    snr_coll_bd     = pool_coll_β_dwell["SNR"]
    snr_noncoll_bd  = pool_non_coll_β_dwell["SNR"]
    mode_coll_bd    = pool_coll_β_dwell["MODE"]
    mode_noncoll_bd = pool_non_coll_β_dwell["MODE"]
    zcov_coll_bd    = pool_coll_β_dwell["ZeroCov"]
    zcov_noncoll_bd = pool_non_coll_β_dwell["ZeroCov"]
    wid_coll_bd     = pool_coll_β_dwell["Width"]
    wid_noncoll_bd  = pool_non_coll_β_dwell["Width"]

    # β cov
    snr_coll_bc     = pool_coll_β_cov["SNR"]
    snr_noncoll_bc  = pool_non_coll_β_cov["SNR"]
    mode_coll_bc    = pool_coll_β_cov["MODE"]
    mode_noncoll_bc = pool_non_coll_β_cov["MODE"]
    zcov_coll_bc    = pool_coll_β_cov["ZeroCov"]
    zcov_noncoll_bc = pool_non_coll_β_cov["ZeroCov"]
    wid_coll_bc     = pool_coll_β_cov["Width"]
    wid_noncoll_bc  = pool_non_coll_β_cov["Width"]

    # α cov
    snr_coll_ac     = pool_coll_α_cov["SNR"]
    snr_noncoll_ac  = pool_non_coll_α_cov["SNR"]
    mode_coll_ac    = pool_coll_α_cov["MODE"]
    mode_noncoll_ac = pool_non_coll_α_cov["MODE"]
    zcov_coll_ac    = pool_coll_α_cov["ZeroCov"]
    zcov_noncoll_ac = pool_non_coll_α_cov["ZeroCov"]
    wid_coll_ac     = pool_coll_α_cov["Width"]
    wid_noncoll_ac  = pool_non_coll_α_cov["Width"]

    @rput snr_coll_bd snr_noncoll_bd mode_coll_bd mode_noncoll_bd
    @rput zcov_coll_bd zcov_noncoll_bd wid_coll_bd wid_noncoll_bd
    @rput snr_coll_bc snr_noncoll_bc mode_coll_bc mode_noncoll_bc
    @rput zcov_coll_bc zcov_noncoll_bc wid_coll_bc wid_noncoll_bc
    @rput snr_coll_ac snr_noncoll_ac mode_coll_ac mode_noncoll_ac
    @rput zcov_coll_ac zcov_noncoll_ac wid_coll_ac wid_noncoll_ac
    @rput collasso_pdf_path

    R"""
    if (np_has_cairo) cairo_pdf(collasso_pdf_path, width = 16, height = 10, onefile = TRUE) else pdf(collasso_pdf_path, width = 16, height = 10, onefile = TRUE, useDingbats = FALSE)

    col_coll    <- np_col_true
    col_noncoll <- np_col_est
    fmt3 <- function(x) ifelse(is.na(x)|is.nan(x), "NaN", as.character(round(x,3)))

    metriche <- c("|posterior mean| / posterior sd", "|posterior mode| (KDE)", "Share of 95% CIs including 0", "95% CI width")
    plot_boxplot_page <- function(coll_list, noncoll_list, titolo) {
        par(mfrow=c(2,2), mar=c(5,4,4,2))
        for (i in seq_along(metriche)) {
            vc <- coll_list[[i]]
            vn <- noncoll_list[[i]]
            if (length(vc) < 2 || length(vn) < 2) {
                plot.new()
                title(main=paste0(titolo, " - ", metriche[i], " (insufficient data)"))
                next
            }
            boxplot(list("Non-collapsed"=vn, "Collapsed"=vc),
                    main    = paste0(titolo, " - ", metriche[i]),
                    col     = c(col_noncoll, col_coll),
                    border  = "grey30",
                    ylab    = metriche[i],
                    las     = 1,
                    outline = FALSE)
            mtext(paste0("N_nc=", length(vn), "  N_c=", length(vc)),
                  side=3, cex=0.65)
        }
    }

    plot_density_page <- function(coll_list, noncoll_list, titolo) {
        par(mfrow=c(2,2), mar=c(5,4,4,2))
        for (i in seq_along(metriche)) {
            vc <- coll_list[[i]]
            vn <- noncoll_list[[i]]
            if (length(vc) < 5 || length(vn) < 5) {
                plot.new()
                title(main=paste0(titolo, " - ", metriche[i], " (insufficient data)"))
                next
            }
            xr <- range(c(vc, vn), na.rm=TRUE)
            dc <- density(vc)
            dn <- density(vn)
            yr <- c(0, max(dc$y, dn$y) * 1.1)
            plot(dn, col=col_noncoll, lwd=2,
                 xlim=xr, ylim=yr,
                 main=paste0(titolo, " - ", metriche[i]),
                 xlab=metriche[i], ylab="Density")
            lines(dc, col=col_coll, lwd=2)
            legend("topright",
                   legend = c("Non-collapsed", "Collapsed"),
                   col    = c(col_noncoll, col_coll),
                   lwd=2, bty="n", cex=0.8)
            mtext(paste0("N_nc=", length(vn), "  N_c=", length(vc)),
                  side=3, cex=0.65)
        }
    }

    plot_table_page <- function(coll_list, noncoll_list, titolo) {
        par(mfrow=c(1,1), mar=c(2,2,3,2))
        plot.new()
        title(main=paste0("Horseshoe collapse - ", titolo),
              cex.main=1.4, font.main=2)
        col_names <- c("Metric", "Mean NC", "SD NC", "Median NC",
                                  "Mean C",  "SD C",  "Median C")
        n_cols <- length(col_names)
        x_pos  <- seq(0.02, 0.98, length.out=n_cols)
        y0 <- 0.88
        dy <- 0.12
        for (j in seq_len(n_cols))
            text(x_pos[j], y0, col_names[j], font=2, cex=0.70, adj=0.5)
        abline(h=y0 - 0.02, col="grey50")
        for (i in seq_along(metriche)) {
            y  <- y0 - i * dy
            vc <- coll_list[[i]]
            vn <- noncoll_list[[i]]
            vals <- c(metriche[i],
                      fmt3(mean(vn,   na.rm=TRUE)),
                      fmt3(sd(vn,     na.rm=TRUE)),
                      fmt3(median(vn, na.rm=TRUE)),
                      fmt3(mean(vc,   na.rm=TRUE)),
                      fmt3(sd(vc,     na.rm=TRUE)),
                      fmt3(median(vc, na.rm=TRUE)))
            for (j in seq_len(n_cols))
                text(x_pos[j], y, vals[j], cex=0.70, adj=0.5)
        }
    }

    # beta dwell
    coll_bd    <- list(snr_coll_bd,    mode_coll_bd,    zcov_coll_bd,    wid_coll_bd)
    noncoll_bd <- list(snr_noncoll_bd, mode_noncoll_bd, zcov_noncoll_bd, wid_noncoll_bd)
    plot_boxplot_page(coll_bd, noncoll_bd, "beta dwell-time")
    plot_density_page(coll_bd, noncoll_bd, "beta dwell-time")
    plot_table_page(  coll_bd, noncoll_bd, "beta dwell-time")

    # beta cov
    coll_bc    <- list(snr_coll_bc,    mode_coll_bc,    zcov_coll_bc,    wid_coll_bc)
    noncoll_bc <- list(snr_noncoll_bc, mode_noncoll_bc, zcov_noncoll_bc, wid_noncoll_bc)
    plot_boxplot_page(coll_bc, noncoll_bc, "beta covariate")
    plot_density_page(coll_bc, noncoll_bc, "beta covariate")
    plot_table_page(  coll_bc, noncoll_bc, "beta covariate")

    # alpha cov
    coll_ac    <- list(snr_coll_ac,    mode_coll_ac,    zcov_coll_ac,    wid_coll_ac)
    noncoll_ac <- list(snr_noncoll_ac, mode_noncoll_ac, zcov_noncoll_ac, wid_noncoll_ac)
    plot_boxplot_page(coll_ac, noncoll_ac, "alpha covariate")
    plot_density_page(coll_ac, noncoll_ac, "alpha covariate")
    plot_table_page(  coll_ac, noncoll_ac, "alpha covariate")

    dev.off()
    """

    println("  PDF collasso salvato in: ", collasso_pdf_path)

else
    println("  Pool insufficienti per generare il PDF collasso.")
end