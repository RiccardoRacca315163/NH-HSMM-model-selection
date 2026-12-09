# ============================================================
# aggregate_regimes_AM.jl
# ============================================================
dir = joinpath(@__DIR__, "NP_NH_HSMM")

using Pkg
Pkg.activate(joinpath(dir, "NP_NH_HSMM_scripts"))

using JLD2
using Printf
using Statistics

# ============================================================
# A. PARAMETRI
# ============================================================

    T          :: Int64 = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 2000
    M          :: Int64 = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 12
    K          :: Int64 = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 4
    iter       :: Int64 = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 200000
    DIFFICOLTA :: Bool  = length(ARGS) >= 5 ? parse(Bool, ARGS[5]) : true        # true: intercette vicine ("near")

    # Regola KL (la principale del paper)
    D_STAR, EPS, P_RIL = log(100), 0.05, 0.5

    SOTTOMODELLI = [((false, false), "HMM"), ((false, true), "NH-HMM"), ((true, false), "HSMM"), ((true, true), "NH-HSMM")]

    base_percorso_concat = joinpath(dir, "NP_NH_HSMM_outs", "concat")
    percorso_out         = joinpath(dir, "NP_NH_HSMM_multi", "regimi_T$(T)_M$(M)_K$(K)_it$(Int(iter/1000))k_d$(Int(DIFFICOLTA))")
    mkpath(percorso_out)

# ============================================================
# B. FUNZIONI
# ============================================================

q_o_nan(v, p) = isempty(v) ? NaN : quantile(v, p)
f3(x) = isnan(x) ? "NA" : @sprintf("%.3f", x)
f1(x) = isnan(x) ? "NA" : @sprintf("%.1f", x)
qstr(v) = isempty(v) ? "NA" : "$(f3(median(v))) [$(f3(quantile(v, 0.05))), $(f3(quantile(v, 0.95)))]"

# OK
function carica(path::String)
    """
    Dal returns_agg.jld2 di un dataset: scalari, catene di K e C, occupazione (M x S) e perdite KL (con i valori veri).
    """
    return jldopen(path, "r") do f
        (SCALARI = f["SCALARI"], K = Int.(vec(f["K_out_concat"])), C = Int.(vec(f["C_out_concat"])),
         N = Matrix{Int}(f["N_k_out_concat"]),
         KL = haskey(f, "KL_RIM") ? f["KL_RIM"] : Dict{String, Vector{Float64}}(),
         KLT = haskey(f, "KL_TRUE") ? f["KL_TRUE"] : Dict{String, Float64}())
    end
end

# OK
function p_ril(c::AbstractVector, c0::AbstractVector)::Float64
    """
    P(rilevante | y): quota di campioni (perdita finita) con L^(s) >= max{log R, ε L0^(s)}.
    """
    n, ok = 0, 0
    for s in eachindex(c)
        isfinite(c[s]) || continue
        n  += 1
        ok += c[s] >= (isfinite(c0[s]) ? max(D_STAR, EPS * c0[s]) : D_STAR)
    end
    return n > 0 ? ok / n : NaN
end

# OK
function ril_s(c::Float64, c0::Float64)::Bool
    """
    Decisione nel singolo campione: L^(s) >= max{log R, ε L0^(s)} (soglia fissa log R se L0^(s) non è finito).
    """
    return c >= (isfinite(c0) ? max(D_STAR, EPS * c0) : D_STAR)
end

# OK
function p_sottomodello(cw::AbstractVector, cc::AbstractVector, c0::AbstractVector, vw::Bool, vc::Bool)::Float64
    """
    P(sottomodello vero | y): quota di campioni (perdite finite) in cui le decisioni su dwell (cw) e covariate (cc) coincidono
    con i valori veri (vw, vc).
    """
    n, ok = 0, 0
    for s in eachindex(cw)
        (isfinite(cw[s]) && isfinite(cc[s])) || continue
        n  += 1
        ok += (ril_s(cw[s], c0[s]) == vw) && (ril_s(cc[s], c0[s]) == vc)
    end
    return n > 0 ? ok / n : NaN
end

# ============================================================
# C. CARICAMENTO E SINTESI PER SCENARIO
# ============================================================

    core = "_T$(T)_M$(M)_K$(K)_it$(Int(iter/1000))k_"
    cartelle = filter(f -> isdir(joinpath(base_percorso_concat, f)) && occursin(r"^AGG_s\d+_", f) && occursin(core, f),
                      readdir(base_percorso_concat))

    righe_reg = String["scenario,n_dataset,pct_Chat_eq_K,ARI_mean,ARI_median,ARI_q05,ARI_q95,PC_true_median,PC_true_q05,PC_true_q95,PK_true_median,PK_true_q05,PK_true_q95,pct_draws_extra,extra_obs_median,extra_obs_q95,extra_obs_max"]
    righe_pck = String["scenario,quantita,valore,prob_media"]
    righe_kl  = String["scenario,regime,componente,gruppo_vero,n,pct_corrette,P_mediana,P_q05,P_q95"]
    righe_klP = String["scenario,livello,componente,gruppo_vero,n,pct_corrette,P_mediana,P_q05,P_q95"]

    for (hc, nome) in SOTTOMODELLI
        flag  = "_$(Int(DIFFICOLTA))$(Int(hc[1]))$(Int(hc[2]))"
        paths = [joinpath(base_percorso_concat, f, "returns_agg.jld2") for f in cartelle if endswith(f, flag)]
        paths = filter(isfile, paths)
        println("\n===== $(nome) (flag $(flag[2:end])): $(length(paths)) dataset =====")
        isempty(paths) && continue

        Chat = Int[]; ari = Float64[]; pc_true = Float64[]; pk_true = Float64[]
        distC = zeros(M + 1); distK = zeros(M + 1)                        # P(C = c), P(K = k) mediate sui dataset (indice c+1)
        n_draws = 0; n_extra = 0; extra_obs = Int[]
        kl = Dict{Tuple{Int, String, Symbol}, Vector{Tuple{Bool, Float64}}}()   # (regime, componente, gruppo) -> (corretta, P)
        klP = Dict{Tuple{String, String, Symbol}, Vector{Tuple{Bool, Float64}}}()   # (livello, componente, gruppo) -> (corretta, P)
        sm_mod = Bool[]                                                          # sottomodello del modello intero corretto

        for p in paths
            d = carica(p)
            ke = Float64(get(d.SCALARI, "K_est", NaN)); isnan(ke) || push!(Chat, Int(round(ke)))
            a = Float64(get(d.SCALARI, "ARI", NaN)); isnan(a) || push!(ari, a)
            S = length(d.C)
            push!(pc_true, mean(d.C .== K)); push!(pk_true, mean(d.K .== K))
            for c in d.C; distC[min(c, M) + 1] += 1 / S; end
            for k in d.K; distK[min(k, M) + 1] += 1 / S; end

            # Osservazioni nei regimi oltre i K veri: i K regimi con l'occupazione media più alta sono quelli veri (le etichette
            # dopo il label switching non sono necessariamente 1:K), gli altri sono in più
            extra_r = sortperm(vec(mean(d.N, dims = 2)), rev = true)[(K + 1):end]
            for s in 1:size(d.N, 2)
                e = sum(@view d.N[extra_r, s])
                n_draws += 1
                if e > 0
                    n_extra += 1
                    push!(extra_obs, e)
                end
            end

            # Regola KL per regime: dwell (β_k_2) e covariate (nh_k), L0 = hmm_k
            for (key, v) in d.KL
                mm = match(r"^(β_(\d+)_2|nh_(\d+))$", key)
                mm === nothing && continue
                k    = parse(Int, something(mm[2], mm[3]))
                comp = startswith(key, "β") ? "dwell" : "covariates"
                l0   = get(d.KL, "hmm_$(k)", fill(NaN, length(v)))
                tv   = Float64(get(d.KLT, key, NaN))
                isnan(tv) && continue
                P    = p_ril(v, l0)
                isnan(P) && continue
                gr   = tv > 1e-10 ? :non_nullo : :nullo
                push!(get!(kl, (k, comp, gr), Tuple{Bool, Float64}[]), ((P >= P_RIL) == (gr === :non_nullo), P))
                push!(get!(klP, ("regime", comp, gr), Tuple{Bool, Float64}[]), ((P >= P_RIL) == (gr === :non_nullo), P))
            end

            # Modello intero: catene medie sui regimi, campione per campione (somma dei valori finiti / numero di regimi),
            # anche per L(0); gruppo vero dalla media dei KL veri sui regimi
            ch = Dict{Tuple{String, Int}, Vector{Float64}}(); tvd = Dict{Tuple{String, Int}, Float64}(); l0d = Dict{Int, Vector{Float64}}()
            for (key, v) in d.KL
                any(isfinite, v) || continue
                m0 = match(r"^hmm_(\d+)$", key)
                m0 === nothing || (l0d[parse(Int, m0[1])] = v)
                mm = match(r"^(β_(\d+)_2|nh_(\d+))$", key)
                mm === nothing && continue
                k = parse(Int, something(mm[2], mm[3]))
                comp = startswith(key, "β") ? "dwell" : "covariates"
                ch[(comp, k)] = v; tvd[(comp, k)] = Float64(get(d.KLT, key, NaN))
            end
            isempty(ch) && continue
            S_d    = length(first(values(ch)))
            tot_l0 = fill(NaN, S_d)
            if !isempty(l0d)
                tot_l0 = [sum(filter(isfinite, [l0d[k][s] for k in keys(l0d)]); init = 0.0) / length(l0d) for s in 1:S_d]
            end
            dec_mod = Dict{String, Union{Nothing, Bool}}()
            tch     = Dict{String, Tuple{Vector{Float64}, Bool}}()                 # catena media e valore vero, per il sottomodello
            for comp in ("dwell", "covariates")
                ks = sort([k for (c, k) in keys(ch) if c == comp])
                dec_mod[comp] = nothing
                isempty(ks) && continue
                t_c = [sum(filter(isfinite, [ch[(comp, k)][s] for k in ks]); init = 0.0) / length(ks) for s in 1:S_d]
                tv  = sum(tvd[(comp, k)] for k in ks) / length(ks)
                isnan(tv) && continue
                P   = p_ril(t_c, tot_l0)
                isnan(P) && continue
                gr  = tv > 1e-10 ? :non_nullo : :nullo
                ok  = (P >= P_RIL) == (gr === :non_nullo)
                dec_mod[comp] = ok
                tch[comp]     = (t_c, gr === :non_nullo)
                push!(get!(klP, ("model", comp, gr), Tuple{Bool, Float64}[]), (ok, P))
            end
            (dec_mod["dwell"] === nothing || dec_mod["covariates"] === nothing) || push!(sm_mod, dec_mod["dwell"] && dec_mod["covariates"])

            # Sottomodello del modello intero: decisione corretta e P(sottomodello vero | y)
            if haskey(tch, "dwell") && haskey(tch, "covariates")
                (tw, vw), (tc, vc) = tch["dwell"], tch["covariates"]
                Psm = p_sottomodello(tw, tc, tot_l0, vw, vc)
                isnan(Psm) || push!(get!(klP, ("model", "sub-model", :tutti), Tuple{Bool, Float64}[]),
                                    (dec_mod["dwell"] && dec_mod["covariates"], Psm))
            end

            # Sottomodello di ciascun regime: decisione corretta e P(sottomodello vero | y), con L0 del regime
            for k in sort(unique([k for (_, k) in keys(ch)]))
                (haskey(ch, ("dwell", k)) && haskey(ch, ("covariates", k))) || continue
                tvw, tvc = tvd[("dwell", k)], tvd[("covariates", k)]
                (isnan(tvw) || isnan(tvc)) && continue
                vw, vc = tvw > 1e-10, tvc > 1e-10
                l0     = get(l0d, k, fill(NaN, S_d))
                cw, cc = ch[("dwell", k)], ch[("covariates", k)]
                Psm    = p_sottomodello(cw, cc, l0, vw, vc)
                isnan(Psm) && continue
                corr   = ((p_ril(cw, l0) >= P_RIL) == vw) && ((p_ril(cc, l0) >= P_RIL) == vc)
                push!(get!(klP, ("regime", "sub-model", :tutti), Tuple{Bool, Float64}[]), (corr, Psm))
            end
        end

        nd = length(paths)
        distC ./= nd; distK ./= nd
        pct_C = 100 * mean(Chat .== K)
        println("  Ĉ = $(K): $(f1(pct_C))% dei dataset   (Ĉ osservati: $(join(sort(unique(Chat)), ", ")))")
        println("  ARI: media $(f3(mean(ari))), mediana [Q05, Q95] $(qstr(ari))")
        println("  P(C = $(K) | y) per dataset: $(qstr(pc_true)),  media $(f3(mean(pc_true)))")
        println("  P(K = $(K) | y) per dataset: $(qstr(pk_true)),  media $(f3(mean(pk_true)))")
        println("  P(C = c | y) media sui dataset: ", join(["$(c): $(f3(distC[c + 1]))" for c in 1:M if distC[c + 1] > 5e-4], ", "))
        println("  P(K = k | y) media sui dataset: ", join(["$(k): $(f3(distK[k + 1]))" for k in 1:M if distK[k + 1] > 5e-4], ", "))
        println("  Campioni con osservazioni oltre i $(K) regimi veri: $(f1(100 * n_extra / max(n_draws, 1)))%; ",
                isempty(extra_obs) ? "nessuno" : "osservazioni in più: mediana $(median(extra_obs)), Q95 $(quantile(extra_obs, 0.95)), max $(maximum(extra_obs))")

        push!(righe_reg, join([nome, nd, f1(pct_C), f3(mean(ari)), f3(q_o_nan(ari, 0.5)), f3(q_o_nan(ari, 0.05)), f3(q_o_nan(ari, 0.95)),
                               f3(median(pc_true)), f3(quantile(pc_true, 0.05)), f3(quantile(pc_true, 0.95)),
                               f3(median(pk_true)), f3(quantile(pk_true, 0.05)), f3(quantile(pk_true, 0.95)),
                               f1(100 * n_extra / max(n_draws, 1)),
                               isempty(extra_obs) ? "NA" : string(median(extra_obs)),
                               isempty(extra_obs) ? "NA" : string(quantile(extra_obs, 0.95)),
                               isempty(extra_obs) ? "NA" : string(maximum(extra_obs))], ","))
        for c in 1:M; distC[c + 1] > 0 && push!(righe_pck, "$(nome),C,$(c),$(distC[c + 1])"); end
        for k in 1:M; distK[k + 1] > 0 && push!(righe_pck, "$(nome),K,$(k),$(distK[k + 1])"); end

        println("  Regola KL per regime (log 100, 5%, P >= 1/2): regime | componente | gruppo vero | n | corrette % | P mediana [Q05, Q95]")
        for key in sort(collect(keys(kl)))
            v  = kl[key]
            Ps = [x[2] for x in v]
            pc = 100 * mean([x[1] for x in v])
            println("    $(key[1]) | $(rpad(key[2], 10)) | $(rpad(String(key[3]), 9)) | $(rpad(length(v), 4)) | $(rpad(f1(pc), 6)) | $(qstr(Ps))")
            push!(righe_kl, join([nome, key[1], key[2], String(key[3]), length(v), f1(pc), f3(median(Ps)), f3(quantile(Ps, 0.05)), f3(quantile(Ps, 0.95))], ","))
        end

        println("  Regola KL ai due livelli: livello | componente | gruppo vero | n | corrette % | P mediana [Q05, Q95]")
        for key in sort(collect(keys(klP)))
            v  = klP[key]
            Ps = [x[2] for x in v]
            pc = 100 * mean([x[1] for x in v])
            println("    $(rpad(key[1], 6)) | $(rpad(key[2], 10)) | $(rpad(String(key[3]), 9)) | $(rpad(length(v), 4)) | $(rpad(f1(pc), 6)) | $(qstr(Ps))")
            push!(righe_klP, join([nome, key[1], key[2], String(key[3]), length(v), f1(pc), f3(median(Ps)), f3(quantile(Ps, 0.05)), f3(quantile(Ps, 0.95))], ","))
        end
        println("  Sottomodello del modello intero corretto (controllo con la tabella del paper): $(f1(100 * mean(sm_mod)))% su $(length(sm_mod)) dataset")
    end

# ============================================================
# D. SALVATAGGIO
# ============================================================

    write(joinpath(percorso_out, "regimi.csv"),        join(righe_reg, "\n") * "\n")
    write(joinpath(percorso_out, "posterior_CK.csv"),  join(righe_pck, "\n") * "\n")
    write(joinpath(percorso_out, "kl_regimi.csv"),     join(righe_kl,  "\n") * "\n")
    write(joinpath(percorso_out, "kl_P.csv"),          join(righe_klP, "\n") * "\n")
    println("\nSalvati regimi.csv, posterior_CK.csv, kl_regimi.csv, kl_P.csv in ", percorso_out)