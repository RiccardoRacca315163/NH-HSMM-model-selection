# ============================================================
# real_summary_AM.jl
# ============================================================
dir = joinpath(@__DIR__, "NP_NH_HSMM")

using Pkg
Pkg.activate(joinpath(dir, "NP_NH_HSMM_scripts"))

using LinearAlgebra
BLAS.set_num_threads(8)

using JLD2
using Printf
using Statistics
include(joinpath(dir, "NP_NH_HSMM_scripts", "NP_NH_HSMM_returns_io.jl"))
using NP_NH_HSMM_mcmc

# ============================================================
# A0. PARAMETRI
# ============================================================

    dataset_name     = length(ARGS) >= 1 ? ARGS[1] : "RedFox"
    individuo_target = length(ARGS) >= 2 ? ARGS[2] : "S18F02"
    iter             :: Int64 = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 200000
    M                :: Int64 = 12
    subsample_step   :: Int64 = 1

    # Come in mainReal
    all_covariate_cols = [:temperature, :wind_speed, :radiation, :cloud_cover, :day_night, :water_dist]
    covariate_cols     = [:temperature, :radiation, :day_night, :water_dist]
    covariate_string   = join([c in covariate_cols ? "1" : "0" for c in all_covariate_cols])
    n_cov              = length(covariate_cols)
    link_z_to_x        = vcat([0], collect(3:(2 + n_cov)))
    w0, w1, c0         = 1/3, 1/3, 0.025

    path_csv             = joinpath(dirname(dir), "Processed_Data", "$(dataset_name)_df_$(individuo_target).csv")
    base_percorso_out    = joinpath(dir, "NP_NH_HSMM_outs")
    base_percorso_concat = joinpath(base_percorso_out, "concat")
    percorso_res         = joinpath(dir, "NP_NH_HSMM_multi", "real_summary_$(dataset_name)$(individuo_target)")
    mkpath(percorso_res)

# ============================================================
# B. FUNZIONI
# ============================================================

f3(x) = (x isa Real && isnan(x)) ? "NA" : @sprintf("%.3f", x)
f4(x) = (x isa Real && isnan(x)) ? "NA" : @sprintf("%.4f", x)
q_o_nan(v, p) = isempty(v) ? NaN : quantile(v, p)

# OK
function split_csv(line::AbstractString)::Vector{String}
    """
    Divide una riga CSV sulle virgole fuori dalle virgolette (le virgolette vengono tolte).
    """
    out = String[]; buf = IOBuffer(); in_q = false
    for ch in line
        if ch == '"'
            in_q = !in_q
        elseif ch == ',' && !in_q
            push!(out, String(take!(buf)))
        else
            write(buf, ch)
        end
    end
    push!(out, String(take!(buf)))
    return out
end

valore(s::AbstractString) = (v = tryparse(Float64, strip(s)); v === nothing ? NaN : v)

# OK
function prova_datetime(s::AbstractString)
    """
    Prova alcuni formati comuni di data-ora; nothing se nessuno funziona.
    """
    t = strip(replace(s, r"(\.\d+)?(Z|[+-]\d\d:?\d\d)?$" => ""))
    for fmt in ("yyyy-mm-dd HH:MM:SS", "yyyy-mm-ddTHH:MM:SS", "yyyy-mm-dd HH:MM", "dd/mm/yyyy HH:MM:SS", "dd/mm/yyyy HH:MM")
        d = tryparse(NP_NH_HSMM_mcmc.Dates.DateTime, t, NP_NH_HSMM_mcmc.Dates.DateFormat(fmt))
        d !== nothing && return d
    end
    return nothing
end

# OK
function famiglia_tab(key::String)::String
    """
    Famiglia di un parametro, con tutte le covariate in β[3] e α[2] (come aggregate_table.jl).
    """
    f = NP_NH_HSMM_mcmc.famiglia_di(key)
    mm = match(r"^(β|α)\[(\d+)\]$", f)
    mm === nothing && return f
    j = parse(Int, mm[2])
    return mm[1] == "β" ? (j >= 3 ? "β[3]" : f) : (j >= 2 ? "α[2]" : f)
end

# OK
function sintesi(ch::AbstractVector)
    """
    Media, mediana, IC 95%, quota esattamente 0 e 1 (per ρ).
    """
    v = filter(isfinite, ch)
    isempty(v) && return (media = NaN, mediana = NaN, q025 = NaN, q975 = NaN, p0 = NaN, p1 = NaN)
    return (media = mean(v), mediana = median(v), q025 = quantile(v, 0.025), q975 = quantile(v, 0.975),
            p0 = mean(v .== 0.0), p1 = mean(v .== 1.0))
end

# ============================================================
# C. A: DATI GREZZI
# ============================================================

    println("===== A. DATI GREZZI: $(path_csv) =====")
    righe  = readlines(path_csv)
    header = split_csv(righe[1])
    dati   = [split_csv(r) for r in righe[2:end] if !isempty(strip(r))]
    n_r    = length(dati)
    println("Righe: $(n_r)   Colonne ($(length(header))): ", join(header, ", "))
    println("Prime 3 righe:");  foreach(r -> println("  ", join(r, " | ")), dati[1:min(3, n_r)])
    println("Ultime 3 righe:"); foreach(r -> println("  ", join(r, " | ")), dati[max(1, n_r - 2):n_r])

    # Colonne numeriche: sintesi (tutte, così si vedono anche coordinate e identificativi)
    println("\nSintesi delle colonne (n validi, mancanti, min, max, media, sd, valori distinti se pochi):")
    for (j, h) in enumerate(header)
        col = [j <= length(r) ? r[j] : "" for r in dati]
        v   = valore.(col)
        ok  = filter(isfinite, v)
        nmiss = count(!isfinite, v)
        if length(ok) >= 0.5 * n_r
            dist = unique(ok)
            extra = length(dist) <= 5 ? "  distinti: $(join(sort(dist), ", "))" : ""
            println("  $(rpad(h, 22)) n $(length(ok))  mancanti $(nmiss)  min $(f3(minimum(ok)))  max $(f3(maximum(ok)))  media $(f3(mean(ok)))  sd $(f3(std(ok)))$(extra)")
        else
            esempi = unique(filter(!isempty, strip.(col)))
            println("  $(rpad(h, 22)) non numerica, $(length(esempi)) valori distinti, es.: $(join(esempi[1:min(3, length(esempi))], " | "))")
            # Colonna di data-ora: intervallo di campionamento
            d = [prova_datetime(s) for s in col]
            if count(!isnothing, d) >= 0.5 * n_r
                dd = [x for x in d if x !== nothing]
                Δ  = [NP_NH_HSMM_mcmc.Dates.value(dd[i + 1] - dd[i]) / 60000 for i in 1:(length(dd) - 1)]   # minuti
                println("      data-ora: da $(first(dd)) a $(last(dd)); intervallo mediano $(f3(median(Δ))) min, ",
                        "minimo $(f3(minimum(Δ))), massimo $(f3(maximum(Δ))); intervalli > 1.5 mediana: $(count(>(1.5 * median(Δ)), Δ))")
            end
        end
    end

# ============================================================
# D. B: COVARIATE NEL MODELLO
# ============================================================

    println("\n===== B. COVARIATE COME ENTRANO NEL MODELLO (Load_Data_Real_STAP) =====")
    Distr_true, Cluster_true, ind_miss_x_true, ind_miss_z_true, e_true =
        NP_NH_HSMM_mcmc.Load_Data_Real_STAP(path_csv, individuo_target; covariate_cols = covariate_cols, link_z_to_x = link_z_to_x,
                                            w0 = w0, w1 = w1, c0 = c0, subsample_step = subsample_step)
    T = length(Distr_true.y)
    println("T = $(T), posizioni mancanti = $(count(Distr_true.idx_miss)), componenti di x/z mancanti = $(length(ind_miss_x_true) + length(ind_miss_z_true))")
    X = Cluster_true.x isa AbstractMatrix ? Cluster_true.x : reduce(hcat, Cluster_true.x)     # (l, T)
    miss_x = Set(ind_miss_x_true)
    for (i, nome) in enumerate(covariate_cols)
        j  = i + 2
        v  = [X[j, t] for t in 1:size(X, 2) if !((t, j) in miss_x)]
        nd = length(unique(v))
        println("  x[$(j)] $(rpad(string(nome), 12)): media $(f4(mean(v))), sd $(f4(std(v))), min $(f3(minimum(v))), max $(f3(maximum(v))), ",
                "valori distinti $(nd), mancanti $(count(p -> p[2] == j, ind_miss_x_true))")
    end

# ============================================================
# E. C: POSTERIOR DI C E K DAI RUN
# ============================================================

    println("\n===== C. POSTERIOR DI C E K (run REAL_ uniti) =====")
    core = "_M$(M)_it$(Int(iter/1000))k_"
    runs = sort(filter(f -> isdir(joinpath(base_percorso_out, f)) &&
                            startswith(f, "REAL_$(dataset_name)$(individuo_target)_$(subsample_step)_$(covariate_string)_") && contains(f, core),
                       readdir(base_percorso_out)))
    Cv = Int[]; Kv = Int[]
    for f in runs
        p = joinpath(base_percorso_out, f, "returns.jld2")
        isfile(p) || continue
        o = carica_out_ls(p)
        # C_out e K_out salvati dal sampler; se assenti (file vecchi) si ricavano dal cammino e dai regimi attivi
        if hasproperty(o, :C_out) && hasproperty(o, :K_out)
            append!(Cv, Int.(vec(o.C_out))); append!(Kv, Int.(vec(o.K_out)))
        else
            for s in 1:size(o.u, 2)
                push!(Cv, length(unique(@view o.u[:, s])))
                push!(Kv, count(@view o.idx_K_out[:, s]))
            end
        end
        o = nothing; GC.gc()
        println("  letto $(f)")
    end
    righe_ck = String["quantita,valore,prob"]
    for (nome, v) in (("C", Cv), ("K", Kv))
        isempty(v) && continue
        println("  P($(nome) = c | y): ", join(["$(c): $(f3(mean(v .== c)))" for c in sort(unique(v))], ", "), "   (campioni: $(length(v)))")
        for c in sort(unique(v)); push!(righe_ck, "$(nome),$(c),$(mean(v .== c))"); end
    end

# ============================================================
# F. D: PARAMETRI DAL RETURNS_AGG DI CONCAT
# ============================================================

    println("\n===== D. PARAMETRI (returns_agg di concat_post_Real_AM) =====")
    agg = filter(f -> startswith(f, "AGG_REAL_$(dataset_name)$(individuo_target)_$(subsample_step)_") && endswith(f, "_M$(M)_it$(Int(iter/1000))k"),
                 readdir(base_percorso_concat))
    isempty(agg) && error("Nessuna cartella AGG_REAL_ per $(dataset_name)$(individuo_target) in $(base_percorso_concat)")
    path_agg = joinpath(base_percorso_concat, first(agg), "returns_agg.jld2")
    println("File: ", path_agg)
    SCALARI, CATENE, Ess, RHAT, MODE = jldopen(path_agg, "r") do f
        (f["SCALARI"], f["CATENE"], f["Ess"], f["RHAT"], haskey(f, "MODE") ? f["MODE"] : Dict{String, Float64}())
    end

    println("\nScalari:")
    for k in sort(collect(keys(SCALARI)))
        v = SCALARI[k]
        (v isa Real && isnan(v)) && continue
        println("  $(rpad(k, 20)) $(v isa AbstractFloat ? f4(v) : v)")
    end

    # Parametri: una riga per chiave (solo famiglie del paper e η polare)
    fam_paper = ("μ", "η", "Σ", "ρ", "τ", "β[1]", "β[2]", "β[3]", "α[1]", "α[2]", "absη", "argη")
    righe_par = String["chiave,famiglia,media,mediana,q025,q975,moda,P_0,P_1,ESS,Rhat"]
    println("\nParametri: chiave | media | mediana | IC 95% | moda | P(=0) P(=1) | ESS | R-hat")
    for key in sort(collect(keys(CATENE)))
        fam = famiglia_tab(key)
        fam in fam_paper || continue
        s = sintesi(CATENE[key])
        isnan(s.media) && continue
        e = Float64(get(Ess, key, NaN)); r = Float64(get(RHAT, key, NaN)); mo = Float64(get(MODE, key, NaN))
        println("  $(rpad(key, 12)) $(lpad(f3(s.media), 8)) $(lpad(f3(s.mediana), 8))  [$(f3(s.q025)), $(f3(s.q975))]  moda $(f3(mo))",
                (fam == "ρ" ? "  P0 $(f3(s.p0)) P1 $(f3(s.p1))" : ""), "  ESS $(f3(e))  Rhat $(f4(r))")
        push!(righe_par, join([key, fam, s.media, s.mediana, s.q025, s.q975, mo, s.p0, s.p1, e, r], ","))
    end

    # Sintesi per famiglia
    righe_fam = String["famiglia,n,Rhat_max,ESS_min,ESS_mediana"]
    println("\nPer famiglia: R-hat massimo, ESS minimo e mediano")
    for fam in fam_paper
        ks = [k for k in keys(CATENE) if famiglia_tab(k) == fam && any(isfinite, CATENE[k])]
        isempty(ks) && continue
        rh = filter(isfinite, [Float64(get(RHAT, k, NaN)) for k in ks])
        es = filter(isfinite, [Float64(get(Ess, k, NaN)) for k in ks])
        println("  $(rpad(fam, 6)) n $(rpad(length(ks), 3)) Rhat_max $(isempty(rh) ? "NA" : f4(maximum(rh)))  ESS_min $(isempty(es) ? "NA" : f3(minimum(es)))  ESS_med $(isempty(es) ? "NA" : f3(median(es)))")
        push!(righe_fam, join([fam, length(ks), isempty(rh) ? NaN : maximum(rh), isempty(es) ? NaN : minimum(es), isempty(es) ? NaN : median(es)], ","))
    end

    # Rami di ρ per regime: quote e parametri di emissione condizionati
    righe_rami = String["regime,ramo,quota,parametro,media,q025,q975"]
    println("\nRami di rho per regime (BRW: rho = 0, BCRW: 0 < rho < 1, CRW: rho = 1) e emissione condizionata:")
    regimi = sort(unique([parse(Int, m[1]) for m in (match(r"^ρ_(\d+)$", k) for k in keys(CATENE)) if m !== nothing]))
    for k in regimi
        ρ = CATENE["ρ_$(k)"]
        rami = (("BRW", ρ .== 0.0), ("BCRW", (ρ .> 0.0) .& (ρ .< 1.0)), ("CRW", ρ .== 1.0))
        println("  Regime $(k): ", join(["$(n) $(f3(mean(m)))" for (n, m) in rami], ", "))
        for (nome, msk) in rami
            q = mean(msk)
            q < 0.05 && continue
            for par in ("ρ_$(k)", "τ_$(k)", "μ_$(k)_1", "μ_$(k)_2", "η_$(k)_1", "η_$(k)_2", "absη_$(k)", "Σ_$(k)_11", "Σ_$(k)_12", "Σ_$(k)_22")
                haskey(CATENE, par) || continue
                v = CATENE[par][msk]
                s = sintesi(v)
                println("      $(rpad(nome, 4)) ($(f3(q)))  $(rpad(par, 10)) media $(f3(s.media))  [$(f3(s.q025)), $(f3(s.q975))]")
                push!(righe_rami, join([k, nome, q, par, s.media, s.q025, s.q975], ","))
            end
        end
    end

# ============================================================
# G. SALVATAGGIO
# ============================================================

    write(joinpath(percorso_res, "parametri.csv"), join(righe_par, "\n") * "\n")
    write(joinpath(percorso_res, "famiglie.csv"),  join(righe_fam, "\n") * "\n")
    write(joinpath(percorso_res, "rami_rho.csv"),  join(righe_rami, "\n") * "\n")
    write(joinpath(percorso_res, "CK.csv"),        join(righe_ck, "\n") * "\n")
    println("\nSalvati parametri.csv, famiglie.csv, rami_rho.csv, CK.csv in ", percorso_res)