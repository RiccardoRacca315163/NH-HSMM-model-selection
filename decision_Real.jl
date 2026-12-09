# ============================================================
# decision_Real.jl
# ============================================================
dir = joinpath(@__DIR__, "NP_NH_HSMM")

using Pkg
Pkg.activate(joinpath(dir, "NP_NH_HSMM_scripts"))

using JLD2
using RCall
using Statistics
include(joinpath(dir, "NP_NH_HSMM_scripts", "NP_NH_HSMM_returns_io.jl"))
using NP_NH_HSMM_mcmc

using LinearAlgebra
BLAS.set_num_threads(8)

NP_NH_HSMM_mcmc.set_plot_config!(gen_pdf = false, flag_title = true)

# ============================================================
# A. PARAMETRI: INDIVIDUO DA ANALIZZARE
# ============================================================

    dataset_name     = length(ARGS) >= 1 ? ARGS[1] : "RedFox"
    individuo_target = length(ARGS) >= 2 ? ARGS[2] : "S18F02"
    M                :: Int64 = 12
    iter             :: Int64 = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 200000
    subsample_step   :: Int64 = 1

    # Covariate: le stesse di concat_post_Real_AM.jl, nello stesso ordine
    all_covariate_cols = [:temperature, :wind_speed, :radiation, :cloud_cover, :day_night, :water_dist]
    covariate_cols     = [:temperature, :radiation, :day_night, :water_dist]
    covariate_string   = join([c in covariate_cols ? "1" : "0" for c in all_covariate_cols])
    NOMI_COV           = replace.(string.(covariate_cols), "_" => " ")

    # Regole: (nome, log R, ε). Soglia del campione s: max{log R, ε L0^(s)}; ε = 0: soglia fissa di Bernardo.
    # L'ultima è la regola principale (titoli del PDF e P mostrata nelle celle).
    REGOLE = [("log10", log(10), 0.0), ("log100", log(100), 0.0), ("log100 & 5%", log(100), 0.05)]
    NOMI_REG = [r[1] for r in REGOLE]

    # Segno del coefficiente: "+" se P(> 0 | y) >= P_SEGNO, "-" se <= 1 - P_SEGNO, "~" altrimenti
    P_SEGNO = 0.95

    # Rilevante se P(L >= soglia | y) >= P_RIL (0.5: mediana). Per confronto si riporta anche la decisione con la media E[L | y].
    P_RIL = 0.5

    SOTTOMODELLI = Dict((false, false) => "HMM", (true, false) => "HSMM", (false, true) => "NH-HMM", (true, true) => "NH-HSMM")
    ORD_SM       = [((false, false), "HMM"), ((false, true), "NH-HMM"), ((true, false), "HSMM"), ((true, true), "NH-HSMM")]   # ordine delle colonne

    base_percorso_out    = joinpath(dir, "NP_NH_HSMM_outs/")
    base_percorso_concat = joinpath(dir, "NP_NH_HSMM_outs", "concat")
    base_percorso_dec    = joinpath(dir, "NP_NH_HSMM_decision_Real")

    tag = "$(dataset_name) $(individuo_target)"

# ============================================================
# B. FUNZIONI
# ============================================================

# OK
function perdite_regime!(Lex::AbstractVector{Float64}, Lde::AbstractVector{Float64}, Lct::AbstractMatrix{Float64},
                         rim::Vector{Tuple{Vector{Int}, Vector{Int}}}, h::Int, ref::Int,
                         βh::AbstractVector{<:Real}, αh::AbstractMatrix{<:Real},
                         x::AbstractMatrix{<:Real}, z::AbstractMatrix{<:Real},
                         u::AbstractVector{<:Integer}, u_0::Integer, idx_K::AbstractVector{Bool},
                         a::Vector{Float64}, a2::Vector{Float64})::Int
    """
    INPUT:
    Lex      : R-vettore di uscita: perdita sull'hazard (fuga dallo stato), per rimozione.
    Lde      : R-vettore di uscita: perdita sulla transizione con la componente tolta da tutte le destinazioni (riga intera = Lex + Lde).
    Lct      : Matrice R x M di uscita: perdita sul contrasto h -> d rispetto a h -> ref (α_{h,d} = α_{h,ref} per le righe tolte);
               0 per d = h, d = ref o d non attiva.
    rim      : Rimozioni (jx, jz): righe di x (β) e di z (α) tolte.
    h, ref   : Regime di partenza e destinazione di riferimento dei contrasti (0 = nessun contrasto).
    βh       : l-vettore dei coefficienti dell'hazard di h.
    αh       : Matrice m x M: αh[i, d] coefficiente della covariata i per la destinazione d.
    x, z     : Matrici l x T e m x T delle covariate (riga 2 di x = dwell-time).
    u, u_0   : Sequenza degli stati e stato pre-osservazione.
    idx_K    : Componenti attive (destinazioni ammesse: attive e diverse da h).
    a, a2    : Vettori di appoggio di lunghezza M (zero-alloc).

    OUTPUT:
    |{t : u_{t-1} = h}|. Uscite sovrascritte; le perdite sono somme su t.
    """
    fill!(Lex, 0.0); fill!(Lde, 0.0); fill!(Lct, 0.0)
    l, T = size(x)
    m    = size(z, 1)
    M    = length(idx_K)

    n_dest = 0
    for d in 1:M
        (d != h && idx_K[d]) && (n_dest += 1)
    end
    n_dest == 0 && return 0
    con_ref = ref > 0 && ref != h && idx_K[ref]

    n = 0
    for t in 1:T
        prev = t == 1 ? u_0 : u[t-1]
        prev == h || continue
        n += 1

        # Modello completo: hazard e destinazioni
        η = 0.0
        for j in 1:l
            η += βh[j] * x[j, t]
        end
        for d in 1:M
            if d != h && idx_K[d]
                acc = 0.0
                for i in 1:m
                    acc += αh[i, d] * z[i, t]
                end
                a[d] = acc
            else
                a[d] = -Inf
            end
        end
        lse = NP_NH_HSMM_mcmc._lse_finiti(a)
        q   = -expm1(-exp(clamp(η, -700.0, 700.0)))

        for r in eachindex(rim)
            jx, jz = rim[r]

            # Hazard: η' = η - Σ_{j ∈ jx} β_j x_j
            Δη = 0.0
            for j in jx
                Δη += βh[j] * x[j, t]
            end
            kl_b, _ = NP_NH_HSMM_mcmc._kl_lr_bern(η, η - Δη, true)
            Lex[r] += kl_b

            isempty(jz) && continue

            # Componente tolta da tutte le destinazioni: a'_d = a_d - Σ_{i ∈ jz} α_{i,d} z_i
            for d in 1:M
                if isfinite(a[d])
                    Δa = 0.0
                    for i in jz
                        Δa += αh[i, d] * z[i, t]
                    end
                    a2[d] = a[d] - Δa
                else
                    a2[d] = -Inf
                end
            end
            lse2 = NP_NH_HSMM_mcmc._lse_finiti(a2)
            klω  = lse2 - lse
            for d in 1:M
                isfinite(a[d]) && (klω += exp(a[d] - lse) * (a[d] - a2[d]))
            end
            Lde[r] += q * max(klω, 0.0)

            # Contrasti: solo a_d cambia, a'_d = a_d - Σ_{i ∈ jz} (α_{i,d} - α_{i,ref}) z_i;
            # KL(ω || ω') = lse' - lse + ω_d Δ_d
            con_ref || continue
            for d in 1:M
                (isfinite(a[d]) && d != ref) || continue
                Δd = 0.0
                for i in jz
                    Δd += (αh[i, d] - αh[i, ref]) * z[i, t]
                end
                for e in 1:M
                    a2[e] = a[e]
                end
                a2[d] = a[d] - Δd
                klc = NP_NH_HSMM_mcmc._lse_finiti(a2) - lse + exp(a[d] - lse) * Δd
                Lct[r, d] += q * max(klc, 0.0)
            end
        end
    end
    return n
end

# OK
function risultati_vuoti(R::Int, M::Int, S::Int)
    """
    Risultati di un regime: Lex, Lde (R x S), Lct (R x M x S), coefficienti Bco (R x S) e Cco (R x M x S) per il segno,
    NaN dove da h non parte nessuna transizione (o, per i contrasti, la destinazione di riferimento non è attiva); nT (S).
    """
    return (Lex = fill(NaN, R, S), Lde = fill(NaN, R, S), Lct = fill(NaN, R, M, S),
            Bco = fill(NaN, R, S), Cco = fill(NaN, R, M, S), nT = zeros(Int, S))
end

# OK
function perdite_blocco!(res, o, h::Int, ref::Int, rim::Vector{Tuple{Vector{Int}, Vector{Int}}}, s0::Int)
    """
    INPUT:
    res  : Risultati del regime h (da risultati_vuoti), riempiti nelle colonne s0 + 1 : s0 + S_run.
    o    : Catene di un run dopo il label switching (u, u_0, x, z, β, α, idx_K_out).
    h    : Regime (etichetta post label switching).
    ref  : Destinazione di riferimento dei contrasti di h (0 = nessuna).
    rim  : Rimozioni (cfr. perdite_regime!).
    s0   : Campioni dei run precedenti.

    OUTPUT:
    nothing. Per le rimozioni di una sola variabile salva anche il coefficiente dell'hazard (Bco) e i contrasti (Cco).
    """
    S_run = size(o.u, 2)
    M     = size(o.α, 2)
    R     = length(rim)

    lex = zeros(R); lde = zeros(R); lct = zeros(R, M)
    a = zeros(M); a2 = zeros(M)

    for s in 1:S_run
        βh  = view(o.β, :, h, s)
        αh  = view(o.α, :, :, h, s)
        idx = view(o.idx_K_out, :, s)
        n = perdite_regime!(lex, lde, lct, rim, h, ref, βh, αh,
                            view(o.x, :, :, s), view(o.z, :, :, s),
                            view(o.u, :, s), o.u_0[s], idx, a, a2)
        g = s0 + s
        res.nT[g] = n
        n > 0 || continue
        con_ref = ref > 0 && ref != h && idx[ref]
        for r in 1:R
            jx, jz = rim[r]
            res.Lex[r, g] = lex[r]; res.Lde[r, g] = lde[r]
            length(jx) == 1 && (res.Bco[r, g] = βh[jx[1]])
            for d in 1:M
                (d != h && d != ref && idx[d] && con_ref && !isempty(jz)) || continue
                res.Lct[r, d, g] = lct[r, d]
                length(jz) == 1 && (res.Cco[r, d, g] = αh[jz[1], d] - αh[jz[1], ref])
            end
        end
    end
    return nothing
end

# OK
function label_switching_ridotto(o, pivot::Vector{Int}, K::Int)
    """
    INPUT:
    o     : out_ls di un run (pre label switching).
    pivot : u_est di minVI.
    K     : Etichetta massima su tutti i run (la stessa K che concat passa a label.switching).

    OUTPUT:
    NamedTuple (u, u_0, x, z, β, α, idx_K_out) con le permutazioni ECR applicate come in apply_label_switching.
    ECR con pivot sceglie la permutazione di ogni campione da sola: farlo run per run dà le stesse etichette di concat,
    che lo fa sulla catena concatenata, tenendo in memoria un run alla volta.
    """
    T, S = size(o.u)
    M    = size(o.β, 2)
    u_chain_trasp = Matrix{Int32}(o.u')
    z_pivot       = Int32.(pivot)
    @rput K u_chain_trasp z_pivot
    R"""
    library(label.switching)
    perm_mat <- label.switching(method = "ECR", zpivot = z_pivot, z = u_chain_trasp, K = K)$permutations[["ECR"]]
    """
    perm_mat = Matrix{Int}(@rget perm_mat)

    β   = copy(o.β);  α = copy(o.α);  idx = copy(o.idx_K_out)
    u   = copy(o.u);  u_0 = copy(o.u_0)
    inv = zeros(Int, M)
    for s in 1:S
        fill!(inv, 0)
        for new_k in 1:K
            old_k = perm_mat[s, new_k]
            inv[old_k] = new_k
            β[:, new_k, s] = o.β[:, old_k, s]
            idx[new_k, s]  = o.idx_K_out[old_k, s]
        end
        for new_from in 1:K, new_to in 1:K
            α[:, new_from, new_to, s] = o.α[:, perm_mat[s, new_from], perm_mat[s, new_to], s]
        end
        for i in 1:T
            inv[o.u[i, s]] > 0 && (u[i, s] = inv[o.u[i, s]])
        end
        inv[o.u_0[s]] > 0 && (u_0[s] = inv[o.u_0[s]])
    end
    return (u = u, u_0 = u_0, x = o.x, z = o.z, β = β, α = α, idx_K_out = idx)
end


finiti(c) = filter(isfinite, c)
media_finita(c) = (v = finiti(c); isempty(v) ? NaN : mean(v))
quant(c, p) = (v = finiti(c); isempty(v) ? NaN : quantile(v, p))
fmt(x) = (x isa AbstractFloat && isnan(x)) ? "-" : string(round(x, sigdigits = 3))
fmt_pct(x) = isnan(x) ? "-" : string(round(100 * x, digits = 1)) * "%"
soglia(dR, ε, L0) = (ε > 0 && isfinite(L0)) ? max(dR, ε * L0) : dR
rilevante_media(E, E0, (_, dR, ε)) = E >= soglia(dR, ε, E0)                                  # regola con la media (confronto)
dec_media(E, E0, reg) = isnan(E) ? "n/a" : (rilevante_media(E, E0, reg) ? "relevant" : "negligible")
breve_media(E, E0) = isnan(E) ? "-" : join([rilevante_media(E, E0, reg) ? "R" : "N" for reg in REGOLE], "|")
dec_str(P) = isnan(P) ? "n/a" : (P >= P_RIL ? "relevant" : "negligible")
lettera(P) = isnan(P) ? "-" : (P >= P_RIL ? "R" : "N")
breve(Ps) = all(isnan, Ps) ? "-" : join(lettera.(Ps), "|")                                     # nell'ordine di REGOLE
segno(P) = isnan(P) ? "" : (P >= P_SEGNO ? "+" : (P <= 1 - P_SEGNO ? "-" : "~"))
p_pos(c) = media_finita([isfinite(v) ? Float64(v > 0) : NaN for v in c])

# OK
function p_rilevante(c::AbstractVector, c0::AbstractVector, reg)::Float64
    """
    Probabilità a posteriori di rilevanza: quota di campioni (con perdite finite) in cui L^(s) >= max{log R, ε L0^(s)}.
    """
    _, dR, ε = reg
    n, ok = 0, 0
    for s in eachindex(c)
        (isfinite(c[s]) && isfinite(c0[s])) || continue
        n  += 1
        ok += (c[s] >= soglia(dR, ε, c0[s]))
    end
    return n > 0 ? ok / n : NaN
end

# OK
function p_sottomodello(cψ::AbstractVector, cn::AbstractVector, c0::AbstractVector, reg, scelto::Tuple{Bool, Bool})::Float64
    """
    Quota di campioni (con le perdite finite) in cui le decisioni campione per campione, con soglia max{log R, ε L0^(s)},
    danno il sottomodello scelto.
    """
    _, dR, ε = reg
    n, ok = 0, 0
    for s in eachindex(cψ)
        (isfinite(cψ[s]) && isfinite(cn[s]) && isfinite(c0[s])) || continue
        d   = soglia(dR, ε, c0[s])
        n  += 1
        ok += ((cψ[s] >= d, cn[s] >= d) == scelto)
    end
    return n > 0 ? ok / n : NaN
end

# OK
function media_regimi(catene::Vector{Vector{Float64}})::Vector{Float64}
    """
    Perdita media per regime, campione per campione: un regime senza transizioni nel campione (NaN) contribuisce 0.
    """
    tot = zeros(length(catene[1]))
    for c in catene, s in eachindex(tot)
        isfinite(c[s]) && (tot[s] += c[s])
    end
    return tot ./ length(catene)
end

# OK
function scrivi_csv(path::String, righe::Vector)
    """
    Scrive un vettore di NamedTuple (stessi campi) in CSV, separatore virgola, NaN come NA.
    """
    open(path, "w") do io
        isempty(righe) && return
        println(io, join(string.(keys(righe[1])), ","))
        for r in righe
            vals = [x isa AbstractFloat ? (isnan(x) ? "NA" : string(round(x, sigdigits = 6))) : string(x) for x in values(r)]
            println(io, join(vals, ","))
        end
    end
    println("  Salvato: ", path)
end

# ============================================================
# C. CARICAMENTO DEI RUN (come concat_post_Real_AM.jl)
# ============================================================

    stable_core = "_M$(M)_it$(Int(iter/1000))k_"
    all_folders = sort(filter(
        f -> isdir(joinpath(base_percorso_out, f)) &&
             startswith(f, "REAL_$(dataset_name)$(individuo_target)_$(subsample_step)_$(covariate_string)_") &&
             contains(f, stable_core),
        readdir(base_percorso_out)))
    @assert !isempty(all_folders) "Nessuna cartella trovata per $(tag) con core $(stable_core)"
    println("Run trovati ($(length(all_folders))):")
    foreach(f -> println("  ", f), all_folders)

    # Primo passaggio: solo u e u_0 di ogni run (per minVI); un run alla volta in memoria
    paths  = String[]
    u_runs = Matrix{Int}[]
    u0_runs = Vector{Int}[]
    l, m = 0, 0
    for folder in all_folders
        path = joinpath(base_percorso_out, folder, "returns.jld2")
        isfile(path) || (@warn "returns.jld2 non trovato in $folder: saltato"; continue)
        o = carica_out_ls(path)
        push!(paths, path); push!(u_runs, o.u); push!(u0_runs, o.u_0)
        global l = size(o.x, 1)
        global m = size(o.z, 1)
        # L'AME tratta x[i+2, t] e z[i+1, t] come la stessa variabile: controllo sul primo campione
        if length(paths) == 1
            for i in 1:(l - 2)
                maximum(abs.(o.x[i + 2, :, 1] .- o.z[i + 1, :, 1])) < 1e-8 ||
                    @warn "Covariata $(i): valori diversi in x e z, l'AME sulle transizioni somma due derivate di variabili diverse"
            end
        end
        o = nothing
        GC.gc()
        println("Letto (u): $folder")
    end
    @assert !isempty(paths) "Nessun run caricato"

    u_all   = reduce(hcat, u_runs)
    u0_all  = reduce(vcat, u0_runs)
    S_runs  = [size(c, 2) for c in u_runs]
    u_runs  = nothing; u0_runs = nothing
    T, S    = size(u_all)
    K_ls    = maximum(u_all)                         # come concat: K di label.switching = etichetta massima di u
    n_cov   = l - 2
    @assert n_cov == m - 1 "Hazard con $(n_cov) covariate, transizioni con $(m - 1): attese le stesse"
    @assert n_cov == length(NOMI_COV) "$(n_cov) covariate nelle catene, $(length(NOMI_COV)) in covariate_cols"
    println("\nT = $(T), S = $(S) ($(join(S_runs, " + "))), l = $(l), m = $(m)")

    folder_name  = "AGG_REAL_$(dataset_name)$(individuo_target)_$(subsample_step)_T$(T)_M$(M)_it$(Int(iter/1000))k"
    percorso_dec = joinpath(base_percorso_dec, folder_name)
    mkpath(percorso_dec)

# ============================================================
# D. MinVI (come concat_post_Real_AM.jl)
# ============================================================

    minVI_result = NP_NH_HSMM_mcmc.minVI_clustering(vcat(u0_all', u_all), "PSM.png", percorso = mktempdir(), u_true = nothing, max_k = M, method = "avg")
    u_est        = minVI_result.u_est[2:end]
    regimi       = sort(unique(u_est))
    K_hat        = length(regimi)
    minVI_result = nothing; u_all = nothing; u0_all = nothing
    GC.gc()
    println("K stimato (minVI): $(K_hat), regimi $(regimi)")

# ============================================================
# E. PERDITE PER REGIME
# ============================================================

    # Rimozioni: dwell-time, ciascuna covariata (in hazard e transizioni), tutte le covariate, tutto (modello vuoto, L0)
    NOMI_RIM = vcat(["dwell time"], NOMI_COV, ["all covariates", "all (empty model)"])
    rim = Tuple{Vector{Int}, Vector{Int}}[([2], Int[])]
    for i in 1:n_cov
        push!(rim, ([i + 2], [i + 1]))
    end
    push!(rim, (collect(3:l), collect(2:m)))
    push!(rim, (collect(2:l), collect(2:m)))
    R_DW, R_ALL, R_0 = 1, length(rim) - 1, length(rim)

    # Destinazione di riferimento dei contrasti: la stessa regola di concat (_alpha_ref sugli stati minVI)
    REF = Dict(h => something(NP_NH_HSMM_mcmc._alpha_ref(h, regimi), 0) for h in regimi)
    println("Riferimenti dei contrasti: ", join(["$(h) -> $(REF[h])" for h in regimi], ", "))

    # Secondo passaggio: per ogni run, label switching (stesso pivot) e perdite dei suoi campioni
    t0  = time()
    RES = Dict(h => risultati_vuoti(length(rim), M, S) for h in regimi)
    for (r_i, path) in enumerate(paths)
        o  = label_switching_ridotto(carica_out_ls(path), u_est, K_ls)
        s0 = sum(S_runs[1:r_i-1]; init = 0)
        for h in regimi
            perdite_blocco!(RES[h], o, h, REF[h], rim, s0)
        end
        o = nothing
        GC.gc()
        println("Run $(r_i)/$(length(paths)): perdite calcolate ($(round(time() - t0, digits = 1))s)")
    end

    # Bersagli di una rimozione r nel regime h: (nome, catena della perdita, catena di L0 dello stesso bersaglio, catena del coefficiente)
    function bersagli(res, r, h)
        nan = fill(NaN, S)
        b = Tuple{String, Vector{Float64}, Vector{Float64}, Vector{Float64}}[]
        push!(b, ("hazard", res.Lex[r, :], res.Lex[R_0, :], res.Bco[r, :]))
        if !isempty(rim[r][2]) && REF[h] > 0
            for d in regimi
                (d == h || d == REF[h]) && continue
                push!(b, ("$(h)->$(d) vs $(h)->$(REF[h])", res.Lct[r, d, :], res.Lct[R_0, d, :], res.Cco[r, d, :]))
            end
        end
        return b
    end

    # Sottomodello da tre catene (dwell, covariate, L0 della riga intera): decisione e P per ciascuna regola
    function sottomodelli(cψ, cn, c0)
        Eψ, En, E0 = media_finita(cψ), media_finita(cn), media_finita(c0)
        out = NamedTuple[]
        for reg in REGOLE
            Pψ, Pn = p_rilevante(cψ, c0, reg), p_rilevante(cn, c0, reg)
            dec    = (Pψ >= P_RIL, Pn >= P_RIL)
            decm   = (rilevante_media(Eψ, E0, reg), rilevante_media(En, E0, reg))
            Psm    = [p_sottomodello(cψ, cn, c0, reg, k) for (k, _) in ORD_SM]                  # P di ciascun sottomodello
            push!(out, (regola = reg[1], soglia = soglia(reg[2], reg[3], E0), E_dwell = Eψ, E_cov = En, E_L0 = E0,
                        P_dwell = Pψ, P_cov = Pn, dwell = dec_str(Pψ), cov = dec_str(Pn),
                        submodel = SOTTOMODELLI[dec], P = p_sottomodello(cψ, cn, c0, reg, dec),
                        submodel_media = SOTTOMODELLI[decm],
                        P_HMM = Psm[1], P_NH_HMM = Psm[2], P_HSMM = Psm[3], P_NH_HSMM = Psm[4]))
        end
        return out
    end
    dec_sm(sms, campo) = join([lettera(getfield(x, campo)) for x in sms], "|")      # sms nell'ordine di REGOLE

    righe_sm   = NamedTuple[]
    righe_cmp  = NamedTuple[]
    CATENE_DEC = Dict{String, Vector{Float64}}()

    println("\n===== $(tag): R|N = relevant/negligible con le regole $(join(NOMI_REG, " | ")) =====")
    for h in regimi
        res = RES[h]
        n_h = mean(res.nT)

        # Sottomodello del regime: dwell (hazard) e covariate sulla riga intera, soglia relativa a L0 della riga
        cψ = res.Lex[R_DW, :]
        cn = res.Lex[R_ALL, :] .+ res.Lde[R_ALL, :]
        c0 = res.Lex[R_0, :]   .+ res.Lde[R_0, :]
        CATENE_DEC["dwell_$(h)"] = cψ
        CATENE_DEC["cov_$(h)"]   = cn
        CATENE_DEC["L0_$(h)"]    = c0
        CATENE_DEC["nT_$(h)"]    = Float64.(res.nT)
        sms = sottomodelli(cψ, cn, c0)
        for x in sms
            push!(righe_sm, merge((individuo = individuo_target, livello = "regime $(h)", n_medio = n_h), x))
        end
        println("\n  REGIME $(h) (n medio $(round(n_h, digits = 1)), L0 $(fmt(sms[1].E_L0))): dwell $(fmt(sms[1].E_dwell)) ($(dec_sm(sms, :P_dwell)), P $(fmt(sms[end].P_dwell))), ",
                "covariate $(fmt(sms[1].E_cov)) ($(dec_sm(sms, :P_cov)), P $(fmt(sms[end].P_cov))) -> $(join([x.submodel for x in sms], " | "))",
                "  [media: $(join([x.submodel_media for x in sms], " | "))]")

        # Componenti e bersagli (la riga del modello vuoto dà solo i riferimenti L0)
        for r in 1:(R_0 - 1)
            nome = NOMI_RIM[r]
            riga_print = "    $(rpad(nome, 15))"
            for (b, cL, cL0, cC) in bersagli(res, r, h)
                E, E0 = media_finita(cL), media_finita(cL0)
                Ps    = [p_rilevante(cL, cL0, reg) for reg in REGOLE]
                PC    = p_pos(cC)
                tg    = replace.(NOMI_REG, r"[^A-Za-z0-9]+" => "_")
                Pr    = NamedTuple{Tuple(Symbol.("P_" .* tg))}(Tuple(Ps))
                dec   = NamedTuple{Tuple(Symbol.("dec_" .* tg))}(Tuple(dec_str.(Ps)))
                decm  = NamedTuple{Tuple(Symbol.("dec_media_" .* tg))}(Tuple(dec_media(E, E0, reg) for reg in REGOLE))
                push!(righe_cmp, merge((individuo = individuo_target, regime = h, n_medio = n_h, componente = nome, bersaglio = b,
                                        EKL = E, EL0 = E0, quota = E / E0, L_mediana = quant(cL, 0.5)), Pr, dec, decm,
                                       (breve = breve(Ps), breve_media = breve_media(E, E0), P_princ = Ps[end],
                                        coef_media = media_finita(cC), coef_q025 = quant(cC, 0.025), coef_q975 = quant(cC, 0.975),
                                        P_coef_pos = PC, segno = segno(PC))))
                key = "$(replace(nome, r"[^A-Za-z0-9]+" => "_"))_$(h)_$(replace(b, r"[^A-Za-z0-9]+" => "_"))"
                CATENE_DEC["L_" * key] = cL
                any(isfinite, cC) && (CATENE_DEC["coef_" * key] = cC)
                riga_print *= "  $(b): $(fmt(E)) [$(fmt_pct(E / E0))] P $(fmt(Ps[end])) ($(breve(Ps))$(segno(PC)); media $(breve_media(E, E0)))"
            end
            println(riga_print)
        end
    end

    # Modello intero: perdite medie per regime, campione per campione (anche L0)
    tψ  = media_regimi([CATENE_DEC["dwell_$(h)"] for h in regimi])
    tn  = media_regimi([CATENE_DEC["cov_$(h)"]   for h in regimi])
    tL0 = media_regimi([CATENE_DEC["L0_$(h)"]    for h in regimi])
    sms = sottomodelli(tψ, tn, tL0)
    for x in sms
        push!(righe_sm, merge((individuo = individuo_target, livello = "whole model", n_medio = NaN), x))
    end
    println("\n  MODELLO (per regime): L0 $(fmt(sms[1].E_L0)), dwell $(fmt(sms[1].E_dwell)) ($(dec_sm(sms, :P_dwell)), P $(fmt(sms[end].P_dwell))), ",
            "covariate $(fmt(sms[1].E_cov)) ($(dec_sm(sms, :P_cov)), P $(fmt(sms[end].P_cov))) -> ",
            join(["$(x.submodel) (P $(fmt_pct(x.P)))" for x in sms], " | "), "  [media: ", join([x.submodel_media for x in sms], " | "), "]")

    # Matrice delle probabilità dei sottomodelli (regola principale): righe regimi e modello intero, colonne i sottomodelli
    righe_mat = NamedTuple[]
    for x in righe_sm
        x.regola == NOMI_REG[end] || continue
        push!(righe_mat, (individuo = individuo_target, livello = x.livello, n_medio = x.n_medio, HMM = x.P_HMM, NH_HMM = x.P_NH_HMM,
                          HSMM = x.P_HSMM, NH_HSMM = x.P_NH_HSMM, selezionato = x.submodel))
    end
    println("\n  P(sottomodello | y), regola $(NOMI_REG[end]):  livello | ", join([nm for (_, nm) in ORD_SM], " | "), " | selezionato")
    for r in righe_mat
        println("    $(rpad(r.livello, 12)) | ", join([fmt(v) for v in (r.HMM, r.NH_HMM, r.HSMM, r.NH_HSMM)], " | "), " | $(r.selezionato)")
    end

# ============================================================
# F. CONTROLLO CON returns_agg.jld2 DI CONCAT (se presente)
# ============================================================

    # Hazard e riga coincidono con le chiavi β_h_j, nh_h, hmm_h di KL_RIM, i contrasti con α_h_d_j: stessi campioni, stesse etichette
    # OK
    function scarto_concat(KL_RIM, RES, regimi, n_cov)::Float64
        """
        Scarto relativo massimo tra E[KL | y] di KL_RIM (concat) e quello delle stesse rimozioni ricalcolate qui.
        """
        scarto = 0.0
        for h in regimi
            res = RES[h]
            coppie = [("β_$(h)_2", res.Lex[R_DW, :]), ("nh_$(h)", res.Lex[R_ALL, :] .+ res.Lde[R_ALL, :]),
                      ("hmm_$(h)", res.Lex[R_0, :] .+ res.Lde[R_0, :])]
            for i in 1:n_cov
                push!(coppie, ("β_$(h)_$(i + 2)", res.Lex[1 + i, :]))
                for d in regimi
                    (d == h || d == REF[h] || REF[h] == 0) && continue
                    push!(coppie, ("α_$(h)_$(d)_$(i + 1)", res.Lct[1 + i, d, :]))
                end
            end
            for (key, c) in coppie
                haskey(KL_RIM, key) || continue
                e1, e2 = media_finita(KL_RIM[key]), media_finita(c)
                scarto = max(scarto, abs(e1 - e2) / max(abs(e1), 1e-12))
            end
        end
        return scarto
    end

    path_agg = joinpath(base_percorso_concat, folder_name, "returns_agg.jld2")
    KL_RIM   = isfile(path_agg) ? jldopen(f -> haskey(f, "KL_RIM") ? f["KL_RIM"] : nothing, path_agg, "r") : nothing
    if KL_RIM === nothing
        println("\nControllo con concat saltato: $(path_agg) assente o senza KL_RIM")
    else
        sc = scarto_concat(KL_RIM, RES, regimi, n_cov)
        println("\nControllo con concat (returns_agg.jld2): scarto relativo massimo su E[KL|y] = $(round(sc, sigdigits = 3))",
                sc < 1e-6 ? " (ok)" : "  <-- ATTENZIONE: etichette o campioni diversi da concat")
    end

# ============================================================
# G. SALVATAGGIO: CSV E JLD2
# ============================================================

    println("\n===== SALVATAGGIO =====")
    scrivi_csv(joinpath(percorso_dec, "decision_Real_sottomodelli.csv"), righe_sm)
    scrivi_csv(joinpath(percorso_dec, "decision_Real_componenti.csv"),   righe_cmp)
    scrivi_csv(joinpath(percorso_dec, "decision_Real_matrice_sottomodelli.csv"), righe_mat)
    path_jld = joinpath(percorso_dec, "decision_Real.jld2")
    u_minVI = u_est
    @save path_jld u_minVI righe_sm righe_cmp righe_mat CATENE_DEC REGOLE P_SEGNO P_RIL regimi REF NOMI_RIM
    println("  Salvato: ", path_jld)

# ============================================================
# H. PDF
# ============================================================

    R"""
    dr_tab <- function(main, header, cols, sub = NULL, cex = 0.85) {
        s <- if (is.null(sub)) character(0) else strwrap(sub, width = 230)
        par(mfrow = c(1, 1), mar = c(1, 1, 2.5 + 0.9 * length(s), 1))
        plot.new()
        title(main = main, cex.main = 1.2, font.main = 2, line = 0.8 + 0.9 * length(s))
        for (i in seq_along(s)) mtext(s[i], side = 3, line = 0.2 + 0.9 * (length(s) - i), cex = 0.72, col = "grey30")
        nc <- length(header)
        nr <- length(cols[[1]])
        x  <- seq(0.5 / nc, 1 - 0.5 / nc, length.out = nc)
        y0 <- 0.96
        dy <- min(0.06, 0.92 / (nr + 1))
        text(x, y0, header, font = 2, cex = cex + 0.05)
        abline(h = y0 - dy / 2, col = "grey60")
        for (i in seq_len(nr)) {
            for (j in seq_len(nc)) {
                text(x[j], y0 - i * dy, cols[[j]][i], cex = cex, font = if (j == 1) 2 else 1)
            }
        }
    }
    """

    asc(v) = [NP_NH_HSMM_mcmc._ascii(string(s)) for s in v]
    function pagina(titolo, header, cols, sub)
        tit, head, sb = NP_NH_HSMM_mcmc._ascii(titolo), asc(header), NP_NH_HSMM_mcmc._ascii(sub)
        cc = Any[asc(c) for c in cols]
        R"dr_tab($tit, $head, $cc, sub = $sb)"
    end

    cella(r) = r === nothing ? "-" : "$(fmt(r.EKL)) [$(fmt_pct(r.quota))]  P $(fmt(r.P_princ))  $(r.breve) $(r.segno)  (mean: $(r.breve_media))"
    trova(h, nome, b) = (i = findfirst(x -> x.regime == h && x.componente == nome && x.bersaglio == b, righe_cmp); i === nothing ? nothing : righe_cmp[i])
    sm_di(liv, reg)   = righe_sm[findfirst(x -> x.livello == liv && x.regola == reg, righe_sm)]
    livelli           = vcat(["regime $(h)" for h in regimi], ["whole model"])
    NOMI_TAB          = NOMI_RIM[1:R_0-1]

    pdf_path = replace(joinpath(percorso_dec, "decision_Real.pdf"), "\\" => "/")
    R"""
    if (exists("np_has_cairo") && np_has_cairo) cairo_pdf($pdf_path, width = 16, height = 10, onefile = TRUE) else pdf($pdf_path, width = 16, height = 10, onefile = TRUE)
    """
    try
        legenda = "Rules, in this order: $(join(NOMI_REG, " | ")). Threshold of draw s: max(log R, eps L0^(s)); eps = 0 gives Bernardo's fixed threshold. " *
                  "A component is relevant (R) if P(L >= threshold | y) >= $(P_RIL), i.e. the posterior median of L is above the threshold, negligible (N) otherwise. " *
                  "P: this probability for the last rule. mean: decisions of the rule E[L|y] >= max(log R, eps E[L0|y]), for comparison. " *
                  "L: loss of setting the coefficients of the component to 0, everything else unchanged. " *
                  "L0: loss of the same target when all the shrunk coefficients of the regime are set to 0 (empty model)."

        pagina("$(tag): sub-models",
               vcat(["Level", "Mean n", "Dwell E[L|y]", "Covariates E[L|y]", "Empty model E[L0|y]", "Dwell", "Covariates"], ["SM: $(nm)" for nm in NOMI_REG],
                    ["SM mean: $(NOMI_REG[end])"]),
               vcat(Vector{String}[livelli,
                    [(x = sm_di(lv, NOMI_REG[1]); isnan(x.n_medio) ? "-" : string(round(x.n_medio, digits = 1))) for lv in livelli],
                    [(x = sm_di(lv, NOMI_REG[1]); "$(fmt(x.E_dwell)) [$(fmt_pct(x.E_dwell / x.E_L0))]") for lv in livelli],
                    [(x = sm_di(lv, NOMI_REG[1]); "$(fmt(x.E_cov)) [$(fmt_pct(x.E_cov / x.E_L0))]") for lv in livelli],
                    [fmt(sm_di(lv, NOMI_REG[1]).E_L0) for lv in livelli],
                    [join([lettera(sm_di(lv, nm).P_dwell) for nm in NOMI_REG], "|") * "  P $(fmt(sm_di(lv, NOMI_REG[end]).P_dwell))" for lv in livelli],
                    [join([lettera(sm_di(lv, nm).P_cov) for nm in NOMI_REG], "|") * "  P $(fmt(sm_di(lv, NOMI_REG[end]).P_cov))" for lv in livelli]],
                    Vector{String}[[(x = sm_di(lv, nm); "$(x.submodel) ($(fmt_pct(x.P)))") for lv in livelli] for nm in NOMI_REG],
                    Vector{String}[[sm_di(lv, NOMI_REG[end]).submodel_media for lv in livelli]]),
               legenda * " Sub-model of a regime: dwell time judged on the hazard, covariates on the whole transition row (hazard and destination). " *
               "In square brackets: share of E[L0|y]. Whole model: losses averaged over regimes draw by draw. In brackets: share of draws giving the same sub-model.")

        pagina("$(tag): posterior probability of each sub-model (rule $(NOMI_REG[end]))",
               vcat(["Level"], [nm for (_, nm) in ORD_SM], ["Selected"]),
               vcat(Vector{String}[[r.livello for r in righe_mat]],
                    Vector{String}[[fmt(getfield(r, c)) for r in righe_mat] for c in (:HMM, :NH_HMM, :HSMM, :NH_HSMM)],
                    Vector{String}[[r.selezionato for r in righe_mat]]),
               "Share of posterior draws in which the draw-by-draw decisions on the dwell time and on the covariates (threshold max(log R, eps L0^(s))) " *
               "give each sub-model; each row sums to 1 over the draws with finite losses. Selected: sub-model given by the decisions P(R | y) >= $(P_RIL).")

        for h in regimi
            rs    = sm_di("regime $(h)", NOMI_REG[end])
            bs    = [b for (b, _, _, _) in bersagli(RES[h], R_ALL, h)]          # hazard e contrasti del regime
            l0    = [media_finita(b == "hazard" ? RES[h].Lex[R_0, :] : RES[h].Lct[R_0, parse(Int, match(r"->(\d+) vs", b)[1]), :]) for b in bs]
            head  = vcat(["Component"], [b == "hazard" ? "Hazard (exit) [L0 = $(fmt(e0))]" : "omega $(b) [L0 = $(fmt(e0))]" for (b, e0) in zip(bs, l0)])
            pagina("$(tag), regime $(h) (mean n = $(round(rs.n_medio, digits = 1)); sub-model $(join([sm_di("regime $(h)", nm).submodel for nm in NOMI_REG], " | ")))",
                   head,
                   vcat([NOMI_TAB], [[cella(trova(h, nm, b)) for nm in NOMI_TAB] for b in bs]),
                   legenda * " Hazard: effect on leaving regime $(h) (beta set to 0); sign of beta. " *
                   "omega $(h)->k vs $(h)->ref: effect on the choice of destination k against the reference destination, given that the regime is left " *
                   "(contrast alpha_k - alpha_ref set to 0); sign of the contrast (+: the covariate favours k). " *
                   "Cell: E[L|y] [share of L0 of the column], P, decisions, sign: + / - if P(> 0 | y) >= $(P_SEGNO) / <= $(round(1 - P_SEGNO, digits = 2)), ~ otherwise; " *
                   "(mean: decisions with E[L|y]).")
        end
    finally
        R"dev.off()"
    end
    println("  Salvato: ", pdf_path)

println("\n===== DECISIONI SU $(tag) COMPLETATE =====")