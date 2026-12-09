# ============================================================
# aggregate_table_AM.jl
# ============================================================
dir = joinpath(@__DIR__, "NP_NH_HSMM")

using Pkg
Pkg.activate(joinpath(dir, "NP_NH_HSMM_scripts"))

using LinearAlgebra
BLAS.set_num_threads(8)

using JLD2
using RCall
using Printf
using Statistics
using NP_NH_HSMM_mcmc

NP_NH_HSMM_mcmc.set_plot_config!(gen_pdf = false, flag_title = true)

# ============================================================
# A. PARAMETRI
# ============================================================

    # Scenari: stessi T, M, K, iter di concat_post_AM.jl (le cartelle AGG_ con altri valori sono ignorate)
    T    :: Int64 = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 2000
    M    :: Int64 = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 12
    K    :: Int64 = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 4
    iter :: Int64 = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 200000

    # Famiglie, nell'ordine della tabella: (famiglia, etichetta R plotmath, etichetta LaTeX)
    # β[1] intercetta dell'hazard, β[2] dwell-time (ψ), β[3+] covariate; α[1] intercetta del contrasto, α[2+] covariate
    FAMIGLIE = [("μ",    "mu",                          "\\bm\\mu"),
                ("η",    "eta",                         "\\bm\\eta"),
                ("Σ",    "Sigma",                       "\\bm\\Sigma"),
                ("ρ",    "rho",                         "\\bm\\rho"),
                ("τ",    "tau",                         "\\bm\\tau"),
                ("β[1]", "beta[list(h, 0)]",            "\\beta_{h,0}"),
                ("β[2]", "psi[h]",                      "\\psi_h"),
                ("β[3]", "beta[h]",                     "\\bm\\beta_h"),
                ("α[1]", "alpha[list(h, h*minute, 0)]", "\\alpha_{h,h',0}"),
                ("α[2]", "alpha[list(h, h*minute)]",    "\\bm\\alpha_{h,h'}")]

    # Componenti escluse: famiglia => regimi (etichette originali, come nelle chiavi di concat)
    ESCLUSI = Dict("μ" => [2], "η" => [1], "τ" => [2])

    # Scenari, nell'ordine della tabella: (flag_hsmm, flag_cov) => sottomodello; intercette: difficolta_dwell 0 / 1
    SOTTOMODELLI = [((false, false), "HMM"), ((false, true), "NH-HMM"), ((true, false), "HSMM"), ((true, true), "NH-HSMM")]
    INTERCETTE   = [(false, "Separated intercepts"), (true, "Near intercepts")]

    base_percorso_concat = joinpath(dir, "NP_NH_HSMM_outs", "concat")
    percorso_tab         = joinpath(dir, "NP_NH_HSMM_multi", "tabella_famiglie_T$(T)_M$(M)_K$(K)_it$(Int(iter/1000))k")
    mkpath(percorso_tab)

# ============================================================
# B. FUNZIONI
# ============================================================

# OK
function famiglia_tab(key::String)::String
    """
    Famiglia della tabella (cfr. NP_NH_HSMM_mcmc.famiglia_di), con tutte le covariate in β[3] e α[2]; "" se la chiave non
    appartiene a nessuna famiglia della tabella (es. absη, prodotti).
    """
    f = NP_NH_HSMM_mcmc.famiglia_di(key)
    mm = match(r"^(β|α)\[(\d+)\]$", f)
    mm === nothing && return f
    j = parse(Int, mm[2])
    return mm[1] == "β" ? (j >= 3 ? "β[3]" : f) : (j >= 2 ? "α[2]" : f)
end

# OK
function escluso(key::String, fam::String)::Bool
    """
    true se la componente è tra quelle escluse (ESCLUSI: famiglia => regimi).
    """
    haskey(ESCLUSI, fam) || return false
    k = NP_NH_HSMM_mcmc._key_state(key)
    return k !== nothing && k in ESCLUSI[fam]
end

# OK
function carica_dataset(path::String)
    """
    Solo le quantità che servono alla tabella da un returns_agg.jld2 di concat (le catene non si leggono).
    """
    return jldopen(path, "r") do f
        (TRUE_VALS = f["TRUE_VALS"], BIAS = f["BIAS"], IC = f["IC"], Ess = f["Ess"], RHAT = f["RHAT"])
    end
end

q_o_nan(v, p) = isempty(v) ? NaN : quantile(v, p)

# OK
function metriche_famiglia(dati::Vector, fam::String)
    """
    INPUT:
    dati : Dataset di uno scenario (da carica_dataset).
    fam  : Famiglia della tabella.

    OUTPUT:
    NamedTuple con n (coppie dataset-componente), RMSE, copertura (%), lunghezza dell'IC (mediana, Q05, Q95), ESS (minimo, Q05,
    Q50), R-hat massimo, nullo (true se tutti i valori veri sono 0) e il numero di coppie escluse.
    """
    err = Float64[]; cop = Float64[]; lun = Float64[]; ess = Float64[]; rh = Float64[]; tv = Float64[]
    n_escl = 0
    for d in dati, (key, v) in d.TRUE_VALS
        famiglia_tab(key) == fam || continue
        vt = Float64(v)
        isnan(vt) && continue
        if escluso(key, fam)
            n_escl += 1
            continue
        end
        push!(tv, vt)
        b = Float64(get(d.BIAS, key, NaN))
        isnan(b) || push!(err, b)
        ic = get(d.IC, key, [NaN, NaN])
        if !any(isnan, ic)
            push!(cop, ic[1] <= vt <= ic[2] ? 1.0 : 0.0)
            push!(lun, ic[2] - ic[1])
        end
        e = Float64(get(d.Ess, key, NaN))
        isnan(e) || push!(ess, e)
        r = Float64(get(d.RHAT, key, NaN))
        isnan(r) || push!(rh, r)
    end
    return (n = length(tv), rmse = isempty(err) ? NaN : sqrt(mean(err .^ 2)), cov = isempty(cop) ? NaN : 100 * mean(cop),
            l50 = q_o_nan(lun, 0.50), l05 = q_o_nan(lun, 0.05), l95 = q_o_nan(lun, 0.95),
            essmin = isempty(ess) ? NaN : minimum(ess), ess05 = q_o_nan(ess, 0.05), ess50 = q_o_nan(ess, 0.50),
            rhat = isempty(rh) ? NaN : maximum(rh), nullo = !isempty(tv) && all(x -> abs(x) < 1e-12, tv), n_escl = n_escl)
end

# OK
function controllo_esclusi(dati::Vector)::Int
    """
    Confronto tra ESCLUSI e NP_NH_HSMM_mcmc.is_identified (che decide dal ρ vero del regime), per μ, η e τ: numero di coppie
    (dataset, componente) su cui le due regole non coincidono.
    """
    n_diff = 0
    for d in dati, (key, v) in d.TRUE_VALS
        fam = famiglia_tab(key)
        fam in ("μ", "η", "τ") || continue
        isnan(Float64(v)) && continue
        n_diff += (escluso(key, fam) == NP_NH_HSMM_mcmc.is_identified(key, d.TRUE_VALS))   # escluso ⇔ non identificato
    end
    return n_diff
end

# Formati
f3(x)  = isnan(x) ? "--" : @sprintf("%.3f", x)
f1(x)  = isnan(x) ? "--" : @sprintf("%.1f", x)
f4(x)  = isnan(x) ? "--" : @sprintf("%.4f", x)
fi(x)  = isnan(x) ? "--" : string(round(Int, x))
lun_str(r) = isnan(r.l50) ? "--" : "$(f3(r.l50)) [$(f3(r.l05)), $(f3(r.l95))]"
ess_str(r) = isnan(r.essmin) ? "--" : "$(fi(r.essmin)) [$(fi(r.ess05)), $(fi(r.ess50))]"

# ============================================================
# C. CARICAMENTO DEGLI SCENARI
# ============================================================

    core = "_T$(T)_M$(M)_K$(K)_it$(Int(iter/1000))k_"
    cartelle = filter(f -> isdir(joinpath(base_percorso_concat, f)) && occursin(r"^AGG_s\d+_", f) && occursin(core, f),
                      readdir(base_percorso_concat))
    println("Cartelle AGG_ con $(core): $(length(cartelle))")

    # Scenario = (difficolta_dwell, flag_hsmm, flag_cov), dalle ultime tre cifre del nome della cartella
    gruppi = Dict{Tuple{Bool, Bool, Bool}, Vector{String}}()
    for f in cartelle
        mm = match(r"_(\d)(\d)(\d)$", f)
        mm === nothing && (@warn "Flag non riconosciuti: $(f)"; continue)
        push!(get!(gruppi, (mm[1] == "1", mm[2] == "1", mm[3] == "1"), String[]), joinpath(base_percorso_concat, f, "returns_agg.jld2"))
    end

    RIGHE  = NamedTuple[]
    N_DATI = Dict{Tuple{Bool, Bool, Bool}, Int}()
    for ((hc, nome_sm), (dd, nome_int)) in Iterators.product(SOTTOMODELLI, INTERCETTE)
        chiave = (dd, hc[1], hc[2])
        paths  = filter(isfile, get(gruppi, chiave, String[]))
        dati   = [carica_dataset(p) for p in paths]
        N_DATI[chiave] = length(dati)
        println("\n===== $(nome_sm), $(lowercase(nome_int)) (flag $(Int(dd))$(Int(hc[1]))$(Int(hc[2]))): $(length(dati)) dataset =====")
        isempty(dati) && continue

        n_diff = controllo_esclusi(dati)
        n_diff > 0 && @warn "ESCLUSI e is_identified (ρ vero) non coincidono su $(n_diff) coppie: controllare ESCLUSI"

        for (fam, _, _) in FAMIGLIE
            r = metriche_famiglia(dati, fam)
            push!(RIGHE, merge((sottomodello = nome_sm, intercette = nome_int, difficolta_dwell = dd, flag_hsmm = hc[1], flag_cov = hc[2],
                                n_dataset = length(dati), famiglia = fam), r))
            println("  $(rpad(fam, 5)) n $(rpad(r.n, 5)) escluse $(rpad(r.n_escl, 4)) RMSE $(f3(r.rmse))  cov $(f1(r.cov))%  ",
                    "CI $(lun_str(r))  ESS $(ess_str(r))  Rhat $(f4(r.rhat))$(r.nullo ? "  (tutti nulli)" : "")")
        end
    end

    riga_di(sm, int, fam) = (i = findfirst(x -> x.sottomodello == sm && x.intercette == int && x.famiglia == fam, RIGHE);
                             i === nothing ? nothing : RIGHE[i])

# ============================================================
# D. SALVATAGGIO: CSV E JLD2
# ============================================================

    open(joinpath(percorso_tab, "tabella_famiglie.csv"), "w") do io
        campi = (:sottomodello, :intercette, :n_dataset, :famiglia, :n, :n_escl, :rmse, :cov, :l50, :l05, :l95, :essmin, :ess05, :ess50, :rhat, :nullo)
        println(io, join(string.(campi), ","))
        for r in RIGHE
            println(io, join([(x = getfield(r, c); x isa AbstractFloat ? (isnan(x) ? "NA" : string(round(x, sigdigits = 6))) : string(x)) for c in campi], ","))
        end
    end
    path_jld = joinpath(percorso_tab, "tabella_famiglie.jld2")
    @save path_jld RIGHE N_DATI ESCLUSI
    println("\nSalvati: tabella_famiglie.csv, tabella_famiglie.jld2 in ", percorso_tab)

# ============================================================
# E. TABELLA LATEX (unica, per l'articolo)
# ============================================================

    # Celle di una riga: le cinque metriche di una configurazione delle intercette ("--" se lo scenario manca)
    celle_tex(r) = r === nothing || r.n == 0 ? fill("--", 5) :
                   [f3(r.rmse), f1(r.cov), lun_str(r), ess_str(r), f4(r.rhat)]

    n_vals = sort(unique(values(N_DATI)))
    n_vals = filter(>(0), n_vals)
    rep_str = isempty(n_vals) ? "the replicates" : (length(n_vals) == 1 ? "$(n_vals[1]) replicates" : "$(n_vals[1])--$(n_vals[end]) replicates per scenario")

    tex = IOBuffer()
    println(tex, "% Generato da aggregate_table.jl (T = $(T), M = $(M), K = $(K), iter = $(iter)). Pacchetti: booktabs, rotating, bm.")
    println(tex, "\\begin{sidewaystable}")
    println(tex, "\\centering")
    println(tex, "\\caption{MCMC diagnostics for the simulation scenarios, grouped by generating sub-model and intercept configuration. ",
                 "Metrics are pooled over the regimes and over $(rep_str): RMSE of the posterior mean, coverage of the 95\\% credible interval, ",
                 "length of the 95\\% credible interval (median, with the 5\\% and 95\\% quantiles in brackets), minimum effective sample size ",
                 "(with the 5\\% and 50\\% quantiles in brackets) and maximum \$\\hat R\$. The structurally absent components ",
                 "(\$\\mu_2\$, \$\\eta_1\$, \$\\tau_2\$) are excluded; \$\\rho_1\$ and \$\\rho_2\$ are reported although their true values lie on the ",
                 "boundary (0 and 1). \$\\dagger\$ marks the coefficients set to zero in the generating process.}")
    println(tex, "\\label{tab:sim_diagnostics}")
    println(tex, "\\footnotesize")
    println(tex, "\\setlength{\\tabcolsep}{3.5pt}")
    println(tex, "\\begin{tabular}{@{}l rrccr @{\\hspace{0.9em}\\vrule\\hspace{0.9em}} rrccr@{}}")
    println(tex, "\\toprule")
    println(tex, " & \\multicolumn{5}{c}{$(INTERCETTE[1][2])} & \\multicolumn{5}{c}{$(INTERCETTE[2][2])} \\\\")
    println(tex, "\\cmidrule(lr){2-6}\\cmidrule(lr){7-11}")
    hdr = "RMSE & Cov.\\ (\\%) & CI length [Q05, Q95] & ESS\$_{\\min}\$ [Q05, Q50] & \$\\hat R_{\\max}\$"
    println(tex, "Family & $(hdr) & $(hdr) \\\\")
    for (i_sm, (_, nome_sm)) in enumerate(SOTTOMODELLI)
        println(tex, i_sm == 1 ? "\\midrule" : "\\addlinespace")
        println(tex, "\\multicolumn{11}{@{}l}{\\textit{$(nome_sm)}} \\\\")
        for (fam, _, lab_tex) in FAMIGLIE
            rs = [riga_di(nome_sm, nome_int, fam) for (_, nome_int) in INTERCETTE]
            all(r -> r === nothing || r.n == 0, rs) && continue
            nullo = any(r -> r !== nothing && r.n > 0 && r.nullo, rs)
            lab = "\$$(lab_tex)$(nullo ? "^{\\dagger}" : "")\$"
            println(tex, "$(lab) & ", join(vcat(celle_tex(rs[1]), celle_tex(rs[2])), " & "), " \\\\")
        end
    end
    println(tex, "\\bottomrule")
    println(tex, "\\end{tabular}")
    println(tex, "\\end{sidewaystable}")
    path_tex = joinpath(percorso_tab, "tabella_famiglie.tex")
    write(path_tex, String(take!(tex)))
    println("Salvato: ", path_tex)

# ============================================================
# F. PDF: UNA PAGINA PER SCENARIO
# ============================================================

    R"""
    tab_famiglie <- function(main, sub, header, fam, nullo, cols, cex = 0.95) {
        s <- strwrap(sub, width = 190)
        par(mfrow = c(1, 1), mar = c(1, 1, 3 + 0.9 * length(s), 1))
        plot.new()
        title(main = main, cex.main = 1.3, font.main = 2, line = 1.4 + 0.9 * length(s))
        for (i in seq_along(s)) mtext(s[i], side = 3, line = 0.2 + 0.9 * (length(s) - i), cex = 0.75, col = "grey30")
        if (length(fam) == 0) {
            text(0.5, 0.5, "No datasets found for this scenario", cex = 1.3, col = "grey40")
            return(invisible(NULL))
        }
        cairo_ok <- exists("np_has_cairo") && isTRUE(np_has_cairo)
        dag <- if (cairo_ok) intToUtf8(8224) else "*"
        x   <- c(0.06, 0.15, 0.25, 0.35, 0.53, 0.74, 0.92)
        y0  <- 0.95
        dy  <- min(0.08, 0.9 / (length(fam) + 1))
        text(x, y0, header, font = 2, cex = cex + 0.05)
        abline(h = y0 - dy / 2, col = "grey60")
        for (i in seq_along(fam)) {
            e <- parse(text = fam[i])[[1]]
            if (nullo[i]) e <- bquote(.(e)^.(dag))
            text(x[1], y0 - i * dy, e, cex = cex + 0.15)
            for (j in seq_along(cols)) text(x[j + 1], y0 - i * dy, cols[[j]][i], cex = cex)
        }
        abline(h = y0 - (length(fam) + 0.5) * dy, col = "grey60")
    }
    """

    asc(s) = NP_NH_HSMM_mcmc._ascii(string(s))
    header = ["Family", "n", "RMSE", "Cov. (%)", "CI length: median [Q05, Q95]", "ESS min [Q05, Q50]", "R-hat max"]

    pdf_path = replace(joinpath(percorso_tab, "tabella_famiglie.pdf"), "\\" => "/")
    R"""
    if (exists("np_has_cairo") && np_has_cairo) cairo_pdf($pdf_path, width = 14, height = 8.5, onefile = TRUE) else pdf($pdf_path, width = 14, height = 8.5, onefile = TRUE)
    """
    try
        for (_, nome_sm) in SOTTOMODELLI, (dd, nome_int) in INTERCETTE
            # Famiglie presenti nello scenario: (etichetta plotmath, riga)
            sel = [(lab_r, riga_di(nome_sm, nome_int, fam)) for (fam, lab_r, _) in FAMIGLIE]
            sel = [(l, r) for (l, r) in sel if r !== nothing && r.n > 0]
            fams  = String[l for (l, _) in sel]
            nulli = Bool[r.nullo for (_, r) in sel]
            n_d   = isempty(sel) ? 0 : sel[1][2].n_dataset
            cols  = Any[String[asc(string(r.n)) for (_, r) in sel], String[asc(f3(r.rmse)) for (_, r) in sel],
                        String[asc(f1(r.cov)) for (_, r) in sel],   String[asc(lun_str(r)) for (_, r) in sel],
                        String[asc(ess_str(r)) for (_, r) in sel],  String[asc(f4(r.rhat)) for (_, r) in sel]]
            main  = asc("$(nome_sm), $(lowercase(nome_int)) ($(n_d) datasets)")
            sub   = asc("Metrics pooled over regimes and datasets; n: (dataset, component) pairs. RMSE of the posterior mean (not standardised); " *
                        "Cov.: coverage of the 95% CI; CI length: median [5%, 95% quantiles] of the length of the 95% CI; ESS min: minimum " *
                        "[5%, 50% quantiles] of the ESS; R-hat max: maximum R-hat over the runs. Excluded (structurally absent): mu_2, eta_1, tau_2; " *
                        "rho_1 and rho_2 kept (true values on the boundary). Dagger: all true values of the family are zero in the generating process.")
            hd    = String[asc(h) for h in header]
            R"tab_famiglie($main, $sub, $hd, $fams, $nulli, $cols)"
        end
    finally
        R"dev.off()"
    end
    println("Salvato: ", pdf_path)