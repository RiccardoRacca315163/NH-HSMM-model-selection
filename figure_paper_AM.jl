# ============================================================
# figure_paper.jl
# ============================================================
dir = joinpath(@__DIR__, "NP_NH_HSMM")

using Pkg
Pkg.activate(joinpath(dir, "NP_NH_HSMM_scripts"))

using Revise
using RCall
using JLD2
using Dates
using Statistics
using NP_NH_HSMM_mcmc

# ============================================================
# A. PARAMETRI E STILE
# ============================================================

    dataset_name     = "RedFox"
    individuo_target = "S18F02"
    seed_dati        = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 2       # replica simulata da mostrare

    # Terne di colori per i tre regimi della volpe (Regime 1, 2, 3), scelte con PALETTE_NOME. Il riposo (Regime 2, 69% dei
    # punti) e' disegnato per primo e piu' trasparente, cosi' non copre i regimi attivi.
    # Verifica (validatore della skill dataviz, tutte le coppie): PASS per Dark2, OkabeIto, NEJM, Bold, Set1;
    # NPG e TolBright hanno il blu poco saturo, TolHC il blu troppo scuro, viridis estremi fuori banda di luminosita'
    # (distinguibili comunque per i daltonici). viridis suggerisce un ordine tra i regimi.
    # BRN (blu, rosso, nero): rosso e blu ben separati anche per i daltonici; il nero non e' una tinta ma si distingue per
    # luminosita'. Il nero va al Regime 3 (punti sparsi), il blu al riposo, che e' trasparente e non diventa una macchia scura.
    # Toro: arancio, blu e rosso vivi (il verde del modello originale e' stato tolto: con il rosso falliva per i daltonici).
    # Con Toro l'acqua e' grigia neutra, perche' un regime e' blu. Lo stesso schema per RVN, VAN, VVN (tutte PASS). Il verde e' un verde acqua (#1B9E77): il verde puro (#2CA02C) con il
    # rosso fallisce per i deuteranopi (Delta E 3.9).
    PALETTE_NOME = "OI"
    PALETTE_TERNE = Dict("Dark2"    => ["#D95F02", "#7570B3", "#1B9E77"],   # Regime 1 arancio, 2 viola, 3 verde acqua
                         "OkabeIto" => ["#E69F00", "#0072B2", "#009E73"],   # Regime 1 arancio, 2 blu, 3 verde
                         "viridis"  => ["#7AD151", "#440154", "#2A788E"],   # Regime 1 verde, 2 viola, 3 petrolio
                         "NEJM"     => ["#E18727", "#0072B5", "#BC3C29"],   # Regime 1 arancio, 2 blu, 3 rosso mattone
                         "NPG"      => ["#E64B35", "#3C5488", "#00A087"],   # Regime 1 rosso, 2 blu notte, 3 verde
                         "Bold"     => ["#E68310", "#3969AC", "#11A579"],   # CARTOColors Bold: arancio, blu, verde
                         "Set1"     => ["#E41A1C", "#377EB8", "#4DAF4A"],   # ColorBrewer Set1: rosso, blu, verde
                         "TolHC"    => ["#DDAA33", "#004488", "#BB5566"],   # Paul Tol high-contrast: giallo, blu notte, rosso
                         "TolBright"=> ["#EE6677", "#4477AA", "#228833"],   # Paul Tol bright: rosa, blu, verde
                         "BRN"      => ["#D62728", "#1F77B4", "#222222"],   # rosso, blu, nero: Regime 1 rosso, 2 blu, 3 nero
                         "RVN"      => ["#D62728", "#1B9E77", "#222222"],   # rosso, verde acqua, nero: 1 rosso, 2 verde, 3 nero
                         "VAN"      => ["#F28E2B", "#7B3294", "#222222"],   # viola, arancio, nero: 1 arancio, 2 viola, 3 nero
                         "VVN"      => ["#1B9E77", "#6A3D9A", "#222222"],   # viola, verde, nero: 1 verde, 2 viola, 3 nero
                         "Toro"     => ["#EB991C", "#3B8ED8", "#E5383B"],   # arancio, blu, rosso (dal grafico sul toro): PASS
                         "ToroM"    => ["#EB991C", "#3B8ED8", "#C51B7D"],   # giallo-arancio, blu, magenta: tinte opposte, PASS
                         "ToroV"    => ["#EB991C", "#3B8ED8", "#1A9850"],   # giallo-arancio, blu, verde: PASS
                         "OI"       => ["#E69F00", "#0072B2", "#882E72"],   # Okabe-Ito con viola scuro (Tol): 1 arancio, 2 blu, 3 viola: PASS
                         "OI_verde" => ["#E69F00", "#009E73", "#CC79A7"])   # Okabe-Ito senza blu: 2 verde (CVD 7.6, al limite)
    PAL_VOLPE = PALETTE_TERNE[PALETTE_NOME]                              # Regime 1, 2, 3
    ORD_VOLPE = [3, 1, 2]                                                # ordine di disegno: Regime 3 (ampio) sotto, riposo sopra
    LWD_VOLPE   = [0.18, 0.26, 0.18]                                     # spessore dei segmenti per regime (1, 2, 3)
    ALPHA_VOLPE = [0.80, 0.90, 0.75]                                     # opacita' dei segmenti per regime (1, 2, 3)
    TRAIETTORIA = true                                                   # true: segmenti tra posizioni consecutive; false: solo punti
    ZOOM_Q    = 0.0                                                      # finestra della mappa: quantili ZOOM_Q e 1 - ZOOM_Q (0 = tutte le posizioni)
    # Simulazione: Okabe-Ito con il viola scuro della volpe; quarto colore verde-azzurro (#009E73). Tutte le 6 coppie PASS
    # (il nero passerebbe per i daltonici ma in linee sottili sembra grigio).
    # Quarto colore: nero (default) oppure verde-azzurro "#009E73". Il nero si distingue per luminosita' anche per i
    # daltonici; per non farlo sembrare grigio nelle linee sottili ha opacita' piena e tratto un po' piu' spesso.
    PAL_SIM   = ["#E69F00", "#0072B2", "#882E72", "#1A1A1A"]            # Regime 1, 2, 3, 4
    ORD_SIM   = [2, 3, 4, 1]                                             # ordine di disegno: il CRW (spostamenti lunghi) sotto
    LWD_SIM   = [0.22, 0.22, 0.22, 0.26]                                 # spessore dei segmenti per regime
    ALPHA_SIM = [0.85, 0.85, 0.85, 1.00]                                 # opacita' dei segmenti per regime
    CEX_SIM   = 0.15
    ACQUA_FILL, ACQUA_LINE = "#E6F0F8", "#B5D3EA"                        # acqua azzurro chiarissimo: molto piu' chiara del blu del riposo
    CEX_PUNTI = 0.12                                                     # puntini sulle posizioni, sotto le linee
    FONT_FAMILY = "serif"                                                # "serif" -> Times New Roman su Windows
    FONT_PT     = 8                                                      # 8 pt nella figura ~ testo a 11 pt del paper

    LARGHEZZA = 6.5                                                      # larghezza del testo (in)
    LATO_S5   = 4.4                                                      # lato della mappa (in)
    LATO_SIM  = 4.4                                                      # lato della figura simulata (in), come la mappa

    # Figura 3: durata dei soggiorni (covariate alla media condizionata al regime, come suggerito da Marco)
    MODO_DUR   = "regime"                                                # "giorno_notte": due pannelli (giorno, notte), covariate alla media
                                                                         #   condizionata al regime e alla condizione; "regime": un pannello,
                                                                         #   covariate alla media condizionata al solo regime; "regime_dn": come
                                                                         #   "regime", con in piu' le curve di giorno (tratteggiate) e di notte
                                                                         #   (punteggiate), sottili e senza banda
    BANDE_DUR  = true                                                    # true: bande di credibilita' attorno alle mediane (in "regime_dn" solo sulla curva media)
    LIV_BANDA  = 0.95                                                    # livello delle bande
    EMPIRICA   = false                                                   # true: quota empirica dei soggiorni minVI ancora in corso
    ORE_MAX    = 12.0                                                    # orizzonte dell'asse x (ore)
    W_DUR, H_DUR = MODO_DUR == "giorno_notte" ? (LARGHEZZA, 2.8) : (MODO_DUR == "regime" ? (LATO_S5, 3.0) : (LATO_S5, 3.2))   # dimensioni (in)
    TITOLI_DUR = ["Regime 1 (localised movement)", "Regime 2 (rest)", "Regime 3 (wide-ranging movement)"]
    COV_FIGURA = ["temperature", "radiation", "day_night", "water_dist"]   # ordine di covariate_cols in mainReal: beta j = 3, ..., 6

    # Figura 4: durata dei soggiorni nello scenario NH-HSMM della simulazione (coefficienti generatori della Tabella 3)
    B0_SIM  = [-3.0, -3.0, -4.0, -4.0]                                   # beta_{h,0}
    PSI_SIM = [0.20, 0.10, 0.15, 0.05]                                   # psi_h
    B1_SIM  = [1.0, 0.5, -1.0, 1.5]                                      # beta_{h,1}
    X_SIM   = 0.0                                                        # covariata alla sua media: x_t ~ N(0, 1) i.i.d. e' indipendente
                                                                         # da u_{t-1}, quindi la media condizionata al regime e' 0
    PASSI_MAX_SIM = 60                                                   # orizzonte dell'asse x (passi)

    path_csv   = joinpath(dirname(dir), "Processed_Data", "$(dataset_name)_df_$(individuo_target).csv")
    base_dec   = joinpath(dir, "NP_NH_HSMM_decision_Real")
    base_agg   = joinpath(dir, "NP_NH_HSMM_outs", "concat")             # returns_agg.jld2 del concat sui dati reali
    perc_out   = joinpath(dir, "NP_NH_HSMM_multi", "figure_paper")
    dir_cache  = joinpath(dirname(dir), "Processed_Data", "cache_overpass")
    path_cache = joinpath(dir_cache, "figure_acqua_$(dataset_name)$(individuo_target).jld2")
    mkpath(perc_out); mkpath(dir_cache)

# ============================================================
# B. FUNZIONI
# ============================================================

# OK
function leggi_csv(path::String)
    """
    Lettura minimale del CSV del pre-processing (separatore virgola, nessun campo quotato): Dict colonna => Vector{String}.
    """
    righe = readlines(path)
    nomi  = String.(split(righe[1], ","))
    col   = Dict(n => String[] for n in nomi)
    for r in righe[2:end]
        isempty(strip(r)) && continue
        v = split(r, ",")
        for (j, n) in enumerate(nomi)
            push!(col[n], j <= length(v) ? String(v[j]) : "")
        end
    end
    return col
end

num(v::Vector{String}) = [(x = tryparse(Float64, s); x === nothing ? NaN : x) for s in v]
parse_ts(s::String) = DateTime(replace(s, r"\.\d+$" => ""), dateformat"yyyy-mm-ddTHH:MM:SS")      # UTC

# OK
function cerca_decision(base::String, individuo::String)::String
    """
    Percorso di decision_Real.jld2 dell'individuo (cartella AGG_REAL_<dataset><individuo>_1_...).
    """
    isdir(base) || error("Cartella $(base) assente: copiare dal cluster NP_NH_HSMM_decision_Real/AGG_REAL_...")
    cand = filter(f -> startswith(f, "AGG_REAL_$(dataset_name)$(individuo)_1_") && isfile(joinpath(base, f, "decision_Real.jld2")), readdir(base))
    isempty(cand) && error("Nessun decision_Real.jld2 per $(individuo) in $(base)")
    return joinpath(base, last(sort(cand)), "decision_Real.jld2")
end

# OK
function acqua_da_json(dir_cache::String, lat_r, lon_r)
    """
    Corpi idrici da una risposta Overpass grezza in cache (overpass_<latmin>_<latmax>_<lonmin>_<lonmax>.json) il cui
    bounding box contiene quello richiesto; stessa lettura di fetch_corpi_idrici_overpass. nothing se non disponibile.
    """
    isdefined(NP_NH_HSMM_mcmc, :JSON3) || return nothing
    J = getfield(NP_NH_HSMM_mcmc, :JSON3)
    for f in readdir(dir_cache)
        m = match(r"^overpass_(-?[\d.]+)_(-?[\d.]+)_(-?[\d.]+)_(-?[\d.]+)\.json$", f)
        m === nothing && continue
        la1, la2, lo1, lo2 = parse.(Float64, m.captures)
        (la1 <= lat_r[1] && la2 >= lat_r[2] && lo1 <= lon_r[1] && lo2 >= lon_r[2]) || continue
        dati = try J.read(read(joinpath(dir_cache, f), String)) catch; continue end
        haskey(dati, :elements) || continue
        linee, chiuse = Vector{Tuple{Float64,Float64}}[], Bool[]
        function agg!(geom, sup::Bool)
            l = [(Float64(p.lat), Float64(p.lon)) for p in geom if p !== nothing && haskey(p, :lat) && haskey(p, :lon)]
            isempty(l) && return
            push!(linee, l); push!(chiuse, sup && length(l) >= 4 && l[1] == l[end])
        end
        for el in dati.elements
            sup = haskey(el, :tags) && haskey(el.tags, :natural) && String(el.tags.natural) == "water"
            if haskey(el, :geometry)
                agg!(el.geometry, sup)
            elseif haskey(el, :members)
                for mem in el.members
                    haskey(mem, :geometry) || continue
                    agg!(mem.geometry, sup && haskey(mem, :role) && String(mem.role) == "outer")
                end
            end
        end
        println("Corpi idrici da cache Overpass esistente: $(f) ($(length(linee)) elementi)")
        return (linee, chiuse)
    end
    return nothing
end

# OK
function apri_pdf(path::String, w::Float64, h::Float64)
    """
    Apre un device PDF (cairo se disponibile, font incorporati) e imposta lo stile comune degli assi.
    """
    fam, pt = FONT_FAMILY, FONT_PT
    @rput path w h fam pt
    R"""
    if (capabilities("cairo")) cairo_pdf(path, width = w, height = h, family = fam, pointsize = pt) else pdf(path, width = w, height = h, family = if (fam == "serif") "Times" else "Helvetica", pointsize = pt)
    par(mgp = c(1.6, 0.35, 0), tcl = -0.2, las = 1, col.axis = "grey20", col.lab = "grey10", fg = "grey45", lwd = 0.6)
    """
end

# OK
function in_km(linee, sel, a, b, lon0, lat0)
    """
    Spezzate (lat, lon) in km nella proiezione della traiettoria, concatenate con NaN come separatore (per polygon/lines di R).
    """
    xs, ys = Float64[], Float64[]
    for (j, l) in enumerate(linee)
        sel[j] || continue
        append!(xs, [a * (p[2] - lon0) for p in l]); push!(xs, NaN)
        append!(ys, [b * (p[1] - lat0) for p in l]); push!(ys, NaN)
    end
    return xs, ys
end

# OK
function soggiorni(u::Vector{Int})
    """
    Soggiorni di una sequenza di regimi: vettori di istante di inizio, regime e lunghezza (numero di istanti nel regime).
    """
    inizi, reg_s, lung = Int[], Int[], Int[]
    t, n = 1, length(u)
    while t <= n
        t2 = t
        while t2 < n && u[t2 + 1] == u[t]
            t2 += 1
        end
        push!(inizi, t); push!(reg_s, u[t]); push!(lung, t2 - t + 1)
        t = t2 + 1
    end
    return inizi, reg_s, lung
end

# ============================================================
# C. FIGURA 1: TRAIETTORIA SIMULATA
# ============================================================

    println("\n===== Figura 1: traiettoria simulata (seed_dati = $(seed_dati)) =====")
    gen = NP_NH_HSMM_mcmc.Gen_Data_Test_STAP(2000, 12; step = 1.0, flag_hsmm = true, flag_cov = true, difficolta_dwell = true,
                                             λ_0_μ = 10.0, λ_0_η = 10.0, w0 = 1/3, w1 = 1/3, c0 = 0.025,
                                             link_z_to_x = [0, 3], seed_xz = 42, seed_u = 99, seed_y = seed_dati)
    sx = [v[1] for v in gen.Distr.y]; sy = [v[2] for v in gen.Distr.y]; su = gen.Cluster.u
    println("Regimi simulati: ", join(["$(k): $(count(==(k), su))" for k in sort(unique(su))], ", "))

    path_f1 = joinpath(perc_out, "traiettoria_simulata.pdf")
    mai_sim = [0.40, 0.46, 0.30, 0.08]
    H_sim   = LATO_SIM - (mai_sim[2] + mai_sim[4]) + (mai_sim[1] + mai_sim[3])     # area del grafico quadrata
    apri_pdf(path_f1, LATO_SIM, H_sim)
    pal = PAL_SIM; ord_k = ORD_SIM; traj = TRAIETTORIA
    @rput sx sy su pal ord_k traj mai_sim LWD_SIM ALPHA_SIM CEX_SIM
    R"""
    # Un solo grafico, stesso stile della mappa: traiettoria a segmenti sottili colorati per regime (segmento t-1 -> t con il
    # regime al tempo t) e puntini sulle posizioni; nessuno sfondo
    par(mai = mai_sim)
    r  <- max(diff(range(sx)), diff(range(sy))) / 2 * 1.04
    cx <- mean(range(sx)); cy <- mean(range(sy))
    xl <- cx + c(-r, r); yl <- cy + c(-r, r)
    plot(NA, xlim = xl, ylim = yl, asp = 1, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    n <- length(sx)
    for (k in ord_k) {
        if (traj) {
            s <- which(su[-1] == k)
            segments(sx[s], sy[s], sx[s + 1], sy[s + 1], lwd = LWD_SIM[k], col = adjustcolor(pal[k], alpha.f = ALPHA_SIM[k]))
        }
        q <- which(su == k)
        points(sx[q], sy[q], pch = 16, cex = CEX_SIM, col = pal[k])
    }
    box(col = "grey70", lwd = 0.6)
    axis(1, lwd = 0, lwd.ticks = 0.6); axis(2, lwd = 0, lwd.ticks = 0.6)
    mtext(expression(italic(s)[1]), side = 1, line = 1.5)
    mtext(expression(italic(s)[2]), side = 2, line = 1.6, las = 0)
    k <- sort(unique(su))
    par(xpd = NA)
    legend(x = mean(par("usr")[1:2]), y = par("usr")[4], xjust = 0.5, yjust = 0, horiz = TRUE, bty = "n",
           legend = paste("Regime", k), col = pal[k], lwd = 2, seg.len = 1.2, x.intersp = 0.7, text.width = NA)
    dev.off()
    """
    println("Salvato: ", path_f1)

# ============================================================
# D. DATI DELLA VOLPE, PARTIZIONE minVI E CORPI IDRICI
# ============================================================

    println("\n===== Dati reali =====")
    csv   = leggi_csv(path_csv)
    x_km  = num(csv["x_km"]);      y_km = num(csv["y_km"])
    lon   = num(csv["lon_gradi"]); lat  = num(csv["lat_gradi"])
    giorno = num(csv["day_night"])                                       # 1 = giorno
    ts    = parse_ts.(csv["timestamp"])
    T     = length(x_km)

    path_dec = cerca_decision(base_dec, individuo_target)
    u_minVI  = load(path_dec, "u_minVI")
    length(u_minVI) == T || error("u_minVI ha lunghezza $(length(u_minVI)), il CSV $(T) righe")
    reg_vals = sort(unique(u_minVI))
    u_idx    = [findfirst(==(u), reg_vals) for u in u_minVI]                # 1..C come nelle tabelle
    println("T = $(T), posizioni mancanti = $(count(isnan, x_km)); regimi: ", join(["$(k): $(count(==(k), u_idx))" for k in 1:length(reg_vals)], ", "))

    # Proiezione km <-> gradi di preprocess_individuo_movimento, ricavata dai dati (regressione lineare esatta)
    ok   = .!(isnan.(x_km) .| isnan.(lon) .| isnan.(lat))
    a    = cov(lon[ok], x_km[ok]) / var(lon[ok]);  lon0 = mean(lon[ok]) - mean(x_km[ok]) / a
    b    = cov(lat[ok], y_km[ok]) / var(lat[ok]);  lat0 = mean(lat[ok]) - mean(y_km[ok]) / b
    res  = maximum(abs.(a .* (lon[ok] .- lon0) .- x_km[ok])) + maximum(abs.(b .* (lat[ok] .- lat0) .- y_km[ok]))
    println("Proiezione: scarto massimo $(round(res, sigdigits = 3)) km", res < 1e-6 ? " (ok)" : "  <-- ATTENZIONE")

    # Corpi idrici: 1) cache delle figure; 2) JSON Overpass di data_load; 3) API (una volta). 2) e 3) scrivono la cache.
    marg  = 0.02
    lat_r = (minimum(lat[ok]) - marg, maximum(lat[ok]) + marg)
    lon_r = (minimum(lon[ok]) - marg, maximum(lon[ok]) + marg)
    if isfile(path_cache)
        acqua_linee = load(path_cache, "acqua_linee"); acqua_chiuse = load(path_cache, "acqua_chiuse")
        println("Corpi idrici dalla cache: $(length(acqua_linee)) elementi")
    else
        da_json = acqua_da_json(dir_cache, lat_r, lon_r)
        if da_json === nothing
            acqua = NP_NH_HSMM_mcmc.fetch_corpi_idrici_overpass(lat_r[1], lat_r[2], lon_r[1], lon_r[2])
            acqua_linee, acqua_chiuse = acqua.linee, acqua.chiuse
        else
            acqua_linee, acqua_chiuse = da_json
        end
        isempty(acqua_linee) || @save path_cache acqua_linee acqua_chiuse
        println("Corpi idrici: $(length(acqua_linee)) elementi, cache in $(path_cache)")
    end
    sup_x, sup_y = in_km(acqua_linee, acqua_chiuse, a, b, lon0, lat0)
    lin_x, lin_y = in_km(acqua_linee, .!acqua_chiuse, a, b, lon0, lat0)

# ============================================================
# E. FIGURA 2: MAPPA DEI REGIMI
# ============================================================

    println("\n===== Figura 2: mappa dei regimi =====")
    # Finestra quadrata centrata sui gruppi: dal quantile ZOOM_Q al quantile 1 - ZOOM_Q delle posizioni su ciascun asse,
    # con un piccolo margine; le poche posizioni piu' lontane e l'acqua restano fuori (tagliate ai bordi)
    xr = (quantile(x_km[ok], ZOOM_Q), quantile(x_km[ok], 1 - ZOOM_Q))
    yr = (quantile(y_km[ok], ZOOM_Q), quantile(y_km[ok], 1 - ZOOM_Q))
    r  = max(xr[2] - xr[1], yr[2] - yr[1]) / 2 * 1.08
    cx = (xr[1] + xr[2]) / 2; cy = (yr[1] + yr[2]) / 2
    xlim = [cx - r, cx + r]; ylim = [cy - r, cy + r]
    mai_map  = [0.40, 0.46, 0.30, 0.08]                                  # basso, sinistra, alto (legenda), destra
    W_mappa, H_mappa = LATO_S5, LATO_S5 - (mai_map[2] + mai_map[4]) + (mai_map[1] + mai_map[3])   # area del grafico quadrata

    px = copy(x_km); py = copy(y_km)                                     # NaN = posizione mancante (interrompe il percorso)
    pu = u_idx
    pal = PAL_VOLPE; ord_k = ORD_VOLPE
    acf, acl = ACQUA_FILL, ACQUA_LINE; traj = TRAIETTORIA
    LWD_TRAJ, ALPHA_TRAJ = LWD_VOLPE, ALPHA_VOLPE; cex_p = CEX_PUNTI

    path_f2 = joinpath(perc_out, "mappa_regimi.pdf")
    apri_pdf(path_f2, W_mappa, H_mappa)
    @rput px py pu pal ord_k xlim ylim sup_x sup_y lin_x lin_y acf acl mai_map traj LWD_TRAJ ALPHA_TRAJ cex_p
    R"""
    par(mai = mai_map)
    plot(NA, xlim = xlim, ylim = ylim, asp = 1, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    sup_x[is.nan(sup_x)] <- NA; sup_y[is.nan(sup_y)] <- NA
    lin_x[is.nan(lin_x)] <- NA; lin_y[is.nan(lin_y)] <- NA
    if (length(sup_x) > 0) polygon(sup_x, sup_y, col = acf, border = acl, lwd = 0.4)
    if (length(lin_x) > 0) lines(lin_x, lin_y, col = acl, lwd = 0.9)
    # Traiettoria: segmento t-1 -> t colorato con il regime al tempo t (la posizione t e' generata sotto u_t); i segmenti
    # con un estremo mancante sono omessi. Linee sottili: prima il Regime 3 (spostamenti lunghi), poi 1, infine il riposo,
    # i cui spostamenti brevi restano visibili sopra.
    px[is.nan(px)] <- NA; py[is.nan(py)] <- NA
    n <- length(px)
    for (k in ord_k) {
        primo <- k == ord_k[1]
        if (traj) {
            s <- which(pu[-1] == k & !is.na(px[-n]) & !is.na(px[-1]))
            segments(px[s], py[s], px[s + 1], py[s + 1], lwd = LWD_TRAJ[k], col = adjustcolor(pal[k], alpha.f = ALPHA_TRAJ[k]))
            q <- which(pu == k & !is.na(px))
            points(px[q], py[q], pch = 16, cex = cex_p, col = adjustcolor(pal[k], alpha.f = min(1, ALPHA_TRAJ[k] + 0.1)))
        } else {
            s <- which(pu == k & !is.na(px))
            points(px[s], py[s], pch = 16, cex = 0.42, col = adjustcolor(pal[k], alpha.f = if (primo) 0.45 else 0.80))
        }
    }
    box(col = "grey70", lwd = 0.6)
    axis(1, lwd = 0, lwd.ticks = 0.6); axis(2, lwd = 0, lwd.ticks = 0.6)
    mtext("Easting (km)", side = 1, line = 1.4)
    mtext("Northing (km)", side = 2, line = 1.6, las = 0)
    k <- sort(unique(pu))
    par(xpd = NA)
    legend(x = mean(par("usr")[1:2]), y = par("usr")[4], xjust = 0.5, yjust = 0, horiz = TRUE, bty = "n",
           legend = c(paste("Regime", k), "Water"), col = c(pal[k], acl),
           pch = c(rep(if (traj) NA else 16, length(k)), 15), lwd = c(rep(if (traj) 2 else NA, length(k)), NA),
           seg.len = 1.2, pt.cex = c(rep(1.0, length(k)), 1.3), x.intersp = 0.7, text.width = NA)
    dev.off()
    """
    println("Salvato: ", path_f2, "  (larghezza $(round(W_mappa, digits = 2)) in)")

# ============================================================
# F. FIGURA 3: DURATA DEI SOGGIORNI
# ============================================================

    println("\n===== Figura 3: durata dei soggiorni =====")

    # Catene dei coefficienti dell'hazard dal returns_agg.jld2 del concat sui dati reali (copiato dal cluster)
    cand_agg = isdir(base_agg) ? filter(f -> startswith(f, "AGG_REAL_$(dataset_name)$(individuo_target)_1_") &&
                                         isfile(joinpath(base_agg, f, "returns_agg.jld2")), readdir(base_agg)) : String[]
    isempty(cand_agg) && error("Nessun returns_agg.jld2 per $(individuo_target) in $(base_agg): copiarlo dal cluster (NP_NH_HSMM_outs/concat/AGG_REAL_...)")
    path_agg = joinpath(base_agg, last(sort(cand_agg)), "returns_agg.jld2")
    CATENE   = load(path_agg, "CATENE")
    println("Catene: ", path_agg)

    # Le etichette di CATENE coincidono con quelle di u_minVI (stesso label switching): pannello h -> etichetta reg_vals[h]
    C_reg = length(reg_vals)
    J_cov = length(COV_FIGURA)
    for k in reg_vals, j in 1:(2 + J_cov)
        haskey(CATENE, "β_$(k)_$(j)") || error("Chiave β_$(k)_$(j) assente in CATENE")
    end

    # Passo temporale dei dati (minuti) e numero di passi sull'asse x
    dt_min = median(Dates.value.(diff(ts))) / 60000
    n_pass = round(Int, ORE_MAX * 60 / dt_min)
    ore    = collect(0:n_pass) .* dt_min ./ 60
    println("Passo temporale: $(dt_min) min; orizzonte $(ORE_MAX) h = $(n_pass) passi")

    # Profilo delle covariate di ciascun regime: media dei valori usati dall'MCMC (colonne del CSV, passate cosi' come sono
    # da Load_Data_Real_STAP) nei tempi in cui la catena puo' lasciare il regime, cioe' con u_{t-1} = h. Per day_night la media
    # e' la quota di tempo diurno. Controllo: le continue devono avere, su tutta la serie, media ~0 e sd ~1.
    Xcov = hcat([num(csv[c]) for c in COV_FIGURA]...)                    # T x J_cov
    for (j, c) in enumerate(COV_FIGURA)
        v = filter(!isnan, Xcov[:, j])
        println("  $(rpad(c, 12)) media $(round(mean(v), digits = 3))  sd $(round(std(v), digits = 3))")
    end
    # Profilo delle covariate: media dei valori nei tempi in cui la catena puo' lasciare il regime h (u_{t-1} = h), solo
    # di giorno (g = 1), solo di notte (g = 0) o in tutti (g = -1). Con g = 0 o 1 la media di day_night vale g.
    function profilo(h, g)
        sel = [t > 1 && u_idx[t - 1] == h && (g < 0 || giorno[t] == g) for t in 1:T]
        return [mean(filter(!isnan, Xcov[sel, j])) for j in 1:J_cov]
    end
    cond   = MODO_DUR == "regime" ? [-1] : (MODO_DUR == "regime_dn" ? [-1, 1, 0] : [1, 0])
    nomi_c = MODO_DUR == "regime" ? [""] : (MODO_DUR == "regime_dn" ? ["All times", "Day", "Night"] : ["Day", "Night"])
    n_c    = length(cond)

    # Probabilita' di restare nel regime oltre n passi, draw per draw:
    #   S(n) = prod_{k=0}^{n-1} (1 - q(k)),  q(k) = 1 - exp(-exp(psi (k + 0.5) + beta0 + x' beta))
    # poi mediana e banda LIV_BANDA sui draw
    function sopravvivenza(k, pr)
        b0 = CATENE["β_$(k)_1"]; ψ = CATENE["β_$(k)_2"]
        B  = hcat([CATENE["β_$(k)_$(2 + j)"] for j in 1:J_cov]...)       # S x J_cov
        S  = length(b0)
        Sv = ones(Float64, S, n_pass + 1)
        for s in 1:S
            η0 = b0[s] + sum(B[s, j] * pr[j] for j in 1:J_cov)
            sv = 1.0
            for n in 1:n_pass
                sv *= exp(-exp(ψ[s] * (n - 1 + 0.5) + η0))               # 1 - q(n - 1)
                Sv[s, n + 1] = sv
            end
        end
        buoni = [all(isfinite, Sv[s, :]) for s in 1:S]
        a_b   = (1 - LIV_BANDA) / 2
        qv(p) = [quantile(Sv[buoni, n], p) for n in 1:(n_pass + 1)]
        return (med = qv(0.5), lo = qv(a_b), hi = qv(1 - a_b))
    end

    # Soggiorni della partizione minVI; il primo e l'ultimo sono troncati dalla finestra di osservazione e vengono esclusi
    inizi, reg_s, lung = soggiorni(Int.(u_idx))
    interni = 2:(length(inizi) - 1)

    # Quota empirica dei soggiorni del regime h che durano piu' di n passi (iniziati di giorno, di notte o tutti)
    function empirica(h, g)
        L = [lung[i] for i in interni if reg_s[i] == h && (g < 0 || giorno[inizi[i]] == g)]
        isempty(L) && return fill(NaN, n_pass + 1)
        return [mean(L .> n) for n in 0:n_pass]
    end

    # Array condizione x regime x tempo
    med_a = zeros(n_c, C_reg, n_pass + 1); lo_a = similar(med_a); hi_a = similar(med_a); emp_a = similar(med_a)
    for (c, g) in enumerate(cond), h in 1:C_reg
        pr = profilo(h, g)
        rr = sopravvivenza(reg_vals[h], pr)
        med_a[c, h, :] = rr.med; lo_a[c, h, :] = rr.lo; hi_a[c, h, :] = rr.hi
        emp_a[c, h, :] = empirica(h, g)
        i50 = findfirst(<=(0.5), rr.med)
        println(rpad(g < 0 ? "Tutti" : (g == 1 ? "Giorno" : "Notte"), 7), " Regime $(h): profilo ",
                join(["$(COV_FIGURA[j]) $(round(pr[j], digits = 2))" for j in 1:J_cov], ", "),
                "; mediana del modello ", i50 === nothing ? "> $(ORE_MAX) h" : "$(round(ore[i50], digits = 2)) h",
                "; P(resta oltre $(ORE_MAX) h) $(round(rr.med[end], digits = 3))")
    end

    path_f3 = joinpath(perc_out, "durate_soggiorno.pdf")
    apri_pdf(path_f3, W_DUR, H_DUR)
    pal = PAL_VOLPE; emp = EMPIRICA; bande = BANDE_DUR; titoli = TITOLI_DUR[1:C_reg]; modo = MODO_DUR
    @rput ore med_a lo_a hi_a emp_a pal emp bande titoli nomi_c C_reg n_c modo
    R"""
    nc <- C_reg
    emp_a[is.nan(emp_a)] <- NA
    if (modo == "regime_dn") {
        # Un pannello: curva media (continua, con banda), giorno (tratteggiata) e notte (punteggiata), sottili e senza banda
        par(mai = c(0.40, 0.50, 0.50, 0.08))
        plot(NA, xlim = range(ore), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
        abline(h = seq(0, 1, by = 0.25), col = "grey92", lwd = 0.5)
        if (bande) for (h in 1:nc) polygon(c(ore, rev(ore)), c(lo_a[1, h, ], rev(hi_a[1, h, ])),
                                          col = adjustcolor(pal[h], alpha.f = 0.18), border = NA)
        for (h in 1:nc) {
            lines(ore, med_a[2, h, ], col = pal[h], lwd = 0.9, lty = 2)
            lines(ore, med_a[3, h, ], col = pal[h], lwd = 0.9, lty = 3)
        }
        for (h in 1:nc) lines(ore, med_a[1, h, ], col = pal[h], lwd = 1.6)
        box(col = "grey70", lwd = 0.6)
        axis(1, at = pretty(range(ore)), lwd = 0, lwd.ticks = 0.6)
        axis(2, at = seq(0, 1, by = 0.25), lwd = 0, lwd.ticks = 0.6)
        mtext("Time in the regime (h)", side = 1, line = 1.4)
        mtext("Probability of staying", side = 2, line = 1.9, las = 0)
        # Legenda su due righe: regimi (colori) e tipi di linea (grigio)
        par(xpd = NA)
        u <- par("usr"); dy <- diff(u[3:4])
        legend(x = mean(u[1:2]), y = u[4] + 0.17 * dy, xjust = 0.5, yjust = 0, horiz = TRUE, bty = "n",
               legend = paste("Regime", 1:nc), col = pal[1:nc], lwd = 1.6, seg.len = 1.6, x.intersp = 0.6, text.width = NA)
        legend(x = mean(u[1:2]), y = u[4] + 0.01 * dy, xjust = 0.5, yjust = 0, horiz = TRUE, bty = "n",
               legend = nomi_c, col = "grey20", lty = c(1, 2, 3), lwd = c(1.6, 0.9, 0.9), seg.len = 2.2,
               x.intersp = 0.6, text.width = NA)
        dev.off()
    } else {
    par(mfrow = c(1, n_c), mai = c(0.40, if (n_c == 1) 0.50 else 0.10, if (n_c == 1) 0.10 else 0.22, 0.06),
        omi = c(0, if (n_c == 1) 0 else 0.32, if (n_c == 1) 0.04 else 0.36, 0))
    for (c in 1:n_c) {
        plot(NA, xlim = range(ore), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
        abline(h = seq(0, 1, by = 0.25), col = "grey92", lwd = 0.5)
        if (bande) for (h in 1:nc) polygon(c(ore, rev(ore)), c(lo_a[c, h, ], rev(hi_a[c, h, ])),
                                          col = adjustcolor(pal[h], alpha.f = 0.18), border = NA)
        if (emp) for (h in 1:nc) lines(ore, emp_a[c, h, ], type = "s", col = pal[h], lwd = 0.7, lty = 2)
        for (h in 1:nc) lines(ore, med_a[c, h, ], col = pal[h], lwd = 1.6)
        box(col = "grey70", lwd = 0.6)
        axis(1, at = pretty(range(ore)), lwd = 0, lwd.ticks = 0.6)
        axis(2, at = seq(0, 1, by = 0.25), labels = (c == 1), lwd = 0, lwd.ticks = 0.6)
        if (n_c > 1) mtext(nomi_c[c], side = 3, line = 0.3, col = "grey10")
        mtext("Time in the regime (h)", side = 1, line = 1.4)
        if (n_c == 1) mtext("Probability of staying", side = 2, line = 1.9, las = 0)
    }
    leg <- titoli; lt <- rep(1, nc); lc <- pal[1:nc]; lw <- rep(1.6, nc)
    if (emp) { leg <- c(leg, "Observed sojourns (minVI)"); lt <- c(lt, 2); lc <- c(lc, "grey30"); lw <- c(lw, 0.7) }
    if (n_c == 1) {
        # Un pannello: legenda in colonna nell'angolo in alto a destra, vuoto (le curve scendono da 1 verso destra)
        legend("topright", inset = c(0.02, 0.03), legend = leg, lty = lt, col = lc, lwd = lw, bty = "n",
               seg.len = 1.8, x.intersp = 0.6, y.intersp = 1.1, bg = "white")
    } else {
        mtext("Probability of staying", side = 2, line = 1.4, outer = TRUE, las = 0)
        # Legenda comune in alto, nel margine esterno
        par(fig = c(0, 1, 0, 1), omi = c(0, 0, 0, 0), mai = c(0, 0, 0, 0), new = TRUE)
        plot.new()
        legend("top", legend = leg, lty = lt, col = lc, lwd = lw, horiz = TRUE, bty = "n", seg.len = 1.8, x.intersp = 0.6,
               text.width = NA, inset = 0)
    }
    dev.off()
    }
    """
    println("Salvato: ", path_f3, "  ($(round(W_DUR, digits = 2)) x $(round(H_DUR, digits = 2)) in)")

# ============================================================
# F2. FIGURA 4: DURATA DEI SOGGIORNI NELLA SIMULAZIONE (scenario NH-HSMM, valori veri)
# ============================================================

    println("\n===== Figura 4: durata dei soggiorni nella simulazione (NH-HSMM) =====")
    # S(n) = prod_{k=0}^{n-1} (1 - q(k)), q(k) = 1 - exp(-exp(psi (k + 0.5) + beta0 + x beta1)), con i valori della Tabella 3
    passi = collect(0:PASSI_MAX_SIM)
    K_sim = length(B0_SIM)
    S_sim = ones(Float64, K_sim, PASSI_MAX_SIM + 1)
    for h in 1:K_sim
        sv = 1.0
        for n in 1:PASSI_MAX_SIM
            sv *= exp(-exp(PSI_SIM[h] * (n - 1 + 0.5) + B0_SIM[h] + X_SIM * B1_SIM[h]))
            S_sim[h, n + 1] = sv
        end
        i50 = findfirst(<=(0.5), S_sim[h, :])
        println("Regime $(h): durata mediana ", i50 === nothing ? "> $(PASSI_MAX_SIM)" : "$(passi[i50])", " passi; ",
                "P(resta oltre $(PASSI_MAX_SIM) passi) $(round(S_sim[h, end], digits = 4))")
    end

    path_f4 = joinpath(perc_out, "durate_soggiorno_sim.pdf")
    apri_pdf(path_f4, LATO_S5, 3.0)
    pal = PAL_SIM
    @rput passi S_sim pal K_sim
    R"""
    par(mai = c(0.40, 0.50, 0.10, 0.08), omi = c(0, 0, 0.04, 0))
    plot(NA, xlim = range(passi), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    abline(h = seq(0, 1, by = 0.25), col = "grey92", lwd = 0.5)
    for (h in 1:K_sim) lines(passi, S_sim[h, ], col = pal[h], lwd = 1.6)
    box(col = "grey70", lwd = 0.6)
    axis(1, at = pretty(range(passi)), lwd = 0, lwd.ticks = 0.6)
    axis(2, at = seq(0, 1, by = 0.25), lwd = 0, lwd.ticks = 0.6)
    mtext("Time in the regime (steps)", side = 1, line = 1.4)
    mtext("Probability of staying", side = 2, line = 1.9, las = 0)
    legend("topright", inset = c(0.02, 0.03), legend = paste("Regime", 1:K_sim), col = pal[1:K_sim], lwd = 1.6,
           bty = "n", seg.len = 1.8, x.intersp = 0.6, y.intersp = 1.1)
    dev.off()
    """
    println("Salvato: ", path_f4)

# ============================================================
# G. LaTeX DA COPIARE
# ============================================================

    println("\n===== LaTeX =====")
    println("""
    % Sezione 4
    \\begin{figure}[t]
        \\centering
        \\includegraphics{images/S18F02/traiettoria_simulata.pdf}
        \\caption{...}
        \\label{fig:traj-true}
    \\end{figure}

    % Sezione 4, durata dei soggiorni nello scenario NH-HSMM
    \\begin{figure}[t]
        \\centering
        \\includegraphics{images/S18F02/durate_soggiorno_sim.pdf}
        \\caption{...}
        \\label{fig:dwell-sim}
    \\end{figure}

    % Sezione 5, mappa
    \\begin{figure}[t]
        \\centering
        \\includegraphics{images/S18F02/mappa_regimi.pdf}
        \\caption{...}
        \\label{fig:maps}
    \\end{figure}

    % Sezione 5, durata dei soggiorni (dopo il paragrafo sull'hazard)
    \\begin{figure}[t]
        \\centering
        \\includegraphics{images/S18F02/durate_soggiorno.pdf}
        \\caption{...}
        \\label{fig:dwell}
    \\end{figure}
    """)

println("\n===== FIGURE COMPLETATE in $(perc_out) =====")