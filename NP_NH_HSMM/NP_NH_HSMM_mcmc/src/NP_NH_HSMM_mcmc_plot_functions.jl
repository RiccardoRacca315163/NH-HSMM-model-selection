# ================================================================
# [CONFIGURAZIONE GRAFICA]
# ================================================================

# OK
Base.@kwdef mutable struct PlotConfig
    gen_pdf    :: Bool    = false    # true → oltre al PNG salva anche un PDF vettoriale (stesso nome, estensione .pdf)
    flag_title :: Bool    = true     # true → titolo sopra il grafico; false → nessun titolo (versione per il paper)
    pdf_width  :: Float64 = 6.0      # larghezza dei PDF in pollici (6.0 in ≈ 15.2 cm)
    pdf_height :: Float64 = 4.0      # altezza dei PDF in pollici (4.0 in ≈ 10.2 cm)
    pointsize  :: Int64   = 11       # dimensione base del testo nei PDF (pt)
    png_width  :: Int64   = 800      # larghezza dei PNG in pixel (anteprima e PDF riassuntivi)
    png_height :: Int64   = 600      # altezza dei PNG in pixel
end

const PLOT_CFG = PlotConfig()

# OK
function set_plot_config!(; kwargs...)
    """
    Modifica la configurazione grafica globale e la ricarica in R.
    Esempio: set_plot_config!(gen_pdf = true, flag_title = false, pdf_width = 3.3, pdf_height = 2.6)
    """
    for (k, v) in kwargs
        hasfield(PlotConfig, k) || error("set_plot_config!: campo sconosciuto '$k'. Campi: $(fieldnames(PlotConfig))")
        setfield!(PLOT_CFG, k, convert(fieldtype(PlotConfig, k), v))
    end
    r_plot_setup!()
    return PLOT_CFG
end

# OK
function r_plot_setup!()
    """
    Definisce in R la configurazione e le funzioni comuni a tutti i plot:
      np_open(path_png)   : apre il PNG (display list attivo) e imposta margini e dimensioni del testo
      np_close(path_png)  : se gen_pdf, copia il grafico in un PDF vettoriale; poi chiude il PNG
      np_main(s)          : s se flag_title, altrimenti NULL (nessun titolo)
      np_pal(n), np_pch(n), np_lty(n) : colori, simboli e tipi di linea per n categorie (Okabe–Ito + Tol)
      np_seq(n)           : n colori sequenziali (viridis), per heatmap
      np_col_true, np_col_est, np_col_ci, np_col_ref : colori con ruolo fisso
    """
    gen_pdf    = PLOT_CFG.gen_pdf
    flag_title = PLOT_CFG.flag_title
    pdf_w      = PLOT_CFG.pdf_width
    pdf_h      = PLOT_CFG.pdf_height
    ps         = PLOT_CFG.pointsize
    png_w      = PLOT_CFG.png_width
    png_h      = PLOT_CFG.png_height

    R"""
    np_cfg <- list(gen_pdf = $gen_pdf, title = $flag_title, pdf_w = $pdf_w, pdf_h = $pdf_h, ps = $ps, png_w = $png_w, png_h = $png_h)

    # Impostazioni della singola chiamata (sovrascritte da _np_set! all'inizio di ogni funzione di plot)
    np_cur <- list(title = np_cfg[["title"]], pdf = np_cfg[["gen_pdf"]])

    # Palette categorica: Okabe-Ito (8, sicura per daltonici) + 4 colori di Paul Tol
    np_pal_base <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442",
                     "#882255", "#44AA99", "#999933", "#888888")
    np_pch_base <- c(16, 17, 15, 18, 1, 2, 0, 5, 3, 4, 8, 6)
    np_lty_base <- c(1, 2, 3, 4, 5, 6, 1, 2, 3, 4, 5, 6)

    np_pal <- function(n) np_pal_base[(seq_len(n) - 1) %% length(np_pal_base) + 1]
    np_pch <- function(n) np_pch_base[(seq_len(n) - 1) %% length(np_pch_base) + 1]
    np_lty <- function(n) np_lty_base[(seq_len(n) - 1) %% length(np_lty_base) + 1]
    np_seq <- function(n) hcl.colors(n, "viridis")

    # Palette per catene multiple: Okabe-Ito/Tol senza vermiglio (valore vero), nero e arancio (assi secondari)
    np_pal_chain <- function(n) { b <- np_pal_base[-c(2, 5, 7)]; b[(seq_len(n) - 1) %% length(b) + 1] }

    # Colori con ruolo fisso
    np_col_true <- "#D55E00"   # valore vero (vermiglio)
    np_col_est  <- "#0072B2"   # stima puntuale (blu)
    np_col_ci   <- "#56B4E9"   # intervallo di credibilita (azzurro)
    np_col_ref  <- "grey40"    # riferimenti e soglie

    np_main <- function(s) if (isTRUE(np_cur[["title"]])) s else ""

    # Etichetta: se la stringa e' un'espressione plotmath valida (es. "italic(s)[1]") la interpreta, altrimenti testo
    np_lab <- function(s) {
        e <- tryCatch(parse(text = s), error = function(err) NULL)
        if (is.null(e) || length(e) != 1) s else e[[1]]
    }

    # Stili per regime: stati ordinati, colore, simbolo, tipo di linea e indice di ogni osservazione
    np_states <- function(u) {
        s <- sort(unique(u[is.finite(u)]))
        n <- length(s)
        list(states = s, col = np_pal(n), pch = np_pch(n), lty = np_lty(n), idx = match(u, s))
    }

    # Margini standard, con margine destro modificabile (per legende esterne)
    np_mar <- function(right = 1.2) par(mar = c(4.2, 4.4, if (isTRUE(np_cur[["title"]])) 3.2 else 1.0, right))

    # Legenda fuori dall'area dei dati, a destra (richiede np_mar(right = 7.5) circa)
    np_legend_out <- function(...) legend("topleft", inset = c(1.02, 0), xpd = TRUE, bty = "n", ...)

    # Tratteggi per riempimenti categorici (leggibili in bianco e nero); densita' 0 = nessun tratteggio
    np_dens_base <- c(0, 20, 20, 12, 12, 30, 30, 0, 20, 20, 12, 12)
    np_ang_base  <- c(0, 45, 135, 45, 135, 0, 90, 0, 0, 90, 0, 90)
    np_dens <- function(n) np_dens_base[(seq_len(n) - 1) %% length(np_dens_base) + 1]
    np_ang  <- function(n) np_ang_base[(seq_len(n) - 1) %% length(np_ang_base) + 1]

    # Barra dei colori a destra dell'area dei dati (richiede np_mar(right = 6) circa)
    np_colorbar <- function(zlim, cols, label = "") {
        if (diff(zlim) == 0) zlim <- zlim + c(-0.5, 0.5)
        usr <- par("usr")
        dx  <- diff(usr[1:2])
        x0  <- usr[2] + 0.03 * dx
        x1  <- x0 + 0.035 * dx
        yb  <- seq(usr[3], usr[4], length.out = length(cols) + 1)
        rect(x0, yb[-length(yb)], x1, yb[-1], col = cols, border = NA, xpd = TRUE)
        rect(x0, usr[3], x1, usr[4], border = "grey30", xpd = TRUE)
        at <- pretty(zlim, n = 5)
        at <- at[at >= zlim[1] & at <= zlim[2]]
        ya <- usr[3] + (at - zlim[1]) / diff(zlim) * diff(usr[3:4])
        text(x1, ya, labels = at, pos = 4, offset = 0.3, xpd = TRUE, cex = 0.85)
        if (nchar(label) > 0) text(x1 + 0.10 * dx, mean(usr[3:4]), label, srt = 270, xpd = TRUE, cex = 0.95)
    }

    # Moda a posteriori via KDE (density di R, banda nrd0): la stessa stima usata in density_plot
    np_kde_mode <- function(x) {
        x <- x[is.finite(x)]
        if (length(x) == 0) return(NaN)
        if (length(x) == 1 || diff(range(x)) == 0) return(x[1])
        d <- density(x)
        d[["x"]][which.max(d[["y"]])]
    }

    # Cairo disponibile? (alcune installazioni di R, es. su cluster, ne sono prive): altrimenti device standard
    np_has_cairo <- isTRUE(capabilities("cairo"))

    np_open <- function(path_png, width = np_cfg[["png_w"]], height = np_cfg[["png_h"]]) {
        if (np_has_cairo) {
            png(path_png, type = "cairo", width = width, height = height, pointsize = 12)
        } else {
            png(path_png, width = width, height = height, pointsize = 12)
        }
        dev.control("enable")                                   # necessario per poter copiare il grafico nel PDF
        par(cex.lab = 1.15, cex.axis = 1.0, mgp = c(2.4, 0.7, 0), tcl = -0.3,
            mar = c(4.2, 4.4, if (isTRUE(np_cur[["title"]])) 3.2 else 1.0, 1.2))
        invisible(NULL)
    }

    np_close <- function(path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_h"]]) {
        if (isTRUE(np_cur[["pdf"]])) {
            path_pdf <- paste0(tools::file_path_sans_ext(path_png), ".pdf")
            if (np_has_cairo) {
                dev.copy(cairo_pdf, file = path_pdf, width = width, height = height, pointsize = np_cfg[["ps"]])
            } else {
                dev.copy(pdf, file = path_pdf, width = width, height = height, pointsize = np_cfg[["ps"]], useDingbats = FALSE)
            }
            dev.off()
        }
        dev.off()
        invisible(NULL)
    }
    """
    return nothing
end

# OK
# Imposta, per la singola chiamata di plot, se generare il PDF e se mostrare il titolo
function _np_set!(gen_pdf::Bool, flag_title::Bool)
    R"np_cur <- list(title = $flag_title, pdf = $gen_pdf)"
    return nothing
end

# Al caricamento del pacchetto le funzioni R esistono già con i valori di default
function __init__()
    r_plot_setup!()
end

# Formattazione compatta dei numeri nelle legende: interi senza decimali, altrimenti 3 cifre significative
_fmt(x::Real)::String = !isfinite(x) ? "NA" : (isinteger(x) ? string(Int(x)) : string(round(Float64(x), sigdigits = 3)))

# OK
# Conversione in ASCII delle stringhe passate a R (lettere greche per nome, altri caratteri non ASCII → "_")
const _GREEK_ASCII = Dict('α' => "alpha", 'β' => "beta", 'γ' => "gamma", 'δ' => "delta", 'η' => "eta", 'θ' => "theta",
                          'λ' => "lambda", 'μ' => "mu", 'ρ' => "rho", 'σ' => "sigma", 'Σ' => "Sigma", 'τ' => "tau",
                          'φ' => "phi", 'ω' => "omega")
_ascii(s::AbstractString)::String = join(isascii(c) ? string(c) : get(_GREEK_ASCII, c, "_") for c in s)

# OK
function posterior_mode(v::AbstractVector{<:Real})::Float64
    """
    INPUT:
    v : Catena MCMC (i valori non finiti vengono scartati).

    OUTPUT:
    Moda a posteriori, coerente con density_plot:
      - catena a valori interi → valore più frequente;
      - catena in [0, 1] con atomi in 0 e/o 1 (es. ρ) → moda KDE della sola parte continua;
        se la parte continua ha meno di 2 valori, l'atomo con massa maggiore;
      - altrimenti → massimo del KDE (density di R, banda nrd0).
    NaN se non ci sono valori finiti.
    """
    x = Float64.(filter(isfinite, v))
    isempty(x) && return NaN
    all(isinteger, x) && return Float64(StatsBase.mode(x))

    if all(t -> 0.0 <= t <= 1.0, x) && any(t -> t == 0.0 || t == 1.0, x)
        p0 = mean(x .== 0.0)
        p1 = mean(x .== 1.0)
        xc = filter(t -> 0.0 < t < 1.0, x)
        length(xc) < 2 && return p1 > p0 ? 1.0 : 0.0
        x = xc
    end

    return rcopy(R"np_kde_mode($x)")
end

# ================================================================
# [minVI & CLUSTERING]
# ================================================================

# OK
function adjusted_rand_index(u1::Vector{Int}, u2::Vector{Int})::Float64
    """
    INPUT:
    u1: Assegnazioni 1 (la stima), vettore colonna di lunghezza N.
    u2: Assegnazioni 2 (il vero), vettore colonna di lunghezza N.

    OUTPUT:
    Adjusted Rand Index tra i due vettori.
    """
    @assert length(u1) == length(u2)

    @rput u1 u2
    R"""
    library(mcclust)
    library(mcclust.ext)
    # arandi: Adjusted Rand Index tra due partizioni
    # INPUT:  due vettori di assegnazioni
    # OUTPUT: scalare in [-1, 1], dove 1 = identiche, 0 = casuale
    ari <- mcclust::arandi(u1, u2)
    """
    @rget ari
    return Float64(ari)
end

# OK
function minVI_clustering(Chain_u::Matrix{Int64}, filename::String = ""; percorso::Union{String, Nothing}=nothing, u_true::Union{Vector{Int64}, Nothing} = nothing, max_k::Int64 = length(unique(vec(Chain_u))), method::String = "all", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    Chain_u   : Matrice T x S di assegnazioni MCMC (osservazioni x campioni).
    percorso  : Cartella dove salvare il PNG (necessaria se save_plot=true).
    filename  : Nome del file PNG (necessario se save_plot=true).
    u_true    : Etichette vere (opzionale, default nothing).
    max_k     : Numero massimo di cluster da considerare.
    method    : Stringa per il metodo di ottimizzazione ("avg", "comp", "draws", "all").

    OUTPUT:
    NamedTuple con:
      u_est    : Vettore T-dimensionale di assegnazioni ottimali (minVI).
      psm      : Posterior Similarity Matrix (T x T).
      ari      : ARI rispetto al ground truth (o nothing se u_true non fornito).
      path_psm : Percorso del file PNG salvato, oppure `nothing` se save_plot=false.
    """

    # La catena del vettore delle u:
    mcmc_samples = Matrix{Int32}(Chain_u')

    # Passaggio delle quantità da Julia a R:
    @rput mcmc_samples
    @rput max_k
    @rput method

    # Chiamata in R:
    R"""
    library(mcclust)
    library(mcclust.ext)

    psm <- comp.psm(mcmc_samples)

    res <- minVI(psm, cls.draw = mcmc_samples, method = method, max.k = max_k)

    if (method == "all") {
        u_est <- res$cl[1, ] 
        VI_opt <- res$value[1]
    } else {
        u_est <- res$cl      
        VI_opt <- res$value   
    }
    """

    psm    = Matrix{Float64}(@rget psm)
    u_est  = vec(Int.(@rget u_est))
    VI_opt = Float64(@rget VI_opt)

    println("minVI - VI ottimale: $(round(VI_opt, digits=4))")
    println("minVI - K stimato:   $(length(unique(u_est)))")

    ari = nothing
    if u_true !== nothing
        ari = adjusted_rand_index(u_est, u_true)
        println("minVI - ARI:         $(round(ari, digits=4))")
    end

    # Salvataggio Plot condizionato
    path_png = nothing
    if percorso !== nothing
        _np_set!(gen_pdf, flag_title)
        ord      = sortperm(u_est)
        psm_ord  = psm[ord, ord]
        sizes    = [count(==(k), u_est) for k in sort(unique(u_est))]   # blocchi nell'ordine di sortperm(u_est)
        path_png = joinpath(percorso, filename)

        R"""
        np_open($path_png, width = 800, height = 800)
        np_mar(right = 6.5)
        z <- $psm_ord
        n <- nrow(z)
        image(1:n, 1:n, z, col = np_seq(100), zlim = c(0, 1), useRaster = TRUE,
              xlab = "Observation (sorted by minVI cluster)", ylab = "Observation (sorted by minVI cluster)",
              main = np_main("Posterior similarity matrix"))
        b <- cumsum($sizes)
        b <- b[-length(b)] + 0.5
        abline(h = b, v = b, col = "white", lwd = 1.2)
        box()
        np_colorbar(c(0, 1), np_seq(100), "Co-clustering probability")
        np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]])
        """
    end

    return (u_est=u_est, psm=psm, ari=ari, path_psm=path_png)
end

# OK
function cluster_mapping_hungarian(u_est::Vector{Int64}, u_true::Vector{Int64})
    """
    INPUT:
    u_est  : Assegnazioni stimate, vettore T-dimensionale.
    u_true : Assegnazioni vere, vettore T-dimensionale.

    OUTPUT:
    NamedTuple con:
      mapping         : Dict{Int,Int} - mappa stato_stimato => stato_vero per gli stati matched.
      unmatched_est   : Vector{Int}   - stati stimati senza corrispondenza (K_est > K_true).
      unmatched_true  : Vector{Int}   - stati veri senza corrispondenza (K_est < K_true).
    
    CASI:
      K_est == K_true : matching biiettivo completo, entrambi unmatched vuoti.
      K_est >  K_true : K_true stati matched, (K_est - K_true) stati stimati unmatched.
      K_est <  K_true : K_est  stati matched, (K_true - K_est) stati veri unmatched.
    """

    true_labels = sort(unique(u_true))
    est_labels  = sort(unique(u_est))

    idx_true = Dict(l => i for (i, l) in enumerate(true_labels))
    idx_est  = Dict(l => j for (j, l) in enumerate(est_labels))

    # Matrice di contingenza: righe = stati stimati, colonne = stati veri
    C = zeros(Int, length(est_labels), length(true_labels))
    for i in eachindex(u_est)
        C[idx_est[u_est[i]], idx_true[u_true[i]]] += 1
    end

    # Algoritmo ungherese su -C (massimizza la concordanza)
    assignment, _ = hungarian(-C)

    # Costruzione del mapping e raccolta degli unmatched
    mapping        = Dict{Int,Int}()
    matched_true   = Set{Int}()

    for (j, k_est) in enumerate(est_labels)
        matched_col = assignment[j]
        if matched_col != 0
            mapping[k_est] = true_labels[matched_col]
            push!(matched_true, true_labels[matched_col])
        end
    end

    # Stati stimati senza corrispondenza (K_est > K_true)
    unmatched_est  = [k for k in est_labels if !haskey(mapping, k)]

    # Stati veri senza corrispondenza (K_est < K_true)
    unmatched_true = [k for k in true_labels if k ∉ matched_true]

    return (mapping=mapping, unmatched_est=unmatched_est, unmatched_true=unmatched_true)
end

# OK
function apply_mapping(v::Vector{Int64}, mapping::Dict{Int,Int}, unmatched_est::Vector{Int64}, K_true::Int64)::Tuple{Vector{Int64}, Dict{Int,Int}}

    "
    Dato:

        Etichetta stimata --> etichetta vera
        3-->1
        4-->2
        5-->3
        6-->4

        Mentre
        1 e 2 cluster stimati non hanno matching.

        Questa funzione prende:
        mapping {3=>1, 4=>2, 5=>3, 6=>4}
        
        e dà:
        extra_mapping sarà {1 => 5, 2 => 6}
        full_mapping sarà {3=>1, 4=>2, 5=>3, 6=>4, 1=>5, 2=>6}
    
    "

    # Assegna alle etichette unmatched nuovi indici da K_true+1 in su
    extra_mapping = Dict(k => K_true + i for (i, k) in enumerate(unmatched_est))
    full_mapping  = merge(mapping, extra_mapping)
    return [full_mapping[x] for x in v], full_mapping
end

# ================================================================
# [LABEL SWITCHING]
# ================================================================

# OK
function apply_label_switching(out, pivot::Vector{Int64})

    t_total = time()

    # Slicing della catena ai campioni richiesti
    u_chain = deepcopy(out.u)

    T, S = size(u_chain)

    # Label: tutti i componenti 1:M (già interi contigui, nessuna rimappatura)
    println("\n===== LABEL SWITCHING =====")
    println("  S = $S  |  T = $T")
    println("  Pivot                  : fornito esternamente")

    # --- 2. Costruzione z_matrix (S x T) in formato R ---
    # Catena trasposta
    u_chain_trasp = Matrix{Int32}(u_chain')

    M = maximum(unique(vec(u_chain_trasp)))

    # --- 3. Chiamata R: label.switching ---
    z_pivot = Int32.(pivot)

    @rput M
    @rput u_chain_trasp
    @rput z_pivot

    println("  Avvio label.switching...")
    t_r = time()

    # label.switching
    # spiegazione 1:
    # INPUT:
    # - method: "ECR"
    # - zpivot: T-dimensional array of pivot allocation vectors. This is demanded by the ecr method.
    # - z: (sample_to_save, T)-integer array of the latent allocation vectors generated from an MCMC algorithm. 
    # - K: the number of mixture components. 
    # 
    # OUTPUT:
    # - permutations: (sample_to_save, K)-array of permutations. 
    # e.g.
    # campione 1:               [ 3,  1,  4,  2 ]   <- "la componente 1 prende i valore della componente 3, la componente 2 prende i valori della componente 1 etc..."
    # campione 2:               [ 1,  3,  2,  4 ]
    # ...
    # campione sample_to_save:  [ 2,  1,  3,  4 ]

    # spiegazione 2:
    # e.g. con corrispondenza vera: 5->1, 7->2, 9->3, 1->4
    #
    # campione 1:               [ 4,  ?,  ?,  ?,  1,  ?,  2,  ?,  3,  ?, ... ]
    #                             ↑                ↑        ↑        ↑
    #                          new=1            new=5    new=7    new=9
    #   <- "il nuovo cluster 1 prende i valori del vecchio cluster 5,
    #       il nuovo cluster 2 prende i valori del vecchio cluster 7,
    #       il nuovo cluster 3 prende i valori del vecchio cluster 9,
    #       il nuovo cluster 4 prende i valori del vecchio cluster 1,
    #       le posizioni rimanenti (2,3,4,6,8,10,...) sono componenti inattive:
    #       ricevono una permutazione arbitraria, incoerente tra campioni diversi
    #       → i loro parametri risultano NaN dopo il label switching"
    #
    # Dopo applicazione (blocco 5c):
    #   old label 5 → cerca 5 in perm_s → trovato in posizione 1 → u_ls = 1
    #   old label 7 → cerca 7 in perm_s → trovato in posizione 2 → u_ls = 2
    #   old label 9 → cerca 9 in perm_s → trovato in posizione 3 → u_ls = 3
    #   old label 1 → cerca 1 in perm_s → trovato in posizione 4 → u_ls = 4
    #
    # Risultato finale: u_ls contiene sempre etichette in {1,...,M},
    # con le etichette attive rinominate coerentemente al pivot {1,2,3,4}.
    R"""
    library(label.switching)
    ls_result <-  label.switching(method="ECR", zpivot=z_pivot, z=u_chain_trasp, K=M)
    perm_mat  <-  ls_result$permutations[["ECR"]]                                      
    """

    # Estrazione della matrice delle permutazioni e del vettore u rappresentativo:
    perm_mat = Matrix{Int}(@rget perm_mat)

    println("  Completato in $(round(time()-t_r, digits=1))s")
    println("  Permutazioni ricevute  : dimensione $(size(perm_mat))")

    # --- 4. Pre-allocazione degli array corretti ---
    μ_ls            = deepcopy(out.μ)
    η_ls            = deepcopy(out.η)
    Σ_ls            = deepcopy(out.Σ)
    ρ_ls            = deepcopy(out.ρ)
    τ_ls            = deepcopy(out.τ)
    φ0_ls           = deepcopy(out.φ0)
    y_ls            = deepcopy(out.y)
    u_ls            = deepcopy(out.u)
    u_0_ls          = deepcopy(out.u_0)
    x_ls            = deepcopy(out.x)
    z_ls            = deepcopy(out.z)
    β_ls            = deepcopy(out.β)
    α_ls            = deepcopy(out.α)
    idx_K_out_ls    = deepcopy(out.idx_K_out)
    N_k_out_ls      = deepcopy(out.N_k_out)
    K_out_ls        = deepcopy(out.K_out)
    C_out_ls        = deepcopy(out.C_out)
    τ_quadro_out_ls = deepcopy(out.τ_quadro_out)

    # --- 5. Applicazione della permutazione per ogni campione s ---
    t_jl = time()
    for s in 1:S

        perm_s = perm_mat[s, :]     # es. perm_s=perm_mat[s, :] = [3, 1, 4, 2]   # nuovo k è l'indice -> il vecchio k è il valore (ovvero: nuovo cluster 1 <- vecchio cluster 3)

        # -- 5a. μ, η, Σ, ρ, τ, β, ω --
        for new_k in 1:M
            old_k                   = perm_s[new_k]
            μ_ls[:, new_k, s]       = out.μ[:, old_k, s]
            η_ls[:, new_k, s]       = out.η[:, old_k, s]
            Σ_ls[:, :, new_k, s]    = out.Σ[:, :, old_k, s]
            ρ_ls[new_k, s]          = out.ρ[old_k, s]
            τ_ls[new_k, s]          = out.τ[old_k, s]
            β_ls[:, new_k, s]       = out.β[:, old_k, s]
            idx_K_out_ls[new_k, s]  = out.idx_K_out[old_k, s]
            N_k_out_ls[new_k, s]    = out.N_k_out[old_k, s]
        end

        # -- 5b. α: entrambe le dimensioni cluster (from e to) --
        for new_from in 1:M
            old_from = perm_s[new_from]
            for new_to in 1:M
                old_to = perm_s[new_to]
                α_ls[:, new_from, new_to, s] = out.α[:, old_from, old_to, s]
            end
        end

        # Il nuovo k è l'indice -> il vecchio k è il valore

        # -- 5c. u --
        for i in 1:T
            old_label = out.u[i, s]
            for (idx_s, label) in enumerate(perm_s)
                if label == old_label
                    u_ls[i, s] = idx_s
                end
            end
        end

        # -- 5d. u_0 --
        old_label_0 = out.u_0[s]
        for (idx_s, label) in enumerate(perm_s)
            if label == old_label_0
                u_0_ls[s] = idx_s
            end
        end

    end

    println("  Permutazioni applicate in $(round(time()-t_jl, digits=1))s")
    println("  Tempo totale: $(round(time()-t_total, digits=1))s")
    println("==========================================\n")

    return (
        μ            =  μ_ls,
        η            =  η_ls,
        Σ            =  Σ_ls,
        ρ            =  ρ_ls,
        τ            =  τ_ls,
        φ0           =  φ0_ls,
        y            =  y_ls,
        u            =  u_ls,
        u_0          =  u_0_ls,
        x            =  x_ls,
        z            =  z_ls,
        β            =  β_ls,
        α            =  α_ls,
        idx_K_out    =  idx_K_out_ls,
        N_k_out      =  N_k_out_ls,
        K_out        =  K_out_ls,
        C_out        =  C_out_ls,
        τ_quadro_out =  τ_quadro_out_ls,

    )

end

# ================================================================
# [HELLINGER]
# ================================================================

# OK
function hellinger_sq_sample(u_true::Vector{Int64}, u_m::Vector{Int64}, μ_true::Vector{Vector{Float64}}, η_true::Vector{Vector{Float64}}, Σ_true::Vector{Matrix{Float64}}, ρ_true::Vector{Float64}, τ_true::Vector{Float64}, μ_m::Matrix{Float64}, η_m::Matrix{Float64}, Σ_m::Array{Float64,3}, ρ_m::Vector{Float64}, τ_m::Vector{Float64}, y_m::Matrix{Float64}, φ0_m::Float64)::Float64
    """
    Calcola la Hellinger distance al quadrato media tra la distribuzione one-step-ahead vera
    e quella stimata, per un singolo campione MCMC.

    INPUT:
    u_true   : T-vettore degli stati latenti veri.
    u_m      : T-vettore degli stati latenti stimati al campione m.
    μ_true   : M-vettore di vettori p-dim - centri di attrazione veri.
    η_true   : M-vettore di vettori p-dim - drift persistenti veri.
    Σ_true   : M-vettore di matrici pxp  - covarianze vere.
    ρ_true   : M-vettore - pesi BRW/CRW veri.
    τ_true   : M-vettore - forze di attrazione vere.
    μ_m      : p x M matrice - centri di attrazione stimati al campione m.
    η_m      : p x M matrice - drift persistenti stimati al campione m.
    Σ_m      : p x p x M array - covarianze stimate al campione m.
    ρ_m      : M-vettore - pesi BRW/CRW stimati al campione m.
    τ_m      : M-vettore - forze di attrazione stimate al campione m.
    y_m      : p x T matrice - traiettoria osservata/imputata al campione m.
    φ0_m     : scalare - angolo pre-campionario φ_prev[2] al campione m.

    OUTPUT:
    H̄ᵐ ∈ [0,1] - media su t = 1,…,T-1 della H² tra le gaussiane vera e stimata di s_{t+1} | s_t, s_{t-1}.

    NOTE: come in logpdf_stap!, s_{t+1} è governato da u_t e usa l'angolo del passo che arriva in s_t,
          cioè φ_prev[t+1] = bearing(s_t, s_{t-1}) (φ0 per t = 1).
    """
    T     = length(u_true)
    H_sum = 0.0
    n_ok  = 0

    for t in 1:T-1

        # Punto di condizionamento: s_t
        St = y_m[:, t]

        # Angolo del passo che arriva in s_t: φ0 per t = 1, bearing(s_t, s_{t-1}) per t >= 2
        φ_t = t == 1 ? φ0_m : atan(y_m[2, t] - y_m[2, t-1], y_m[1, t] - y_m[1, t-1])

        cφ_raw = cos(φ_t)
        sφ_raw = sin(φ_t)

        # --- Gaussiana vera (regime u_t) ---
        h_true = u_true[t]
        ρ_h    = ρ_true[h_true]
        τ_h    = τ_true[h_true]
        μ_h    = μ_true[h_true]
        η_h    = η_true[h_true]
        Σ_h    = Σ_true[h_true]

        cφ_true = cos(ρ_h * φ_t)
        sφ_true = sin(ρ_h * φ_t)

        M_true = St .+ (1 - ρ_h) * τ_h .* (μ_h .- St) .+ ρ_h .* [cφ_raw * η_h[1] - sφ_raw * η_h[2], sφ_raw * η_h[1] + cφ_raw * η_h[2]]
        V_true = [cφ_true  -sφ_true; sφ_true   cφ_true] * Σ_h * [cφ_true  sφ_true; -sφ_true  cφ_true]

        # --- Gaussiana stimata (regime u_t al campione m) ---
        h_m   = u_m[t]
        ρ_hm  = ρ_m[h_m]
        τ_hm  = τ_m[h_m]
        μ_hm  = μ_m[:, h_m]
        η_hm  = η_m[:, h_m]
        Σ_hm  = Σ_m[:, :, h_m]

        cφ_est = cos(ρ_hm * φ_t)
        sφ_est = sin(ρ_hm * φ_t)

        M_est = St .+ (1 - ρ_hm) * τ_hm .* (μ_hm .- St) .+ ρ_hm .* [cφ_raw * η_hm[1] - sφ_raw * η_hm[2], sφ_raw * η_hm[1] + cφ_raw * η_hm[2]]
        V_est = [cφ_est  -sφ_est; sφ_est   cφ_est] * Σ_hm * [cφ_est  sφ_est; -sφ_est  cφ_est]

        # --- Hellinger al quadrato: 1 - BC, BC = |V1|^(1/4) |V2|^(1/4) / |Vbar|^(1/2) exp(-δ' Vbar^{-1} δ / 8) ---
        Σ_mean   = (V_true .+ V_est) ./ 2
        δ        = M_true .- M_est
        det_mean = Σ_mean[1,1]*Σ_mean[2,2] - Σ_mean[1,2]^2
        if det_mean < 1e-300
            continue
        end

        # |V| = |Σ| (la rotazione non cambia il determinante)
        logdet_true = log(max(Σ_h[1,1]*Σ_h[2,2]   - Σ_h[1,2]^2,  1e-300))
        logdet_est  = log(max(Σ_hm[1,1]*Σ_hm[2,2] - Σ_hm[1,2]^2, 1e-300))
        logdet_mean = log(det_mean)

        # Forma quadratica via inversa esplicita p = 2
        quad = (Σ_mean[2,2]*δ[1]^2 - 2*Σ_mean[1,2]*δ[1]*δ[2] + Σ_mean[1,1]*δ[2]^2) / det_mean

        log_AB = 0.25*logdet_true + 0.25*logdet_est - 0.5*logdet_mean - 0.125*quad

        H_sum += clamp(1.0 - exp(log_AB), 0.0, 1.0)
        n_ok  += 1
    end

    return n_ok > 0 ? H_sum / n_ok : NaN
end

# OK
function chain_hellinger(out_ls::NamedTuple, Distr_true::Any, Cluster_true::Any, percorso::String, filename::String; title_str::String = "One-step-ahead Hellinger distance along the chain", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    Calcola la Hellinger distance al quadrato media per ogni campione MCMC e produce il trace plot.

    INPUT:
    out_ls       : NamedTuple output MCMC post label-switching.
    Distr_true   : Struttura con parametri veri (μ, η, Σ, ρ, τ).
    Cluster_true : Struttura con stati latenti veri (u).
    percorso     : Cartella di salvataggio.
    filename     : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str    : Titolo (solo se flag_title).

    OUTPUT:
    NamedTuple con:
      H_mean   : Float64 - media posteriore di H̄.
      H_q025   : Float64 - quantile 2.5% di H̄.
      H_q975   : Float64 - quantile 97.5% di H̄.
      H_by_K   : Dict{Int,Float64} - media di H̄ condizionata a K.
      path_png : String - percorso del PNG salvato.

    NOTE: la legenda riporta le medie condizionate a K solo se la catena visita più di un valore di K.
    """
    _np_set!(gen_pdf, flag_title)

    T, S    = size(out_ls.u)
    H_chain = Vector{Float64}(undef, S)

    for m in 1:S
        H_chain[m] = hellinger_sq_sample(
            Cluster_true.u,
            out_ls.u[:, m],
            Distr_true.μ,
            Distr_true.η,
            Distr_true.Σ,
            Distr_true.ρ,
            Distr_true.τ,
            out_ls.μ[:, :, m],
            out_ls.η[:, :, m],
            out_ls.Σ[:, :, :, m],
            out_ls.ρ[:, m],
            out_ls.τ[:, m],
            out_ls.y[:, :, m],
            out_ls.φ0[m]
        )
    end

    H_mean = mean(H_chain)
    H_q025 = quantile(H_chain, 0.025)
    H_q975 = quantile(H_chain, 0.975)

    H_by_K = Dict{Int,Float64}()
    for k in unique(out_ls.K_out)
        idx = findall(out_ls.K_out .== k)
        H_by_K[k] = mean(H_chain[idx])
    end

    K_keys = sort(collect(keys(H_by_K)))
    leg    = ["Posterior mean: " * _fmt(H_mean), "95% CI: [" * _fmt(H_q025) * ", " * _fmt(H_q975) * "]"]
    if length(K_keys) > 1
        append!(leg, ["Mean given K = $(k): " * _fmt(H_by_K[k]) for k in K_keys])
    end
    n_leg_K  = length(leg) - 2
    path_png = joinpath(percorso, filename)

    R"""
    np_open($path_png, width = 1000, height = 600)
    h  <- $H_chain
    q  <- c($H_q025, $H_q975)
    nk <- $n_leg_K
    if (nk > 0) np_mar(right = 13)
    plot(seq_along(h), h, type = "n", ylim = c(0, (if (nk > 0) 1.05 else 1.30) * max(h, na.rm = TRUE)),
         xlab = "Iteration (post burn-in)", ylab = np_lab("bar(H)^2"), main = np_main($title_str))
    usr <- par("usr")
    rect(usr[1], q[1], usr[2], q[2], col = adjustcolor(np_col_ci, alpha.f = 0.30), border = NA)
    lines(seq_along(h), h, col = "grey30", lwd = 0.8)
    abline(h = mean(h, na.rm = TRUE), col = np_col_est, lwd = 2)
    box()
    lg <- list(legend = $leg, col = c(np_col_est, adjustcolor(np_col_ci, alpha.f = 0.6), rep(NA, nk)),
               lty = c(1, NA, rep(NA, nk)), pch = c(NA, 15, rep(NA, nk)), lwd = c(2, NA, rep(NA, nk)),
               pt.cex = 2, cex = 0.9)
    if (nk > 0) {
        do.call(np_legend_out, lg)
    } else {
        do.call(legend, c(list(x = "topright", bg = adjustcolor("white", alpha.f = 0.85), box.col = NA), lg))
    }
    np_close($path_png)
    """

    println("\n===== HELLINGER DISTANCE =====")
    println("  Posterior mean : $(_fmt(H_mean))")
    println("  95% CI         : [$(_fmt(H_q025)), $(_fmt(H_q975))]")
    println("  By K:")
    for k in K_keys
        println("    K=$k : $(_fmt(H_by_K[k]))")
    end

    return (H_mean = H_mean, H_q025 = H_q025, H_q975 = H_q975, H_by_K = H_by_K, path_png = path_png)
end

# ================================================================
# [LOG-LIKELIHOOD]
# ================================================================

# OK
# Tempi t in {2,…,T} con s_t e s_{t-1} osservati e, per t >= 3, anche s_{t-2} (serve all'angolo φ_prev[t])
function _loglik_valid_times(idx_miss::AbstractVector{Bool})::Vector{Int64}
    T = length(idx_miss)
    return [t for t in 2:T if !idx_miss[t] && !idx_miss[t-1] && (t == 2 || !idx_miss[t-2])]
end

# OK
function loglik_terms(u_m::Vector{Int64}, μ_m::Matrix{Float64}, η_m::Matrix{Float64}, Σ_m::Array{Float64,3}, ρ_m::Vector{Float64}, τ_m::Vector{Float64}, y_obs::Vector{Vector{Float64}}, t_valid::Vector{Int64}, φ0_m::Float64)::Vector{Float64}
    """
    Contributi della log-verosimiglianza di emissione, uno per ogni tempo valido.

    INPUT:
    u_m      : T-vettore degli stati latenti al campione m.
    μ_m      : p x M matrice - centri di attrazione al campione m.
    η_m      : p x M matrice - drift persistenti al campione m.
    Σ_m      : p x p x M array - covarianze al campione m.
    ρ_m      : M-vettore - pesi BRW/CRW al campione m.
    τ_m      : M-vettore - forze di attrazione al campione m.
    y_obs    : T-vettore di vettori p-dim - osservazioni.
    t_valid  : Tempi da valutare (cfr. _loglik_valid_times).
    φ0_m     : Angolo pre-campionario φ_prev[2] al campione m.

    OUTPUT:
    Vettore di lunghezza length(t_valid) con log p(s_t | s_{t-1}, s_{t-2}, u_{t-1}) per ogni t in t_valid.
    """
    l = Vector{Float64}(undef, length(t_valid))

    for (i, t) in enumerate(t_valid)

        St_prev = y_obs[t-1]
        St      = y_obs[t]

        # Angolo φ_prev[t]: φ0 per t = 2, bearing(s_{t-1}, s_{t-2}) per t >= 3
        φ_t = t == 2 ? φ0_m : atan(y_obs[t-1][2] - y_obs[t-2][2], y_obs[t-1][1] - y_obs[t-2][1])

        # Stato che governa s_t
        h_m  = u_m[t-1]
        ρ_hm = ρ_m[h_m]
        τ_hm = τ_m[h_m]
        μ_hm = μ_m[:, h_m]
        η_hm = η_m[:, h_m]
        Σ_hm = Σ_m[:, :, h_m]

        cφ_raw = cos(φ_t)
        sφ_raw = sin(φ_t)

        # Media M_{t-1,h} e residuo
        M_est = St_prev .+ (1 - ρ_hm) * τ_hm .* (μ_hm .- St_prev) .+ ρ_hm .* [cφ_raw * η_hm[1] - sφ_raw * η_hm[2], sφ_raw * η_hm[1] + cφ_raw * η_hm[2]]
        δ     = St .- M_est

        # |V| = |Σ|
        det_Σ = Σ_hm[1,1]*Σ_hm[2,2] - Σ_hm[1,2]^2
        if det_Σ <= 0
            l[i] = -Inf
            continue
        end

        # δ' V^{-1} δ con V = R(ρφ) Σ R(ρφ)': si ruota il residuo, δ_rot = R(ρφ)' δ
        cφ_est = cos(ρ_hm * φ_t)
        sφ_est = sin(ρ_hm * φ_t)
        δ_rot  = [cφ_est * δ[1] + sφ_est * δ[2], -sφ_est * δ[1] + cφ_est * δ[2]]
        quad   = (Σ_hm[2,2]*δ_rot[1]^2 - 2*Σ_hm[1,2]*δ_rot[1]*δ_rot[2] + Σ_hm[1,1]*δ_rot[2]^2) / det_Σ

        l[i] = -log(2π) - 0.5*log(det_Σ) - 0.5*quad
    end

    return l
end

# OK
function loglik_sample(u_m::Vector{Int64}, μ_m::Matrix{Float64}, η_m::Matrix{Float64}, Σ_m::Array{Float64,3}, ρ_m::Vector{Float64}, τ_m::Vector{Float64}, y_obs::Vector{Vector{Float64}}, idx_miss::Vector{Bool}, φ0_m::Float64)::Float64
    """
    Log-verosimiglianza di un singolo campione MCMC sui tempi osservati (somma di loglik_terms).

    INPUT:
    u_m, μ_m, η_m, Σ_m, ρ_m, τ_m : Stati e parametri al campione m.
    y_obs    : T-vettore di vettori p-dim - osservazioni (con mancanti).
    idx_miss : T-vettore Bool - true se s_t è mancante.
    φ0_m     : Angolo pre-campionario φ_prev[2] al campione m.

    OUTPUT:
    L_m - log-verosimiglianza totale sui tempi validi.
    """
    return sum(loglik_terms(u_m, μ_m, η_m, Σ_m, ρ_m, τ_m, y_obs, _loglik_valid_times(idx_miss), φ0_m))
end

# OK
function chain_loglik(out_ls::NamedTuple, Distr_true::Any, Cluster_true::Any, percorso::String, filename::String; title_str::String = "One-step-ahead log-likelihood along the chain", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    Calcola la log-verosimiglianza per ogni campione MCMC, la lppd in-sample e il confronto con la verità.

    INPUT:
    out_ls       : NamedTuple output MCMC post label-switching.
    Distr_true   : Struttura con parametri veri (μ, η, Σ, ρ, τ, y, idx_miss, φ_prev).
    Cluster_true : Struttura con stati latenti veri (u).
    percorso     : Cartella di salvataggio.
    filename     : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str    : Titolo (solo se flag_title).

    OUTPUT:
    NamedTuple con:
      L_chain       : Vector{Float64} S-dim - log-lik per campione.
      L_chain_per_t : Vector{Float64} S-dim - log-lik per campione divisa per n_obs.
      ELPD          : Float64 - lppd in-sample, sum_t log( (1/S) sum_m p(s_t | θ_m) ).
      ELPD_per_t    : Float64 - lppd / n_obs.
      L_true        : Float64 - log-lik ai parametri veri.
      L_true_per_t  : Float64 - L_true / n_obs.
      gap_per_t     : Float64 - (lppd - L_true) / n_obs.
      L_by_K        : Dict{Int,Float64} - media di L/n_obs condizionata a K.
      path_png      : String - percorso del PNG salvato.

    NOTE: "ELPD" è la lppd in-sample, non un ELPD leave-one-out (nomi dei campi invariati per compatibilità).
          È ottimista: un gap leggermente positivo è atteso anche con un modello ben specificato.
    """
    _np_set!(gen_pdf, flag_title)

    T, S     = size(out_ls.u)
    y_obs    = Distr_true.y
    idx_miss = Distr_true.idx_miss
    t_valid  = _loglik_valid_times(idx_miss)
    n_obs    = length(t_valid)

    # --- Log-verosimiglianza per campione e lppd con log-sum-exp progressivo (memoria O(n_obs)) ---
    L_chain = Vector{Float64}(undef, S)
    lse_max = fill(-Inf, n_obs)        # massimo corrente su m di log p(s_t | θ_m)
    lse_sum = zeros(Float64, n_obs)    # somma corrente di exp(log p(s_t | θ_m) - lse_max)

    for m in 1:S
        l = loglik_terms(out_ls.u[:, m], out_ls.μ[:, :, m], out_ls.η[:, :, m], out_ls.Σ[:, :, :, m], out_ls.ρ[:, m], out_ls.τ[:, m], y_obs, t_valid, out_ls.φ0[m])
        L_chain[m] = sum(l)
        for i in 1:n_obs
            li = l[i]
            isfinite(li) || continue
            if li > lse_max[i]
                lse_sum[i] = lse_sum[i] * exp(lse_max[i] - li) + 1.0
                lse_max[i] = li
            else
                lse_sum[i] += exp(li - lse_max[i])
            end
        end
    end
    L_chain_per_t = L_chain ./ n_obs
    ELPD          = sum(lse_max .+ log.(lse_sum ./ S))
    ELPD_per_t    = ELPD / n_obs

    # --- Log-verosimiglianza ai parametri veri ---
    L_true = loglik_sample(
        Cluster_true.u,
        hcat(Distr_true.μ...),
        hcat(Distr_true.η...),
        cat([Distr_true.Σ[k] for k in 1:length(Distr_true.Σ)]..., dims = 3),
        Distr_true.ρ,
        Distr_true.τ,
        y_obs,
        idx_miss,
        Distr_true.φ_prev[2]
    )
    L_true_per_t = L_true / n_obs
    gap_per_t    = ELPD_per_t - L_true_per_t

    # --- Medie condizionate a K ---
    L_by_K = Dict{Int,Float64}()
    for k in unique(out_ls.K_out)
        idx = findall(out_ls.K_out .== k)
        L_by_K[k] = mean(L_chain_per_t[idx])
    end
    K_keys = sort(collect(keys(L_by_K)))

    leg = ["Posterior mean: "     * _fmt(mean(L_chain_per_t)),
           "lppd (in-sample): "   * _fmt(ELPD_per_t),
           "True parameters: "    * _fmt(L_true_per_t),
           "Gap (lppd - true): "  * _fmt(gap_per_t)]
    if length(K_keys) > 1
        append!(leg, ["Mean given K = $(k): " * _fmt(L_by_K[k]) for k in K_keys])
    end
    n_leg_K  = length(leg) - 4
    path_png = joinpath(percorso, filename)

    R"""
    np_open($path_png, width = 1000, height = 600)
    l  <- $L_chain_per_t
    lt <- $L_true_per_t
    lp <- $ELPD_per_t
    nk <- $n_leg_K
    if (nk > 0) np_mar(right = 13)
    yl <- range(c(l, lt, lp), finite = TRUE)
    yl[2] <- yl[2] + (if (nk > 0) 0.05 else 0.30) * max(diff(yl), 1e-8)
    plot(seq_along(l), l, type = "l", col = "grey30", lwd = 0.8, ylim = yl,
         xlab = "Iteration (post burn-in)", ylab = "Log-likelihood per observation", main = np_main($title_str))
    abline(h = mean(l), col = np_col_est, lwd = 2)
    abline(h = lp, col = "#009E73", lwd = 2, lty = 4)
    abline(h = lt, col = np_col_true, lwd = 2, lty = 2)
    lg <- list(legend = $leg, col = c(np_col_est, "#009E73", np_col_true, NA, rep(NA, nk)),
               lty = c(1, 4, 2, NA, rep(NA, nk)), lwd = c(2, 2, 2, NA, rep(NA, nk)), cex = 0.9)
    if (nk > 0) {
        do.call(np_legend_out, lg)
    } else {
        do.call(legend, c(list(x = "topright", bg = adjustcolor("white", alpha.f = 0.85), box.col = NA), lg))
    }
    np_close($path_png)
    """

    println("\n===== LOG-LIKELIHOOD =====")
    println("  L_true / n : $(_fmt(L_true_per_t))")
    println("  lppd   / n : $(_fmt(ELPD_per_t))")
    println("  Gap    / n : $(_fmt(gap_per_t))")
    println("  n_obs      : $(n_obs)")

    return (
        L_chain       = L_chain,
        L_chain_per_t = L_chain_per_t,
        ELPD          = ELPD,
        ELPD_per_t    = ELPD_per_t,
        L_true        = L_true,
        L_true_per_t  = L_true_per_t,
        gap_per_t     = gap_per_t,
        L_by_K        = L_by_K,
        path_png      = path_png
    )
end

# ================================================================
# [POSTERIOR PREDICTIVE CHECKS]
# ================================================================

# OK
function generate_replicated_trajectory(u_m::Vector{Int64}, μ_m::Matrix{Float64}, η_m::Matrix{Float64}, Σ_m::Array{Float64,3}, ρ_m::Vector{Float64}, τ_m::Vector{Float64}, S1_obs::Vector{Float64}, φ0_m::Float64)::Matrix{Float64} 
    
    """
    Genera una traiettoria replicata per un singolo campione MCMC.

    INPUT:
    u_m    : T-vettore degli stati latenti stimati al campione m.
    mu_m   : p x M matrice - centri di attrazione stimati al campione m.
    eta_m  : p x M matrice - drift persistenti stimati al campione m.
    Sigma_m: p x p x M array - covarianze stimate al campione m.
    rho_m  : M-vettore - pesi BRW/CRW stimati al campione m.
    tau_m  : M-vettore - forze di attrazione stimate al campione m.
    S1_obs : p-vettore - punto di partenza fisso (prima osservazione vera).
    phi0_m : scalare - angolo pre-campionario phi_prev[2] al campione m.

    OUTPUT:
    S_rep : p x T matrice - traiettoria replicata.
    """

    T   = length(u_m)
    p   = length(S1_obs)
    S_rep = zeros(Float64, p, T)
    S_rep[:, 1] = S1_obs

    for t in 1:T-1

        h_m   = u_m[t]
        ρ_hm  = ρ_m[h_m]
        τ_hm  = τ_m[h_m]
        μ_hm  = μ_m[:, h_m]
        η_hm  = η_m[:, h_m]
        Σ_hm  = Σ_m[:, :, h_m]

        St = S_rep[:, t]

        # phi_{t-1}: phi0 per t=1, ricalcolato per t>=2
        φ_t = t == 1 ? φ0_m : atan(S_rep[2, t] - S_rep[2, t-1], S_rep[1, t] - S_rep[1, t-1])

        cφ_raw = cos(φ_t)
        sφ_raw = sin(φ_t)
        
        cφ_rot = cos(ρ_hm * φ_t)
        sφ_rot = sin(ρ_hm * φ_t)

        # Media M_{t,h}
        M_t = St .+ (1 - ρ_hm) * τ_hm .* (μ_hm .- St) .+ ρ_hm .* [cφ_raw * η_hm[1] - sφ_raw * η_hm[2], sφ_raw * η_hm[1] + cφ_raw * η_hm[2]]

        # Covarianza V_{t,h} = R(rho*phi) Sigma R^T(rho*phi)
        R_rot = [cφ_rot  -sφ_rot; sφ_rot   cφ_rot]
        V_t   = R_rot * Σ_hm * R_rot'

        # Campionamento
        S_rep[:, t+1] = rand(MvNormal(M_t, Symmetric(V_t)))

    end

    return S_rep
end

# OK
function compute_ppc_statistics(S::Matrix{Float64}, obs::AbstractVector{Bool})
    """
    Calcola le statistiche PPC su una traiettoria, usando solo le posizioni osservate.

    INPUT:
    S   : p x T matrice - traiettoria (osservata o replicata).
    obs : T-vettore Bool - true se la posizione al tempo t è osservata. Si usano solo i passi (t, t+1) con
          entrambi gli estremi osservati e gli angoli di svolta in s_t con s_{t-1}, s_t, s_{t+1} osservati.
          La stessa maschera va applicata a dati osservati e repliche, che così restano confrontabili.

    OUTPUT:
    NamedTuple con:
      sl_mean, sl_sd, sl_q50, sl_q95 : media, sd, mediana e quantile 95% delle step length.
      sl_acf1     : autocorrelazione lag-1 delle step length (coppie di passi consecutivi validi).
      ta_R        : lunghezza risultante media dei turning angle.
      ta_mean_dir : direzione media dei turning angle, in (-pi, pi].
      sl_vals     : step length valide (per Wasserstein).
      nsd_vals    : NSD rispetto alla prima posizione osservata, ai tempi osservati (per Wasserstein).
      ta_vals     : turning angle validi, in (-pi, pi] (per Wasserstein circolare).

    NOTE: l'angolo pre-campionario φ0 non entra: nei dati reali non è osservato.
    """
    T = size(S, 2)

    # --- Step length: solo passi con entrambi gli estremi osservati ---
    step_ok = [obs[t] && obs[t+1] for t in 1:T-1]
    sl_all  = [step_ok[t] ? norm(S[:, t+1] .- S[:, t]) : NaN for t in 1:T-1]
    sl_vals = sl_all[step_ok]
    n_sl    = length(sl_vals)

    sl_mean = n_sl > 0 ? mean(sl_vals)              : NaN
    sl_sd   = n_sl > 1 ? std(sl_vals)               : NaN
    sl_q50  = n_sl > 0 ? quantile(sl_vals, 0.50)    : NaN
    sl_q95  = n_sl > 0 ? quantile(sl_vals, 0.95)    : NaN

    # --- Coppie di passi consecutivi validi (s_{t-1} -> s_t -> s_{t+1}) ---
    pair_ok = [step_ok[t] && step_ok[t+1] for t in 1:T-2]
    sl_acf1 = count(pair_ok) > 2 ? cor(sl_all[1:T-2][pair_ok], sl_all[2:T-1][pair_ok]) : NaN

    # --- Turning angle in s_t: differenza tra la direzione del passo uscente e quella del passo entrante ---
    ta_vals = Float64[]
    for t in 2:T-1
        if pair_ok[t-1]
            b_in  = atan(S[2, t]   - S[2, t-1], S[1, t]   - S[1, t-1])
            b_out = atan(S[2, t+1] - S[2, t],   S[1, t+1] - S[1, t])
            push!(ta_vals, atan(sin(b_out - b_in), cos(b_out - b_in)))
        end
    end
    n_ta        = length(ta_vals)
    cos_mean    = n_ta > 0 ? mean(cos.(ta_vals)) : NaN
    sin_mean    = n_ta > 0 ? mean(sin.(ta_vals)) : NaN
    ta_R        = sqrt(cos_mean^2 + sin_mean^2)
    ta_mean_dir = atan(sin_mean, cos_mean)

    # --- NSD rispetto alla prima posizione osservata ---
    t0       = findfirst(obs)
    nsd_vals = t0 === nothing ? Float64[] : [sum(abs2, S[:, t] .- S[:, t0]) for t in t0:T if obs[t]]

    return (
        sl_mean     = sl_mean,
        sl_sd       = sl_sd,
        sl_q50      = sl_q50,
        sl_q95      = sl_q95,
        sl_acf1     = sl_acf1,
        ta_R        = ta_R,
        ta_mean_dir = ta_mean_dir,
        sl_vals     = sl_vals,
        nsd_vals    = nsd_vals,
        ta_vals     = ta_vals
    )
end

# OK
function wasserstein1(x::Vector{Float64}, y::Vector{Float64})::Float64
    """
    Calcola la Wasserstein distance W1 tra due campioni empirici.

    INPUT:
    x : primo campione.
    y : secondo campione.

    OUTPUT:
    W1 - distanza di Wasserstein di ordine 1.
    """
    n  = length(x)
    m  = length(y)
    (n == 0 || m == 0) && return NaN

    xs = sort(x)
    ys = sort(y)

    # Interpolazione sul supporto comune
    all_points = sort(union(xs, ys))
    F_x = [searchsortedlast(xs, p) / n for p in all_points]
    F_y = [searchsortedlast(ys, p) / m for p in all_points]

    # Integrale della differenza assoluta tra CDF
    W1 = 0.0
    for i in 1:length(all_points)-1
        W1 += abs(F_x[i] - F_y[i]) * (all_points[i+1] - all_points[i])
    end

    return W1
end

# OK
function wasserstein1_circular(a::Vector{Float64}, b::Vector{Float64})::Float64
    """
    Calcola la Wasserstein distance W1 tra due campioni empirici di angoli sul cerchio.
    Formula: W1 = min_{alpha in R} integral_0^{2pi} |F_a(x) - F_b(x) - alpha| dx
    Riferimento: Otani & Matsuda (2025), arXiv:2510.18367.

    INPUT:
    a : primo campione di angoli (qualsiasi scala, viene avvolto in [0, 2pi)).
    b : secondo campione di angoli (anche di lunghezza diversa da a).

    OUTPUT:
    W1 - distanza di Wasserstein circolare di ordine 1 (NaN se un campione è vuoto).

    NOTE: D = F_a - F_b è costante a tratti; il calcolo è esatto sugli archi [0, g_1), [g_i, g_{i+1}), [g_N, 2pi)
          (D = 0 sul primo e sull'ultimo), con alpha* = mediana di D pesata con le lunghezze degli archi.
    """
    (isempty(a) || isempty(b)) && return NaN

    a_sort = sort(mod.(a, 2π))
    b_sort = sort(mod.(b, 2π))
    grid   = sort(vcat(a_sort, b_sort))
    N      = length(grid)

    D = [searchsortedlast(a_sort, x) / length(a_sort) - searchsortedlast(b_sort, x) / length(b_sort) for x in grid]

    # Valore di D e lunghezza di ciascun arco
    vals = vcat(0.0, D[1:N-1], 0.0)
    lens = vcat(grid[1], diff(grid), 2π - grid[N])

    # alpha* = mediana pesata di D
    ord   = sortperm(vals)
    cw    = cumsum(lens[ord])
    α_opt = vals[ord][findfirst(cw .>= 0.5 * cw[end])]

    return sum(lens .* abs.(vals .- α_opt))
end

# OK
function chain_ppc(out_ls::NamedTuple, Distr_true::Any, percorso::String, filename_prefix::String; title_str::String = "Posterior predictive check", env_log_x::Bool = true, gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    Calcola i PPC su step length (SL), turning angle (TA) e NSD e produce i grafici.

    INPUT:
    out_ls          : NamedTuple output MCMC post label-switching.
    Distr_true      : Struttura con le osservazioni (y, idx_miss).
    percorso        : Cartella di salvataggio.
    filename_prefix : Prefisso dei nomi dei file.
    title_str       : Titolo base (solo se flag_title).
    env_log_x       : true → asse x logaritmico nell'envelope della CDF della SL (se tutte le SL osservate sono > 0).
    gen_pdf, flag_title : Valgono per tutti i grafici prodotti, comprese le tracce.

    OUTPUT:
    NamedTuple con:
      stats_obs : Statistiche sui dati osservati.
      p_B       : Dict{String, Float64} - p-value predittivi P(T_rep >= T_obs).
      z_scores  : Dict{String, Float64} - (T_obs - media(T_rep)) / sd(T_rep).
      W1_sl     : Media sui campioni di W1(SL replicate, SL osservate).
      W1_nsd    : Idem per l'NSD.
      W1_ta     : Idem, W1 circolare, per il TA.
      paths_png : Percorsi dei PNG prodotti.

    NOTE:
    - ogni replica ha lunghezza T e parte da s_1 del campione m (uguale al dato se s_1 è osservato);
    - osservati e repliche usano la STESSA maschera delle posizioni osservate (cfr. compute_ppc_statistics);
    - ta_mean_dir è circolare: p_B e z sono calcolati sugli scarti avvolti in (-pi, pi] rispetto alla
      media circolare delle repliche.
    """
    _np_set!(gen_pdf, flag_title)

    T, S     = size(out_ls.u)
    p        = size(out_ls.y, 1)
    obs_mask = .!Distr_true.idx_miss
    println("PPC: observed positions used $(count(obs_mask)) / $T")

    # --- Statistiche osservate (colonne mancanti a zero, escluse dalla maschera) ---
    S_obs_mat = zeros(Float64, p, T)
    for t in 1:T
        if obs_mask[t]
            S_obs_mat[:, t] = Distr_true.y[t]
        end
    end
    stats_obs = compute_ppc_statistics(S_obs_mat, obs_mask)

    # --- Statistiche replicate ---
    stat_keys   = ["sl_mean", "sl_sd", "sl_q50", "sl_q95", "sl_acf1", "ta_R", "ta_mean_dir"]
    rep         = Dict(k => zeros(Float64, S) for k in stat_keys)
    W1_sl_rep   = zeros(Float64, S)
    W1_nsd_rep  = zeros(Float64, S)
    W1_ta_rep   = zeros(Float64, S)
    sl_vals_all = Vector{Vector{Float64}}(undef, S)

    for m in 1:S
        S_rep = generate_replicated_trajectory(
            out_ls.u[:, m],
            out_ls.μ[:, :, m],
            out_ls.η[:, :, m],
            out_ls.Σ[:, :, :, m],
            out_ls.ρ[:, m],
            out_ls.τ[:, m],
            out_ls.y[:, 1, m],
            out_ls.φ0[m]
        )
        st = compute_ppc_statistics(S_rep, obs_mask)
        for k in stat_keys
            rep[k][m] = getfield(st, Symbol(k))
        end
        sl_vals_all[m] = st.sl_vals
        W1_sl_rep[m]   = wasserstein1(st.sl_vals,  stats_obs.sl_vals)
        W1_nsd_rep[m]  = wasserstein1(st.nsd_vals, stats_obs.nsd_vals)
        W1_ta_rep[m]   = wasserstein1_circular(st.ta_vals, stats_obs.ta_vals)
    end

    # --- p-value predittivi e z-score ---
    obs_val  = Dict(k => Float64(getfield(stats_obs, Symbol(k))) for k in stat_keys)
    p_B      = Dict{String, Float64}()
    z_scores = Dict{String, Float64}()
    for k in stat_keys
        r = filter(isfinite, rep[k])
        o = obs_val[k]
        if k == "ta_mean_dir" && !isempty(r)
            c = atan(mean(sin.(r)), mean(cos.(r)))     # media circolare delle repliche
            r = [atan(sin(x - c), cos(x - c)) for x in r]
            o = atan(sin(o - c), cos(o - c))
        end
        sd_r        = length(r) > 1 ? std(r) : NaN
        p_B[k]      = (isempty(r) || !isfinite(o)) ? NaN : mean(r .>= o)
        z_scores[k] = (isfinite(o) && isfinite(sd_r) && sd_r > 0) ? (o - mean(r)) / sd_r : NaN
    end

    mean_finite(x) = (xf = filter(isfinite, x); isempty(xf) ? NaN : mean(xf))
    W1_sl  = mean_finite(W1_sl_rep)
    W1_nsd = mean_finite(W1_nsd_rep)
    W1_ta  = mean_finite(W1_ta_rep)

    # --- Riepilogo ---
    println("\n===== POSTERIOR PREDICTIVE CHECKS =====")
    println("Statistic    | Observed | Rep. mean | Rep. SD |    z    |   pB")
    println("-"^70)
    for k in stat_keys
        r = filter(isfinite, rep[k])
        println("  $(rpad(k, 11)) | $(_fmt(obs_val[k])) | $(_fmt(isempty(r) ? NaN : mean(r))) | $(_fmt(length(r) > 1 ? std(r) : NaN)) | $(_fmt(z_scores[k])) | $(_fmt(p_B[k]))")
    end
    println("-"^70)
    println("  W1_sl  : $(_fmt(W1_sl))")
    println("  W1_nsd : $(_fmt(W1_nsd))")
    println("  W1_ta  : $(_fmt(W1_ta))")

    # --- Istogrammi delle statistiche replicate ---
    paths_png = String[]
    stat_lab  = Dict(
        "sl_mean"     => "Mean step length",
        "sl_sd"       => "Standard deviation of step length",
        "sl_q50"      => "Median step length",
        "sl_q95"      => "95th percentile of step length",
        "sl_acf1"     => "Lag-1 autocorrelation of step length",
        "ta_R"        => "Mean resultant length of turning angle",
        "ta_mean_dir" => "Mean direction of turning angle (rad)"
    )

    for k in stat_keys
        path_png = joinpath(percorso, "$(filename_prefix)_$(k).png")
        r_k      = filter(isfinite, rep[k])
        o_k      = obs_val[k]
        circ     = k == "ta_mean_dir"
        lab_k    = stat_lab[k]
        ttl      = "$(title_str): $(lab_k)"
        leg      = ["Observed: " * _fmt(o_k), "P(T_rep >= T_obs) = " * _fmt(p_B[k]), "z = " * _fmt(z_scores[k])]

        R"""
        np_open($path_png)
        r    <- $r_k
        o    <- $o_k
        circ <- $circ
        if (length(r) == 0) {
            plot.new()
            title(main = np_main($ttl))
            text(0.5, 0.5, "No finite replicated values", cex = 1.0)
        } else {
            if (circ) {
                br <- seq(-pi, pi, length.out = 37)
                xl <- c(-pi, pi)
            } else {
                br <- 30
                xl <- range(c(r, o), finite = TRUE)
                xl <- xl + c(-0.05, 0.05) * max(diff(xl), 1e-8)
            }
            hh <- hist(r, breaks = br, plot = FALSE)
            plot(hh, col = adjustcolor(np_col_est, alpha.f = 0.45), border = "white", axes = FALSE,
                 xlim = xl, ylim = c(0, 1.3 * max(hh[["counts"]])),
                 xlab = $lab_k, ylab = "Frequency", main = np_main($ttl))
            axis(2)
            if (circ) {
                axis(1, at = c(-pi, -pi / 2, 0, pi / 2, pi), labels = expression(-pi, -pi / 2, 0, pi / 2, pi))
            } else {
                axis(1)
            }
            if (is.finite(o)) abline(v = o, col = np_col_true, lwd = 2.5, lty = 2)
            legend("topright", legend = $leg, col = c(np_col_true, NA, NA), lty = c(2, NA, NA), lwd = c(2.5, NA, NA),
                   bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
        }
        np_close($path_png)
        """

        push!(paths_png, path_png)
    end

    # --- Envelope della CDF della step length ---
    path_env_sl   = joinpath(percorso, "$(filename_prefix)_envelope_sl.png")
    sl_obs_sorted = sort(stats_obs.sl_vals)
    n_sl_obs      = length(sl_obs_sorted)

    if n_sl_obs >= 2
        lo_sl, hi_sl = sl_obs_sorted[1], sl_obs_sorted[end]
        log_x   = env_log_x && lo_sl > 0
        sl_grid = log_x ? exp.(collect(range(log(0.95 * lo_sl), log(1.05 * hi_sl), length = 200))) :
                          collect(range(0.95 * lo_sl, 1.05 * hi_sl, length = 200))

        cdf_rep_mat = zeros(Float64, S, length(sl_grid))
        for m in 1:S
            sl_s = sort(sl_vals_all[m])
            n_s  = length(sl_s)
            for (gi, gp) in enumerate(sl_grid)
                cdf_rep_mat[m, gi] = searchsortedlast(sl_s, gp) / n_s
            end
        end
        cdf_lower = [quantile(cdf_rep_mat[:, gi], 0.025) for gi in eachindex(sl_grid)]
        cdf_upper = [quantile(cdf_rep_mat[:, gi], 0.975) for gi in eachindex(sl_grid)]
        cdf_mean  = [mean(cdf_rep_mat[:, gi])             for gi in eachindex(sl_grid)]
        cdf_obs   = [searchsortedlast(sl_obs_sorted, gp) / n_sl_obs for gp in sl_grid]
        env_title = "$(title_str): step-length ECDF"

        R"""
        np_open($path_env_sl)
        g <- $sl_grid
        plot(g, $cdf_obs, type = "n", ylim = c(0, 1), log = if ($log_x) "x" else "",
             xlab = "Step length", ylab = "Cumulative probability", main = np_main($env_title))
        polygon(c(g, rev(g)), c($cdf_upper, rev($cdf_lower)), col = adjustcolor(np_col_ci, alpha.f = 0.35), border = NA)
        lines(g, $cdf_mean, col = np_col_est, lwd = 2, lty = 2)
        lines(g, $cdf_obs, type = "s", col = np_col_true, lwd = 2)
        legend("bottomright", legend = c("Observed", "Replicated: mean", "Replicated: pointwise 95% band"),
               col = c(np_col_true, np_col_est, adjustcolor(np_col_ci, alpha.f = 0.6)),
               lty = c(1, 2, NA), pch = c(NA, NA, 15), lwd = c(2, 2, NA), pt.cex = 2,
               bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
        np_close($path_env_sl)
        """

        push!(paths_png, path_env_sl)
    end

    # --- Tracce delle distanze W1 per campione ---
    push!(paths_png, trace_plot(W1_sl_rep, nothing, percorso, "$(filename_prefix)_trace_W1_sl.png";
        title_str = "W1 distance, step length", xlab = "Posterior sample", ylab = "W1 distance", level = nothing,
        gen_pdf = gen_pdf, flag_title = flag_title))
    push!(paths_png, trace_plot(W1_ta_rep, nothing, percorso, "$(filename_prefix)_trace_W1_ta.png";
        title_str = "Circular W1 distance, turning angle", xlab = "Posterior sample", ylab = "W1 distance", level = nothing,
        gen_pdf = gen_pdf, flag_title = flag_title))

    # --- Tracce delle statistiche replicate (linea = valore osservato) ---
    for k in stat_keys
        o_ref = isfinite(obs_val[k]) ? obs_val[k] : nothing
        push!(paths_png, trace_plot(rep[k], o_ref, percorso, "$(filename_prefix)_trace_ppc_$(k).png";
            title_str = stat_lab[k], xlab = "Posterior sample", ylab = stat_lab[k], level = nothing,
            ref_lab = "Observed", gen_pdf = gen_pdf, flag_title = flag_title))
    end

    return (
        stats_obs = stats_obs,
        p_B       = p_B,
        z_scores  = z_scores,
        W1_sl     = W1_sl,
        W1_nsd    = W1_nsd,
        W1_ta     = W1_ta,
        paths_png = paths_png
    )
end

# ================================================================
# [EMISSION]
# ================================================================

# OK
function scatter_y_2d(y::Vector{Vector{Float64}}, percorso::String, filename::String; u::Union{Nothing, Vector{Int64}} = nothing, title_str::String = "Observed positions", cex::Float64 = 0.6, lab1::String = "italic(s)[1]", lab2::String = "italic(s)[2]", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    y          : Posizioni (T-vettori 2-dim; eventuali NaN ignorati).
    percorso   : Cartella di salvataggio.
    filename   : Nome del PNG (PDF quadrato con lo stesso nome se gen_pdf).
    u          : Regime di ogni posizione (passare emission_states(u)), opzionale.
    title_str  : Titolo (solo se flag_title).
    cex        : Dimensione dei punti.
    lab1, lab2 : Etichette degli assi (plotmath ammesso).

    OUTPUT:
    path_png : Percorso del PNG.
    """
    _np_set!(gen_pdf, flag_title)
    Y        = reduce(hcat, y)
    y1       = Y[1, :]
    y2       = Y[2, :]
    path_png = joinpath(percorso, filename)
    has_u    = u !== nothing
    u_r      = has_u ? u : zeros(Int64, length(y1))

    R"""
    np_open($path_png, width = 800, height = 800)
    y1 <- $y1
    y2 <- $y2
    if ($has_u) {
        st <- np_states($u_r)
        np_mar(right = 7.5)
        plot(y1, y2, type = "n", asp = 1, xlab = np_lab($lab1), ylab = np_lab($lab2), main = np_main($title_str))
        points(y1, y2, pch = st[["pch"]][st[["idx"]]], cex = $cex,
               col = adjustcolor(st[["col"]][st[["idx"]]], alpha.f = 0.7))
        np_legend_out(legend = paste0("Regime ", st[["states"]]), col = st[["col"]], pch = st[["pch"]], pt.cex = 1.3)
    } else {
        plot(y1, y2, asp = 1, pch = 16, cex = $cex, col = adjustcolor(np_col_est, alpha.f = 0.5),
             xlab = np_lab($lab1), ylab = np_lab($lab2), main = np_main($title_str))
    }
    np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]])
    """

    return path_png
end

# OK
function contour_plot(y::Vector{Vector{Float64}}, percorso::String, filename::String; u::Union{Nothing, Vector{Int64}} = nothing, title_str::String = "Observed positions: density contours", lab1::String = "italic(s)[1]", lab2::String = "italic(s)[2]", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    y          : Posizioni (T-vettori 2-dim; eventuali NaN ignorati).
    percorso   : Cartella di salvataggio.
    filename   : Nome del PNG (PDF quadrato con lo stesso nome se gen_pdf).
    u          : Regime di ogni posizione (passare emission_states(u)), opzionale.
    title_str  : Titolo (solo se flag_title).
    lab1, lab2 : Etichette degli assi (plotmath ammesso).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: contorni KDE 2D (MASS::kde2d); con u, un contorno per regime (colore + tipo di linea).
    """
    _np_set!(gen_pdf, flag_title)
    Y        = reduce(hcat, y)
    y1       = Y[1, :]
    y2       = Y[2, :]
    path_png = joinpath(percorso, filename)
    has_u    = u !== nothing
    u_r      = has_u ? u : zeros(Int64, length(y1))

    R"""
    np_open($path_png, width = 800, height = 800)
    y1 <- $y1
    y2 <- $y2
    ok <- is.finite(y1) & is.finite(y2)
    safe_kde <- function(a, b) tryCatch(MASS::kde2d(a, b, n = 150), error = function(e) NULL)

    if ($has_u) {
        st   <- np_states($u_r)
        n_st <- length(st[["states"]])
        cnt  <- sapply(seq_len(n_st), function(i) sum(ok & st[["idx"]] == i))
        np_mar(right = 9)
        plot(NULL, xlim = range(y1[ok]), ylim = range(y2[ok]), asp = 1,
             xlab = np_lab($lab1), ylab = np_lab($lab2), main = np_main($title_str))
        for (i in seq_len(n_st)) {
            sel <- ok & st[["idx"]] == i
            if (sum(sel) < 5) next
            points(y1[sel], y2[sel], pch = 16, cex = 0.35, col = adjustcolor(st[["col"]][i], alpha.f = 0.25))
        }
        for (i in seq_len(n_st)) {
            sel <- ok & st[["idx"]] == i
            if (sum(sel) < 5) next
            dens <- safe_kde(y1[sel], y2[sel])
            if (!is.null(dens)) contour(dens, add = TRUE, col = st[["col"]][i], lty = st[["lty"]][i], lwd = 1.8,
                                        drawlabels = FALSE, nlevels = 6)
        }
        np_legend_out(legend = paste0("Regime ", st[["states"]], " (n = ", cnt, ")"),
                      col = st[["col"]], lty = st[["lty"]], lwd = 2)
    } else {
        plot(y1[ok], y2[ok], asp = 1, pch = 16, cex = 0.35, col = adjustcolor("grey30", alpha.f = 0.3),
             xlab = np_lab($lab1), ylab = np_lab($lab2), main = np_main($title_str))
        dens <- safe_kde(y1[ok], y2[ok])
        if (!is.null(dens)) contour(dens, add = TRUE, col = np_col_est, lwd = 1.8, drawlabels = FALSE, nlevels = 8)
    }
    np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]])
    """

    return path_png
end

# ================================================================
# [ANIMAL MOVEMENT]
# ================================================================

# OK
function compute_movement_metrics(y::Vector{Vector{Float64}}, φ0::Float64)::@NamedTuple{step::Vector{Float64}, turn::Vector{Float64}, bearing::Vector{Float64}}
    """
    INPUT:
    y   : Traiettoria osservata (o ricostruita), T-vettori di posizione 2-dim.
    φ0  : Angolo pre-campionario (sostituisce la vecchia posizione s0); coincide con Distr.φ0 nel modello.

    OUTPUT:
    step    : T-vettore delle lunghezze di passo (step length) r_t = || s_t - s_{t-1} ||. 
    turn    : (T-1)-vettore dei turning angle θ_t = φ_t - φ_{t-1}, avvolti in (-π, π]. → è la variazione di direzione tra due passi consecutivi:
    bearing : T-vettore dei bearing angle φ_t = atan2(s_t - s_{t-1}). bearing[1] = φ0. → è la direzione assoluta del movimento al tempo t, misurata rispetto all'asse x positivo
    """

    T :: Int64 = length(y)

    step    :: Vector{Float64} = zeros(Float64, T)
    turn    :: Vector{Float64} = zeros(Float64, T - 1)
    bearing :: Vector{Float64} = zeros(Float64, T)

    bearing[1] = φ0
    step[1]    = NaN

    for t in 2:T
        step[t]    = sqrt((y[t][1]-y[t-1][1])^2 + (y[t][2]-y[t-1][2])^2)
        bearing[t] = bearing_angle(y[t], y[t-1])    # differenza in angolo rispetto all'asse x
        dphi       = bearing[t] - bearing[t-1]
        turn[t-1]  = mod(dphi + π, 2π) - π   # avvolgimento in (-π, π]
    end

    return (step = step, turn = turn, bearing = bearing)
end

# OK
function eta_polar(η1::AbstractVector{<:Real}, η2::AbstractVector{<:Real})
    """
    INPUT:
    η1, η2 : Catene delle due componenti di η_k.

    OUTPUT:
    NamedTuple con:
      r      : modulo |η| per campione;
      theta  : angolo arg(η) per campione, "srotolato" attorno alla media circolare (valori in (center - pi, center + pi]):
               così media, quantili, bias e IC lineari hanno senso quando la posteriori è concentrata;
      center : media circolare di arg(η).

    NOTE: η vive nel riferimento dell'animale (nella media compare R(φ)η): arg(η) = 0 vuol dire deriva in avanti lungo
          la direzione di marcia precedente, pi/2 a sinistra, -pi/2 a destra, +/-pi all'indietro.
    """
    r      = hypot.(η1, η2)
    a      = atan.(η2, η1)
    ok     = isfinite.(a)
    center = any(ok) ? atan(mean(sin.(a[ok])), mean(cos.(a[ok]))) : 0.0
    theta  = center .+ atan.(sin.(a .- center), cos.(a .- center))
    return (r = r, theta = theta, center = center)
end

# OK
# Riporta l'angolo x nel ramo (c - pi, c + pi] (per confrontare un valore vero con una catena srotolata attorno a c)
unwrap_near(x::Real, c::Real)::Float64 = c + atan(sin(x - c), cos(x - c))

# OK
function eta_rose_plot(eta_chain::AbstractMatrix{<:Real}, rho_chain::AbstractVector{<:Real}, k::Int, percorso::String, filename::String; eps_rho::Float64 = 0.0, v_true::Union{Nothing, AbstractVector{<:Real}} = nothing, title_str::String = "", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    Rose diagram della direzione arg(η_k) nel riferimento dell'animale, sui soli campioni con ρ_k > eps_rho
    (con ρ_k = 0, BRW, η_k non entra nella verosimiglianza ed è campionato dalla prior).

    INPUT:
    eta_chain : Matrice 2 x S della catena di η_k.
    rho_chain : Catena di ρ_k (lunghezza S).
    k         : Regime (solo per titolo e messaggi).
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF quadrato con lo stesso nome se gen_pdf).
    eps_rho   : Soglia: si escludono i campioni con ρ_k <= eps_rho (0 = solo l'atomo in 0).
    v_true    : η_k vero (opzionale): direzione vera tratteggiata.
    title_str : Titolo (solo se flag_title); "" = titolo di default.

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: 0 = avanti, pi/2 = sinistra, +/-pi = indietro, -pi/2 = destra. Raggio proporzionale a sqrt(frequenza),
          quindi AREA proporzionale alla frequenza; freccia = direzione media, lunga quanto R in [0, 1].
    """
    _np_set!(gen_pdf, flag_title)
    path_png = joinpath(percorso, filename)
    ttl      = isempty(title_str) ? "Direction of the drift eta, regime $(k)" : title_str

    mask = rho_chain .> eps_rho
    n_ok = count(mask)
    pct  = _fmt(round(100 * (1 - n_ok / length(rho_chain)), digits = 1))

    if n_ok < 10
        msg = "Fewer than 10 draws with rho > $(_fmt(eps_rho)): eta not identified"
        R"""
        np_open($path_png, width = 700, height = 700)
        plot.new()
        title(main = np_main($ttl))
        text(0.5, 0.5, $msg, cex = 1.0)
        np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]])
        """
        return path_png
    end

    th       = atan.(eta_chain[2, mask], eta_chain[1, mask])
    has_true = v_true !== nothing
    th_true  = has_true ? atan(v_true[2], v_true[1]) : NaN
    excl_lab = "Draws with rho <= $(_fmt(eps_rho)) (BRW) excluded: $(pct)%"

    R"""
    np_open($path_png, width = 700, height = 700)
    par(mar = c(1.0, 1.0, if (isTRUE(np_cur[["title"]])) 3.2 else 1.0, 1.0))
    th  <- $th
    tht <- $th_true
    ht  <- $has_true
    br  <- seq(-pi, pi, length.out = 37)
    cnt <- hist(th, breaks = br, plot = FALSE)[["counts"]]
    fr  <- cnt / sum(cnt)
    rad <- sqrt(fr / max(fr))
    cm  <- atan2(mean(sin(th)), mean(cos(th)))
    Rl  <- sqrt(mean(sin(th))^2 + mean(cos(th))^2)
    plot(NULL, xlim = c(-1.45, 1.45), ylim = c(-1.55, 1.3), asp = 1, axes = FALSE, xlab = "", ylab = "",
         main = np_main($ttl))
    tt <- seq(0, 2 * pi, length.out = 300)
    for (rr in c(0.25, 0.5, 0.75, 1)) lines(rr * cos(tt), rr * sin(tt), col = "grey88")
    ang <- c(0, pi / 2, pi, -pi / 2)
    segments(0, 0, cos(ang), sin(ang), col = "grey80", lty = 3)
    for (i in seq_along(fr)) {
        if (fr[i] <= 0) next
        a <- seq(br[i], br[i + 1], length.out = 15)
        polygon(c(0, rad[i] * cos(a), 0), c(0, rad[i] * sin(a), 0),
                col = adjustcolor(np_col_est, alpha.f = 0.55), border = "white", lwd = 0.5)
    }
    arrows(0, 0, Rl * cos(cm), Rl * sin(cm), length = 0.12, lwd = 2.5, col = "black")
    if (ht) segments(0, 0, 1.12 * cos(tht), 1.12 * sin(tht), col = np_col_true, lty = 2, lwd = 2.5)
    text(c(1.3, 0, -1.3, 0), c(0, 1.18, 0, -1.18), c("ahead", "left", "back", "right"), cex = 1.0, col = "grey30")
    lg <- c(paste0("Mean direction: ", signif(cm, 3), " rad,  R = ", signif(Rl, 3)), if (ht) paste0("True direction: ", signif(tht, 3), " rad"), $excl_lab)
    legend("bottom", legend = lg, col = c("black", if (ht) np_col_true, NA), lty = c(1, if (ht) 2, NA), lwd = 2.5,
           cex = 0.95, bty = "n", inset = 0.0)
    np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]])
    """

    return path_png
end

# OK
function emission_by_rho_plots(out_ls::NamedTuple, k::Int, percorso::String; eps_rho::Float64 = 0.0, level::Float64 = 0.95, min_n::Int = 50, params::Vector{String} = ["mu1", "mu2", "tau", "abseta", "argeta", "S11", "S12", "S22"], true_vals::AbstractDict = Dict{String, Float64}(), prefix::String = "byrho", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)::Vector{String}
    """
    Posteriori dei parametri di emissione del regime k CONDIZIONATE al modo di movimento: i campioni sono divisi
    secondo ρ_k in BRW (ρ_k <= eps_rho), BCRW (eps_rho < ρ_k < 1 - eps_rho) e CRW (ρ_k >= 1 - eps_rho), e per ogni
    parametro e ogni modo si disegna una densità separata (density_plot: media, moda, IC, valore vero).
    Serve quando ρ_k salta tra gli atomi 0 e 1: ogni parametro è letto nel caso BRW e CRW separatamente invece che
    mescolando due modelli diversi.

    INPUT:
    out_ls    : NamedTuple post label-switching (.μ, .η, .τ, .Σ, .ρ).
    k         : Regime (etichetta di out_ls).
    percorso  : Cartella di salvataggio.
    eps_rho   : Soglia sugli atomi (0 = solo ρ esattamente 0 o 1).
    level     : Livello degli IC.
    min_n     : Campioni minimi perché un modo venga disegnato.
    params    : Parametri, fra "mu1", "mu2", "tau", "abseta", "argeta", "S11", "S12", "S22".
    true_vals : Valori veri opzionali con le stesse chiavi di params (arg(η) in radianti, in qualunque ramo).
    prefix    : Radice dei file: <prefix>_<param>_<k>_<BRW|BCRW|CRW>.png.

    OUTPUT:
    paths_png : Percorsi dei PNG, ordinati per parametro e poi per modo (così BRW e CRW dello stesso parametro
                finiscono affiancati nel PDF riassuntivo). Vuoto se meno di due modi hanno almeno min_n campioni:
                in quel caso non c'è nulla da separare e bastano le catene complete.

    NOTE:
    - si saltano i casi non identificati, in cui la posteriori coincide con la prior: η (|η|, arg(η)) in BRW,
      μ e τ in CRW;
    - arg(η) è srotolato attorno alla media circolare del sottoinsieme, come nelle catene polari.
    """
    _np_set!(gen_pdf, flag_title)

    ρc     = out_ls.ρ[k, :]
    S      = length(ρc)
    reg    = [x <= eps_rho ? 1 : (x >= 1 - eps_rho ? 3 : 2) for x in ρc]
    n_reg  = [count(==(i), reg) for i in 1:3]
    modes  = ["BRW", "BCRW", "CRW"]
    e_lo   = eps_rho == 0 ? "rho = 0" : "rho <= $(_fmt(eps_rho))"
    e_hi   = eps_rho == 0 ? "rho = 1" : "rho >= $(_fmt(1 - eps_rho))"
    conds  = [e_lo, "0 < rho < 1", e_hi]
    pcts   = [_fmt(round(100 * n / S, digits = 1)) for n in n_reg]

    println("\n===== EMISSION BY MOVEMENT MODE: regime $(k) =====")
    println("  BRW: $(n_reg[1])  |  BCRW: $(n_reg[2])  |  CRW: $(n_reg[3])  (S = $(S))")

    paths_png = String[]
    if count(>=(min_n), n_reg) < 2
        println("  Meno di due modi con almeno $(min_n) campioni: nessuna separazione necessaria.")
        return paths_png
    end

    η1 = out_ls.η[1, k, :]
    η2 = out_ls.η[2, k, :]
    all_ch  = Dict("mu1" => out_ls.μ[1, k, :], "mu2" => out_ls.μ[2, k, :], "tau" => out_ls.τ[k, :],
                   "abseta" => hypot.(η1, η2), "argeta" => atan.(η2, η1),
                   "S11" => out_ls.Σ[1, 1, k, :], "S12" => out_ls.Σ[1, 2, k, :], "S22" => out_ls.Σ[2, 2, k, :])
    lab_all = Dict("mu1" => "mu[1]", "mu2" => "mu[2]", "tau" => "tau", "abseta" => "|eta|", "argeta" => "arg(eta) [rad]",
                   "S11" => "Sigma[1,1]", "S12" => "Sigma[1,2]", "S22" => "Sigma[2,2]")
    prior_only = Dict(1 => ("abseta", "argeta"), 2 => (), 3 => ("mu1", "mu2", "tau"))

    for p in params
        haskey(all_ch, p) || continue
        for ri in 1:3
            n_reg[ri] < min_n && continue
            p in prior_only[ri] && continue

            x  = Float64.(all_ch[p][reg .== ri])
            vt = haskey(true_vals, p) ? Float64(true_vals[p]) : nothing
            if p == "argeta"
                c  = atan(mean(sin.(x)), mean(cos.(x)))
                x  = unwrap_near.(x, c)
                vt = vt === nothing ? nothing : unwrap_near(vt, c)
            end

            lab = lab_all[p]
            ttl = "$(lab), regime $(k), $(modes[ri]) draws ($(conds[ri])): $(pcts[ri])% of the chain"
            push!(paths_png, density_plot(x, vt, percorso, "$(prefix)_$(p)_$(k)_$(modes[ri]).png"; title_str = ttl, xlab = "$(lab), regime $(k), $(modes[ri]) draws", level = level, gen_pdf = gen_pdf, flag_title = flag_title))
        end
    end

    return paths_png
end

# OK
function trajectory_plot_STAP(y::Vector{Vector{Float64}}, percorso::String, filename::String; u::Union{Nothing, Vector{Int64}} = nothing, title_str::String = "Trajectory", cex::Float64 = 0.5, lab1::String = "italic(s)[1]", lab2::String = "italic(s)[2]", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    y          : Traiettoria (osservata o ricostruita), T-vettori di posizione 2-dim.
    percorso   : Cartella di salvataggio.
    filename   : Nome del PNG (PDF quadrato con lo stesso nome se gen_pdf).
    u          : Regimi: passare v = emission_states(u), così il segmento s_{t-1} -> s_t riceve v[t] = u_{t-1},
                 cioè il regime che lo ha generato; ogni punto s_t riceve v[t].
    title_str  : Titolo (solo se flag_title).
    cex        : Dimensione dei punti.
    lab1, lab2 : Etichette degli assi (plotmath ammesso).

    OUTPUT:
    path_png : Percorso del PNG.
    """
    _np_set!(gen_pdf, flag_title)
    Y        = reduce(hcat, y)
    y1       = Y[1, :]
    y2       = Y[2, :]
    path_png = joinpath(percorso, filename)
    has_u    = u !== nothing
    u_r      = has_u ? u : zeros(Int64, length(y1))

    R"""
    np_open($path_png, width = 800, height = 800)
    y1 <- $y1
    y2 <- $y2
    n  <- length(y1)

    if ($has_u) {
        st <- np_states($u_r)
        cv <- st[["col"]][st[["idx"]]]
        np_mar(right = 7.5)
        plot(y1, y2, type = "n", asp = 1, xlab = np_lab($lab1), ylab = np_lab($lab2), main = np_main($title_str))
        segments(y1[-n], y2[-n], y1[-1], y2[-1], col = adjustcolor(cv[-1], alpha.f = 0.7), lwd = 1)
        points(y1, y2, pch = st[["pch"]][st[["idx"]]], cex = $cex, col = cv)
        points(y1[1], y2[1], pch = 24, cex = 1.8, bg = "white", col = "black", lwd = 2)
        points(y1[n], y2[n], pch = 22, cex = 1.8, bg = "white", col = "black", lwd = 2)
        n_st <- length(st[["states"]])
        np_legend_out(legend = c(paste0("Regime ", st[["states"]]), "Start", "End"),
                      col = c(st[["col"]], "black", "black"), pch = c(st[["pch"]], 24, 22),
                      pt.bg = c(st[["col"]], "white", "white"), pt.cex = c(rep(1.3, n_st), 1.6, 1.6))
    } else {
        plot(y1, y2, type = "l", asp = 1, col = adjustcolor(np_col_est, alpha.f = 0.6), lwd = 1,
             xlab = np_lab($lab1), ylab = np_lab($lab2), main = np_main($title_str))
        points(y1, y2, pch = 16, cex = $cex, col = adjustcolor(np_col_est, alpha.f = 0.7))
        points(y1[1], y2[1], pch = 24, cex = 1.8, bg = "white", col = "black", lwd = 2)
        points(y1[n], y2[n], pch = 22, cex = 1.8, bg = "white", col = "black", lwd = 2)
        legend("topright", legend = c("Start", "End"), pch = c(24, 22), pt.bg = "white", col = "black",
               pt.cex = 1.6, bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
    }
    np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]])
    """

    return path_png
end

# OK
function step_length_plot_STAP(step::Vector{Float64}, percorso::String, filename::String; u::Union{Nothing, Vector{Int64}} = nothing, title_str::String = "Step length distribution", log_scale::Bool = true, gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    step      : Lunghezze di passo (cfr. compute_movement_metrics; step[1] = NaN).
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    u         : Regimi allineati a step (passare emission_states(u)), opzionale.
    title_str : Titolo (solo se flag_title).
    log_scale : true → densità di log(step length) (gli step sono tipicamente asimmetrici a destra).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: con u → una densità per regime (colore + tipo di linea); senza u → istogramma + densità.
    """
    _np_set!(gen_pdf, flag_title)
    path_png = joinpath(percorso, filename)
    v        = log_scale ? log.(step .+ 1e-8) : step
    xlab_str = log_scale ? "log(step length)" : "Step length"
    has_u    = u !== nothing
    u_r      = has_u ? u : zeros(Int64, length(v))

    R"""
    np_open($path_png)
    v <- $v
    no_data <- function() {
        plot.new()
        title(main = np_main($title_str))
        text(0.5, 0.5, "Not enough valid observations to estimate the density", cex = 1.0)
    }

    if ($has_u) {
        st <- np_states($u_r)
        dl <- lapply(seq_along(st[["states"]]), function(i) {
            x <- v[st[["idx"]] == i]
            x <- x[is.finite(x)]
            if (length(x) < 2) NULL else density(x)
        })
        ok <- !vapply(dl, is.null, logical(1))
        if (any(ok)) {
            xr <- range(unlist(lapply(dl[ok], function(d) d[["x"]])))
            yr <- c(0, 1.15 * max(unlist(lapply(dl[ok], function(d) d[["y"]]))))
            plot(NULL, xlim = xr, ylim = yr, xlab = $xlab_str, ylab = "Density", main = np_main($title_str))
            for (i in which(ok)) lines(dl[[i]], col = st[["col"]][i], lty = st[["lty"]][i], lwd = 2.5)
            legend("topright", legend = paste0("Regime ", st[["states"]], ifelse(ok, "", " (too few data)")),
                   col = st[["col"]], lty = st[["lty"]], lwd = 2.5,
                   bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
        } else {
            no_data()
        }
    } else {
        x <- v[is.finite(v)]
        if (length(x) >= 2) {
            d <- density(x)
            hist(x, breaks = 40, freq = FALSE, col = adjustcolor(np_col_ci, alpha.f = 0.35), border = "white",
                 ylim = c(0, 1.15 * max(d[["y"]])), xlab = $xlab_str, ylab = "Density", main = np_main($title_str))
            lines(d, col = np_col_est, lwd = 2.5)
        } else {
            no_data()
        }
    }
    np_close($path_png)
    """

    return path_png
end

# OK
function turning_angle_plot_STAP(turn::Vector{Float64}, percorso::String, filename::String; u::Union{Nothing, Vector{Int64}} = nothing, title_str::String = "Turning angle distribution", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    turn      : Turning angle in (-pi, pi] (cfr. compute_movement_metrics).
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    u         : Regimi allineati a turn (passare emission_states(u)[2:end]), opzionale.
    title_str : Titolo (solo se flag_title).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: densità CIRCOLARE (KDE sui dati replicati in x - 2pi, x, x + 2pi, ristretta a [-pi, pi] e moltiplicata per 3),
          così la stima non è distorta vicino a +/- pi.
    """
    _np_set!(gen_pdf, flag_title)
    path_png = joinpath(percorso, filename)
    has_u    = u !== nothing
    u_r      = has_u ? u : zeros(Int64, length(turn))

    R"""
    np_open($path_png)
    tr <- $turn

    cdens <- function(x) {
        x <- x[is.finite(x)]
        if (length(x) < 2) return(NULL)
        d <- density(c(x - 2 * pi, x, x + 2 * pi), bw = bw.nrd0(x), from = -pi, to = pi, n = 512)
        d[["y"]] <- 3 * d[["y"]]
        d
    }
    no_data <- function() {
        plot.new()
        title(main = np_main($title_str))
        text(0.5, 0.5, "Not enough valid observations to estimate the density", cex = 1.0)
    }
    ang_axis <- function() axis(1, at = c(-pi, -pi / 2, 0, pi / 2, pi), labels = expression(-pi, -pi / 2, 0, pi / 2, pi))

    if ($has_u) {
        st <- np_states($u_r)
        dl <- lapply(seq_along(st[["states"]]), function(i) cdens(tr[st[["idx"]] == i]))
        ok <- !vapply(dl, is.null, logical(1))
        if (any(ok)) {
            yr <- c(0, 1.15 * max(unlist(lapply(dl[ok], function(d) d[["y"]]))))
            plot(NULL, xlim = c(-pi, pi), ylim = yr, xaxt = "n", xlab = "Turning angle (rad)", ylab = "Density",
                 main = np_main($title_str))
            ang_axis()
            abline(v = c(-pi, 0, pi), col = "grey75", lty = 3)
            for (i in which(ok)) lines(dl[[i]], col = st[["col"]][i], lty = st[["lty"]][i], lwd = 2.5)
            legend("topright", legend = paste0("Regime ", st[["states"]], ifelse(ok, "", " (too few data)")),
                   col = st[["col"]], lty = st[["lty"]], lwd = 2.5,
                   bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
        } else {
            no_data()
        }
    } else {
        x <- tr[is.finite(tr)]
        d <- cdens(x)
        if (!is.null(d)) {
            hist(x, breaks = seq(-pi, pi, length.out = 37), freq = FALSE, xlim = c(-pi, pi), xaxt = "n",
                 col = adjustcolor(np_col_ci, alpha.f = 0.35), border = "white", ylim = c(0, 1.15 * max(d[["y"]])),
                 xlab = "Turning angle (rad)", ylab = "Density", main = np_main($title_str))
            ang_axis()
            lines(d, col = np_col_est, lwd = 2.5)
            abline(v = 0, col = "grey30", lty = 2, lwd = 1.5)
            abline(v = c(-pi, pi), col = "grey30", lty = 3, lwd = 1.5)
            legend("topright", legend = expression("Persistence (0)", paste("Reversal (", "" %+-% pi, ")")),
                   lty = c(2, 3), lwd = 1.5, col = "grey30", bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
        } else {
            no_data()
        }
    }
    np_close($path_png)
    """

    return path_png
end

# OK
function net_squared_displacement_plot(y::Vector{Vector{Float64}}, percorso::String, filename::String; u::Union{Nothing, Vector{Int64}} = nothing, title_str::String = "Net squared displacement", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    y         : Traiettoria (T-vettori 2-dim; eventuali NaN ignorati).
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    u         : Regimi allineati a y (passare emission_states(u)), opzionale.
    title_str : Titolo (solo se flag_title).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: NSD(t) = ||s_t - s_o||^2, con s_o il primo punto valido della traiettoria.
    """
    _np_set!(gen_pdf, flag_title)
    T           = length(y)
    idx_origine = findfirst(p -> !any(isnan, p), y)
    nsd         = fill(NaN, T)

    if idx_origine !== nothing
        s1 = y[idx_origine]
        for t in 1:T
            if !any(isnan, y[t])
                nsd[t] = (y[t][1] - s1[1])^2 + (y[t][2] - s1[2])^2
            end
        end
    else
        @warn "net_squared_displacement_plot: nessun punto valido nella traiettoria, NSD non calcolabile."
    end

    path_png = joinpath(percorso, filename)
    has_u    = u !== nothing
    u_r      = has_u ? u : zeros(Int64, T)

    R"""
    np_open($path_png, width = 1000, height = 600)
    nsd <- $nsd
    tt  <- seq_along(nsd)
    if (sum(is.finite(nsd)) >= 2) {
        if ($has_u) {
            st <- np_states($u_r)
            np_mar(right = 7.5)
            plot(tt, nsd, type = "l", col = "grey70", lwd = 0.8, xlab = "Time step", ylab = "Net squared displacement",
                 main = np_main($title_str))
            points(tt, nsd, pch = st[["pch"]][st[["idx"]]], cex = 0.45, col = st[["col"]][st[["idx"]]])
            np_legend_out(legend = paste0("Regime ", st[["states"]]), col = st[["col"]], pch = st[["pch"]], pt.cex = 1.3)
        } else {
            plot(tt, nsd, type = "l", col = np_col_est, lwd = 1.5, xlab = "Time step", ylab = "Net squared displacement",
                 main = np_main($title_str))
        }
    } else {
        plot.new()
        title(main = np_main($title_str))
        text(0.5, 0.5, "No valid positions: NSD cannot be computed", cex = 1.0)
    }
    np_close($path_png)
    """

    return path_png
end

# OK
function attractor_ellipse_plot_STAP(μ::Vector{Vector{Float64}}, η::Vector{Vector{Float64}}, Σ::Vector{Matrix{Float64}}, ρ::Vector{Float64}, τ::Vector{Float64}, idx_K::Vector{Bool}, percorso::String, filename::String; s_points::Union{Nothing, Vector{Vector{Float64}}} = nothing, φ_points::Union{Nothing, Vector{Float64}} = nothing, level::Float64 = 0.95, title_str::String = "Predictive mean displacements and 95% ellipses", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title) 
    """
    INPUT:
    μ, η, Σ, ρ, τ : Parametri STAP (veri o posterior mean), M-vettori/matrici indicizzati per stato.
    idx_K         : Vettore booleano M-dim degli stati attivi.
    percorso      : Cartella dove salvare il PNG.
    filename      : Nome del file PNG.
    s_points      : Posizioni rappresentative s_i da cui far partire le frecce (default: griglia 3x3 in [-3,3]^2).
    φ_points      : Direzioni precedenti φ_{i-1} rappresentative, in radianti (default: 0, π/2, π, -π/2).
    level         : Livello di probabilità dell'ellisse (default 0.95, cfr. eq. (2) del paper).
    title_str     : Titolo generale del plot.

    OUTPUT:
    path_png : Percorso del file PNG salvato.
    """
    _np_set!(gen_pdf, flag_title)
    if s_points === nothing
        s_points = [[gx, gy] for gx in (-2.0, 0.0, 2.0) for gy in (-2.0, 0.0, 2.0)]
    end
    if φ_points === nothing
        φ_points = [0.0, π/2, π, -π/2]
    end

    active_states = findall(idx_K)
    n_active      = length(active_states)

    n_row = ceil(Int64, sqrt(n_active))
    n_col = ceil(Int64, n_active / n_row)

    # Costruzione, per ogni stato attivo, degli elementi grafici (frecce + ellisse)
    all_arrows_x0 = Vector{Vector{Float64}}(undef, n_active)
    all_arrows_y0 = Vector{Vector{Float64}}(undef, n_active)

    all_arrows_x1 = Vector{Vector{Float64}}(undef, n_active)
    all_arrows_y1 = Vector{Vector{Float64}}(undef, n_active)
    
    all_ellipses_x = Vector{Vector{Float64}}(undef, n_active)
    all_ellipses_y = Vector{Vector{Float64}}(undef, n_active)
    
    panel_titles    = Vector{String}(undef, n_active)

    c_chi2 = quantile(Chisq(2), level)
    n_pts_ellipse = 80
    θ_grid = range(0.0, 2π, length = n_pts_ellipse)

    for (i_panel, k) in enumerate(active_states)

        ax0 = Float64[]
        ay0 = Float64[]
        
        ax1 = Float64[]
        ay1 = Float64[]
        
        ex  = Float64[]
        ey  = Float64[]

        for s_i in s_points
            for φ in φ_points

                Rη = zeros(Float64, 2)
                rotate!(Rη, η[k], φ)
                mean_t = s_i .+ (1.0 - ρ[k]) * τ[k] .* (μ[k] .- s_i) .+ ρ[k] .* Rη

                c, sn = cos(ρ[k]*φ), sin(ρ[k]*φ)
                Rmat  = [c -sn; sn c]
                cov_t = Symmetric(Rmat * Σ[k] * Rmat')

                # Salvataggio punto di partenza:
                push!(ax0, s_i[1])
                push!(ay0, s_i[2])
                
                # Salvataggio punto di arrivo:
                push!(ax1, mean_t[1])
                push!(ay1, mean_t[2])

                # Calcolo della covarianza:
                vals, vecs = eigen(Matrix(cov_t))
                vals = max.(vals, 0.0)
                axes_mat = vecs * Matrix(Diagonal(sqrt.(vals .* c_chi2)))

                for θ in θ_grid
                    circ = axes_mat * [cos(θ), sin(θ)] .+ mean_t
                    push!(ex, circ[1])
                    push!(ey, circ[2])
                end

                # separatore fra ellissi successive
                push!(ex, NaN)
                push!(ey, NaN)
            
            end
        end

        all_arrows_x0[i_panel] = ax0
        all_arrows_y0[i_panel] = ay0
        
        all_arrows_x1[i_panel] = ax1
        all_arrows_y1[i_panel] = ay1
        
        all_ellipses_x[i_panel] = ex
        all_ellipses_y[i_panel] = ey
        
        panel_titles[i_panel]   = "Stato $(k)  (ρ=$(round(ρ[k], digits=2)), τ=$(round(τ[k], digits=2)))"
    end

        path_png  = joinpath(percorso, filename)

    # Valori per i titoli dei pannelli (nomi ASCII: RCall non interpola identificatori greci)
    panel_k   = active_states
    panel_rho = [ρ[k] for k in active_states]
    panel_tau = [τ[k] for k in active_states]

    R"""
    np_open($path_png, width = 400 * $n_col, height = 400 * $n_row)
    par(mfrow = c($n_row, $n_col), mar = c(4, 4, 2.2, 0.8), oma = c(0, 0, if (isTRUE(np_cur[["title"]])) 2 else 0, 0))

    arrows_x0  <- $all_arrows_x0
    arrows_y0  <- $all_arrows_y0
    arrows_x1  <- $all_arrows_x1
    arrows_y1  <- $all_arrows_y1
    ellipses_x <- $all_ellipses_x
    ellipses_y <- $all_ellipses_y
    pk <- $panel_k
    pr <- $panel_rho
    pt <- $panel_tau

    for (p in seq_along(pk)) {
        ex  <- ellipses_x[[p]];  ey  <- ellipses_y[[p]]
        ax0 <- arrows_x0[[p]];   ay0 <- arrows_y0[[p]]
        ax1 <- arrows_x1[[p]];   ay1 <- arrows_y1[[p]]
        plot(NULL, xlim = range(c(ex, ax0, ax1), na.rm = TRUE), ylim = range(c(ey, ay0, ay1), na.rm = TRUE), asp = 1,
             xlab = expression(italic(s)[1]), ylab = expression(italic(s)[2]))
        beh <- if (pr[p] < 0.05) "BRW" else if (pr[p] > 0.95) "CRW" else "BCRW"
        title(main = bquote(paste("Regime ", .(pk[p]), " (", .(beh), "):  ", rho, " = ", .(round(pr[p], 2)), ",  ", tau, " = ", .(round(pt[p], 2)))),
              cex.main = 1.0, font.main = 1)
        lines(ex, ey, col = adjustcolor(np_col_est, alpha.f = 0.6), lwd = 1)
        arrows(ax0, ay0, ax1, ay1, length = 0.06, col = np_col_true, lwd = 1.3)
        points(ax0, ay0, pch = 16, cex = 0.6, col = "black")
    }
    if (isTRUE(np_cur[["title"]])) mtext($title_str, side = 3, outer = TRUE, line = 0.5, font = 2, cex = 1.1)
    np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]] * $n_row / $n_col)
    """

    return path_png
end

# OK
function rho_tau_behavior_plot(ρ_vals::Vector{Float64}, τ_vals::Vector{Float64}, labels::Vector{String}, percorso::String, filename::String; ρ_true::Union{Nothing, Vector{Float64}} = nothing, τ_true::Union{Nothing, Vector{Float64}} = nothing, title_str::String = "Behavioural classification in the (rho, tau) plane", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """

    INPUT:
    ρ_vals, τ_vals : Valori stimati (es. posterior mean) di ρ_k, τ_k per gli stati attivi.
    labels         : Etichette (es. numero di stato vero) per ciascun punto.
    percorso       : Cartella dove salvare il PNG.
    filename       : Nome del file PNG.
    ρ_true, τ_true : Valori veri corrispondenti (opzionali, stesso ordine di ρ_vals/τ_vals).
    title_str      : Titolo del plot.

    OUTPUT:
    path_png : Percorso del file PNG salvato.
    """
    _np_set!(gen_pdf, flag_title)
    path_png = joinpath(percorso, filename)

    has_true = (ρ_true !== nothing) && (τ_true !== nothing)

    # RCall interpola i nomi delle variabili subito dopo '$' con un pattern che non riconosce identificatori di Julia con lettere greche (ρ, τ): si creano quindi alias locali ASCII-safe da usare nei blocchi R"""...""".
    rho_vals_r = ρ_vals
    tau_vals_r = τ_vals
    rho_true_r = ρ_true
    tau_true_r = τ_true

        R"""
    np_open($path_png, width = 800, height = 800)
    plot(NULL, xlim = c(-0.05, 1.05), ylim = c(-0.05, 1.05), xlab = expression(rho), ylab = expression(tau),
         main = np_main($title_str))
    rect(-0.05, -0.05, 0.025, 1.05, col = adjustcolor("grey80", alpha.f = 0.5), border = NA)
    rect(0.975, -0.05, 1.05, 1.05,  col = adjustcolor("grey80", alpha.f = 0.5), border = NA)
    text(-0.033, 1.0, "BRW",  col = "grey30", adj = 0, font = 3)
    text(1.033,  1.0, "CRW",  col = "grey30", adj = 1, font = 3)
    text(0.5,    1.0, "BCRW", col = "grey30", font = 3)
    """

    if has_true
        R"""
        segments($rho_true_r, $tau_true_r, $rho_vals_r, $tau_vals_r, col = "grey50", lty = 2, lwd = 1)
        points($rho_true_r, $tau_true_r, pch = 4, cex = 1.6, col = np_col_true, lwd = 2.5)
        """
    end

    R"""
    points($rho_vals_r, $tau_vals_r, pch = 21, cex = 1.8, bg = np_col_est, col = "black")
    text($rho_vals_r, $tau_vals_r, labels = $labels, pos = 3, cex = 1.0, font = 2)
    if ($has_true) {
        legend("bottomleft", legend = c("Posterior mean", "True value"), pch = c(21, 4), pt.bg = c(np_col_est, NA),
               col = c("black", np_col_true), pt.cex = 1.5, pt.lwd = c(1, 2.5),
               bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
    } else {
        legend("bottomleft", legend = "Posterior mean", pch = 21, pt.bg = np_col_est, col = "black", pt.cex = 1.5,
               bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
    }
    np_close($path_png, width = 0.75 * np_cfg[["pdf_w"]], height = 0.75 * np_cfg[["pdf_w"]])
    """

    return path_png
end

# ================================================================
# [CLUSTERS]
# ================================================================

# OK
function overlap_matrix_chain(u_est::Vector{Int64}, u_true::Vector{Int64}, percorso::String, filename::String; title_str::String = "Overlap matrix: P(estimated regime | true regime)", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    u_est, u_true : Assegnazioni stimate e vere (lunghezza T).
    percorso      : Cartella di salvataggio.
    filename      : Nome del PNG (PDF quadrato con lo stesso nome se gen_pdf).
    title_str     : Titolo (solo se flag_title).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: cella (vero i, stimato j) = P(stimato j | vero i); larghezze e altezze proporzionali alle numerosità.
    """
    _np_set!(gen_pdf, flag_title)

    T             = length(u_true)
    true_clusters = sort(unique(u_true))
    est_clusters  = sort(unique(u_est))
    idx_true      = Dict(c => i for (i, c) in enumerate(true_clusters))
    idx_est       = Dict(c => j for (j, c) in enumerate(est_clusters))
    cl_sizes_true = [count(==(c), u_true) for c in true_clusters]
    cl_sizes_est  = [count(==(c), u_est)  for c in est_clusters]

    Mat = zeros(Float64, length(true_clusters), length(est_clusters))
    for l in 1:T
        Mat[idx_true[u_true[l]], idx_est[u_est[l]]] += 1.0
    end
    for i in axes(Mat, 1)
        Mat[i, :] ./= cl_sizes_true[i]
    end

    path_png = joinpath(percorso, filename)

    R"""
    np_open($path_png, width = 800, height = 800)
    Mat <- $Mat
    tcl <- $true_clusters
    ecl <- $est_clusters
    nt  <- $cl_sizes_true
    ne  <- $cl_sizes_est
    Tn  <- $T
    xb  <- c(0, cumsum(ne / Tn))
    yb  <- c(0, cumsum(nt / Tn))

    np_mar(right = 6.5)
    par(mar = par("mar") + c(1.5, 3, 0, 0))
    plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE,
         xlab = "", ylab = "", main = np_main($title_str))
    cols <- np_seq(101)
    for (i in seq_along(tcl)) {
        for (j in seq_along(ecl)) {
            v <- Mat[i, j]
            rect(xb[j], yb[i], xb[j + 1], yb[i + 1], col = cols[round(100 * v) + 1], border = "white", lwd = 1)
            if (v >= 0.005 && (xb[j + 1] - xb[j]) > 0.05 && (yb[i + 1] - yb[i]) > 0.04) {
                text((xb[j] + xb[j + 1]) / 2, (yb[i] + yb[i + 1]) / 2, sprintf("%.2f", v),
                     col = if (v > 0.6) "black" else "white", cex = 0.95, font = 2)
            }
        }
    }
    xc <- (xb[-1] + xb[-length(xb)]) / 2
    yc <- (yb[-1] + yb[-length(yb)]) / 2
    axis(1, at = xc, labels = paste0(ecl, "\n(n = ", ne, ")"), tick = FALSE, padj = 0.5)
    axis(2, at = yc, labels = paste0(tcl, " (n = ", nt, ")"), tick = FALSE, las = 1)
    mtext("Estimated regime", side = 1, line = 4)
    mtext("True regime", side = 2, line = 6)
    np_colorbar(c(0, 1), cols, "P(estimated | true)")
    np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]])
    """

    return path_png
end

# OK
function cluster_mosaic_plot(u_est::Vector{Int64}, u_true::Vector{Int64}, percorso::String, filename::String; title_str::String = "Composition of estimated regimes by true regime", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    u_est, u_true : Assegnazioni stimate e vere (lunghezza T).
    percorso      : Cartella di salvataggio.
    filename      : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str     : Titolo (solo se flag_title).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: una barra per regime stimato, impilata per regime vero (conteggi); colore + tratteggio per il bianco e nero.
    """
    _np_set!(gen_pdf, flag_title)

    true_clusters = sort(unique(u_true))
    est_clusters  = sort(unique(u_est))
    idx_true      = Dict(c => i for (i, c) in enumerate(true_clusters))
    idx_est       = Dict(c => j for (j, c) in enumerate(est_clusters))
    cl_sizes_true = [count(==(c), u_true) for c in true_clusters]

    Mat = zeros(Float64, length(true_clusters), length(est_clusters))
    for l in eachindex(u_true)
        Mat[idx_true[u_true[l]], idx_est[u_est[l]]] += 1.0
    end

    path_png = joinpath(percorso, filename)

    R"""
    np_open($path_png, width = 900, height = 600)
    Mat <- $Mat
    tcl <- $true_clusters
    ecl <- $est_clusters
    nt  <- $cl_sizes_true
    Kt  <- length(tcl)
    fc  <- np_pal(Kt)
    tot <- colSums(Mat)

    np_mar(right = 9.5)
    mids <- barplot(Mat, col = fc, border = "white", names.arg = ecl, ylim = c(0, 1.10 * max(tot)),
                    xlab = "Estimated regime", ylab = "Number of observations", main = np_main($title_str))
    barplot(Mat, col = adjustcolor("grey15", alpha.f = 0.7), density = np_dens(Kt), angle = np_ang(Kt),
            border = NA, add = TRUE, axes = FALSE, names.arg = rep("", length(ecl)))
    text(mids, tot, labels = paste0("n = ", tot), pos = 3, cex = 0.85, xpd = TRUE)
    leg <- paste0("True ", tcl, " (n = ", nt, ")")
    np_legend_out(legend = leg, fill = fc, border = "white")
    np_legend_out(legend = leg, fill = adjustcolor("grey15", alpha.f = 0.7), density = np_dens(Kt), angle = np_ang(Kt), border = NA)
    np_close($path_png)
    """

    return path_png
end

# OK
function chain_ARI(Chain_u::Matrix{Int64}, u_true::Vector{Int64}, percorso::String, filename::String; title_str::String = "Adjusted Rand index along the chain", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    Chain_u   : Matrice T x S di assegnazioni MCMC.
    u_true    : Assegnazioni vere (lunghezza T).
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str : Titolo (solo se flag_title).

    OUTPUT:
    path_png : Percorso del PNG.
    """
    _np_set!(gen_pdf, flag_title)

    ari_vec  = [adjusted_rand_index(Chain_u[:, s], u_true) for s in 1:size(Chain_u, 2)]
    mean_lab = "Posterior mean: " * _fmt(mean(ari_vec))
    path_png = joinpath(percorso, filename)

    R"""
    np_open($path_png)
    a <- $ari_vec
    plot(seq_along(a), a, type = "l", col = "grey20", lwd = 0.8, ylim = c(min(0, min(a)), 1),
         xlab = "Iteration (post burn-in)", ylab = "Adjusted Rand index", main = np_main($title_str))
    abline(h = mean(a), col = np_col_est, lwd = 2)
    legend("bottomright", legend = $mean_lab, col = np_col_est, lwd = 2,
           bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
    np_close($path_png)
    """

    return path_png
end

# OK
function occupancy_boxplot(N_k_out::Matrix{Int64}, percorso::String, filename::String; u_true::Union{Vector{Int64}, Nothing} = nothing, title_str::String = "Posterior occupancy per component", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    N_k_out   : Matrice M x S, numero di osservazioni per componente e iterazione.
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    u_true    : Assegnazioni vere (opzionale): occupazione vera sovrapposta.
    title_str : Titolo (solo se flag_title).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: si mostrano solo le componenti occupate almeno una volta lungo la catena o con occupazione vera > 0;
          sopra ogni box è riportata la moda a posteriori.
    """
    _np_set!(gen_pdf, flag_title)

    M, S        = size(N_k_out)
    has_true    = u_true !== nothing
    true_counts = has_true ? [count(==(h), u_true) for h in 1:M] : zeros(Int64, M)
    keep        = [h for h in 1:M if maximum(N_k_out[h, :]) > 0 || true_counts[h] > 0]
    Nk_keep     = N_k_out[keep, :]
    tc_keep     = true_counts[keep]
    modes       = [StatsBase.mode(N_k_out[h, :]) for h in keep]
    path_png    = joinpath(percorso, filename)

    R"""
    np_open($path_png, width = 1000, height = 600)
    Z    <- $Nk_keep
    kp   <- $keep
    tc   <- $tc_keep
    md   <- $modes
    med  <- apply(Z, 1, median)
    cols <- ifelse(med == 0, "grey85", adjustcolor(np_col_est, alpha.f = 0.6))
    ytop <- 1.10 * max(c(Z, tc))
    boxplot(as.data.frame(t(Z)), col = cols, border = "grey30", names = kp, outline = FALSE, ylim = c(0, ytop),
            xlab = "Component", ylab = "Number of assigned observations", main = np_main($title_str))
    mtext(paste0("mode ", md), side = 3, at = seq_along(kp), line = 0.2, cex = 0.75, col = "grey30")
    if ($has_true) {
        points(seq_along(kp), tc, pch = 23, bg = np_col_true, col = "black", cex = 1.6)
        legend("topright", legend = "True occupancy", pch = 23, pt.bg = np_col_true, col = "black", pt.cex = 1.4,
               bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
    }
    np_close($path_png)
    """

    return path_png
end

# OK
function posterior_count_plot(v::AbstractVector{<:Integer}, percorso::String, filename::String; v_true::Union{Nothing, Integer} = nothing, xlab::String = "Value", title_str::String = "Posterior distribution", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    Distribuzione a posteriori di una quantità intera (K, C), con percentuali sopra le barre.

    INPUT:
    v         : Campioni (anche concatenati da più dataset).
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    v_true    : Valore vero (barra vermiglia ed etichetta "(true)", leggibile anche in bianco e nero).
    xlab      : Etichetta dell'asse x.
    title_str : Titolo (solo se flag_title).

    OUTPUT:
    path_png : Percorso del PNG.
    """
    _np_set!(gen_pdf, flag_title)
    path_png = joinpath(percorso, filename)

    if isempty(v)
        R"""
        np_open($path_png, width = 800, height = 550)
        plot.new()
        title(main = np_main($title_str))
        text(0.5, 0.5, "No draws available", cex = 1.0)
        np_close($path_png)
        """
        return path_png
    end

    vals   = sort(unique(Int.(v)))
    freqs  = [count(==(x), v) / length(v) for x in vals]
    istrue = [v_true !== nothing && x == v_true for x in vals]
    labs   = [(f >= 0.005 ? _fmt(round(100 * f, digits = 1)) * "%" : "") * (t ? " (true)" : "") for (f, t) in zip(freqs, istrue)]

    R"""
    np_open($path_png, width = 800, height = 550)
    fr <- $freqs
    it <- $istrue
    bp <- barplot(fr, names.arg = $vals, col = ifelse(it, np_col_true, adjustcolor(np_col_est, alpha.f = 0.7)),
                  border = "grey25", ylim = c(0, 1.2 * max(fr)), las = 1, xlab = $xlab, ylab = "Posterior probability",
                  main = np_main($title_str))
    text(bp, fr, labels = $labs, pos = 3, cex = 0.85)
    np_close($path_png)
    """

    return path_png
end

# ================================================================
# [TRACE & DENSITY & ACF]
# ================================================================

# OK
function trace_plot(v::Vector{<:Real}, v_true::Union{Nothing, <:Real}, percorso::String, filename::String; title_str::String = "", xlab::String = "Iteration (post burn-in)", ylab::String = "Parameter value", level::Union{Nothing, Float64} = 0.95, ref_lab::String = "True value", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    v         : Vettore di campioni MCMC (eventuali NaN restano buchi nella traccia).
    v_true    : Valore vero del parametro (opzionale).
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (il PDF, se richiesto, ha lo stesso nome con estensione .pdf).
    title_str : Titolo (mostrato solo se flag_title).
    xlab,ylab : Etichette degli assi.
    level     : Livello dell'intervallo di credibilità (nothing = nessun intervallo).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: catena discreta (es. K, C) → linea a gradini e moda come centro; continua → media.
    """
    _np_set!(gen_pdf, flag_title)
    path_png = joinpath(percorso, filename)
    v_finite = filter(isfinite, v)

    if isempty(v_finite)
        R"""
        np_open($path_png)
        plot.new()
        title(main = np_main(paste0("Trace plot: ", $title_str)))
        text(0.5, 0.5, "No finite values available\n(component never active or matched in this chain)", cex = 1.0)
        np_close($path_png)
        """
        return path_png
    end

    v_plot      = Float64.(v)
    is_discrete = all(isinteger, v_finite)
    v_center    = is_discrete ? Float64(StatsBase.mode(v_finite)) : mean(v_finite)
    center_lab  = (is_discrete ? "Posterior mode: " : "Posterior mean: ") * _fmt(v_center)

    has_level = level !== nothing
    lower     = has_level ? quantile(v_finite, (1 - level) / 2)     : NaN
    upper     = has_level ? quantile(v_finite, 1 - (1 - level) / 2) : NaN
    level_lab = has_level ? "$(round(Int, 100 * level))% CI: [$(_fmt(lower)), $(_fmt(upper))]" : ""

    has_true = v_true !== nothing
    vt       = has_true ? Float64(v_true) : NaN
    true_lab = has_true ? ref_lab * ": " * _fmt(vt) : ""

    # Limiti verticali: dati e valore vero, con il 25% di spazio in alto riservato alla legenda
    ymin = has_true ? min(minimum(v_finite), vt) : minimum(v_finite)
    ymax = has_true ? max(maximum(v_finite), vt) : maximum(v_finite)
    rng  = max(ymax - ymin, 1e-8)
    ylo  = ymin - 0.05 * rng
    yhi  = ymax + 0.25 * rng

    R"""
    np_open($path_png)
    v <- $v_plot
    S <- length(v)
    plot(NULL, xlim = c(1, S), ylim = c($ylo, $yhi), xlab = $xlab, ylab = $ylab,
         main = np_main(paste0("Trace plot: ", $title_str)))
    usr <- par("usr")
    if ($has_level) rect(usr[1], $lower, usr[2], $upper, col = adjustcolor(np_col_ci, alpha.f = 0.30), border = NA)
    lines(seq_len(S), v, type = if ($is_discrete) "s" else "l", col = "grey20", lwd = 0.7)
    abline(h = $v_center, col = np_col_est, lty = 1, lwd = 2)
    if ($has_true) abline(h = $vt, col = np_col_true, lty = 2, lwd = 2)

    leg_lab <- $center_lab
    leg_col <- np_col_est
    leg_lty <- 1
    leg_pch <- NA
    if ($has_level) {
        leg_lab <- c(leg_lab, $level_lab)
        leg_col <- c(leg_col, adjustcolor(np_col_ci, alpha.f = 0.6))
        leg_lty <- c(leg_lty, NA)
        leg_pch <- c(leg_pch, 15)
    }
    if ($has_true) {
        leg_lab <- c($true_lab, leg_lab)
        leg_col <- c(np_col_true, leg_col)
        leg_lty <- c(2, leg_lty)
        leg_pch <- c(NA, leg_pch)
    }
    legend("topright", legend = leg_lab, col = leg_col, lty = leg_lty, pch = leg_pch, lwd = 2, pt.cex = 2,
           bg = adjustcolor("white", alpha.f = 0.85), box.col = NA, cex = 0.95)
    np_close($path_png)
    """

    return path_png
end

# OK
function density_plot(v::Vector{<:Real}, v_true::Union{Nothing, <:Real}, percorso::String, filename::String; title_str::String = "", xlab::String = "Parameter value", level::Union{Nothing, Float64} = 0.95, show_mode::Bool = true, gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    v         : Vettore di campioni MCMC (i NaN vengono scartati).
    v_true    : Valore vero del parametro (opzionale).
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str : Titolo (mostrato solo se flag_title).
    xlab      : Etichetta dell'asse x.
    level     : Livello dell'intervallo di credibilità (nothing = nessun intervallo).
    show_mode : true → linea della moda a posteriori (massimo del KDE).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE:
    - catena discreta (es. K, C) → PMF a barre con moda e valore vero sulla barra corrispondente;
    - catena continua → KDE (density di R, banda nrd0) con media, moda, IC ombreggiato;
    - catena in [0,1] con atomi in 0 e/o 1 (es. ρ) → KDE della sola parte continua, riscalata per la sua massa,
      e atomi come barre verticali con asse delle masse a destra.
    """
    _np_set!(gen_pdf, flag_title)
    path_png = joinpath(percorso, filename)
    v_finite = Float64.(filter(isfinite, v))

    if length(v_finite) < 2
        R"""
        np_open($path_png)
        plot.new()
        title(main = np_main(paste0("Posterior density: ", $title_str)))
        text(0.5, 0.5, "Not enough finite samples to estimate the density (< 2)", cex = 1.0)
        np_close($path_png)
        """
        return path_png
    end

    has_true = v_true !== nothing
    vt       = has_true ? Float64(v_true) : NaN

    # ---- Caso discreto: PMF ----
    if all(isinteger, v_finite)

        vals     = sort(unique(v_finite))
        probs    = [mean(v_finite .== k) for k in vals]
        mode_lab = "Posterior mode: " * _fmt(vals[argmax(probs)])
        true_lab = has_true ? "True value: " * _fmt(vt) * ((vt in vals) ? "" : " (never visited)") : ""

        R"""
        np_open($path_png)
        vals  <- $vals
        probs <- $probs
        mids  <- barplot(probs, names.arg = vals, col = adjustcolor(np_col_est, alpha.f = 0.55), border = np_col_est,
                         ylim = c(0, 1.25 * max(probs)), xlab = $xlab, ylab = "Posterior probability",
                         main = np_main(paste0("Posterior PMF: ", $title_str)))
        leg_lab <- $mode_lab
        leg_col <- adjustcolor(np_col_est, alpha.f = 0.55)
        leg_lty <- NA
        leg_pch <- 15
        if ($has_true) {
            idx <- match($vt, vals)
            if (!is.na(idx)) abline(v = mids[idx], col = np_col_true, lty = 2, lwd = 2)
            leg_lab <- c($true_lab, leg_lab)
            leg_col <- c(np_col_true, leg_col)
            leg_lty <- c(2, leg_lty)
            leg_pch <- c(NA, leg_pch)
        }
        legend("topright", legend = leg_lab, col = leg_col, lty = leg_lty, pch = leg_pch, lwd = 2, pt.cex = 2,
               bg = adjustcolor("white", alpha.f = 0.85), box.col = NA, cex = 0.95)
        np_close($path_png)
        """
        return path_png
    end

    # ---- Caso continuo (eventualmente con atomi in 0 e 1) ----
    in_unit   = all(x -> 0.0 <= x <= 1.0, v_finite)
    p0        = in_unit ? mean(v_finite .== 0.0) : 0.0
    p1        = in_unit ? mean(v_finite .== 1.0) : 0.0
    has_atoms = (p0 > 0.0) || (p1 > 0.0)
    v_cont    = has_atoms ? v_finite[(v_finite .> 0.0) .& (v_finite .< 1.0)] : v_finite
    has_cont  = length(v_cont) >= 2
    w_cont    = 1.0 - p0 - p1                     # massa della parte continua

    v_mean    = mean(v_finite)
    mean_lab  = "Posterior mean: " * _fmt(v_mean)
    has_level = level !== nothing
    lower     = has_level ? quantile(v_finite, (1 - level) / 2)     : NaN
    upper     = has_level ? quantile(v_finite, 1 - (1 - level) / 2) : NaN
    level_lab = has_level ? "$(round(Int, 100 * level))% CI: [$(_fmt(lower)), $(_fmt(upper))]" : ""
    true_lab  = has_true  ? "True value: " * _fmt(vt) : ""
    atom_lab  = has_atoms ? "Point masses: P(0) = $(_fmt(p0)), P(1) = $(_fmt(p1))" : ""

    R"""
    np_open($path_png)
    has_cont  <- $has_cont
    has_atoms <- $has_atoms
    if (has_cont) {
        d      <- density($v_cont)
        dx     <- d[["x"]]
        dy     <- d[["y"]] * $w_cont
        mode_x <- dx[which.max(dy)]
    } else {
        dx <- numeric(0); dy <- numeric(0); mode_x <- NA
    }
    ytop <- if (length(dy) > 0) 1.25 * max(dy) else 1

    if (has_atoms) {
        xl <- c(-0.05, 1.05)
        par(mar = par("mar") + c(0, 0, 0, 3))
    } else {
        xl <- range(c(dx, if ($has_true) $vt))
        xl <- xl + c(-1, 1) * 0.04 * diff(xl)
    }

    plot(NULL, xlim = xl, ylim = c(0, ytop), xlab = $xlab, ylab = "Posterior density",
         main = np_main(paste0("Posterior density: ", $title_str)))

    if ($has_level && has_cont) {
        sel <- dx >= $lower & dx <= $upper
        if (any(sel)) polygon(c(min(dx[sel]), dx[sel], max(dx[sel])), c(0, dy[sel], 0),
                              col = adjustcolor(np_col_ci, alpha.f = 0.35), border = NA)
    }
    if (has_cont) lines(dx, dy, col = "grey20", lwd = 1.8)

    if (has_atoms) {
        sf <- 0.8 * ytop
        segments(c(0, 1), 0, c(0, 1), sf * c($p0, $p1), col = "#E69F00", lwd = 7, lend = 1)
        axis(4, at = sf * pretty(c(0, 1)), labels = pretty(c(0, 1)))
        mtext("Point mass", side = 4, line = 2.4, cex = 1.15)
    }

    abline(v = $v_mean, col = np_col_est, lty = 1, lwd = 2)
    if ($show_mode && has_cont) abline(v = mode_x, col = np_col_est, lty = 4, lwd = 2)
    if ($has_true) abline(v = $vt, col = np_col_true, lty = 2, lwd = 2)

    leg_lab <- character(0); leg_col <- character(0); leg_lty <- numeric(0); leg_pch <- numeric(0); leg_lwd <- numeric(0)
    if ($has_true) {
        leg_lab <- c(leg_lab, $true_lab); leg_col <- c(leg_col, np_col_true)
        leg_lty <- c(leg_lty, 2); leg_pch <- c(leg_pch, NA); leg_lwd <- c(leg_lwd, 2)
    }
    leg_lab <- c(leg_lab, $mean_lab); leg_col <- c(leg_col, np_col_est)
    leg_lty <- c(leg_lty, 1); leg_pch <- c(leg_pch, NA); leg_lwd <- c(leg_lwd, 2)
    if ($show_mode && has_cont) {
        leg_lab <- c(leg_lab, paste0("Posterior mode (KDE): ", signif(mode_x, 3))); leg_col <- c(leg_col, np_col_est)
        leg_lty <- c(leg_lty, 4); leg_pch <- c(leg_pch, NA); leg_lwd <- c(leg_lwd, 2)
    }
    if ($has_level) {
        leg_lab <- c(leg_lab, $level_lab); leg_col <- c(leg_col, adjustcolor(np_col_ci, alpha.f = 0.6))
        leg_lty <- c(leg_lty, NA); leg_pch <- c(leg_pch, 15); leg_lwd <- c(leg_lwd, NA)
    }
    if (has_atoms) {
        leg_lab <- c(leg_lab, $atom_lab); leg_col <- c(leg_col, "#E69F00")
        leg_lty <- c(leg_lty, 1); leg_pch <- c(leg_pch, NA); leg_lwd <- c(leg_lwd, 7)
    }
    legend(if (has_atoms) "top" else "topright", legend = leg_lab, col = leg_col, lty = leg_lty, pch = leg_pch,
           lwd = leg_lwd, pt.cex = 2, bg = adjustcolor("white", alpha.f = 0.85), box.col = NA, cex = 0.95)
    np_close($path_png)
    """

    return path_png
end

# OK
function acf_plot(v::Vector{<:Real}, percorso::String, filename::String; title_str::String = "", lag_max::Int = 50, gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    v         : Vettore di campioni MCMC (eventuali NaN gestiti con na.pass).
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str : Titolo (mostrato solo se flag_title).
    lag_max   : Numero massimo di lag.

    OUTPUT:
    path_png : Percorso del PNG (anche per catene costanti: grafico segnaposto).
    """
    _np_set!(gen_pdf, flag_title)
    path_png = joinpath(percorso, filename)
    v_plot   = Float64.(v)
    v_finite = filter(isfinite, v_plot)

    if length(v_finite) <= 1 || all(==(v_finite[1]), v_finite)
        R"""
        np_open($path_png)
        plot.new()
        title(main = np_main(paste0("ACF: ", $title_str)))
        text(0.5, 0.5, "Constant or empty chain: autocorrelation not defined", cex = 1.0)
        np_close($path_png)
        """
        return path_png
    end

    R"""
    np_open($path_png)
    a <- acf($v_plot, lag.max = $lag_max, na.action = na.pass, plot = FALSE)
    plot(a, main = np_main(paste0("ACF: ", $title_str)), xlab = "Lag", ylab = "Autocorrelation",
         col = np_col_est, lwd = 2, ci.col = np_col_ref)
    np_close($path_png)
    """

    return path_png
end

# OK
function param_diag_plots(chain::Vector{<:Real}, v_true::Union{Nothing, Real}, percorso::String, stem::String, label::String; ess::Real = NaN, rhat::Real = NaN, level::Union{Nothing, Float64} = 0.95, gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)::Vector{String}
    """
    Trace, densità e ACF di un parametro, con titolo uniforme "label   ESS = …   R-hat = …".

    INPUT:
    chain     : Catena MCMC.
    v_true    : Valore vero (nothing o NaN = assente).
    percorso  : Cartella di salvataggio.
    stem      : Radice dei nomi: trace_<stem>.png, density_<stem>.png, acf_<stem>.png.
    label     : Nome del parametro (convertito in ASCII), usato nel titolo e sull'asse.
    ess, rhat : Diagnostiche riportate nel titolo (NaN = omesse).
    level     : Livello dell'IC (nothing = nessun IC).

    OUTPUT:
    I tre percorsi PNG (da aggiungere con append! ad all_plots).
    """
    lab  = _ascii(label)
    info = (isfinite(ess) ? "   ESS = $(round(Int, ess))" : "") * (isfinite(rhat) ? "   R-hat = $(_fmt(round(rhat, digits = 3)))" : "")
    ttl  = lab * info
    vt   = (v_true === nothing || !isfinite(v_true)) ? nothing : Float64(v_true)
    return [
        trace_plot(chain, vt, percorso, "trace_$(stem).png"; title_str = ttl, ylab = lab, level = level, gen_pdf = gen_pdf, flag_title = flag_title),
        density_plot(chain, vt, percorso, "density_$(stem).png"; title_str = ttl, xlab = lab, level = level, gen_pdf = gen_pdf, flag_title = flag_title),
        acf_plot(chain, percorso, "acf_$(stem).png"; title_str = ttl, gen_pdf = gen_pdf, flag_title = flag_title),
    ]
end

# ================================================================
# [HIDDEN STATES]
# ================================================================

# OK
function count_transitions(u::Vector{Int64}, M::Int64, percorso::String, filename::String; title_str::String = "Transition counts", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    u         : Sequenza degli stati (lunghezza T).
    M         : Numero massimo di componenti.
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF quadrato con lo stesso nome se gen_pdf).
    title_str : Titolo (solo se flag_title).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: conteggi u_t -> u_{t+1}; la diagonale (permanenze) è in grigio, la scala dei colori riguarda solo i cambi di regime.
    """
    _np_set!(gen_pdf, flag_title)

    Mat = zeros(Int64, M, M)
    for i in 1:(length(u) - 1)
        Mat[u[i], u[i+1]] += 1
    end
    K_used   = sort(unique(u))
    mat_out  = Mat[K_used, K_used]
    K        = length(K_used)
    path_png = joinpath(percorso, filename)

    R"""
    np_open($path_png, width = 750, height = 700)
    np_mar(right = 6.5)
    K   <- $K
    mo  <- matrix($mat_out, nrow = K)
    lab <- $K_used
    z   <- mo
    diag(z) <- NA
    zmax <- max(c(1, z), na.rm = TRUE)
    cols <- np_seq(100)
    image(1:K, 1:K, t(z[K:1, , drop = FALSE]), col = cols, zlim = c(0, zmax), axes = FALSE,
          xlab = "To regime", ylab = "From regime", main = np_main($title_str))
    for (i in 1:K) rect(i - 0.5, K - i + 0.5, i + 0.5, K - i + 1.5, col = "grey85", border = NA)
    axis(1, at = 1:K, labels = lab, tick = FALSE)
    axis(2, at = 1:K, labels = rev(lab), tick = FALSE, las = 1)
    for (i in 1:K) {
        for (j in 1:K) {
            v  <- mo[i, j]
            tc <- if (i == j || v / zmax > 0.6) "black" else "white"
            text(j, K - i + 1, labels = v, col = tc, cex = 1.1, font = 2)
        }
    }
    box()
    np_colorbar(c(0, zmax), cols, "Number of switches")
    np_close($path_png, width = np_cfg[["pdf_w"]], height = 0.93 * np_cfg[["pdf_w"]])
    """

    return path_png
end

# OK
function plot_N_k_chain_heatmap(Chain_N_k::Matrix{Int64}, percorso::String, filename::String; title_str::String = "Occupancy of each component along the chain", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    Chain_N_k : Matrice M x S, Chain_N_k[k, s] = osservazioni assegnate a k all'iterazione s.
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str : Titolo (solo se flag_title).

    OUTPUT:
    path_png : Percorso del PNG.
    """
    _np_set!(gen_pdf, flag_title)
    path_png = joinpath(percorso, filename)

    R"""
    np_open($path_png, width = 1200, height = 600)
    np_mar(right = 6.5)
    Z <- $Chain_N_k
    image(1:ncol(Z), 1:nrow(Z), t(Z), col = np_seq(100), useRaster = TRUE, axes = FALSE,
          xlab = "MCMC sample", ylab = "Component k", main = np_main($title_str))
    axis(1)
    axis(2, at = 1:nrow(Z), las = 1)
    box()
    np_colorbar(range(Z), np_seq(100), "Number of observations")
    np_close($path_png)
    """

    return path_png
end

# OK
function plot_u_chain_heatmap(Chain_u::Matrix{Int64}, percorso::String, filename::String; title_str::String = "Allocation of each time step along the chain", order_idx::Union{Vector{Int64}, Nothing} = nothing, ylab::String = "Time t", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    Chain_u   : Matrice T x S, Chain_u[t, s] = regime assegnato al tempo t all'iterazione s.
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str : Titolo (solo se flag_title).
    order_idx : Permutazione opzionale delle righe (es. ordinamento per regime vero).
    ylab      : Etichetta dell'asse y (es. "Time index (sorted by true regime)" se si usa order_idx).

    OUTPUT:
    path_png : Percorso del PNG.

    NOTE: palette categorica (un colore per regime) con legenda esatta.
    """
    _np_set!(gen_pdf, flag_title)

    Chain_u_plot = order_idx === nothing ? Chain_u : Chain_u[order_idx, :]
    path_png     = joinpath(percorso, filename)

    R"""
    np_open($path_png, width = 1400, height = 600)
    np_mar(right = 8)
    U    <- $Chain_u_plot
    st   <- np_states(as.vector(U))
    n_st <- length(st[["states"]])
    I    <- matrix(match(U, st[["states"]]), nrow = nrow(U))
    image(1:ncol(I), 1:nrow(I), t(I), col = st[["col"]], breaks = seq(0.5, n_st + 0.5, by = 1), useRaster = TRUE,
          xlab = "MCMC sample", ylab = $ylab, main = np_main($title_str))
    box()
    np_legend_out(legend = paste0("Regime ", st[["states"]]), fill = st[["col"]], border = NA)
    np_close($path_png)
    """

    return path_png
end

# OK
function scatter_gini_threshold(y::Vector{Vector{Float64}}, gini_u::Vector{Float64}, percorso::String, filename_prefix::String; n_subdiv::Int64 = 10, lab1::String = "italic(s)[1]", lab2::String = "italic(s)[2]", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    Genera fino a n_subdiv scatter delle posizioni con soglia crescente sul Gini index (quantili k/n_subdiv,
    duplicati rimossi tenendo l'ultimo percentile che genera ciascuna soglia). Punti con Gini > soglia: incerti
    (triangoli vermigli); altrimenti certi (cerchi grigi). Dimensione dei punti crescente con il Gini.

    INPUT:
    y               : Posizioni (T-vettori 2-dim).
    gini_u          : Gini index per osservazione (lunghezza T).
    percorso        : Cartella di salvataggio.
    filename_prefix : Prefisso dei file (filename_prefix_pct_XX.png).
    n_subdiv        : Numero massimo di soglie.
    lab1, lab2      : Etichette degli assi (plotmath ammesso).

    OUTPUT:
    paths_png : Percorsi dei PNG.
    """
    _np_set!(gen_pdf, flag_title)

    T  = length(y)
    y1 = [y[i][1] for i in 1:T]
    y2 = [y[i][2] for i in 1:T]

    percentili = [i / n_subdiv for i in 1:n_subdiv]
    soglie     = unique([quantile(gini_u, p) for p in percentili])
    percentili = percentili[end-length(soglie)+1:end]
    cex_vals   = gini_u .+ 0.2

    paths = String[]
    for (soglia, pct_lbl) in zip(soglie, percentili)

        unc       = gini_u .> soglia
        n_unc     = count(unc)
        pct_int   = round(Int, 100 * pct_lbl)
        title_str = "Gini index: threshold at the $(pct_int)th percentile ($(_fmt(soglia)))"
        leg_inc   = "Uncertain (Gini > $(_fmt(soglia))): $(n_unc)"
        leg_cer   = "Certain (Gini <= $(_fmt(soglia))): $(T - n_unc)"
        path_png  = joinpath(percorso, "$(filename_prefix)_pct_$(lpad(pct_int, 2, '0')).png")

        R"""
        np_open($path_png, width = 800, height = 800)
        y1  <- $y1
        y2  <- $y2
        unc <- $unc
        cx  <- $cex_vals
        plot(y1, y2, type = "n", asp = 1, xlab = np_lab($lab1), ylab = np_lab($lab2), main = np_main($title_str))
        points(y1[!unc], y2[!unc], pch = 16, cex = cx[!unc], col = adjustcolor("grey30", alpha.f = 0.6))
        points(y1[unc],  y2[unc],  pch = 17, cex = cx[unc],  col = np_col_true)
        legend("topright", legend = c($leg_inc, $leg_cer), pch = c(17, 16), col = c(np_col_true, "grey30"), pt.cex = 1.3,
               bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
        np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]])
        """

        push!(paths, path_png)
    end

    return paths
end

# ================================================================
# [DWELL TIME]
# ================================================================

# OK
function plot_dwell_times(u::Vector{Int64}, percorso::String, filename::String; title_str::String = "Sojourn-time distribution", style::String = "survival", drop_censored::Bool = true, gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    INPUT:
    u             : Sequenza degli stati (lunghezza T).
    percorso      : Cartella di salvataggio.
    filename      : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str     : Titolo (solo se flag_title).
    style         : "survival" → P(D >= d) empirica per regime, asse y logaritmico (geometrica = retta);
                    "hist"     → un pannello di frequenze relative per regime.
    drop_censored : true → esclude il primo soggiorno (censurato a sinistra) e l'ultimo (censurato a destra).

    OUTPUT:
    path_png : Percorso del PNG.
    """
    _np_set!(gen_pdf, flag_title)

    # Episodi (sequenze massimali) di u: stato e durata; il primo e l'ultimo sono censurati
    T         = length(u)
    ep_states = Int64[]
    ep_dwells = Int64[]
    t_s       = 1
    for t in 2:(T + 1)
        if t > T || u[t] != u[t_s]
            censored = (t_s == 1) || (t > T)
            if !(drop_censored && censored)
                push!(ep_states, u[t_s])
                push!(ep_dwells, t - t_s)
            end
            t_s = t
        end
    end

    path_png = joinpath(percorso, filename)

    if isempty(ep_dwells)
        R"""
        np_open($path_png)
        plot.new()
        title(main = np_main($title_str))
        text(0.5, 0.5, "No complete sojourns available", cex = 1.0)
        np_close($path_png)
        """
        return path_png
    end

    R"""
    np_open($path_png)
    eps  <- $ep_states
    epd  <- $ep_dwells
    st   <- np_states(eps)
    n_st <- length(st[["states"]])
    dmax <- max(epd)
    n_ep <- tabulate(st[["idx"]], n_st)
    m_ep <- sapply(seq_len(n_st), function(i) mean(epd[st[["idx"]] == i]))

    if ($style == "survival") {
        plot(NULL, xlim = c(1, dmax), ylim = c(min(1 / n_ep), 1), log = "y",
             xlab = "Sojourn length d", ylab = "P(D >= d)", main = np_main($title_str))
        for (i in seq_len(n_st)) {
            dw <- epd[st[["idx"]] == i]
            d  <- seq_len(max(dw))
            s  <- vapply(d, function(x) mean(dw >= x), numeric(1))
            lines(d, s, type = "s", col = st[["col"]][i], lty = st[["lty"]][i], lwd = 2.2)
        }
        legend("topright", legend = paste0("Regime ", st[["states"]], " (", n_ep, " sojourns, mean ", round(m_ep, 1), ")"),
               col = st[["col"]], lty = st[["lty"]], lwd = 2.2, cex = 0.9,
               bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
        np_close($path_png)
    } else {
        n_col <- ceiling(sqrt(n_st))
        n_row <- ceiling(n_st / n_col)
        par(mfrow = c(n_row, n_col), mar = c(4, 4, 2.2, 0.8), oma = c(0, 0, if (isTRUE(np_cur[["title"]])) 2 else 0, 0))
        for (i in seq_len(n_st)) {
            dw   <- epd[st[["idx"]] == i]
            tab  <- tabulate(dw, dmax) / length(dw)
            mids <- barplot(tab, space = 0, col = adjustcolor(st[["col"]][i], alpha.f = 0.6), border = st[["col"]][i],
                            xlab = "Sojourn length", ylab = "Relative frequency")
            at <- pretty(seq_len(dmax))
            at <- at[at >= 1 & at <= dmax]
            axis(1, at = mids[at], labels = at)
            title(main = paste0("Regime ", st[["states"]][i], " (", n_ep[i], " sojourns)"), cex.main = 1.0, font.main = 1)
        }
        if (isTRUE(np_cur[["title"]])) mtext($title_str, side = 3, outer = TRUE, line = 0.5, font = 2, cex = 1.1)
        np_close($path_png, height = 0.75 * np_cfg[["pdf_w"]] * n_row / n_col)
    }
    """

    return path_png
end

# ================================================================
# [MISSING DATA RECONSTRUCTION]
# ================================================================

# OK
function missing_reconstruction_scatter(true_vals::Vector{Float64}, chain::Matrix{Float64}, percorso::String, filename::String; label::String = "value", title_str::String = "Reconstruction of missing values", level::Float64 = 0.95, gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    Confronta, per un insieme di componenti mancanti (osservazioni y o covariate x/z), il valore vero con la
    ricostruzione a posteriori (media + intervallo di credibilità): parity plot "vero vs stimato" con barre
    verticali e bisettrice y = x.

    INPUT:
    true_vals : n_miss-vettore dei valori veri.
    chain     : Matrice n_miss x S dei campioni MCMC (riga i = componente i di true_vals).
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF quadrato con lo stesso nome se gen_pdf).
    label     : Nome della quantità (es. "y[1]"), usato nelle etichette degli assi.
    title_str : Titolo (solo se flag_title).
    level     : Livello dell'intervallo di credibilità.

    OUTPUT:
    NamedTuple con:
      rmse     : RMSE tra media a posteriori e valore vero.
      coverage : Frazione di componenti con valore vero dentro l'IC.
      path_png : Percorso del PNG.

    NOTE: punti coperti = cerchi blu; non coperti = triangoli vermigli.
    """
    _np_set!(gen_pdf, flag_title)

    n_miss   = length(true_vals)
    @assert size(chain, 1) == n_miss "chain deve avere una riga per ciascun elemento di true_vals"
    path_png = joinpath(percorso, filename)

    if n_miss == 0
        R"""
        np_open($path_png, width = 800, height = 800)
        plot.new()
        title(main = np_main($title_str))
        text(0.5, 0.5, "No missing values", cex = 1.0)
        np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]])
        """
        return (rmse = NaN, coverage = NaN, path_png = path_png)
    end

    post_mean  = vec(mean(chain, dims = 2))
    post_lower = vec(mapslices(v -> quantile(v, (1 - level) / 2),     chain, dims = 2))
    post_upper = vec(mapslices(v -> quantile(v, 1 - (1 - level) / 2), chain, dims = 2))

    rmse     = sqrt(mean((post_mean .- true_vals).^2))
    covered  = Vector{Bool}((true_vals .>= post_lower) .& (true_vals .<= post_upper))
    coverage = mean(covered)

    level_pct = round(Int, 100 * level)
    leg_lab   = ["Inside $(level_pct)% CI: $(count(covered))", "Outside $(level_pct)% CI: $(n_miss - count(covered))",
                 "RMSE = " * _fmt(rmse), "Coverage = " * _fmt(round(100 * coverage, digits = 1)) * "%", "n = $(n_miss)"]
    xlab_str  = _ascii(label) * ": true value"
    ylab_str  = _ascii(label) * ": posterior mean"

    R"""
    np_open($path_png, width = 800, height = 800)
    tv <- $true_vals
    pm <- $post_mean
    lo <- $post_lower
    up <- $post_upper
    cv <- $covered
    rng <- range(c(tv, lo, up), finite = TRUE)
    pad <- if (diff(rng) > 0) 0.05 * diff(rng) else 1
    lim <- rng + c(-pad, pad)
    plot(NULL, xlim = lim, ylim = lim, asp = 1, xlab = $xlab_str, ylab = $ylab_str, main = np_main($title_str))
    abline(a = 0, b = 1, col = np_col_ref, lty = 2, lwd = 1.5)
    segments(tv, lo, tv, up, lwd = 1,
             col = ifelse(cv, adjustcolor(np_col_est, alpha.f = 0.35), adjustcolor(np_col_true, alpha.f = 0.6)))
    points(tv[cv],  pm[cv],  pch = 16, cex = 0.8, col = adjustcolor(np_col_est, alpha.f = 0.8))
    points(tv[!cv], pm[!cv], pch = 17, cex = 0.9, col = np_col_true)
    legend("topleft", legend = $leg_lab, pch = c(16, 17, NA, NA, NA), col = c(np_col_est, np_col_true, NA, NA, NA),
           pt.cex = 1.2, bg = adjustcolor("white", alpha.f = 0.85), box.col = NA, cex = 0.9)
    np_close($path_png, width = np_cfg[["pdf_w"]], height = np_cfg[["pdf_w"]])
    """

    return (rmse = rmse, coverage = coverage, path_png = path_png)
end

# OK
function missing_classification_barplot(group_labels::Vector{String}, n_correct::Vector{Int64}, n_total::Vector{Int64}, percorso::String, filename::String; title_str::String = "Classification accuracy by missingness group", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)
    """
    Confronta il tasso di corretta classificazione (minVI dopo il mapping stimato -> vero) tra gruppi di istanti
    temporali, tipicamente osservati vs con qualche componente mancante (y, x, z).

    INPUT:
    group_labels : Nomi dei gruppi.
    n_correct    : Istanti correttamente classificati per gruppo (stesso ordine).
    n_total      : Istanti totali per gruppo; n_total = 0 → barra "N/A".
    percorso     : Cartella di salvataggio.
    filename     : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str    : Titolo (solo se flag_title).

    OUTPUT:
    path_png : Percorso del PNG.
    """
    _np_set!(gen_pdf, flag_title)
    @assert length(group_labels) == length(n_correct) == length(n_total) "group_labels, n_correct, n_total devono avere la stessa lunghezza"

    pct      = [t > 0 ? 100 * c / t : NaN for (c, t) in zip(n_correct, n_total)]
    pct_lab  = [isnan(p) ? "N/A" : _fmt(round(p, digits = 1)) * "%" for p in pct]
    pct_plot = [isnan(p) ? 0.0 : p for p in pct]
    names_r  = [_ascii(g) * "\nn = $(t)" for (g, t) in zip(group_labels, n_total)]
    path_png = joinpath(percorso, filename)

    R"""
    np_open($path_png, width = 900, height = 600)
    np_mar()
    par(mar = par("mar") + c(1.5, 0, 0, 0))
    bp <- barplot($pct_plot, names.arg = $names_r, col = adjustcolor(np_col_est, alpha.f = 0.6), border = np_col_est,
                  ylim = c(0, 110), axes = FALSE, ylab = "Correctly classified time steps (%)", main = np_main($title_str))
    axis(2, at = seq(0, 100, by = 20), las = 1)
    text(bp, $pct_plot, labels = $pct_lab, pos = 3, cex = 0.95)
    np_close($path_png)
    """

    return path_png
end

# ================================================================
# [R_HAT]
# ================================================================

# OK
function gelman_rubin(chains::Vector{Vector{Float64}})

    if length(chains) < 2 
        return NaN
    end

    ns = length.(chains)       # lunghezza di ogni catena
    m  = length(chains)        # numero di catene
    n_mean = mean(ns)          # lunghezza media - usata per scalare B

    # Varianza within: media pesata delle varianze interne
    # Peso proporzionale a (n_i - 1) come nello stimatore classico
    W_num = sum((ns[i] - 1) * var(chains[i]) for i in 1:m)
    W_den = sum(ns[i] - 1 for i in 1:m)
    W_den > 0 || return NaN
    W = W_num / W_den

    W > 0 || return NaN

    # Medie delle catene
    chain_means = mean.(chains)
    grand_mean  = sum(ns[i] * chain_means[i] for i in 1:m) / sum(ns)

    # Varianza between: pesata per la lunghezza di ogni catena
    B = sum(ns[i] * (chain_means[i] - grand_mean)^2 for i in 1:m) / (m - 1)

    # Stimatore della varianza marginale
    var_hat = (1 - 1/n_mean) * W + B / n_mean

    if var_hat < 0 
        return NaN
    end

    return sqrt(var_hat / W)

end

# ================================================================
# [FOR AGGREGATE ANALYSIS]
# ================================================================

# OK
function extract_scenario_key_agg(folder_name::String)
    # AGG_s21_T2000_M12_K4_l3_it3k_2chains_011
    # → T2000_M12_K4_l3_it3k_2chains_011
    m = match(r"^AGG_s\d+_(.+)$", folder_name)
    if m === nothing 
        return nothing
    end
    return m[1]
end

# OK
function famiglia_di(key::String)::String
    """
    INPUT:
    key : Stringa che identifica un parametro nel dizionario CATENE/RHAT/ESS
          (e.g. "μ_1", "β_2", "α_1", "1mρτμ_2").
 
    OUTPUT:
    Famiglia di appartenenza del parametro, es. "μ_3" → "μ", "β_2" → "β[2]", "1mρτμ_1" → "1mρτμ[1]". Stringa vuota se la chiave non è riconosciuta.
    I prefissi composti vanno controllati prima di quelli semplici: "1mρτμ_" prima di "1mρτ_" e "1mρμ_" per evitare match parziali.
    """
    # Prodotti composti - da controllare PRIMA dei parametri base
    if startswith(key, "1mρτμ_")
        mm = match(r"_(\d+)$", key)
        mm === nothing && return ""
        return "1mρτμ[$(mm[1])]"
    end
    if startswith(key, "1mρτ_")
        return "1mρτ"
    end
    if startswith(key, "1mρμ_")
        mm = match(r"_(\d+)$", key)
        mm === nothing && return ""
        return "1mρμ[$(mm[1])]"
    end
    if startswith(key, "τμ_")
        mm = match(r"_(\d+)$", key)
        mm === nothing && return ""
        return "τμ[$(mm[1])]"
    end
    if startswith(key, "ρη_")
        mm = match(r"_(\d+)$", key)
        mm === nothing && return ""
        return "ρη[$(mm[1])]"
    end
    # η in coordinate polari
    if startswith(key, "absη_")
        return "absη"
    end
    if startswith(key, "argη_")
        return "argη"
    end
    # Parametri base
    if startswith(key, "μ_") 
        return "μ"
    end
    if startswith(key, "η_") 
        return "η"
    end
    if startswith(key, "ρ_") 
        return "ρ"
    end
    if startswith(key, "τ_") 
        return "τ"
    end
    if startswith(key, "Σ_") 
        return "Σ"
    end
    if startswith(key, "β_")
        mm = match(r"_(\d+)$", key)
        mm === nothing && return ""
        return "β[$(mm[1])]"
    end
    if startswith(key, "α_")
        mm = match(r"_(\d+)$", key)
        mm === nothing && return ""
        return "α[$(mm[1])]"
    end
    return ""
end

# OK
function _key_state(key::String)::Union{Int, Nothing}
    """
    INPUT:
    key : Chiave di CATENE/BIAS/… (es. "μ_2_1", "α_1_3_2", "1mρτμ_4_2").

    OUTPUT:
    Lo stato (etichetta vera) a cui la chiave si riferisce: il primo intero dopo il prefisso; nothing se assente.
    """
    m = match(r"^[^_]+_(\d+)", key)
    return m === nothing ? nothing : parse(Int, m[1])
end

# OK
function is_identified(key::String, true_vals::AbstractDict)::Bool
    """
    INPUT:
    key       : Chiave di un parametro (cfr. famiglia_di).
    true_vals : TRUE_VALS di UN dataset (serve "ρ_k" dello stato della chiave).

    OUTPUT:
    false se la componente non è identificata dai dati, dato il ρ vero del suo stato:
      - ρ_true = 0 (BRW): η e ρ (ρ è all'estremo: si valuta a parte con P(atomo corretto));
      - ρ_true = 1 (CRW): μ, τ, τμ e ρ.
    I prodotti (1-ρ)μ, (1-ρ)τ, (1-ρ)τμ e ρη restano: valgono 0 e sono identificati. Σ, β e i contrasti di α
    sono sempre identificati. true se ρ_true non è disponibile.
    """
    k = _key_state(key)
    k === nothing && return true
    ρt = Float64(get(true_vals, "ρ_$(k)", NaN))
    isnan(ρt) && return true
    fam = famiglia_di(key)
    if ρt == 0.0
        return !(fam in ("η", "ρ", "absη", "argη"))
    elseif ρt == 1.0
        return !(fam in ("μ", "τ", "ρ") || startswith(fam, "τμ"))
    end
    return true
end

# OK
function ascii_fam(l::String)::String
    """
    INPUT:
    l : Stringa Unicode che identifica una famiglia di parametri (e.g. "β[1]", "μ", "Σ").
 
    OUTPUT:
    Stringa ASCII equivalente, compatibile con i nomi di variabili R
    (e.g. "beta_int", "mu", "Sigma"). Usata per produrre etichette grafiche
    sicure da passare tramite RCall.
    """
    return replace(l,
        "β[1]"=>"beta_int", "β[2]"=>"beta_dwell", "β[3]"=>"beta_cov",
        "α[1]"=>"alpha_int", "α[2]"=>"alpha_cov",
        "τμ[1]"=>"taumu1",   "τμ[2]"=>"taumu2",
        "1mρμ[1]"=>"1mrhomu1",   "1mρμ[2]"=>"1mrhomu2",
        "1mρτμ[1]"=>"1mrhotaumu1", "1mρτμ[2]"=>"1mrhotaumu2",
        "ρη[1]"=>"rhoeta1",  "ρη[2]"=>"rhoeta2",
        "1mρτ"=>"1mrhotau",
        "μ"=>"mu", "η"=>"eta", "Σ"=>"Sigma",
        "ρ"=>"rho", "τ"=>"tau", "β"=>"beta", "α"=>"alpha", "-"=>"-")
end

# OK
function find_individual_run_folders(seed::Int, agg_folder_name::String, base_out::String)::Vector{String}
    """
    INPUT:
    seed            : Seed del dataset (intero), e.g. 21.
    agg_folder_name : Nome della cartella AGG_ di riferimento, e.g. "AGG_s21_T2000_M12_K4_it3k_2chains_011".
    base_out        : Percorso base della cartella degli output individuali (tipicamente NP_NH_HSMM_outs/).

    OUTPUT:
    Vettore ordinato di nomi di cartella (relative a base_out) corrispondenti
    alle singole run dello stesso scenario e seed. Il core stabile è ottenuto
    rimuovendo dal nome AGG_ il prefisso "AGG_s{seed}_" e il token "Nchains_",
    quindi cercando le cartelle "s{seed}_*{core}*" in base_out.
    Restituisce un vettore vuoto se il formato di agg_folder_name non è
    riconoscibile o se non viene trovata nessuna cartella.
    """
    m = match(r"^AGG_s\d+_(.+)$", agg_folder_name)
    
    # m è un oggetto RegexMatch, non un vettore.
    # Ha due parti:
    # m.match - l'intera stringa che ha fatto match: "AGG_s21_T2000_M12_K4_it3k_2chains_011"
    # m[1]: il contenuto del primo gruppo catturato dalle parentesi (.+): "T2000_M12_K4_it3k_2chains_011"
    
    if m === nothing 
        return String[]
    end

    rest           = m[1]
    # Rimuove la parte "2chains_"
    rest_no_chains = replace(rest, r"\d+chains_" => "")

    # Aggiunge underscore ai lati per evitare match parziali: stable_core = "_T2000_M12_K4_it3k_011_"
    stable_core    = "_" * rest_no_chains * "_"
    prefix         = "s$(seed)_"

    # Legge tutte le cartelle in base_out e tiene solo quelle che soddisfano tre condizioni simultaneamente:
    # isdir(...) - è una cartella, non un file
    # startswith(f, "s3_") - inizia con il seed giusto
    # contains(f, "_T2000_M12_K4_it3k_011_") - contiene il core dello scenario
    return sort(filter(f -> isdir(joinpath(base_out, f)) && startswith(f, prefix) && contains(f, stable_core), readdir(base_out)))
    
end

# OK
function multi_dataset_analysis_pdf(scenario_key::String, percorso_agg::String, N_dataset::Int, K_true_agg::Union{Int, Nothing}, K_est_moda::Union{Int, Nothing}, K_est_pct_correct::Float64, K_out_pool::Vector{Int}, C_out_pool::Vector{Int}, N_k_out_pool::Matrix{Int64}, SCALARI_mean_agg::Dict{String, Float64}, SCALARI_std_agg::Dict{String, Float64}, SCALARI_vec_agg::Dict{String, Vector{Float64}}, N_agg_SCALARI::Dict{String, Int}, RMSE_agg::Dict{String, Float64}, MAE_agg::Dict{String, Float64}, ERR_agg::Dict{String, Vector{Float64}}, SNR_agg::Dict{String, Float64}, MODE_agg::Dict{String, Float64}, N_agg_BIAS::Dict{String, Int}, Coverage_agg::Dict{String, Float64}, Width_agg::Dict{String, Float64}, Width_q05_agg::Dict{String, Float64}, Width_q25_agg::Dict{String, Float64}, Width_q50_agg::Dict{String, Float64}, Width_q75_agg::Dict{String, Float64}, Width_q95_agg::Dict{String, Float64}, ZeroCov_agg::Dict{String, Float64}, N_agg_IC::Dict{String, Int}, QV_agg::Dict{String, Vector{Float64}}, N_agg_Qv::Dict{String, Int}, ESS_min_agg::Dict{String, Float64}, ESS_ic_agg::Dict{String, Vector{Float64}}, ESS_vec_agg::Dict{String, Vector{Float64}}, N_agg_Ess::Dict{String, Int}, RHAT_ic_agg::Dict{String, Vector{Float64}}, RHAT_worst_agg::Dict{String, Float64}, N_agg_RHAT::Dict{String, Int}, FAM_labels::Vector{String}, FAM_ncomp::Vector{Int}, FAM_zbias::Vector{Float64}, FAM_cov::Vector{Float64}, FAM_ess_min::Vector{Float64}, FAM_rhat_max::Vector{Float64}, FAM_pit_vals::Vector{Vector{Float64}}, FAM_zb_lab::Vector{Vector{String}}, FAM_zb_val::Vector{Vector{Float64}}; MEAN_agg::Dict{String, Float64} = Dict{String, Float64}(), id_summary::Union{Nothing, NamedTuple} = nothing, atom_summary::Union{Nothing, NamedTuple} = nothing, scenario_info::String = "", rope_summary::Union{Nothing, NamedTuple} = nothing, sm_summary::Union{Nothing, NamedTuple} = nothing, extra_tables::Vector = NamedTuple[])
    """
    Report PDF multi-dataset di uno scenario (diagnostica interna, sempre con titoli).

    INPUT (posizionali): invariati rispetto alla versione precedente (cfr. aggregate_post_AM.jl).
    INPUT (keyword):
    MEAN_agg      : Media tra dataset delle medie a posteriori (affiancata alla moda nelle tabelle).
    id_summary    : NamedTuple (labels, ncomp, rmse, cov, wq05, wq50, wq95, essmin, essq05, essq50, rhat) con la
                    sintesi per famiglia sulle SOLE componenti identificate (cfr. is_identified); nothing = pagina omessa.
    atom_summary  : NamedTuple (labels, atom, prob, prob_min, n) con P(rho = atomo vero) per i rho veri in {0, 1}.
    scenario_info : Riga descrittiva dello scenario (flag), mostrata nel frontespizio e nella sintesi finale.
    rope_summary  : NamedTuple (fam, gruppo, n, coll, rel, ind, p0, nota); per il dwell-time P0 è calcolata su Δ = ψ · E[D] con la classificazione dei coefficienti horseshoe
                    secondo la regola ROPE (cfr. rope_prob, rope_classe); nothing = pagina omessa.
    sm_summary    : NamedTuple (livello, vero, n, map_ok, p_vero) con il recupero del sottomodello (cfr. sottomodello_draws).
    extra_tables  : Tabelle aggiuntive, una pagina ciascuna: NamedTuple (main, header, cols, sub) con header e cols[j] vettori di
                    stringhe (una per riga); usate per il criterio predittivo sulla KL (regola di Bernardo).

    OUTPUT:
    pdf_path : Percorso del PDF.

    NOTE: un'unica sessione di disegno su un device PDF; le pagine per famiglia sono disegnate in un ciclo Julia
          (nessuna variabile globale R per famiglia). Il device viene chiuso anche in caso di errore.
    """
    mkpath(percorso_agg)
    pdf_path = replace(joinpath(percorso_agg, scenario_key * "_$(N_dataset)ds_multi.pdf"), "\\" => "/")

    keys_by_prefix(dict, prefix) = sort([k for k in keys(dict) if startswith(k, prefix * "_")])
    vget(d, k)                   = get(d, k, Float64[])

    # Scalari globali
    K_est_vec   = vget(SCALARI_vec_agg, "K_est")
    ARI_vec     = vget(SCALARI_vec_agg, "ARI")
    CCE_vec     = vget(SCALARI_vec_agg, "CCE")
    hell_vec    = vget(SCALARI_vec_agg, "Hellinger_mean")
    hell_q025   = vget(SCALARI_vec_agg, "Hellinger_q025")
    hell_q975   = vget(SCALARI_vec_agg, "Hellinger_q975")
    gap_vec     = vget(SCALARI_vec_agg, "gap_per_t")
    lppd_vec    = vget(SCALARI_vec_agg, "ELPD_per_t")
    K_true_r    = K_true_agg === nothing ? -1 : K_true_agg
    K_moda_r    = K_est_moda === nothing ? -1 : K_est_moda
    hell_K_keys = sort([k for k in keys(SCALARI_vec_agg) if startswith(k, "Hellinger_mean_K")])
    hell_K_vals = [SCALARI_vec_agg[k] for k in hell_K_keys]
    hell_K_labs = [replace(k, "Hellinger_mean_" => "") for k in hell_K_keys]

    ppc_keys  = ["sl_mean", "sl_sd", "sl_q50", "sl_q95", "sl_acf1", "ta_R", "ta_mean_dir"]
    ppc_names = ["Mean step length", "SD of step length", "Median step length", "95th pct of step length",
                 "Lag-1 ACF of step length", "Mean resultant length (TA)", "Mean direction (TA)"]
    ppc_pB    = [vget(SCALARI_vec_agg, "PPC_pB_$(k)") for k in ppc_keys]
    ppc_z     = [vget(SCALARI_vec_agg, "PPC_z_$(k)")  for k in ppc_keys]
    W1_vecs   = [vget(SCALARI_vec_agg, "PPC_W1_sl"), vget(SCALARI_vec_agg, "PPC_W1_nsd"), vget(SCALARI_vec_agg, "PPC_W1_ta")]

    # Metriche per cluster vero
    clu_metrics = ["Precision", "Recall", "F1", "MCC", "Gini_medio"]
    clu_names   = ["Precision", "Recall", "F1 score", "Matthews correlation", "Mean Gini index"]

    # Scalari computazionali
    comp_keys  = filter(k -> haskey(SCALARI_vec_agg, k), ["time_s", "alloc_K", "memory_GiB", "r_Split", "r_Merge", "r_Birth", "r_Death", "r_u_MH", "r_ρ_MH", "r_φ0_MH", "r_missing_MH", "r_missing_cov_MH"])
    comp_names = _ascii.(comp_keys)
    comp_vals  = [SCALARI_vec_agg[k] for k in comp_keys]

    title_main = "Multi-dataset report: " * _ascii(scenario_key)
    info_r     = _ascii(scenario_info)

    R"""
    np_mdev <- -1
    if (np_has_cairo) cairo_pdf($pdf_path, width = 16, height = 10, onefile = TRUE) else pdf($pdf_path, width = 16, height = 10, onefile = TRUE, useDingbats = FALSE)
    np_mdev <- dev.cur()
    """

    try

        # ==============================================================
        # HELPER R + PAGINE GLOBALI
        # ==============================================================
        R"""
        ND <- $N_dataset
        f3 <- function(x) ifelse(is.finite(x), as.character(signif(x, 3)), "NA")
        f4 <- function(x) ifelse(is.finite(x), as.character(signif(x, 4)), "NA")
        col_ok   <- "#009E73"
        col_warn <- "#E69F00"
        col_bad  <- "#D55E00"

        safe_hist <- function(x, main, xlab, ref = NULL, breaks = 30, xlim = NULL, sub = NULL) {
            x <- x[is.finite(x)]
            if (length(x) < 2) {
                plot.new()
                title(main = paste0(main, " (insufficient data)"))
                return(invisible(NULL))
            }
            if (is.null(xlim)) {
                xlim <- range(c(x, ref), finite = TRUE)
                xlim <- xlim + c(-0.04, 0.04) * max(diff(xlim), 1e-8)
            }
            hist(x, main = main, xlab = xlab, ylab = "Density", col = adjustcolor(np_col_est, alpha.f = 0.55),
                 border = "white", freq = FALSE, breaks = breaks, xlim = xlim)
            if (!is.null(ref)) abline(v = ref, col = np_col_true, lwd = 2, lty = 2)
            if (is.null(sub)) sub <- paste0("mean = ", f4(mean(x)), "   sd = ", f4(sd(x)), "   n = ", length(x), "/", ND)
            mtext(sub, side = 3, line = 0.2, cex = 0.7, col = "grey25")
        }

        draw_table <- function(main, header, cols, colors = NULL, cex = 0.72, sub = NULL) {
            par(mfrow = c(1, 1), mar = c(1, 1, 3.5, 1))
            plot.new()
            title(main = main, cex.main = 1.25, font.main = 2)
            if (!is.null(sub)) mtext(sub, side = 3, line = 0.3, cex = 0.8, col = "grey30")
            nc <- length(header)
            nr <- length(cols[[1]])
            x  <- seq(0.5 / nc, 1 - 0.5 / nc, length.out = nc)
            y0 <- 0.96
            dy <- min(0.06, 0.92 / (nr + 1))
            text(x, y0, header, font = 2, cex = cex + 0.06)
            abline(h = y0 - dy / 2, col = "grey60")
            for (i in seq_len(nr)) {
                for (j in seq_len(nc)) {
                    cl <- if (is.null(colors) || is.null(colors[[j]])) "black" else colors[[j]][i]
                    text(x[j], y0 - i * dy, cols[[j]][i], cex = cex, col = cl, font = if (j == 1) 2 else 1)
                }
            }
        }

        hist_grid <- function(vals, idx, labs, main_pfx, xlab, ref = NULL, pit = FALSE, sub_fun = NULL, per_page = 9) {
            n <- length(labs)
            if (n == 0) return(invisible(NULL))
            for (pg in seq_len(ceiling(n / per_page))) {
                ii <- ((pg - 1) * per_page + 1):min(pg * per_page, n)
                nr <- ceiling(sqrt(length(ii)))
                nc <- ceiling(length(ii) / nr)
                par(mfrow = c(nr, nc), mar = c(4, 3.5, 3, 1))
                for (i in ii) {
                    safe_hist(vals[idx == i], main = paste0(main_pfx, labs[i]), xlab = xlab, ref = ref,
                              breaks = if (pit) seq(0, 1, by = 0.1) else 30, xlim = if (pit) c(0, 1) else NULL,
                              sub = if (is.null(sub_fun)) NULL else sub_fun(i))
                    if (pit) abline(h = 1, col = "grey40", lty = 2, lwd = 1.5)
                }
            }
        }

        pmf_bar <- function(v, main, xlab, v_true) {
            v <- v[is.finite(v)]
            if (length(v) < 2) {
                plot.new()
                title(main = paste0(main, " (insufficient data)"))
                return(invisible(NULL))
            }
            tb <- table(v)
            vl <- as.numeric(names(tb))
            fr <- as.numeric(tb) / sum(tb)
            it <- vl == v_true
            bp <- barplot(fr, names.arg = vl, col = ifelse(it, np_col_true, adjustcolor(np_col_est, alpha.f = 0.7)),
                          border = "grey25", ylim = c(0, 1.2 * max(fr)), las = 1, main = main, xlab = xlab,
                          ylab = "Relative frequency")
            lab <- ifelse(fr >= 0.005, paste0(round(100 * fr, 1), "%"), "")
            lab[it] <- paste0(lab[it], " (true)")
            text(bp, fr, labels = lab, pos = 3, cex = 0.85)
            mtext(paste0("n = ", length(v)), side = 3, line = 0.2, cex = 0.7, col = "grey25")
        }

        # ---------------- Frontespizio ----------------
        par(mfrow = c(1, 1), mar = c(2, 2, 2, 2))
        plot.new()
        text(0.5, 0.92, $title_main, cex = 2.0, font = 2)
        text(0.5, 0.84, $info_r, cex = 1.2, col = "grey30")
        lines_txt <- c(
            paste0("Datasets: ", ND),
            paste0("K true: ", $K_true_r, "   |   modal K estimate: ", $K_moda_r, "   |   K estimate = K true: ", round($K_est_pct_correct, 1), "%"),
            paste0("ARI: ", f3(mean($ARI_vec)), " +/- ", f3(sd($ARI_vec))),
            paste0("Co-clustering error: ", f4(mean($CCE_vec)), " +/- ", f4(sd($CCE_vec))),
            paste0("One-step-ahead Hellinger H^2: ", f4(mean($hell_vec)), " +/- ", f4(sd($hell_vec))),
            paste0("(lppd - log-lik at true parameters) / n: ", f4(mean($gap_vec)), " +/- ", f4(sd($gap_vec))))
        text(0.5, seq(0.70, 0.20, length.out = length(lines_txt)), lines_txt, cex = 1.15)

        # ---------------- K, ARI, CCE ----------------
        par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.5, 1.5))
        pmf_bar($K_est_vec, "Estimated K (minVI) across datasets", "K estimate", $K_true_r)
        safe_hist($ARI_vec, "Adjusted Rand index across datasets", "ARI", ref = 1)
        safe_hist($CCE_vec, "Co-clustering error across datasets", "CCE", ref = 0)
        plot.new()

        par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 1.5))
        pmf_bar($K_out_pool, "Posterior of K (pooled draws)", "Number of active regimes K", $K_true_r)
        pmf_bar($C_out_pool, "Posterior of C (pooled draws)", "Number of occupied regimes C", $K_true_r)

        # ---------------- Occupancy (pooled) ----------------
        Nk <- $N_k_out_pool
        par(mfrow = c(1, 1), mar = c(4.5, 4.5, 3.5, 1.5))
        if (ncol(Nk) > 0 && any(Nk > 0)) {
            keep <- which(apply(Nk, 1, max) > 0)
            Z    <- Nk[keep, , drop = FALSE]
            md   <- apply(Z, 1, function(x) as.numeric(names(which.max(table(x)))))
            mn   <- apply(Z, 1, mean)
            med  <- apply(Z, 1, median)
            boxplot(as.data.frame(t(Z)), names = keep, outline = FALSE, border = "grey30",
                    col = ifelse(med == 0, "grey85", adjustcolor(np_col_est, alpha.f = 0.6)),
                    ylim = c(0, 1.12 * max(Z)), xlab = "Component", ylab = "Number of assigned observations",
                    main = paste0("Posterior occupancy per component (pooled over ", ND, " datasets, ", ncol(Nk), " draws)"))
            points(seq_along(keep), mn, pch = 21, bg = "white", col = "black", cex = 1.2)
            mtext(paste0("mode ", md), side = 3, at = seq_along(keep), line = 0.2, cex = 0.75, col = "grey30")
            legend("topright", legend = "Posterior mean", pch = 21, pt.bg = "white", col = "black",
                   bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
        } else {
            plot.new()
            title(main = "Posterior occupancy per component (no draws)")
        }

        # ---------------- Hellinger ----------------
        par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 1.5))
        safe_hist($hell_vec, "One-step-ahead Hellinger H^2 (posterior mean)", "H^2", ref = 0)
        draw_hk <- $hell_K_labs
        plot.new()
        text(0.5, 0.90, "Hellinger H^2: summary", font = 2, cex = 1.2)
        text(0.5, c(0.75, 0.65, 0.55, 0.45),
             c(paste0("Mean: ", f4(mean($hell_vec))), paste0("SD: ", f4(sd($hell_vec))),
               paste0("Mean 2.5% quantile: ", f4(mean($hell_q025))), paste0("Mean 97.5% quantile: ", f4(mean($hell_q975)))), cex = 1.05)
        hk_vals <- $hell_K_vals
        if (length(draw_hk) > 0) {
            nr <- ceiling(sqrt(length(draw_hk)))
            nc <- ceiling(length(draw_hk) / nr)
            par(mfrow = c(nr, nc), mar = c(4, 3.5, 3, 1))
            for (i in seq_along(draw_hk)) safe_hist(hk_vals[[i]], paste0("H^2 given ", draw_hk[i]), "H^2")
        }

        # ---------------- Log-likelihood ----------------
        par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 1.5))
        safe_hist($gap_vec, "(lppd - log-lik at true parameters) per observation", "Gap per observation", ref = 0)
        safe_hist($lppd_vec, "In-sample lppd per observation", "lppd / n")

        # ---------------- PPC ----------------
        pnames <- $ppc_names
        pB     <- $ppc_pB
        zz     <- $ppc_z
        pB_m   <- sapply(pB, function(v) mean(v[is.finite(v)]))
        z_m    <- sapply(zz, function(v) mean(v[is.finite(v)]))
        draw_table("Posterior predictive checks: summary across datasets",
                   c("Statistic", "Mean P(T_rep >= T_obs)", "SD", "Mean z", "SD z", "n"),
                   list(pnames, f3(pB_m), f3(sapply(pB, function(v) sd(v[is.finite(v)]))),
                        f3(z_m), f3(sapply(zz, function(v) sd(v[is.finite(v)]))),
                        paste0(sapply(pB, function(v) sum(is.finite(v))), "/", ND)),
                   colors = list(NULL, ifelse(is.finite(pB_m) & (pB_m < 0.05 | pB_m > 0.95), col_bad, col_ok), NULL,
                                 ifelse(is.finite(z_m) & abs(z_m) > 2, col_bad, col_ok), NULL, NULL),
                   cex = 0.85)
        nr <- ceiling(sqrt(length(pnames)))
        nc <- ceiling(length(pnames) / nr)
        par(mfrow = c(nr, nc), mar = c(4, 3.5, 3, 1))
        for (i in seq_along(pnames)) {
            safe_hist(pB[[i]], paste0("p_B: ", pnames[i]), "P(T_rep >= T_obs)", breaks = seq(0, 1, by = 0.1), xlim = c(0, 1))
            abline(v = c(0.05, 0.95), col = "grey40", lty = 3)
        }
        par(mfrow = c(nr, nc), mar = c(4, 3.5, 3, 1))
        for (i in seq_along(pnames)) {
            safe_hist(zz[[i]], paste0("z: ", pnames[i]), "z-score", ref = 0)
            abline(v = c(-2, 2), col = "grey40", lty = 3)
        }
        W1 <- $W1_vecs
        par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.5, 1.5))
        safe_hist(W1[[1]], "W1 distance, step length", "W1", ref = 0)
        safe_hist(W1[[2]], "W1 distance, net squared displacement", "W1", ref = 0)
        safe_hist(W1[[3]], "Circular W1 distance, turning angle", "W1", ref = 0)
        """

        # ---------------- Metriche per cluster vero ----------------
        for (metric, mname) in zip(clu_metrics, clu_names)
            k_keys = sort([k for k in keys(SCALARI_vec_agg) if startswith(k, metric * "_")])
            isempty(k_keys) && continue
            k_vals = [SCALARI_vec_agg[k] for k in k_keys]
            k_labs = ["Regime " * replace(k, metric * "_" => "") for k in k_keys]
            R"""
            kv <- $k_vals
            kl <- $k_labs
            par(mfrow = c(1, 2), mar = c(5, 4.5, 3.5, 1.5))
            ok <- sapply(kv, function(v) sum(is.finite(v)) > 0)
            if (any(ok)) {
                boxplot(kv[ok], names = kl[ok], col = adjustcolor(np_col_est, alpha.f = 0.6), border = "grey30",
                        main = paste0($mname, " per true regime"), ylab = $mname, las = 1)
            } else {
                plot.new(); title(main = paste0($mname, " (no data)"))
            }
            plot.new()
            text(0.5, 0.92, paste0($mname, ": summary"), font = 2, cex = 1.2)
            yy <- seq(0.78, 0.15, length.out = max(length(kl), 2))[seq_along(kl)]
            text(0.5, yy, paste0(kl, ":  mean ", f3(sapply(kv, function(v) mean(v[is.finite(v)]))),
                                 ",  sd ", f3(sapply(kv, function(v) sd(v[is.finite(v)]))),
                                 ",  n ", sapply(kv, function(v) sum(is.finite(v))), "/", ND), cex = 1.0)
            """
        end

        # ---------------- Scalari computazionali ----------------
        if !isempty(comp_keys)
            R"""
            cv <- $comp_vals
            cn <- $comp_names
            for (i in seq_along(cn)) {
                if ((i - 1) %% 4 == 0) par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.5, 1.5))
                safe_hist(cv[[i]], cn[i], cn[i])
            }
            """
        end

        # ==============================================================
        # PAGINE PER FAMIGLIA DI PARAMETRI
        # ==============================================================
        param_types = ["μ", "η", "absη", "argη", "Σ", "ρ", "τ", "β", "α", "τμ", "1mρμ", "1mρτ", "1mρτμ", "ρη"]
        param_names = ["mu (attraction centre)", "eta (persistence drift)", "|eta| (drift magnitude)", "arg(eta) (drift direction, rad)", "Sigma (innovation covariance)",
                       "rho (BRW/CRW weight)", "tau (attraction strength)", "beta (hazard)", "alpha (transition, contrasts)",
                       "tau*mu", "(1-rho)*mu", "(1-rho)*tau", "(1-rho)*tau*mu", "rho*eta"]

        for (prefix, pname) in zip(param_types, param_names)

            ks = keys_by_prefix(ERR_agg, prefix)
            isempty(ks) && continue

            labs     = _ascii.(ks)
            is_coef  = prefix in ("β", "α")
            rmse_v   = [get(RMSE_agg, k, NaN) for k in ks]
            mae_v    = [get(MAE_agg,  k, NaN) for k in ks]
            mean_v   = [get(MEAN_agg, k, NaN) for k in ks]
            mode_v   = [get(MODE_agg, k, NaN) for k in ks]
            snr_v    = [get(SNR_agg,  k, NaN) for k in ks]
            nb_v     = [get(N_agg_BIAS, k, 0) for k in ks]
            cov_v    = [get(Coverage_agg, k, NaN) for k in ks]
            wid_v    = [get(Width_agg, k, NaN) for k in ks]
            wq       = [[get(d, k, NaN) for k in ks] for d in (Width_q05_agg, Width_q25_agg, Width_q50_agg, Width_q75_agg, Width_q95_agg)]
            zc_v     = [get(ZeroCov_agg, k, NaN) for k in ks]
            nic_v    = [get(N_agg_IC, k, 0) for k in ks]
            essmin_v = [get(ESS_min_agg, k, NaN) for k in ks]
            essq     = [[get(ESS_ic_agg, k, fill(NaN, 5))[q] for k in ks] for q in 1:5]
            ness_v   = [get(N_agg_Ess, k, 0) for k in ks]
            rlo_v    = [get(RHAT_ic_agg, k, [NaN, NaN])[1] for k in ks]
            rhi_v    = [get(RHAT_ic_agg, k, [NaN, NaN])[2] for k in ks]
            rw_v     = [get(RHAT_worst_agg, k, NaN) for k in ks]
            nrh_v    = [get(N_agg_RHAT, k, 0) for k in ks]
            nqv_v    = [get(N_agg_Qv, k, 0) for k in ks]

            err_vals = reduce(vcat, [vget(ERR_agg, k) for k in ks]; init = Float64[])
            err_idx  = reduce(vcat, [fill(i, length(vget(ERR_agg, k))) for (i, k) in enumerate(ks)]; init = Int[])
            qv_vals  = reduce(vcat, [vget(QV_agg, k) for k in ks]; init = Float64[])
            qv_idx   = reduce(vcat, [fill(i, length(vget(QV_agg, k))) for (i, k) in enumerate(ks)]; init = Int[])
            ess_vals = reduce(vcat, [vget(ESS_vec_agg, k) for k in ks]; init = Float64[])
            ess_idx  = reduce(vcat, [fill(i, length(vget(ESS_vec_agg, k))) for (i, k) in enumerate(ks)]; init = Int[])

            R"""
            labs <- $labs
            pn   <- $pname
            nb   <- $nb_v
            wq   <- $wq
            eq   <- $essq

            # Stima puntuale: RMSE, MAE, media e moda a posteriori (medie tra dataset), |mean|/sd
            draw_table(paste0("Point estimation: ", pn), c("Parameter", "RMSE", "MAE", "Mean of posterior means", "Mean of posterior modes", "|mean| / sd", "n"),
                       list(labs, f3($rmse_v), f3($mae_v), f3($mean_v), f3($mode_v), f3($snr_v), paste0(nb, "/", ND)))
            ev <- $err_vals
            ei <- $err_idx
            par(mfrow = c(1, 1), mar = c(8, 4.5, 3.5, 1.5))
            if (length(ev) > 0) {
                ui <- sort(unique(ei))
                boxplot(ev ~ factor(ei, levels = ui), names = labs[ui], col = adjustcolor(np_col_est, alpha.f = 0.6),
                        border = "grey30", las = 2, cex.axis = 0.75, xlab = "", ylab = "Posterior mean - true value",
                        main = paste0("Estimation error: ", pn))
                abline(h = 0, col = np_col_true, lty = 2, lwd = 1.5)
            } else {
                plot.new(); title(main = paste0("Estimation error: ", pn, " (no data)"))
            }
            hist_grid(ev, ei, labs, "Error: ", "Posterior mean - true value", ref = 0)

            # Intervalli di credibilita'
            cv <- $cov_v
            hdr <- c("Parameter", "Coverage", "Mean width", "Width quantiles [5, 25, 50, 75, 95]%")
            cls <- list(labs, paste0(f3(100 * cv), "%"), f3($wid_v),
                        paste0("[", f3(wq[[1]]), ", ", f3(wq[[2]]), ", ", f3(wq[[3]]), ", ", f3(wq[[4]]), ", ", f3(wq[[5]]), "]"))
            if ($is_coef) {
                hdr <- c(hdr, "CI includes 0")
                cls <- c(cls, list(paste0(f3(100 * $zc_v), "%")))
            }
            hdr <- c(hdr, "n")
            cls <- c(cls, list(paste0($nic_v, "/", ND)))
            cov_col <- ifelse(!is.finite(cv), "black", ifelse(cv >= 0.93 & cv <= 0.97, col_ok, col_bad))
            draw_table(paste0("95% credible intervals: ", pn), hdr, cls,
                       colors = c(list(NULL, cov_col), rep(list(NULL), length(hdr) - 2)))
            nqv <- $nqv_v
            hist_grid($qv_vals, $qv_idx, labs, "PIT: ", "PIT value", pit = TRUE,
                      sub_fun = function(i) paste0("n = ", nqv[i], "/", ND))

            # ESS
            em <- $essmin_v
            draw_table(paste0("Effective sample size: ", pn), c("Parameter", "Minimum", "[5%, 25%]", "Median", "[75%, 95%]", "n"),
                       list(labs, f3(em), paste0("[", f3(eq[[1]]), ", ", f3(eq[[2]]), "]"), f3(eq[[3]]),
                            paste0("[", f3(eq[[4]]), ", ", f3(eq[[5]]), "]"), paste0($ness_v, "/", ND)))
            hist_grid($ess_vals, $ess_idx, labs, "ESS: ", "ESS",
                      sub_fun = function(i) paste0("min ", f3(em[i]), "   median ", f3(eq[[3]][i])))

            # R-hat
            rw <- $rw_v
            diag_r <- ifelse(!is.finite(rw), "NA", ifelse(rw < 1.01, "OK", ifelse(rw < 1.05, "warn", "FAIL")))
            draw_table(paste0("R-hat across chains: ", pn), c("Parameter", "95% range across datasets", "Worst", "Diagnosis", "n"),
                       list(labs, paste0("[", f4($rlo_v), ", ", f4($rhi_v), "]"), f4(rw), diag_r, paste0($nrh_v, "/", ND)),
                       colors = list(NULL, NULL, NULL, ifelse(diag_r == "OK", col_ok, ifelse(diag_r == "warn", col_warn, ifelse(diag_r == "FAIL", col_bad, "black"))), NULL))
            """
        end

        # ==============================================================
        # SINTESI PER FAMIGLIA (TUTTE LE COMPONENTI)
        # ==============================================================
        fam_labs = ascii_fam.(FAM_labels)
        pit_flat = reduce(vcat, FAM_pit_vals; init = Float64[])
        pit_idx  = reduce(vcat, [fill(i, length(FAM_pit_vals[i])) for i in eachindex(FAM_pit_vals)]; init = Int[])
        zb_flat  = reduce(vcat, FAM_zb_val; init = Float64[])
        zb_idx   = reduce(vcat, [fill(i, length(FAM_zb_val[i])) for i in eachindex(FAM_zb_val)]; init = Int[])
        zb_lab   = _ascii.(reduce(vcat, FAM_zb_lab; init = String[]))

        if !isempty(fam_labs)
            R"""
            fl <- $fam_labs
            nf <- length(fl)
            fz <- $FAM_zbias
            fc <- $FAM_cov
            fe <- $FAM_ess_min
            fr <- $FAM_rhat_max
            draw_table("Summary by parameter family (all components)", c("Family", "Components", "RMS(z-bias)", "Coverage", "Min ESS", "Max R-hat"),
                       list(fl, $FAM_ncomp, f3(fz), paste0(f3(fc), "%"), f3(fe), f4(fr)),
                       colors = list(NULL, NULL, NULL,
                                     ifelse(!is.finite(fc), "black", ifelse(fc >= 93 & fc <= 97, col_ok, col_bad)), NULL,
                                     ifelse(!is.finite(fr), "black", ifelse(fr < 1.01, col_ok, ifelse(fr < 1.05, col_warn, col_bad)))),
                       cex = 0.8, sub = "z-bias = (posterior mean - true value) / posterior sd")

            par(mfrow = c(1, 2), mar = c(8, 4.5, 3.5, 1.5))
            ok <- which(is.finite(fz))
            if (length(ok) > 0) {
                barplot(fz[ok], names.arg = fl[ok], las = 2, col = adjustcolor(np_col_est, alpha.f = 0.6), border = "grey30",
                        main = "RMS(z-bias) by family", ylab = "RMS(bias / posterior sd)")
                abline(h = 1, col = np_col_true, lty = 2, lwd = 1.5)
            } else { plot.new(); title(main = "RMS(z-bias) (no data)") }
            ok <- which(is.finite(fc))
            if (length(ok) > 0) {
                barplot(fc[ok], names.arg = fl[ok], las = 2, ylim = c(0, 100), col = adjustcolor(np_col_est, alpha.f = 0.6),
                        border = "grey30", main = "Mean coverage of 95% CIs by family", ylab = "Empirical coverage (%)")
                abline(h = 95, col = np_col_true, lty = 2, lwd = 1.5)
            } else { plot.new(); title(main = "Coverage (no data)") }

            zbv <- $zb_flat
            if (length(zbv) > 0) {
                zbi <- $zb_idx
                zbl <- $zb_lab
                o   <- order(zbi)
                par(mfrow = c(1, 1), mar = c(4.5, 9, 3.5, 9))
                plot(zbv[o], seq_along(o), xlim = range(c(zbv, -1, 1), finite = TRUE), yaxt = "n",
                     pch = np_pch(nf)[zbi[o]], col = np_pal(nf)[zbi[o]],
                     xlab = "z-bias = bias / posterior sd", ylab = "", main = "z-bias by component")
                axis(2, at = seq_along(o), labels = zbl[o], las = 2, cex.axis = 0.5)
                abline(v = 0, col = "grey30", lty = 2)
                abline(v = c(-1, 1), col = "grey60", lty = 3)
                np_legend_out(legend = fl, col = np_pal(nf), pch = np_pch(nf), cex = 0.75)
            }

            pv_all <- $pit_flat
            pv_idx <- $pit_idx
            fw <- sort(unique(pv_idx))
            if (length(fw) > 0) {
                nr <- ceiling(sqrt(length(fw)))
                nc <- ceiling(length(fw) / nr)
                par(mfrow = c(nr, nc), mar = c(4, 3.5, 3, 1))
                for (fi in fw) {
                    pv <- pv_all[pv_idx == fi]
                    ks_p <- if (length(pv) >= 5) suppressWarnings(ks.test(pv, "punif"))[["p.value"]] else NA
                    safe_hist(pv, paste0("Pooled PIT: ", fl[fi]), "PIT value", breaks = seq(0, 1, by = 0.1), xlim = c(0, 1),
                              sub = paste0("KS p = ", if (is.na(ks_p)) "NA" else format.pval(ks_p, digits = 2), "   n = ", length(pv)))
                    abline(h = 1, col = "grey40", lty = 2, lwd = 1.5)
                }
            }
            """
        end

        # ==============================================================
        # SINTESI SULLE COMPONENTI IDENTIFICATE + ATOMI DI rho
        # ==============================================================
        if id_summary !== nothing && !isempty(id_summary.labels)
            id_labs   = ascii_fam.(id_summary.labels)
            id_rmse   = id_summary.rmse
            id_cov    = id_summary.cov
            id_wq05   = id_summary.wq05
            id_wq50   = id_summary.wq50
            id_wq95   = id_summary.wq95
            id_essmin = id_summary.essmin
            id_essq05 = id_summary.essq05
            id_essq50 = id_summary.essq50
            id_rhat   = id_summary.rhat
            id_ncomp  = id_summary.ncomp
            R"""
            ic <- $id_cov
            ir <- $id_rhat
            draw_table(paste0("Summary on identified components  |  ", $info_r),
                       c("Family", "RMSE", "Coverage", "CI width: median [5%, 95%]", "ESS: min [5%, median]", "Max R-hat", "Identified / total"),
                       list($id_labs, f3($id_rmse), paste0(f3(ic), "%"),
                            paste0(f3($id_wq50), " [", f3($id_wq05), ", ", f3($id_wq95), "]"),
                            paste0(f3($id_essmin), " [", f3($id_essq05), ", ", f3($id_essq50), "]"),
                            f4(ir), $id_ncomp),
                       colors = list(NULL, NULL,
                                     ifelse(!is.finite(ic), "black", ifelse(ic >= 93 & ic <= 97, col_ok, col_bad)), NULL, NULL,
                                     ifelse(!is.finite(ir), "black", ifelse(ir < 1.01, col_ok, ifelse(ir < 1.05, col_warn, col_bad))), NULL),
                       cex = 0.8,
                       sub = "Excluded: eta if true rho = 0 (BRW); mu, tau, tau*mu if true rho = 1 (CRW); rho at 0 or 1 (see next page). Counts are (dataset, component) pairs.")
            """
        end

        if atom_summary !== nothing && !isempty(atom_summary.labels)
            atom_labs = _ascii.(atom_summary.labels)
            atom_val  = atom_summary.atom
            atom_prob = atom_summary.prob
            atom_min  = atom_summary.prob_min
            atom_n    = atom_summary.n
            R"""
            draw_table("rho at the boundary: posterior probability of the true point mass",
                       c("Parameter", "True value", "Mean P(rho = true value)", "Min across datasets", "n"),
                       list($atom_labs, f3($atom_val), f3($atom_prob), f3($atom_min), paste0($atom_n, "/", ND)),
                       cex = 0.85)
            """
        end

        # ==============================================================
        # REGOLA ROPE: CLASSIFICAZIONE DEI COEFFICIENTI E SOTTOMODELLI
        # ==============================================================
        if rope_summary !== nothing && !isempty(rope_summary.fam)
            rp_fam  = rope_summary.fam
            rp_grp  = rope_summary.gruppo
            rp_n    = rope_summary.n
            rp_coll = rope_summary.coll
            rp_rel  = rope_summary.rel
            rp_ind  = rope_summary.ind
            rp_p0   = rope_summary.p0
            rp_nota = rope_summary.nota
            R"""
            rc <- $rp_coll
            rr <- $rp_rel
            gr <- $rp_grp
            draw_table(paste0("Practical-irrelevance rule (ROPE) for the horseshoe coefficients  |  ", $info_r),
                       c("Coefficients", "True group", "n", "Collapsed", "Relevant", "Undetermined", "P(|coef| < eps): median [5%, 95%]"),
                       list($rp_fam, gr, $rp_n, paste0(f3(rc), "%"), paste0(f3(rr), "%"), paste0(f3($rp_ind), "%"), $rp_p0),
                       colors = list(NULL, NULL, NULL,
                                     ifelse(gr == "null" & is.finite(rc), ifelse(rc >= 90, col_ok, col_bad), "black"),
                                     ifelse(gr == "non-null" & is.finite(rr), ifelse(rr >= 90, col_ok, col_warn), "black"),
                                     NULL, NULL),
                       cex = 0.85, sub = $rp_nota)
            """
        end

        if sm_summary !== nothing && !isempty(sm_summary.livello)
            sm_liv  = sm_summary.livello
            sm_vero = sm_summary.vero
            sm_n    = sm_summary.n
            sm_ok   = sm_summary.map_ok
            sm_pv   = sm_summary.p_vero
            R"""
            draw_table("Recovery of the generating sub-model (ROPE rule applied draw by draw)",
                       c("Level", "True sub-model", "n", "Posterior mode = true", "P(true sub-model): median [5%, 95%]"),
                       list($sm_liv, $sm_vero, $sm_n, paste0(f3($sm_ok), "%"), $sm_pv),
                       cex = 0.9,
                       sub = "Each regime: one entry per (dataset, estimated true regime). Jointly: one entry per dataset; a missing true regime counts as a failure.")
            """
        end

        # ==============================================================
        # TABELLE AGGIUNTIVE (CRITERIO PREDITTIVO SULLA KL)
        # ==============================================================
        for tab in extra_tables
            tb_main = _ascii(tab.main)
            tb_head = _ascii.(tab.header)
            tb_cols = Any[_ascii.(c) for c in tab.cols]
            tb_sub  = _ascii(tab.sub)
            R"""
            draw_table($tb_main, $tb_head, $tb_cols, cex = 0.78, sub = $tb_sub)
            """
        end

    finally
        R"if (np_mdev %in% dev.list()) dev.off(np_mdev)"
    end

    println("Multi-dataset PDF saved to: ", pdf_path)
    return pdf_path
end

# ================================================================
# [CHAIN DIAGNOSTICS]
# ================================================================
 
# OK
function trace_plot_multi_chains(chains::Vector{Vector{Float64}}, rhat_val::Float64, percorso::String, filename::String; title_str::String = "", colori::Union{Nothing, Vector{String}} = nothing, xlab::String = "Iteration (post burn-in, thinned)", ylab::String = "Parameter value", gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)::String
    """
    INPUT:
    chains    : Catene MCMC dello stesso parametro, una per starting point (post burn-in, post thinning).
    rhat_val  : R̂ del parametro, mostrato nel titolo.
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str : Nome del parametro (convertito in ASCII).
    colori    : Colori R delle catene (ciclici); nothing → palette per catene (senza vermiglio).
    xlab,ylab : Etichette degli assi.

    OUTPUT:
    Percorso del PNG. Usato in chain_diagnosis.jl per i parametri con R̂ sopra soglia.
    """
    _np_set!(gen_pdf, flag_title)

    path_png   = joinpath(percorso, filename)
    ttl        = _ascii(title_str)
    all_finite = filter(isfinite, vcat(chains...))

    if isempty(all_finite)
        R"""
        np_open($path_png, width = 800, height = 400)
        plot.new()
        title(main = np_main(paste0("Multi-chain trace: ", $ttl)))
        text(0.5, 0.5, "No finite values available", cex = 1.0)
        np_close($path_png)
        """
        return path_png
    end

    n_chains = length(chains)
    ymin, ymax = extrema(all_finite)
    rng   = max(ymax - ymin, 1e-8)
    ylo   = ymin - 0.05 * rng
    yhi   = ymax + 0.20 * rng
    flat  = Float64.(vcat(chains...))
    lens  = length.(chains)
    rh    = _fmt(rhat_val)
    use_default = colori === nothing
    cols_r      = use_default ? String[] : [colori[mod1(i, length(colori))] for i in 1:n_chains]

    R"""
    np_open($path_png, width = 800, height = 400)
    v    <- $flat
    len  <- $lens
    nc   <- length(len)
    cols <- if ($use_default) np_pal_chain(nc) else $cols_r
    st   <- cumsum(c(0, len))
    plot(NULL, xlim = c(1, max(len, 2)), ylim = c($ylo, $yhi), xlab = $xlab, ylab = $ylab, main = "")
    if (isTRUE(np_cur[["title"]])) title(main = bquote(paste(.($ttl), "    [", hat(R), " = ", .($rh), "]")))
    for (i in seq_len(nc)) {
        if (len[i] == 0) next
        vi <- v[(st[i] + 1):st[i + 1]]
        lines(seq_along(vi), vi, col = adjustcolor(cols[i], alpha.f = 0.85), lwd = 0.9)
    }
    legend("topright", legend = paste0("Chain ", seq_len(nc)), col = cols, lwd = 2, horiz = TRUE,
           bg = adjustcolor("white", alpha.f = 0.85), box.col = NA, cex = 0.85)
    np_close($path_png)
    """

    return path_png
end
 
# OK
function trace_plot_overview(chains::Vector{Vector{Float64}}, percorso::String, filename::String; title_str::String = "", v_true::Union{Float64, Nothing} = nothing, colori::Union{Nothing, Vector{String}} = nothing, gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)::String
    """
    INPUT:
    chains    : Catene MCMC dello stesso parametro, una per starting point.
    percorso  : Cartella di salvataggio.
    filename  : Nome del PNG (PDF con lo stesso nome se gen_pdf).
    title_str : Titolo compatto (tipicamente nome del parametro + ESS + R-hat), convertito in ASCII.
    v_true    : Valore vero (linea vermiglia tratteggiata) oppure nothing.
    colori    : Colori R delle catene (ciclici); nothing → palette per catene (senza vermiglio).

    OUTPUT:
    Percorso del PNG (600 x 300), pensato per una griglia 3 x 4 per pagina via save_plots_to_pdf
    (chain_overlap_run.jl).
    """
    _np_set!(gen_pdf, flag_title)

    path_png   = joinpath(percorso, filename)
    ttl        = _ascii(title_str)
    all_finite = filter(isfinite, vcat(chains...))

    if isempty(all_finite)
        R"""
        np_open($path_png, width = 600, height = 300)
        plot.new()
        title(main = np_main($ttl), cex.main = 0.8)
        text(0.5, 0.5, "No finite values", cex = 0.8)
        np_close($path_png)
        """
        return path_png
    end

    has_true   = v_true !== nothing && isfinite(v_true)
    vt         = has_true ? v_true : NaN
    ymin, ymax = extrema(all_finite)
    if has_true
        ymin = min(ymin, vt)
        ymax = max(ymax, vt)
    end
    rng  = max(ymax - ymin, 1e-8)
    ylo  = ymin - 0.05 * rng
    yhi  = ymax + 0.15 * rng
    flat = Float64.(vcat(chains...))
    lens = length.(chains)
    use_default = colori === nothing
    cols_r      = use_default ? String[] : [colori[mod1(i, length(colori))] for i in 1:length(chains)]

    R"""
    np_open($path_png, width = 600, height = 300)
    par(mar = c(2.5, 2.5, if (isTRUE(np_cur[["title"]])) 2.2 else 0.5, 0.5), mgp = c(1.4, 0.4, 0), cex.main = 0.78, cex.axis = 0.7)
    v    <- $flat
    len  <- $lens
    nc   <- length(len)
    cols <- if ($use_default) np_pal_chain(nc) else $cols_r
    st   <- cumsum(c(0, len))
    plot(NULL, xlim = c(1, max(len, 2)), ylim = c($ylo, $yhi), xlab = "", ylab = "", main = np_main($ttl))
    for (i in seq_len(nc)) {
        if (len[i] == 0) next
        vi <- v[(st[i] + 1):st[i + 1]]
        lines(seq_along(vi), vi, col = adjustcolor(cols[i], alpha.f = 0.85), lwd = 0.8)
    }
    if ($has_true) abline(h = $vt, col = np_col_true, lty = 2, lwd = 1.4)
    legend("topright", legend = paste0("Chain ", seq_len(nc)), col = cols, lwd = 1.2, horiz = TRUE,
           bty = "n", cex = 0.6)
    np_close($path_png)
    """

    return path_png
end

# =================================================================
# [SAVE]
# ================================================================

# OK
function save_plots_to_pdf(
    all_plots    :: Vector{String},
    pdf_filename :: String,
    percorso     :: String;
    plots_per_row :: Int = 2,
    plots_per_col :: Int = 2,
    plot_width    :: Int = 800,
    plot_height   :: Int = 600)

    pdf_path     = replace(joinpath(percorso, pdf_filename), "\\" => "/")
    all_plots_r  = replace.(all_plots, "\\" => "/")

    # Verifica che tutti i file esistano
    missing_files = filter(f -> !isfile(f), all_plots)
    if !isempty(missing_files)
        println("ATTENZIONE: i seguenti file non esistono e verranno saltati:")
        for f in missing_files
            println("  ", f)
        end
    end
    all_plots_r = filter(isfile, all_plots_r)

    println("Generazione PDF con $(length(all_plots_r)) plot...")
    try
        R"""
        ppp      <- $plots_per_row * $plots_per_col
        imgs     <- $all_plots_r
        n_pages  <- ceiling(length(imgs) / ppp)
        w        <- $plot_width  * $plots_per_row / 72
        h        <- $plot_height * $plots_per_col / 72
        pdf_path <- normalizePath($pdf_path, mustWork = FALSE)
        if (np_has_cairo) {
            cairo_pdf(pdf_path, width = w, height = h, onefile = TRUE)
        } else {
            pdf(pdf_path, width = w, height = h, onefile = TRUE, useDingbats = FALSE)
        }
        tryCatch({
            for (page in seq_len(n_pages)) {
                s <- (page - 1) * ppp + 1
                e <- min(page * ppp, length(imgs))
                par(mfrow = c($plots_per_col, $plots_per_row), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0))
                for (f in imgs[s:e]) {
                    img <- png::readPNG(f)
                    plot.new()
                    plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
                    # Rapporto d'aspetto conservato: l'immagine occupa la massima area della cella senza deformarsi
                    pin    <- par("pin")
                    r_img  <- dim(img)[2] / dim(img)[1]
                    r_cell <- pin[1] / pin[2]
                    if (r_img > r_cell) { bw <- 1; bh <- r_cell / r_img } else { bh <- 1; bw <- r_img / r_cell }
                    rasterImage(img, (1 - bw) / 2, (1 - bh) / 2, (1 + bw) / 2, (1 + bh) / 2, interpolate = TRUE)
                }
                n <- e - s + 1
                if (n < ppp) for (i in seq_len(ppp - n)) plot.new()
            }
        }, finally = dev.off())
        """
        println("PDF creato: ", pdf_path)
    catch e
        println("Errore: ", e); rethrow(e)
    end
    return pdf_path
end

# ================================================================
# [ALPHA DIAGNOSTICS]
# ================================================================

# OK
function _count_ntrans(u::Vector{Int64}, M::Int64; u_0::Int64 = 0)::Matrix{Int64}

    """
    INPUT:
    u   : Vettore T-dimensionale delle assegnazioni latenti u[1..T].
    M   : Numero massimo di componenti (dimensione della matrice MxM).
    u_0 : Stato pre-osservazione (default 0 = ignorato).

    OUTPUT:
    mat : Matrice MxM dove mat[orig, dest] conta le transizioni orig→dest.
          Se u_0 > 0 viene contata anche la transizione u_0→u[1].
    """

    mat = zeros(Int64, M, M)

    if u_0 > 0 && length(u) >= 1
        mat[u_0, u[1]] += 1
    end

    for t in 1:(length(u) - 1)
        mat[u[t], u[t+1]] += 1
    end

    return mat

end

# OK
function _alpha_ref(orig::Int, K_used::Vector{Int})::Union{Int, Nothing}
    """
    INPUT:
    orig   : Stato di origine (etichette vere).
    K_used : Stati attivi (etichette vere).

    OUTPUT:
    Classe di riferimento per i contrasti α[dest] - α[ref]: la convenzione storica (4 se orig = 1, altrimenti 1)
    se è attiva e diversa da orig; altrimenti il primo stato attivo diverso da orig; nothing se non esiste.

    NOTE: α è identificato solo a meno di una traslazione comune tra le destinazioni attive (softmax),
          quindi si leggono solo i contrasti tra due destinazioni attive.
    """
    r = orig == 1 ? 4 : 1
    (r != orig && r in K_used) && return r
    for h in sort(K_used)
        h != orig && return h
    end
    return nothing
end

# OK
function plot_alpha_by_K(out_ls::NamedTuple, percorso::String; K_used_true::Vector{Int}, threshold::Float64 = 0.15, α_true::Union{Nothing, Vector{Vector{Float64}}} = nothing, level::Union{Nothing, Float64} = 0.95, chain_lengths::Union{Nothing, Vector{Int}} = nothing, chains_α_sep::Union{Nothing, Vector{Array{Float64,4}}} = nothing, chains_K_sep::Union{Nothing, Vector{Vector{Int64}}} = nothing, n_trans_chain::Union{Nothing, Array{Int64,3}} = nothing, gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)::Vector{String}
    """
    Trace plot dei contrasti α[j, dest] - α[j, ref] per origine, condizionati a ciascun valore di K frequente.

    INPUT:
    out_ls        : NamedTuple post label-switching (.α (m, M, M, S) con α[j, dest, orig, s]; .K_out (S)).
    percorso      : Cartella di salvataggio.
    K_used_true   : Etichette vere attive.
    threshold     : Frazione minima di campioni con un dato K.
    α_true        : Cluster_true.α (opzionale).
    level         : Livello dell'IC (nothing = nessun IC).

    -- Solo concat (nothing in mainGen) --
    chain_lengths : Lunghezze delle catene concatenate (segmenti colorati per catena).
    chains_α_sep  : α separate per run (R̂ per K fissato).
    chains_K_sep  : K_out separati per run.
    n_trans_chain : (M, M, S) numero di transizioni orig -> dest per campione (asse destro, opzionale).

    OUTPUT:
    paths_png : Percorsi dei PNG.

    NOTE: la classe di riferimento è data da _alpha_ref.
    """
    _np_set!(gen_pdf, flag_title)

    paths_png  = String[]
    alpha_arr  = out_ls.α
    K_out      = out_ls.K_out
    m, M, _, S = size(alpha_arr)

    is_concat = chain_lengths !== nothing && chains_α_sep !== nothing && chains_K_sep !== nothing
    if is_concat
        @assert sum(chain_lengths) == S "plot_alpha_by_K: sum(chain_lengths) deve essere uguale a S"
    end
    chain_id   = is_concat ? reduce(vcat, [fill(ci, chain_lengths[ci]) for ci in eachindex(chain_lengths)]) : ones(Int64, S)
    has_ntrans = n_trans_chain !== nothing
    has_level  = level !== nothing

    # Solo i K con almeno threshold * S campioni
    K_counts = StatsBase.countmap(K_out)
    K_vals   = sort([k for (k, cnt) in K_counts if cnt >= threshold * S])
    if isempty(K_vals)
        println("plot_alpha_by_K: nessun valore di K supera threshold = $threshold.")
        return paths_png
    end

    for K_val in K_vals

        idx_s = findall(K_out .== K_val)
        n_s   = length(idx_s)
        cid_K = chain_id[idx_s]

        for orig_true in K_used_true

            ref_true = _alpha_ref(orig_true, K_used_true)
            ref_true === nothing && continue
            count(i -> isfinite(alpha_arr[1, ref_true, orig_true, i]), idx_s) / n_s >= 0.50 || continue

            for dest_true in 1:M

                (dest_true == orig_true || dest_true == ref_true) && continue

                for j in 1:m

                    chain     = Float64.(alpha_arr[j, dest_true, orig_true, idx_s]) .- Float64.(alpha_arr[j, ref_true, orig_true, idx_s])
                    alpha_fin = filter(isfinite, chain)
                    isempty(alpha_fin) && continue

                    v_true   = α_true === nothing ? NaN : α_true[orig_true][m*(dest_true-1)+j] - α_true[orig_true][m*(ref_true-1)+j]
                    has_true = isfinite(v_true)

                    # R̂ sulle catene separate, filtrate per K = K_val (solo concat)
                    rhat_val = NaN
                    if is_concat
                        sub_chains = Vector{Float64}[]
                        for ci in eachindex(chains_α_sep)
                            idx_si = findall(chains_K_sep[ci] .== K_val)
                            length(idx_si) < 2 && continue
                            sc = Float64.(chains_α_sep[ci][j, dest_true, orig_true, idx_si]) .- Float64.(chains_α_sep[ci][j, ref_true, orig_true, idx_si])
                            any(isnan, sc) && continue
                            push!(sub_chains, sc)
                        end
                        length(sub_chains) >= 2 && (rhat_val = gelman_rubin(sub_chains))
                    end

                    ntr = has_ntrans ? Float64.(n_trans_chain[orig_true, dest_true, idx_s]) : Float64[]

                    mean_a    = mean(alpha_fin)
                    lower     = has_level ? quantile(alpha_fin, (1 - level) / 2)     : NaN
                    upper     = has_level ? quantile(alpha_fin, 1 - (1 - level) / 2) : NaN
                    mean_lab  = "Posterior mean: " * _fmt(mean_a)
                    level_lab = has_level ? "$(round(Int, 100 * level))% CI: [$(_fmt(lower)), $(_fmt(upper))]" : ""
                    true_lab  = has_true ? "True value: " * _fmt(v_true) : ""

                    ymin, ymax = extrema(has_true ? vcat(alpha_fin, v_true) : alpha_fin)
                    rng = max(ymax - ymin, 1e-6)
                    ylo = ymin - 0.05 * rng
                    yhi = ymax + (is_concat ? 0.45 : 0.30) * rng

                    rhat_str  = isnan(rhat_val) ? "" : " | Rhat = $(_fmt(rhat_val))"
                    title_str = "alpha[j = $(j)]: $(orig_true) to $(dest_true) minus ref $(ref_true) | K = $(K_val) (n = $(n_s)/$(S))$(rhat_str)"
                    path_png  = joinpath(percorso, "trace_alpha_K$(K_val)_$(orig_true)to$(dest_true)_j$(j).png")

                    R"""
                    np_open($path_png, width = 900, height = 500)
                    np_mar(right = if ($has_ntrans) 4.5 else 1.2)
                    a   <- $chain
                    n   <- length(a)
                    cid <- $cid_K
                    ids <- sort(unique(cid))
                    cc  <- np_pal_chain(max(cid))
                    plot(NULL, xlim = c(1, max(n, 2)), ylim = c($ylo, $yhi), xlab = "Iteration (post burn-in, K fixed)",
                         ylab = "alpha contrast (dest - ref)", main = np_main($title_str))
                    usr <- par("usr")
                    if ($has_level) rect(usr[1], $lower, usr[2], $upper, col = adjustcolor(np_col_ci, alpha.f = 0.30), border = NA)
                    if (n > 1) segments(1:(n - 1), a[-n], 2:n, a[-1], lwd = 0.8,
                                        col = if ($is_concat) cc[cid[-1]] else "grey20")
                    abline(h = $mean_a, col = "black", lwd = 2)
                    if ($has_true) abline(h = $v_true, col = np_col_true, lty = 2, lwd = 2)

                    leg_lab <- $mean_lab; leg_col <- "black"; leg_lty <- 1; leg_pch <- NA; leg_lwd <- 2
                    if ($has_level) {
                        leg_lab <- c(leg_lab, $level_lab); leg_col <- c(leg_col, adjustcolor(np_col_ci, alpha.f = 0.6))
                        leg_lty <- c(leg_lty, NA); leg_pch <- c(leg_pch, 15); leg_lwd <- c(leg_lwd, NA)
                    }
                    if ($has_true) {
                        leg_lab <- c(leg_lab, $true_lab); leg_col <- c(leg_col, np_col_true)
                        leg_lty <- c(leg_lty, 2); leg_pch <- c(leg_pch, NA); leg_lwd <- c(leg_lwd, 2)
                    }
                    if ($has_ntrans) {
                        leg_lab <- c(leg_lab, "Transitions orig -> dest (right axis)"); leg_col <- c(leg_col, "#E69F00")
                        leg_lty <- c(leg_lty, 1); leg_pch <- c(leg_pch, NA); leg_lwd <- c(leg_lwd, 1.5)
                    }
                    if ($is_concat) {
                        leg_lab <- c(leg_lab, paste0("Chain ", ids)); leg_col <- c(leg_col, cc[ids])
                        leg_lty <- c(leg_lty, rep(1, length(ids))); leg_pch <- c(leg_pch, rep(NA, length(ids)))
                        leg_lwd <- c(leg_lwd, rep(2, length(ids)))
                    }

                    if ($has_ntrans) {
                        nt <- $ntr
                        par(new = TRUE)
                        plot(seq_along(nt), nt, type = "s", col = adjustcolor("#E69F00", alpha.f = 0.8), lwd = 1,
                             xlim = c(1, max(n, 2)), ylim = range(nt) + c(-0.5, 0.5), axes = FALSE, xlab = "", ylab = "")
                        axis(4, col = "#E69F00", col.axis = "#B07800", las = 1)
                        mtext("Transitions", side = 4, line = 2.6, col = "#B07800", cex = 1.0)
                    }
                    box()
                    legend("topright", legend = leg_lab, col = leg_col, lty = leg_lty, pch = leg_pch, lwd = leg_lwd,
                           pt.cex = 2, cex = 0.85, bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
                    np_close($path_png)
                    """

                    push!(paths_png, path_png)
                end
            end
        end
    end

    return paths_png
end

# OK
function plot_alpha_vs_ntrans(out_ls::NamedTuple, percorso::String; K_used_true::Vector{Int}, α_true::Union{Nothing, Vector{Vector{Float64}}} = nothing, n_true::Union{Nothing, Matrix{Int64}} = nothing, level::Union{Nothing, Float64} = 0.95, gen_pdf::Bool = PLOT_CFG.gen_pdf, flag_title::Bool = PLOT_CFG.flag_title)::Vector{String}
    """
    Tre pannelli con lo stesso asse x: contrasto α[j, dest] - α[j, ref], numero di transizioni orig -> dest, K.

    INPUT:
    out_ls      : NamedTuple post label-switching (.α (m, M, M, S) con α[j, dest, orig, s]; .u (T, S); .u_0 (S); .K_out (S)).
    percorso    : Cartella di salvataggio.
    K_used_true : Etichette vere attive.
    α_true      : Cluster_true.α (opzionale).
    n_true      : (M, M) transizioni vere, contate con u_0 (opzionale).
    level       : Livello dell'IC del contrasto (nothing = nessun IC).

    OUTPUT:
    paths_png : Percorsi dei PNG.

    NOTE: le transizioni lungo la catena sono contate con u_0 (se presente in out_ls), come n_true.
    """
    _np_set!(gen_pdf, flag_title)

    paths_png  = String[]
    alpha_arr  = out_ls.α
    m, M, _, S = size(alpha_arr)
    has_u0     = hasproperty(out_ls, :u_0)
    has_level  = level !== nothing

    n_chain = zeros(Int64, M, M, S)
    for s in 1:S
        n_chain[:, :, s] = _count_ntrans(out_ls.u[:, s], M; u_0 = has_u0 ? out_ls.u_0[s] : 0)
    end
    chain_k = Float64.(out_ls.K_out)

    for orig_true in K_used_true

        ref_true = _alpha_ref(orig_true, K_used_true)
        ref_true === nothing && continue

        for dest_true in 1:M

            (dest_true == orig_true || dest_true == ref_true) && continue

            for j in 1:m

                chain_a   = Float64.(alpha_arr[j, dest_true, orig_true, :]) .- Float64.(alpha_arr[j, ref_true, orig_true, :])
                alpha_fin = filter(isfinite, chain_a)
                isempty(alpha_fin) && continue
                chain_n   = Float64.(n_chain[orig_true, dest_true, :])

                v_true_a = α_true === nothing ? NaN : α_true[orig_true][m*(dest_true-1)+j] - α_true[orig_true][m*(ref_true-1)+j]
                v_true_n = n_true === nothing ? NaN : Float64(n_true[orig_true, dest_true])

                mean_a    = mean(alpha_fin)
                lower     = has_level ? quantile(alpha_fin, (1 - level) / 2)     : NaN
                upper     = has_level ? quantile(alpha_fin, 1 - (1 - level) / 2) : NaN
                mean_lab  = "Posterior mean: " * _fmt(mean_a)
                level_lab = has_level ? "$(round(Int, 100 * level))% CI: [$(_fmt(lower)), $(_fmt(upper))]" : ""
                atrue_lab = "True value: " * _fmt(v_true_a)
                ntrue_lab = "True number of transitions: " * _fmt(v_true_n)

                title_str = "alpha[j = $(j)]: $(orig_true) to $(dest_true) minus ref $(ref_true), transitions and K"
                path_png  = joinpath(percorso, "ntrans_alpha_$(orig_true)to$(dest_true)_j$(j).png")

                R"""
                np_open($path_png, width = 950, height = 750)
                layout(matrix(1:3, ncol = 1), heights = c(2, 1, 1))
                par(oma = c(3.2, 0, if (isTRUE(np_cur[["title"]])) 2.2 else 0.3, 0))
                a  <- $chain_a
                nt <- $chain_n
                kk <- $chain_k
                S  <- length(a)
                va <- $v_true_a
                vn <- $v_true_n

                # Pannello 1: contrasto alpha
                par(mar = c(0.4, 4.4, 0.4, 1.2))
                yl <- range(c(a, va), finite = TRUE)
                yl <- yl + c(-0.05, 0.35) * max(diff(yl), 1e-8)
                plot(NULL, xlim = c(1, S), ylim = yl, xaxt = "n", xlab = "", ylab = "alpha contrast")
                usr <- par("usr")
                if ($has_level) rect(usr[1], $lower, usr[2], $upper, col = adjustcolor(np_col_ci, alpha.f = 0.30), border = NA)
                lines(seq_len(S), a, col = "grey20", lwd = 0.7)
                abline(h = $mean_a, col = np_col_est, lwd = 2)
                if (is.finite(va)) abline(h = va, col = np_col_true, lty = 2, lwd = 2)
                leg_lab <- $mean_lab; leg_col <- np_col_est; leg_lty <- 1; leg_pch <- NA; leg_lwd <- 2
                if ($has_level) {
                    leg_lab <- c(leg_lab, $level_lab); leg_col <- c(leg_col, adjustcolor(np_col_ci, alpha.f = 0.6))
                    leg_lty <- c(leg_lty, NA); leg_pch <- c(leg_pch, 15); leg_lwd <- c(leg_lwd, NA)
                }
                if (is.finite(va)) {
                    leg_lab <- c(leg_lab, $atrue_lab); leg_col <- c(leg_col, np_col_true)
                    leg_lty <- c(leg_lty, 2); leg_pch <- c(leg_pch, NA); leg_lwd <- c(leg_lwd, 2)
                }
                legend("topright", legend = leg_lab, col = leg_col, lty = leg_lty, pch = leg_pch, lwd = leg_lwd,
                       pt.cex = 2, cex = 0.9, bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)

                # Pannello 2: transizioni orig -> dest
                par(mar = c(0.4, 4.4, 0.4, 1.2))
                yl2 <- range(c(nt, vn), finite = TRUE) + c(-0.5, 0.5)
                yl2[2] <- yl2[2] + 0.30 * diff(yl2)
                plot(seq_len(S), nt, type = "s", col = "#E69F00", lwd = 0.8, xaxt = "n", xlab = "", ylab = "Transitions", ylim = yl2)
                if (is.finite(vn)) {
                    abline(h = vn, col = np_col_true, lty = 2, lwd = 2)
                    legend("topright", legend = $ntrue_lab, col = np_col_true, lty = 2, lwd = 2, cex = 0.9,
                           bg = adjustcolor("white", alpha.f = 0.85), box.col = NA)
                }

                # Pannello 3: K
                par(mar = c(0.4, 4.4, 0.4, 1.2))
                plot(seq_len(S), kk, type = "s", col = "#009E73", lwd = 0.8, xlab = "", ylab = "K",
                     ylim = range(kk) + c(-0.5, 0.5), yaxt = "n")
                axis(2, at = seq(min(kk), max(kk)), las = 1)
                mtext("Iteration (post burn-in)", side = 1, line = 2.2, outer = TRUE, cex = 0.85)
                if (isTRUE(np_cur[["title"]])) mtext($title_str, side = 3, line = 0.6, outer = TRUE, font = 2, cex = 1.0)
                np_close($path_png, height = np_cfg[["pdf_w"]] * 750 / 950)
                """

                push!(paths_png, path_png)
            end
        end
    end

    return paths_png
end

# ================================================================
# [REGOLA DI IRRILEVANZA PRATICA (ROPE) PER I COEFFICIENTI CON PRIOR HORSESHOE]
# ================================================================
#
# Un coefficiente θ è "collassato" se P(|θ| < ε | y) ≥ p_soglia, "rilevante" se P(|θ| ≥ ε | y) ≥ p_soglia,
# "indeterminato" altrimenti. Le tre classi sono esaustive e disgiunte. ε è la soglia di irrilevanza pratica (fissata in aggregate:
# 0.1 deviazioni standard del rumore latente del link, Kruschke 2018: π/√6 per il cloglog, π/√3 per i contrasti del softmax):
# con il link cloglog e^β è il rapporto tra le intensità di uscita, per α e^(contrasto) è un odds ratio tra
# destinazioni. ψ agisce per passo di dwell-time, quindi non si giudica ψ ma l'effetto cumulato su un soggiorno medio del regime,
# Δ = ψ · E[D] (cfr. effetto_dwell): Δ è il log del rapporto tra l'hazard alla fine e all'inizio di un soggiorno medio,
# sulla stessa scala di β e α, e si confronta con la stessa soglia ε.
#
# Chiavi di CATENE / TRUE_VALS usate (stesse in concat_post_AM e concat_post_Real_AM):
#   "β_k_1"      : intercetta dell'hazard (serve solo per E[D] in effetto_dwell)
#   "β_k_2"      : ψ_k, effetto del dwell-time sull'hazard del regime k
#   "β_k_j", j≥3 : effetti delle covariate esogene sull'hazard del regime k
#   "α_k_h_j", j≥2 : effetti delle covariate sulle transizioni k → h, come contrasti rispetto alla destinazione di riferimento
# Le intercette (β_k_1, α_k_h_1) non hanno prior horseshoe e sono escluse.

# OK
function rope_famiglia(key::String)::Union{Symbol, Nothing}
    """
    INPUT:
    key : Chiave di CATENE / TRUE_VALS.

    OUTPUT:
    :psi per il dwell-time (β_k_2), :beta per le covariate dell'hazard (β_k_j, j≥3), :alpha per le covariate delle
    transizioni (α_k_h_j, j≥2); nothing per le intercette e per tutti gli altri parametri.
    """
    m = match(r"^β_\d+_(\d+)$", key)
    if m !== nothing
        j = parse(Int, m[1])
        return j == 2 ? :psi : (j >= 3 ? :beta : nothing)
    end
    m = match(r"^α_\d+_\d+_(\d+)$", key)
    if m !== nothing
        return parse(Int, m[1]) >= 2 ? :alpha : nothing
    end
    return nothing
end

# OK
function effetto_dwell(ψ::Float64, β0::Float64; d_max::Int = 2000, tol::Float64 = 1e-10)::Float64
    """
    INPUT:
    ψ     : Effetto del dwell-time sull'hazard (coefficiente di x[2] = d, con d = j - 0.5 al passo j del soggiorno).
    β0    : Intercetta dell'hazard (covariate esogene fissate a 0, cioè alla loro media).
    d_max : Troncamento della somma (soggiorni più lunghi di d_max passi contano come d_max).
    tol   : Arresto quando P(D > j) < tol.

    OUTPUT:
    Δ = ψ · E[D], con E[D] = Σ_{j≥0} P(D > j) e P(D > j) = ∏_{i≤j} (1 - q_i), q_i = 1 - exp(-exp(β0 + ψ (i - 0.5))).
    Con il link cloglog 1 - q_i = exp(-exp(η_i)), quindi P(D > j) = exp(-Σ_{i≤j} exp(η_i)). NaN se un input non è finito.
    """
    (isfinite(ψ) && isfinite(β0)) || return NaN
    ED   = 1.0                                  # j = 0: P(D > 0) = 1
    cumH = 0.0
    for j in 1:d_max
        cumH += exp(min(β0 + ψ * (j - 0.5), 700.0))
        S     = exp(-cumH)
        S < tol && break
        ED   += S
    end
    return ψ * ED
end

# OK
function catena_effetto_dwell(D::AbstractDict, k::Int)::Union{Nothing, Vector{Float64}}
    """
    INPUT:
    D : CATENE di un dataset (o di un individuo reale).
    k : Etichetta del regime.

    OUTPUT:
    Catena di Δ_k = ψ_k · E[D_k], campione per campione da β_k_2 (ψ) e β_k_1 (intercetta); nothing se mancano o non sono riempite.
    """
    kψ, k0 = "β_$(k)_2", "β_$(k)_1"
    (haskey(D, kψ) && haskey(D, k0)) || return nothing
    cψ, c0 = D[kψ], D[k0]
    (all(isfinite, cψ) && all(isfinite, c0)) || return nothing
    return [effetto_dwell(Float64(cψ[s]), Float64(c0[s])) for s in eachindex(cψ)]
end

# OK
function effetto_dwell_vero(TRUE_VALS::AbstractDict, k::Int)::Float64
    """
    Δ_k vero, dagli stessi coefficienti veri (NaN se il regime non è stimato e i valori veri non sono riempiti).
    """
    return effetto_dwell(Float64(get(TRUE_VALS, "β_$(k)_2", NaN)), Float64(get(TRUE_VALS, "β_$(k)_1", NaN)))
end

# OK
function rope_prob(ch::AbstractVector{<:Real}, ε::Float64)::Float64
    """
    INPUT:
    ch : Catena MCMC del coefficiente (post label switching).
    ε  : Soglia di irrilevanza pratica (> 0).

    OUTPUT:
    P(|θ| < ε | y), stimata come frazione dei campioni finiti sotto la soglia. NaN se non ci sono campioni finiti.
    """
    n_in  = 0
    n_tot = 0
    for v in ch
        isfinite(v) || continue
        n_tot += 1
        abs(v) < ε && (n_in += 1)
    end
    return n_tot == 0 ? NaN : n_in / n_tot
end

# OK
function rope_classe(P0::Float64; p_soglia::Float64 = 0.9)::Symbol
    """
    INPUT:
    P0       : P(|θ| < ε | y), da rope_prob.
    p_soglia : Probabilità richiesta per decidere (default 0.9).

    OUTPUT:
    :collassato se P0 ≥ p_soglia, :rilevante se 1 - P0 ≥ p_soglia, :indeterminato altrimenti (:nd se P0 è NaN).
    """
    isnan(P0)            && return :nd
    P0 >= p_soglia       && return :collassato
    1.0 - P0 >= p_soglia && return :rilevante
    return :indeterminato
end

# Nomi dei sottomodelli della Tabella 1, indicizzati da (ψ attivo, covariate nell'hazard attive, covariate nelle transizioni attive).
# NHq: hazard non omogeneo; NHw: probabilità di destinazione (ω) non omogenee; NH: entrambe.
const SOTTOMODELLI_NOMI = Dict{NTuple{3, Bool}, String}(
    (false, false, false) => "HMM",      (false, true, false) => "NHq-HMM",
    (true,  false, false) => "HSMM",     (true,  true, false) => "NHq-HSMM",
    (false, false, true)  => "NHw-HMM",  (false, true, true)  => "NH-HMM",
    (true,  false, true)  => "NHw-HSMM", (true,  true, true)  => "NH-HSMM")

# OK
function _rope_chiavi_regime(D::AbstractDict, k::Int)
    """
    Chiavi dei coefficienti horseshoe del regime k presenti in D, divise per famiglia (:psi, :beta, :alpha).
    """
    kψ = "β_$(k)_2"
    kβ = sort([key for key in keys(D) if startswith(key, "β_$(k)_") && rope_famiglia(key) === :beta])
    kα = sort([key for key in keys(D) if startswith(key, "α_$(k)_") && rope_famiglia(key) === :alpha])
    return kψ, kβ, kα
end

# OK
function sottomodello_draws(CATENE::AbstractDict, k::Int, ε::AbstractDict{Symbol, Float64})::Union{Nothing, Vector{String}}
    """
    INPUT:
    CATENE : Catene post label switching di un dataset (o di un individuo reale).
    k      : Etichetta del regime (quella usata nelle chiavi).
    ε      : Soglie per famiglia, Dict(:psi => ..., :beta => ..., :alpha => ...).

    OUTPUT:
    Per ogni campione s, il sottomodello del regime k (nome da SOTTOMODELLI_NOMI): una famiglia è accesa nel campione s
    se almeno un suo coefficiente ha |θ^(s)| ≥ ε; per il dwell-time si usa Δ^(s) = ψ^(s) · E[D]^(s) (cfr. effetto_dwell). La frequenza di ciascun nome è la probabilità a posteriori del
    sottomodello del regime secondo la regola ROPE.
    nothing se il regime non è valutabile: ψ assente, oppure una famiglia presente solo con catene non riempite (NaN),
    per esempio i contrasti di α quando la destinazione di riferimento non è stimata.
    """
    _, kβ_all, kα_all = _rope_chiavi_regime(CATENE, k)
    cψ = catena_effetto_dwell(CATENE, k)
    cψ === nothing && return nothing

    kβ = [key for key in kβ_all if all(isfinite, CATENE[key])]
    kα = [key for key in kα_all if all(isfinite, CATENE[key])]
    (!isempty(kβ_all) && isempty(kβ)) && return nothing
    (!isempty(kα_all) && isempty(kα)) && return nothing

    S   = length(cψ)
    out = Vector{String}(undef, S)
    for s in 1:S
        ψ_on = abs(cψ[s]) >= ε[:psi]
        β_on = any(abs(CATENE[key][s]) >= ε[:beta]  for key in kβ)
        α_on = any(abs(CATENE[key][s]) >= ε[:alpha] for key in kα)
        out[s] = SOTTOMODELLI_NOMI[(ψ_on, β_on, α_on)]
    end
    return out
end

# OK
function sottomodello_vero(TRUE_VALS::AbstractDict, k::Int, ε::AbstractDict{Symbol, Float64})::Union{Nothing, String}
    """
    INPUT:
    TRUE_VALS : Valori veri di un dataset simulato.
    k         : Etichetta del regime.
    ε         : Soglie per famiglia (le stesse della stima, così "vero nullo" e "stimato collassato" usano lo stesso confine).

    OUTPUT:
    Nome del sottomodello vero del regime k (dwell-time giudicato con Δ_k vero); nothing se ψ_k o l'intercetta vera non sono disponibili.
    """
    _, kβ, kα = _rope_chiavi_regime(TRUE_VALS, k)
    tψ = effetto_dwell_vero(TRUE_VALS, k)
    isnan(tψ) && return nothing
    tv(key) = Float64(get(TRUE_VALS, key, NaN))
    ψ_on = abs(tψ) >= ε[:psi]
    β_on = any(key -> (v = tv(key); isfinite(v) && abs(v) >= ε[:beta]),  kβ)
    α_on = any(key -> (v = tv(key); isfinite(v) && abs(v) >= ε[:alpha]), kα)
    return SOTTOMODELLI_NOMI[(ψ_on, β_on, α_on)]
end

# OK
function moda_stringhe(v::AbstractVector{String})::String
    """
    Valore più frequente di un vettore di stringhe (a parità, il primo in ordine alfabetico).
    """
    cnt = Dict{String, Int}()
    for s in v
        cnt[s] = get(cnt, s, 0) + 1
    end
    best = sort(collect(cnt), by = p -> (-p[2], p[1]))
    return best[1][1]
end

# ================================================================
# [CRITERIO PREDITTIVO: EFFETTO DI UN COEFFICIENTE SULLE PROBABILITÀ DI TRANSIZIONE]
# ================================================================
#
# Per il regime h, al tempo t con u_{t-1} = h, la riga della matrice di transizione è
#   p_t(h → h) = 1 - q_t,        p_t(h → h') = q_t ω_{t,h'},
# con q_t = 1 - exp(-exp(η_t)), η_t = Σ_j β_{h,j} x_{t,j}, e ω_t = softmax delle utilità a_{t,h'} = Σ_i α_{h,h',i} z_{t,i}
# sulle destinazioni attive h' ≠ h. Togliere un coefficiente θ (porlo a 0, tutto il resto invariato) sposta η_t di Δη_t,
# oppure le utilità a_{t,·} di Δa_{t,·}, e produce la riga p_t^(-θ). Si confrontano le due righe con:
#   KL_t = KL(p_t || p_t^(-θ)) = KL(Bern(q_t) || Bern(q_t')) + q_t KL(ω_t || ω_t')      (esatta: prima esco o resto, poi dove vado)
#          (il primo pezzo è nullo se si tolgono solo coefficienti delle transizioni, il secondo se solo dell'hazard)
#   LR_t = log p_t(h → u_t) - log p_t^(-θ)(h → u_t)      (log-rapporto realizzato sulla transizione osservata)
# Le somme su {t : u_{t-1} = h} danno KL_θ (perdita attesa, in nat, nel prevedere la sequenza degli stati senza θ) e LR_θ
# (perdita realizzata). Calcolate campione per campione, con stati, dwell-time e covariate (anche imputate) del campione.

const KL_TIPO_β    = 1   # un coefficiente dell'hazard: β_{h,j} (j = 2 dwell-time ψ_h, j ≥ 3 covariate esogene)
const KL_TIPO_βCOV = 2   # tutte le covariate esogene dell'hazard insieme: β_{h,j} = 0, j ≥ 3
const KL_TIPO_αC   = 3   # un contrasto: α_{h,d,j} - α_{h,ref,j} = 0 (covariata j, destinazione d rispetto al riferimento)
const KL_TIPO_αCOV = 4   # la covariata j in tutte le destinazioni di h: α_{h,·,j} = 0
const KL_TIPO_αALL = 5   # tutte le covariate esogene delle transizioni insieme: α_{h,·,j} = 0, j ≥ 2
const KL_TIPO_NH   = 6   # tutte le covariate esogene in hazard e transizioni: β_{h,j} = 0 (j ≥ 3) e α_{h,·,j} = 0 (j ≥ 2)
const KL_TIPO_HMM  = 7   # tutti i coefficienti horseshoe: come KL_TIPO_NH più ψ_h = 0 (il regime diventa un HMM omogeneo)

const KLSpec = NamedTuple{(:tipo, :j, :d, :ref), NTuple{4, Int}}

# OK
function kl_specs_regime(lab_h, l::Int, m::Int, contrasti::Vector{Tuple{Int, Int}}, ref::Union{Nothing, Int})::Tuple{Vector{String}, Vector{KLSpec}}
    """
    INPUT:
    lab_h     : Etichetta del regime nelle chiavi (la stessa di CATENE).
    l, m      : Lunghezze di x (intercetta, dwell-time, covariate) e di z (intercetta, covariate).
    contrasti : Coppie (d, lab_d): indice interno ed etichetta delle destinazioni dei contrasti α_{h,d} - α_{h,ref} (come in CATENE).
    ref       : Indice interno della destinazione di riferimento (nothing = nessun contrasto).

    OUTPUT:
    (chiavi, specs). Chiavi:
      "β_h_j"     j ≥ 2     : un coefficiente dell'hazard (j = 2 dwell-time)
      "βcov_h"              : tutte le covariate esogene dell'hazard
      "α_h_d_j"   j ≥ 2     : un contrasto delle transizioni (stessa chiave di CATENE)
      "αcov_h_j"  j ≥ 2     : la covariata j in tutte le destinazioni
      "αall_h"              : tutte le covariate esogene delle transizioni
      "nh_h"                : tutte le covariate esogene, in hazard e transizioni (collasso della non omogeneità)
      "hmm_h"               : tutti i coefficienti horseshoe, dwell-time compreso (regime ridotto a HMM omogeneo)
    """
    chiavi = String[]
    specs  = KLSpec[]
    for j in 2:l
        push!(chiavi, "β_$(lab_h)_$(j)")
        push!(specs, (tipo = KL_TIPO_β, j = j, d = 0, ref = 0))
    end
    if l >= 3
        push!(chiavi, "βcov_$(lab_h)")
        push!(specs, (tipo = KL_TIPO_βCOV, j = 0, d = 0, ref = 0))
    end
    if ref !== nothing
        for (d, lab_d) in contrasti, j in 2:m
            push!(chiavi, "α_$(lab_h)_$(lab_d)_$(j)")
            push!(specs, (tipo = KL_TIPO_αC, j = j, d = d, ref = ref))
        end
    end
    for j in 2:m
        push!(chiavi, "αcov_$(lab_h)_$(j)")
        push!(specs, (tipo = KL_TIPO_αCOV, j = j, d = 0, ref = 0))
    end
    if m >= 2
        push!(chiavi, "αall_$(lab_h)")
        push!(specs, (tipo = KL_TIPO_αALL, j = 0, d = 0, ref = 0))
    end
    if l >= 3 || m >= 2
        push!(chiavi, "nh_$(lab_h)")
        push!(specs, (tipo = KL_TIPO_NH, j = 0, d = 0, ref = 0))
    end
    if l >= 2
        push!(chiavi, "hmm_$(lab_h)")
        push!(specs, (tipo = KL_TIPO_HMM, j = 0, d = 0, ref = 0))
    end
    return chiavi, specs
end

# OK
@inline function _lse_finiti(a::Vector{Float64})::Float64
    """
    log Σ exp(a_d) sulle sole entrate finite (le destinazioni non ammesse valgono -Inf).
    """
    mx = -Inf
    for v in a
        v > mx && (mx = v)
    end
    isfinite(mx) || return -Inf
    s = 0.0
    for v in a
        isfinite(v) && (s += exp(v - mx))
    end
    return mx + log(s)
end

# OK
@inline function _kl_lr_bern(η::Float64, η2::Float64, resta::Bool)::Tuple{Float64, Float64}
    """
    KL(Bern(q) || Bern(q2)) e log-rapporto realizzato, con q = 1 - exp(-Λ), Λ = exp(η) (cloglog), in forma stabile:
    log(1 - q) = -Λ esatto, log q = log(-expm1(-Λ)).
    """
    Λ   = exp(clamp(η,  -700.0, 700.0))
    Λ2  = exp(clamp(η2, -700.0, 700.0))
    lq  = log(-expm1(-Λ))
    lq2 = log(-expm1(-Λ2))
    q   = -expm1(-Λ)
    kl  = q * (lq - lq2) + exp(-Λ) * (Λ2 - Λ)
    lr  = resta ? (Λ2 - Λ) : (lq - lq2)
    return max(kl, 0.0), lr
end

# OK
function kl_rimozione_regime!(KL::Vector{Float64}, LR::Vector{Float64}, specs::Vector{KLSpec}, h::Int,
                              βh::AbstractVector{<:Real}, αh::AbstractMatrix{<:Real},
                              x::AbstractMatrix{<:Real}, z::AbstractMatrix{<:Real},
                              u::AbstractVector{<:Integer}, u_0::Integer, idx_K::AbstractVector{Bool},
                              a::Vector{Float64}, a2::Vector{Float64})::Int
    """
    INPUT:
    KL, LR : Vettori di uscita (uno per spec), sovrascritti con KL_θ e LR_θ.
    specs  : Coefficienti da togliere (da kl_specs_regime).
    h      : Regime di partenza (indice interno).
    βh     : l-vettore dei coefficienti dell'hazard di h.
    αh     : Matrice m x M: αh[j, d] è il coefficiente della covariata j per la destinazione d.
    x, z   : Matrici l x T e m x T delle covariate (riga 2 di x = dwell-time).
    u, u_0 : Sequenza degli stati e stato pre-osservazione.
    idx_K  : Componenti attive (destinazioni ammesse: attive e diverse da h).
    a, a2  : Vettori di appoggio di lunghezza M (zero-alloc).

    OUTPUT:
    |{t : u_{t-1} = h}|, il numero di transizioni che partono da h (0 = regime non visitato o senza destinazioni: KL e LR restano 0).
    """
    fill!(KL, 0.0)
    fill!(LR, 0.0)
    l, T = size(x)
    m    = size(z, 1)
    M    = length(idx_K)

    n_dest = 0
    for d in 1:M
        (d != h && idx_K[d]) && (n_dest += 1)
    end
    n_dest == 0 && return 0                     # un solo stato attivo: la riga è (1, 0, ..., 0) e nessun coefficiente conta

    n = 0
    for t in 1:T
        prev = t == 1 ? u_0 : u[t-1]
        prev == h || continue
        n    += 1
        ut    = u[t]
        resta = ut == h

        # Predittore dell'hazard e utilità delle destinazioni, modello completo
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
        lse = _lse_finiti(a)
        q   = -expm1(-exp(clamp(η, -700.0, 700.0)))

        for c in eachindex(specs)
            sp      = specs[c]
            tocca_q = sp.tipo == KL_TIPO_β || sp.tipo == KL_TIPO_βCOV || sp.tipo == KL_TIPO_NH || sp.tipo == KL_TIPO_HMM
            tocca_ω = sp.tipo != KL_TIPO_β && sp.tipo != KL_TIPO_βCOV

            # Parte "esco o resto?": KL(Bern(q) || Bern(q')) con η' = η - Δη
            kl = 0.0
            lr = 0.0
            if tocca_q
                Δη = 0.0
                if sp.tipo == KL_TIPO_β
                    Δη = βh[sp.j] * x[sp.j, t]
                else
                    j0 = sp.tipo == KL_TIPO_HMM ? 2 : 3          # HMM: anche il dwell-time (j = 2)
                    for j in j0:l
                        Δη += βh[j] * x[j, t]
                    end
                end
                kl, lr = _kl_lr_bern(η, η - Δη, resta)
            end

            # Parte "dove vado?": q · KL(ω || ω'), con KL(ω || ω') = Σ_d ω_d (a_d - a2_d) - lse + lse2
            if tocca_ω
                for d in 1:M
                    if isfinite(a[d])
                        Δa = 0.0
                        if sp.tipo == KL_TIPO_αC
                            d == sp.d && (Δa = (αh[sp.j, d] - αh[sp.j, sp.ref]) * z[sp.j, t])
                        elseif sp.tipo == KL_TIPO_αCOV
                            Δa = αh[sp.j, d] * z[sp.j, t]
                        else                                     # αALL, NH, HMM: tutte le covariate esogene
                            for i in 2:m
                                Δa += αh[i, d] * z[i, t]
                            end
                        end
                        a2[d] = a[d] - Δa
                    else
                        a2[d] = -Inf
                    end
                end
                lse2 = _lse_finiti(a2)
                klω  = lse2 - lse
                for d in 1:M
                    isfinite(a[d]) && (klω += exp(a[d] - lse) * (a[d] - a2[d]))
                end
                kl += q * max(klω, 0.0)
                (!resta && isfinite(a[ut])) && (lr += (a[ut] - lse) - (a2[ut] - lse2))
            end

            KL[c] += kl
            LR[c] += lr
        end
    end
    return n
end

# OK
function kl_rimozione_catena(out_ls, h::Int, specs::Vector{KLSpec})
    """
    INPUT:
    out_ls : Catene post label switching (u, u_0, x, z, β, α, idx_K_out).
    h      : Regime (etichetta post label switching).
    specs  : Coefficienti da togliere (da kl_specs_regime).

    OUTPUT:
    (KL, LR, nT): KL e LR matrici (n_specs x S), una colonna per campione, NaN nei campioni in cui da h non parte nessuna
    transizione; nT il numero di transizioni che partono da h in ciascun campione.
    """
    S  = size(out_ls.u, 2)
    nc = length(specs)
    M  = size(out_ls.α, 2)

    KL  = fill(NaN, nc, S)
    LR  = fill(NaN, nc, S)
    nT  = zeros(Int, S)
    kl  = zeros(nc)
    lr  = zeros(nc)
    a   = zeros(M)
    a2  = zeros(M)

    for s in 1:S
        n = kl_rimozione_regime!(kl, lr, specs, h,
                                 view(out_ls.β, :, h, s), view(out_ls.α, :, :, h, s),
                                 view(out_ls.x, :, :, s), view(out_ls.z, :, :, s),
                                 view(out_ls.u, :, s), out_ls.u_0[s], view(out_ls.idx_K_out, :, s),
                                 a, a2)
        nT[s] = n
        if n > 0
            for c in 1:nc
                KL[c, s] = kl[c]
                LR[c, s] = lr[c]
            end
        end
    end
    return (KL = KL, LR = LR, nT = nT)
end