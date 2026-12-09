# ================================================================
# [EDA RAW DATA]
# ================================================================

# OK
function parse_timestamp_robusto(vettore_ts)

    """
    Converte un vettore di timestamp (stringhe, DateTime o Any) in un vettore di DateTime,
    adattando automaticamente il formato in base al primo valore valido trovato.

    INPUT:
    vettore_ts : Vettore di timestamp (stringhe, DateTime, Any) da convertire.
                 Tutti gli elementi devono condividere lo stesso formato.

    OUTPUT:
    Vettore di DateTime parsed secondo il formato rilevato:
      - già DateTime                --> restituito così com'è
      - "yyyy-mm-dd HH:MM:SS.sss"  se il campione ha lunghezza >= 19 e contiene '.'
      - "yyyy-mm-dd HH:MM:SS"      se il campione ha lunghezza >= 19 senza '.'
      - "yyyy-mm-dd HH:MM"         altrimenti (timestamp troncati al minuto)
    Il separatore ISO 'T' e il suffisso 'Z' (UTC) vengono normalizzati prima del parsing.
    """

    # CASO 0: CSV.jl ha già riconosciuto la colonna come DateTime
    all(t -> t isa DateTime, vettore_ts) && return DateTime.(vettore_ts)

    # Normalizzazione: "2019-06-27T14:00:00Z" --> "2019-06-27 14:00:00"
    ts_str   = [replace(rstrip(string(t), 'Z'), 'T' => ' ') for t in vettore_ts]
    campione = first(ts_str)

    # CASO 1: ha i millisecondi  -->  "2019-06-27 14:00:00.000"
    if length(campione) >= 19 && occursin('.', campione[1:min(end,23)])
        return DateTime.(ts_str, dateformat"yyyy-mm-dd HH:MM:SS.sss")

    # CASO 2: ha i secondi ma non ms  -->  "2019-06-27 14:00:00"
    elseif length(campione) >= 19
        return DateTime.([t[1:19] for t in ts_str], dateformat"yyyy-mm-dd HH:MM:SS")

    # CASO 3: solo ore e minuti  -->  "2019-06-27 14:00"
    else
        return DateTime.([t[1:16] for t in ts_str], dateformat"yyyy-mm-dd HH:MM")
    end
end

# OK
function passo_moda_minuti(ts::Vector{DateTime})

    """
    Passo dominante della griglia: moda dei Δt consecutivi arrotondati al minuto, calcolata sui soli Δt > 0
    (i timestamp duplicati darebbero Δt = 0 e, se frequenti, un passo nullo con cui la griglia non è costruibile).

    INPUT:
    ts : Timestamp ordinati.

    OUTPUT:
    (valore_moda, freq_moda, conteggi, n_Δt): moda in minuti (Int64), sua frequenza assoluta, value counts ordinati
    per frequenza decrescente (solo Δt > 0), numero di Δt > 0.
    """

    Δt_arrotondati = round.(Int64, Dates.value.(diff(ts)) ./ (1000 * 60))
    Δt_positivi    = filter(>(0), Δt_arrotondati)
    isempty(Δt_positivi) && error("passo_moda_minuti: nessun Δt positivo (timestamp tutti coincidenti?)")

    conteggi               = sort(collect(countmap(Δt_positivi)), by = x -> -x[2])
    valore_moda, freq_moda = conteggi[1]
    return valore_moda, freq_moda, conteggi, length(Δt_positivi)
end

# OK
function a_float(v)::Float64

    """
    Conversione robusta di un valore grezzo del CSV in Float64: missing/nothing --> NaN, Bool --> 0/1,
    numeri --> Float64, stringhe --> tryparse (anche "true"/"false"), altrimenti NaN.
    """

    (v === missing || v === nothing) && return NaN
    v isa Bool   && return v ? 1.0 : 0.0
    v isa Number && return Float64(v)
    if v isa AbstractString
        sv = lowercase(strip(v))
        sv in ("true", "t", "yes")  && return 1.0
        sv in ("false", "f", "no") && return 0.0
        x = tryparse(Float64, sv)
        return x === nothing ? NaN : x
    end
    return NaN
end

# OK
function flag_vero(v)::Bool

    """
    true se il valore della colonna flag (es. "manually-marked-outlier" di Movebank) segnala un record anomalo.
    Accetta Bool, numeri (≠ 0) e stringhe ("true", "t", "1", "yes"); missing/nothing --> false.
    """

    (v === missing || v === nothing) && return false
    v isa Bool   && return v
    v isa Number && return v != 0
    v isa AbstractString && return lowercase(strip(v)) in ("true", "t", "1", "yes")
    return false
end

# OK
function http_con_retry(f::Function, descrizione::String; tentativi::Int = 4, attesa_s::Float64 = 2.0)

    """
    Esegue la richiesta f() ritentando con attesa esponenziale (2, 4, 8 s, ...) in caso di errore
    (rete, timeout, 429 Too Many Requests, 5xx). Rilancia l'ultimo errore se tutti i tentativi falliscono.

    INPUT:
    f           : Funzione senza argomenti che esegue la richiesta HTTP e ne restituisce la risposta.
    descrizione : Testo per i messaggi di avviso.
    """

    for k in 1:tentativi
        try
            return f()
        catch e
            e isa InterruptException && rethrow()   # Ctrl-C interrompe davvero, non viene trattato come errore di rete
            k == tentativi && rethrow()
            @warn "$descrizione: tentativo $k/$tentativi fallito, nuovo tentativo tra $(attesa_s * 2^(k-1)) s" exception = e
            sleep(attesa_s * 2^(k-1))
        end
    end
end

# OK
function indice_griglia(t, t_start, valore_moda)

    """
    Calcola l'indice dello slot della griglia temporale regolare
    più vicino al timestamp t, per arrotondamento.

    INPUT:
    t          : Timestamp da posizionare sulla griglia (DateTime).
    t_start    : Timestamp di inizio della griglia (DateTime).
    valore_moda: Passo della griglia in minuti interi (Int64).

    OUTPUT:
    Indice intero dello slot della griglia più vicino a t.
    """

    # Dates.value(t - t_start)          # distanza in millisecondi da t_start
    #         / (1000 * 60)             # --> converti in secondi e poi in minuti
    #         / valore_moda             # --> quanti "passi" di griglia ci sono?
    # round(Int, ...)                   # --> arrotonda al passo intero più vicino
    #         + 1                       # --> converti da 0-based a 1-based

    return round(Int, Dates.value(t - t_start) / (1000 * 60) / valore_moda) + 1
end

# OK
function analizza_individui_movimento(percorso_csv::String, emissione_x::String, emissione_y::String, colonna_identificativa::String, covariate::Vector{String}; min_osservazioni::Int=100, nome_dataset::String="Dataset", flag_covariata::Union{String,Nothing}=nothing)

    """
    Carica un dataset GPS in formato Movebank, analizza la struttura temporale
    di ciascun individuo e restituisce un DataFrame di riepilogo sulla qualità
    del campionamento.

    INPUT:
    percorso_csv          : Percorso al file CSV grezzo (formato Movebank).
    emissione_x           : Nome della colonna longitudine (es. "location-long").
    emissione_y           : Nome della colonna latitudine  (es. "location-lat").
    colonna_identificativa: Nome della colonna che identifica univocamente l'individuo
                            (es. "individual-local-identifier").
    covariate             : Vettore di nomi di colonne covariata da cercare nel dataset.
                            Se una covariata non è presente viene silenziosamente ignorata.
    min_osservazioni      : Numero minimo di rilevazioni per includere un individuo
                            nell'analisi (default: 100).
    nome_dataset          : Etichetta del dataset, usata nei titoli di stampa (default: "Dataset").
    flag_covariata        : (opzionale) colonna che marca i record anomali, come in preprocess_individuo_movimento:
                            serve solo a contare esattamente gli slot che resteranno senza posizione.

    OUTPUT:
    NamedTuple con:
      riepilogo : DataFrame con una riga per individuo (con almeno min_osservazioni
                  rilevazioni) e le colonne:
                    - individuo             : ID dell'individuo.
                    - n_osservazioni        : Numero di rilevazioni GPS.
                    - delta_moda_min        : Moda dei delta t in minuti (passo dominante).
                    - freq_moda_pct         : Frequenza relativa della moda (%).
                    - n_punti_griglia       : Slot temporali attesi sulla griglia regolare.
                    - n_missing_griglia     : Slot vuoti (buchi nella traiettoria).
                    - pct_missing_griglia   : Percentuale di slot vuoti (%).
                    - n_collisioni          : Slot con più di una rilevazione.
                    - n_missing_coords      : Rilevazioni con coordinate mancanti.
                    - n_missing_<covariata> : Una colonna per ogni covariata trovata,
                                             con il conteggio dei valori mancanti.
                    - n_missing_finale_griglia : slot che resteranno senza posizione dopo il preprocessing
                                                 (stessa griglia e stessa regola di collisione di preprocess_individuo_movimento:
                                                 slot vuoti + slot il cui record vincente non ha coordinate valide o è flaggato).
      df_raw    : DataFrame grezzo caricato dal CSV, con timestamp convertito in String.
    """
    
    # ============================================================
    # 1. CARICAMENTO DATASET GREZZO
    # ============================================================

    df_raw = CSV.read(percorso_csv, DataFrame; missingstring=["", "NA"])
    println("Righe totali nel dataset: ", nrow(df_raw))
    println("Individui disponibili: ", length(unique(df_raw[!, colonna_identificativa])))

    # string. e non String.: se CSV.jl ha già riconosciuto la colonna come DateTime, String.(::DateTime) darebbe errore
    df_raw.timestamp = string.(df_raw.timestamp)

    # La colonna flag viene usata solo se presente nel dataset
    usa_flag = flag_covariata !== nothing && flag_covariata in names(df_raw)
    flag_covariata !== nothing && !usa_flag && @warn "Colonna flag '$flag_covariata' non presente nel dataset: ignorata."

    # Filtro le colonne del dataset per tenere, se presenti, già alcune delle colonne richieste da "covariate":
    # Se non ve ne sono --> cols_covariate_grezze = String[]
    cols_covariate_grezze = filter(c -> c in names(df_raw), covariate)

    # ============================================================
    # 2. ANALISI PRELIMINARE COMPARATIVA
    # ============================================================

    println("\n" * "="^70)
    println("ANALISI PRELIMINARE - TUTTI GLI INDIVIDUI ($nome_dataset)")
    println("="^70)

    individui = unique(df_raw[!, colonna_identificativa])

    # 1. Definiamo le colonne fisse del DataFrame di riepilogo
    nomi_colonne = [
        :individuo, :n_osservazioni, :delta_moda_min, :freq_moda_pct,
        :n_punti_griglia, :n_missing_griglia, :pct_missing_griglia, :n_collisioni,
        :n_missing_coords
    ]

    tipi_colonne = Type[
        String, Int64, Int64, Float64,
        Int64, Int64, Float64, Int64,
        Int64
    ]

    # 2. Aggiungiamo dinamicamente una colonna di conteggio missing per ogni covariata trovata:
    lista_covariate = cols_covariate_grezze
    for cov in lista_covariate
        push!(nomi_colonne, Symbol("n_missing_$cov"))
        push!(tipi_colonne, Int64)
    end

    # Aggiungiamo l'ultima colonna che verrà calcolata alla fine
    push!(nomi_colonne, :n_missing_finale_griglia)
    push!(tipi_colonne, Int64)

    # Inizializziamo il DataFrame vuoto con lo schema appena costruito
    riepilogo = DataFrame([nome => tipo[] for (nome, tipo) in zip(nomi_colonne, tipi_colonne)])

    for ind in individui
        df_i = filter(row -> row[colonna_identificativa] == ind, df_raw)
        n_oss = nrow(df_i)

        if n_oss < min_osservazioni
            println("\n--- Individuo: $ind --- Osservazioni: $n_oss (troppo poche)")
            continue
        end

        println("\n--- Individuo: $ind ---")
        println("  Numero di rilevazioni: $n_oss")

        n_missing_coords = sum(ismissing.(df_i[!, emissione_x]) .| ismissing.(df_i[!, emissione_y]))
        println("  Missing coordinate ($emissione_x/$emissione_y): $n_missing_coords")

        # 3. Calcoliamo i missing per ciascuna covariata presente
        missing_covariate = Int64[]
        for cov in lista_covariate
            n_miss = sum(ismissing.(df_i[!, cov]))
            push!(missing_covariate, n_miss)
            println("  Missing $cov: $n_miss")
        end

        # 4. Conversione colonna temporale (con la permutazione di ordinamento, per allineare coordinate e flag)
        ts_raw = parse_timestamp_robusto(df_i.timestamp)
        perm   = sortperm(ts_raw)
        ts     = ts_raw[perm]

        # Record con posizione utilizzabile: coordinate presenti e, se c'è la colonna flag, non marcati come anomali
        valido = [!ismissing(df_i[i, emissione_x]) && !ismissing(df_i[i, emissione_y]) && !(usa_flag && flag_vero(df_i[i, flag_covariata])) for i in perm]
        usa_flag && println("  Record flaggati ($flag_covariata): $(count(i -> flag_vero(df_i[i, flag_covariata]), 1:n_oss))")

        # Passo dominante: moda dei Δt > 0 arrotondati al minuto (approssimazione al minuto: +/- 30 secondi)
        valore_moda, freq_moda, conteggi, n_Δt = passo_moda_minuti(ts)

        # Print dei conteggi, esempio:
        #    Delta t (minuti) - value counts:
        #    60 min  ->  6376  (98.3%)
        #    59 min  ->  46  (0.7%)
        # ...
        println("  Delta t (minuti, solo > 0) - value counts:")
        for (valore, n) in conteggi
            pct = round(100 * n / n_Δt, digits = 1)
            println("       $(valore) min  ->  $(n)  ($(pct)%)")
        end

        # Frequenza relativa della moda (%)
        freq_moda_pct = round(100 * freq_moda / n_Δt, digits = 1)

        # Costruzione della griglia temporale regolare alla moda dei delta t:
        passo = Dates.Minute(valore_moda)               # Passo della griglia temporale regolare (= moda dei delta t)
        t_start, t_end = ts[1], ts[end]                 # Estremi temporali della traiettoria
        griglia = collect(t_start:passo:t_end)          # Griglia regolare di timestamp da t_start a t_end
        n_punti_griglia = length(griglia)               # Numero di slot temporali attesi

        # Indice dello slot più vicino a ogni timestamp; clamp.(v, 1, n_punti_griglia) difende dagli arrotondamenti ai bordi
        idx_in_griglia = clamp.([indice_griglia(t, t_start, valore_moda) for t in ts], 1, n_punti_griglia)
        conteggio_slot = zeros(Int, n_punti_griglia)
        for idx in idx_in_griglia
            conteggio_slot[idx] += 1
        end

        # Statistiche sulla griglia
        n_missing_griglia   = sum(conteggio_slot .== 0)
        n_collisioni        = sum(max.(conteggio_slot .- 1, 0))
        pct_missing_griglia = round(100 * n_missing_griglia / n_punti_griglia, digits = 1)

        # Slot che resteranno senza posizione: stessa assegnazione del preprocessing (prima: n_missing_griglia + n_missing_coords,
        # che contava anche record senza coordinate scartati per collisione o in slot comunque coperti da un record valido)
        assegnazione = assegna_griglia_nonostante_collisioni(ts, t_start, valore_moda, griglia; valido = valido, verbose = false)
        n_missing_finale_griglia = count(i -> i == 0 || !valido[i], assegnazione)

        println("  Griglia a $(valore_moda) min: $n_punti_griglia punti, $n_missing_griglia buchi ($pct_missing_griglia%), $n_collisioni collisioni")

        # 5. Costruiamo la riga da inserire, aggiungendo anche la lista "scompattata" delle covariate
        riga = (
            string(ind), n_oss, valore_moda, freq_moda_pct,
            n_punti_griglia, n_missing_griglia, pct_missing_griglia, n_collisioni,
            n_missing_coords, 
            missing_covariate..., # L'operatore splat (...) scompatta gli elementi del vettore qui dentro
            n_missing_finale_griglia
        )
        push!(riepilogo, riga)
    end

    println("\n" * "="^70)
    println("RIEPILOGO ORDINATO PER QUALITA' DEL CAMPIONAMENTO")
    println("="^70)
    sort!(riepilogo, [:n_missing_finale_griglia, order(:n_osservazioni, rev=true)])
    println(riepilogo)

    return riepilogo, df_raw
end

# ================================================================
# [COVARIATE: CONVERSIONE DEL NOME PER API]
# ================================================================

# OK - Variabili meteo storiche disponibili via Open-Meteo Archive API
const VARIABILI_OPENMETEO = Dict(
    "temperature" => "temperature_2m",
    "wind_speed"  => "wind_speed_10m",
    "radiation"   => "shortwave_radiation",
    "cloud_cover" => "cloud_cover",
)

# ================================================================
# [SUDDIVISIONE SPAZIALE IN CELLE]
# ================================================================

# OK
function cella_di(lat::Float64, lon::Float64, dim_cella::Float64)
    """
    Converte coordinate geografiche negli indici interi della cella di binning spaziale.

    INPUT:
    lat       : Latitudine in gradi.
    lon       : Longitudine in gradi.
    dim_cella : Lato della cella in gradi (es. 0.05°).

    OUTPUT:
    Tuple{Int, Int}, indici (i_lat, i_lon) della cella che contiene il punto.
    """
    return (floor(Int, lat / dim_cella), floor(Int, lon / dim_cella))
end

# OK
function centroide_cella(i_lat::Int, i_lon::Int, dim_cella::Float64)
    """
    Calcola le coordinate geografiche del centroide di una cella dagli indici interi.
    È l'inverso di cella_di: dagli indici risale al centro geografico della cella.

    INPUT:
    i_lat     : Indice intero della cella in latitudine.
    i_lon     : Indice intero della cella in longitudine.
    dim_cella : Lato della cella in gradi (es. 0.05°).

    OUTPUT:
    Tuple{Float64, Float64}, coordinate (lat_centro, lon_centro) del centroide in gradi.
    """
    return ((i_lat + 0.5) * dim_cella, (i_lon + 0.5) * dim_cella)
end

# ================================================================
# [INTERPOLAZIONE ORARIA]
# ================================================================

# OK
function valore_interpolato_orario(t::DateTime, lookup::Dict{DateTime,Float64})
    """
    Interpola linearmente il valore di una variabile meteo oraria al timestamp
    esatto t, usando i valori dell'ora precedente e successiva nella lookup table.

    INPUT:
    t      : Timestamp esatto del punto GPS (DateTime).
    lookup : Dict{DateTime, Float64} - tabella oraria timestamp --> valore,
             prodotta da fetch_variabile_openmeteo_cella.

    OUTPUT:
    Valore interpolato linearmente (Float64), oppure:
      - il valore dell'ora disponibile, se solo una delle due è presente
      - NaN, se nessuna delle due ore è disponibile nella lookup table
    """
    
    # Il problema che risolve:
    # Meteo disponibile: 14:00 --> 28.5°C,  15:00 --> 27.0°C
    # GPS timestamp:     14:23
    # --> serve il valore a 14:23, non a 14:00 o 15:00

    # Indivudare le due ore che circondano t nella lookup table oraria
    ora_bassa = DateTime(year(t), month(t), day(t), hour(t))    # ex: 14:00
    ora_alta  = ora_bassa + Dates.Hour(1)                       # ex: 15:00

    # Recupera i valori dalla lookup table (NaN se l'ora non è disponibile)
    v_bassa = get(lookup, ora_bassa, NaN)  # ex: 28.5  (NaN se non disponibile)
    v_alta  = get(lookup, ora_alta,  NaN)  # ex: 27.0  (NaN se non disponibile)

    if !isnan(v_bassa) && !isnan(v_alta)

        # Frazione di ora trascorsa da ora_bassa a t, in [0, 1]
        frazione = Dates.value(t - ora_bassa) / (1000 * 60 * 60)   # ex: 23min/60min = 0.383
        return v_bassa + frazione * (v_alta - v_bassa)             # ex: 28.5 + 0.383*(27.0-28.5) = 27.93°C
    
        # Casi Degeneri: I casi degeneri si verificano ai bordi del periodo o in caso di dati mancanti nell'API:
    elseif !isnan(v_bassa)
        return v_bassa   # manca l'ora successiva --> usa l'ora precedente
    
    elseif !isnan(v_alta)
        return v_alta    # manca l'ora precedente --> usa l'ora successiva
    
    else
        return NaN       # nessuna delle due disponibile
    end

end

# ================================================================
# [FETCH METEO - VIA OPENMATEO API]
# ================================================================

# OK
function fetch_meteo_cella(nomi_variabili_api::Vector{String}, lat_centro::Float64, lon_centro::Float64, t_start::DateTime, t_end::DateTime)

    """
    Chiama l'archivio storico Open-Meteo per più variabili in UNA sola richiesta su una sola
    posizione (centroide di cella) e restituisce una lookup table oraria per variabile.

    INPUT:
    nomi_variabili_api : Nomi delle variabili nel formato API Open-Meteo (es. ["temperature_2m", "wind_speed_10m"]).
    lat_centro         : Latitudine del centroide della cella (gradi).
    lon_centro         : Longitudine del centroide della cella (gradi).
    t_start            : DateTime di inizio del periodo richiesto.
    t_end              : DateTime di fine del periodo richiesto.

    OUTPUT:
    Dict{String, Dict{DateTime, Float64}}: per ogni variabile, tabella oraria timestamp --> valore.
    Le variabili il cui fetch fallisce restano con tabella vuota (--> NaN in df_grid).

    NOTE:
    - hourly            : dati orari, coerenti con il campionamento sub-orario/orario dei GPS.
    - wind_speed_unit=ms: m/s invece di km/h (default dell'API), unità coerente prima della standardizzazione.
    - timezone=UTC      : i timestamp GPS Movebank sono in UTC; un altro fuso orario sfaserebbe meteo e posizioni.
    - I valori null del JSON (ore non disponibili nell'archivio) diventano NaN: JSON3 li legge come `nothing`,
      non come `missing`, quindi serve something(v, NaN) e non coalesce(v, NaN).
    """

    data_inizio = Dates.format(Dates.Date(t_start), "yyyy-mm-dd")
    data_fine   = Dates.format(Dates.Date(t_end),   "yyyy-mm-dd")

    url = "https://archive-api.open-meteo.com/v1/archive" *
          "?latitude=$(round(lat_centro, digits=4))" *
          "&longitude=$(round(lon_centro, digits=4))" *
          "&start_date=$data_inizio&end_date=$data_fine" *
          "&hourly=$(join(nomi_variabili_api, ","))&wind_speed_unit=ms&timezone=UTC"

    println("    --> $(join(nomi_variabili_api, ", "))  @ ($(round(lat_centro,digits=4)), $(round(lon_centro,digits=4)))")

    lookup = Dict{String, Dict{DateTime,Float64}}(v => Dict{DateTime,Float64}() for v in nomi_variabili_api)
    try
        resp       = http_con_retry(() -> HTTP.get(url; readtimeout = 120), "Open-Meteo ($(round(lat_centro,digits=4)), $(round(lon_centro,digits=4)))")
        meteo_json = JSON3.read(String(resp.body))

        # Timestamp ISO 8601 senza secondi: "yyyy-mm-ddTHH:MM"
        meteo_times = DateTime.(String.(meteo_json.hourly.time), dateformat"yyyy-mm-ddTHH:MM")

        for v in nomi_variabili_api
            if !haskey(meteo_json.hourly, Symbol(v))
                @warn "Open-Meteo: variabile $v assente nella risposta"
                continue
            end
            valori = getproperty(meteo_json.hourly, Symbol(v))
            tab    = lookup[v]
            for (t, x) in zip(meteo_times, valori)
                tab[t] = (x === nothing || x === missing) ? NaN : Float64(x)
            end
        end
    catch e
        e isa InterruptException && rethrow()
        @warn "Fetch Open-Meteo fallito su cella ($lat_centro, $lon_centro)" exception = e
    end

    return lookup
end

# OK
function fetch_variabile_openmeteo_cella(nome_variabile_api::String, lat_centro::Float64, lon_centro::Float64, t_start::DateTime, t_end::DateTime)

    """
    Versione a variabile singola (mantenuta per compatibilità): vedi fetch_meteo_cella.

    OUTPUT:
    lookup : Dict{DateTime, Float64} - tabella oraria timestamp --> valore. Vuota se la chiamata API fallisce.
    """

    return fetch_meteo_cella([nome_variabile_api], lat_centro, lon_centro, t_start, t_end)[nome_variabile_api]
end

# OK
function riempi_covariate_meteo!(df_grid::DataFrame, nomi_covariate::Vector{String}, lat_gradi::Vector{Float64}, lon_gradi::Vector{Float64}, t_start::DateTime, t_end::DateTime; dim_cella::Float64 = 0.05, interpola::Bool = true)

    """
    Riempie le covariate meteo (chiavi di VARIABILI_OPENMETEO) nelle righe con coordinate valide e valore NaN,
    con UNA richiesta Open-Meteo per cella spaziale per tutte le variabili insieme (prima: una per variabile per cella).

    INPUT:
    df_grid        : DataFrame sulla griglia temporale regolare (modificato in-place).
    nomi_covariate : Covariate meteo da riempire (es. ["temperature", "wind_speed"]).
    lat_gradi      : Latitudini in gradi usate per la cella (NaN --> riga non riempita).
    lon_gradi      : Longitudini in gradi usate per la cella (NaN --> riga non riempita).
    t_start, t_end : Estremi temporali della traiettoria.
    dim_cella      : Lato della cella in gradi (default 0.05°).
    interpola      : Interpolazione lineare tra le due ore che circondano t (altrimenti ora troncata).

    OUTPUT:
    Modifica df_grid in-place.
    """

    isempty(nomi_covariate) && return
    cols    = [Symbol(c) for c in nomi_covariate]
    var_api = [VARIABILI_OPENMETEO[c] for c in nomi_covariate]

    n_nan_prima = Dict(c => count(isnan, df_grid[!, Symbol(c)]) for c in nomi_covariate)

    # Righe da riempire: coordinate valide e almeno una covariata meteo NaN
    idx_da_riempire = findall(i -> !isnan(lat_gradi[i]) && !isnan(lon_gradi[i]) && any(c -> isnan(df_grid[i, c]), cols), 1:nrow(df_grid))
    if isempty(idx_da_riempire)
        println("Meteo ($(join(nomi_covariate, ", "))): nessun valore mancante con coordinate valide, API non necessaria.")
        return
    end

    # Binning spaziale: una richiesta per cella di dim_cella° × dim_cella° invece che per punto
    celle_uniche = unique(cella_di(lat_gradi[i], lon_gradi[i], dim_cella) for i in idx_da_riempire)
    println("Meteo ($(join(nomi_covariate, ", "))): $(length(idx_da_riempire)) righe da riempire su $(length(celle_uniche)) celle spaziali (lato $(dim_cella)°).")

    lookup_per_cella = Dict{Tuple{Int,Int}, Dict{String, Dict{DateTime,Float64}}}()
    for cella in celle_uniche
        lat_c, lon_c = centroide_cella(cella[1], cella[2], dim_cella)
        lookup_per_cella[cella] = fetch_meteo_cella(var_api, lat_c, lon_c, t_start, t_end)
    end

    for i in idx_da_riempire
        cella = cella_di(lat_gradi[i], lon_gradi[i], dim_cella)
        t     = df_grid.timestamp[i]
        for (col, v) in zip(cols, var_api)
            isnan(df_grid[i, col]) || continue
            lookup = lookup_per_cella[cella][v]
            df_grid[i, col] = interpola ? valore_interpolato_orario(t, lookup) : get(lookup, DateTime(Dates.year(t), Dates.month(t), Dates.day(t), Dates.hour(t)), NaN)
        end
    end

    for c in nomi_covariate
        n_nan_dopo = count(isnan, df_grid[!, Symbol(c)])
        println("$c: $(n_nan_prima[c] - n_nan_dopo) valori riempiti via API ($(n_nan_dopo) ancora NaN su $(nrow(df_grid))).")
    end
end

# OK
function riempi_covariata_meteo!(df_grid::DataFrame, nome_covariata::String, lat_gradi::Vector{Float64}, lon_gradi::Vector{Float64}, t_start::DateTime, t_end::DateTime; dim_cella::Float64 = 0.05, interpola::Bool = true)

    """
    Versione a covariata singola (mantenuta per compatibilità): vedi riempi_covariate_meteo!.
    """

    riempi_covariate_meteo!(df_grid, [nome_covariata], lat_gradi, lon_gradi, t_start, t_end; dim_cella = dim_cella, interpola = interpola)
end

# ================================================================
# [DAY / NIGHT]
# ================================================================

# OK
function alba_tramonto_utc(data::Date, lat::Float64, lon::Float64)

    """
    Calcola alba e tramonto in UTC per una data e posizione geografica,
    usando la formula solare NOAA approssimata.

    INPUT:
    data : Data per cui calcolare alba e tramonto (giorno solare il cui mezzogiorno cade alle 12:00 - 4·lon minuti UTC di data).
    lat  : Latitudine in gradi decimali (positivo = Nord).
    lon  : Longitudine in gradi decimali (positivo = Est).

    OUTPUT:
    NamedTuple (alba, tramonto, stato):
      stato = :normale       --> alba, tramonto::DateTime in UTC (possono cadere nel giorno UTC precedente o successivo);
      stato = :sempre_giorno --> sole di mezzanotte (cos_ha < -1), alba = tramonto = nothing;
      stato = :sempre_notte  --> notte polare (cos_ha > 1),      alba = tramonto = nothing.
    """

    # Posizione orbitale terrestre: angolo in radianti che descrive dove si trova
    # la Terra nella sua orbita (0 al 1° gennaio, 2π al 31 dicembre)
    jday  = Dates.dayofyear(data)
    gamma = 2π/365 * (jday - 1)

    # Equazione del tempo: correzione in minuti per l'orbita ellittica (non circolare)
    eqtime = 229.18 * (0.000075 + 0.001868*cos(gamma) - 0.032077*sin(gamma) - 0.014615*cos(2gamma) - 0.040849*sin(2gamma))

    # Declinazione solare: angolo tra il sole e l'equatore (-23.5° in inverno, +23.5° in estate)
    decl   = 0.006918 - 0.399912*cos(gamma) + 0.070257*sin(gamma) - 0.006758*cos(2gamma) + 0.000907*sin(2gamma) - 0.002697*cos(3gamma) + 0.00148*sin(3gamma)

    # Angolo orario al tramonto/alba:
    # 90.833° invece di 90° per tenere conto della rifrazione atmosferica e del diametro solare
    lat_r  = deg2rad(lat)
    cos_ha = cos(deg2rad(90.833)) / (cos(lat_r) * cos(decl)) - tan(lat_r) * tan(decl)

    # cos_ha < -1: il sole non scende mai sotto l'orizzonte (sole di mezzanotte)
    # cos_ha >  1: il sole non sale mai sopra l'orizzonte (notte polare)
    cos_ha < -1 && return (alba = nothing, tramonto = nothing, stato = :sempre_giorno)
    cos_ha >  1 && return (alba = nothing, tramonto = nothing, stato = :sempre_notte)

    # Conversione in minuti dall'inizio del giorno UTC:
    # 720 = mezzogiorno solare in minuti; 4 minuti per grado di longitudine
    ha          = acos(cos_ha)
    sunrise_min = 720 - 4*(lon + rad2deg(ha)) - eqtime
    sunset_min  = 720 - 4*(lon - rad2deg(ha)) - eqtime

    sunrise = DateTime(data) + Dates.Millisecond(round(Int, sunrise_min * 60 * 1000))
    sunset  = DateTime(data) + Dates.Millisecond(round(Int, sunset_min  * 60 * 1000))
    return (alba = sunrise, tramonto = sunset, stato = :normale)

end

# OK
function is_giorno(t::DateTime, lat::Float64, lon::Float64)

    """
    Restituisce 1.0 se il timestamp UTC t cade tra un'alba e il tramonto successivo per quella posizione, 0.0 altrimenti.

    INPUT:
    t   : Timestamp da classificare (DateTime, in UTC).
    lat : Latitudine in gradi decimali.
    lon : Longitudine in gradi decimali.

    OUTPUT:
    1.0 se è giorno, 0.0 se è notte (Float64).

    NOTE:
    - Bordo del giorno UTC: con longitudini lontane da 0 il tramonto (o l'alba) del giorno solare cade nel giorno UTC
      successivo (o precedente). Es. Florida d'estate: tramonto ≈ 00:15 UTC del giorno dopo. Usando solo Date(t) un
      punto alle 00:05 UTC verrebbe confrontato con l'intervallo [alba, tramonto] del giorno sbagliato e classificato notte.
      Per questo si controllano i giorni solari Date(t)-1, Date(t), Date(t)+1: è giorno se t cade in uno dei loro intervalli.
    - Alte latitudini: si guarda lo stato del giorno solare locale di t (data UTC spostata di 4·lon minuti):
      sole di mezzanotte --> 1.0, notte polare --> 0.0.
    """

    # Giorno solare locale di t: per lo stato polare
    data_locale = Date(t + Dates.Millisecond(round(Int, 4 * lon * 60 * 1000)))
    stato_loc   = alba_tramonto_utc(data_locale, lat, lon).stato
    stato_loc === :sempre_giorno && return 1.0
    stato_loc === :sempre_notte  && return 0.0

    d0 = Date(t)
    for d in (d0 - Dates.Day(1), d0, d0 + Dates.Day(1))
        at = alba_tramonto_utc(d, lat, lon)
        at.stato === :normale || continue
        (at.alba <= t <= at.tramonto) && return 1.0
    end
    return 0.0
end

# OK
function coordinate_supporto(lat_gradi::Vector{Float64}, lon_gradi::Vector{Float64})

    """
    Coordinate "di supporto" per le righe senza posizione (slot vuoti della griglia o record flaggati), da usare SOLO
    per le covariate che dipendono dalla posizione in modo debole o liscio (day_night, ed eventualmente meteo/acqua):
    le colonne x_km/y_km delle emissioni restano NaN e il modello continua a trattarle come osservazioni mancanti.

    INPUT:
    lat_gradi, lon_gradi : Coordinate in gradi sulla griglia (NaN = posizione mancante).

    OUTPUT:
    (lat_s, lon_s, gap):
      lat_s, lon_s : uguali alle originali dove valide; altrove interpolazione lineare nell'indice di griglia tra la
                     posizione valida precedente e la successiva, o la più vicina ai due estremi della traiettoria;
      gap          : distanza in slot dalla posizione valida più vicina (0 per le righe valide).
    Se non c'è alcuna posizione valida restituisce vettori NaN e gap = typemax(Int).
    (Nessuna gestione dell'antimeridiano ±180°: irrilevante per i dataset attuali.)
    """

    n      = length(lat_gradi)
    valido = [!isnan(lat_gradi[i]) && !isnan(lon_gradi[i]) for i in 1:n]
    idx_v  = findall(valido)

    lat_s = copy(lat_gradi)
    lon_s = copy(lon_gradi)
    gap   = zeros(Int, n)

    if isempty(idx_v)
        fill!(lat_s, NaN); fill!(lon_s, NaN); fill!(gap, typemax(Int))
        return lat_s, lon_s, gap
    end

    # Estremo iniziale e finale: posizione valida più vicina
    for i in 1:(idx_v[1] - 1)
        lat_s[i] = lat_gradi[idx_v[1]];  lon_s[i] = lon_gradi[idx_v[1]];  gap[i] = idx_v[1] - i
    end
    for i in (idx_v[end] + 1):n
        lat_s[i] = lat_gradi[idx_v[end]]; lon_s[i] = lon_gradi[idx_v[end]]; gap[i] = i - idx_v[end]
    end

    # Buchi interni: interpolazione lineare tra le due posizioni valide che li racchiudono
    for r in 1:(length(idx_v) - 1)
        a, b = idx_v[r], idx_v[r+1]
        b - a > 1 || continue
        for i in (a + 1):(b - 1)
            w        = (i - a) / (b - a)
            lat_s[i] = (1 - w) * lat_gradi[a] + w * lat_gradi[b]
            lon_s[i] = (1 - w) * lon_gradi[a] + w * lon_gradi[b]
            gap[i]   = min(i - a, b - i)
        end
    end

    return lat_s, lon_s, gap
end

# OK
function riempi_day_night!(df_grid::DataFrame, lat_gradi::Vector{Float64}, lon_gradi::Vector{Float64})

    """
    Calcola la covariata day_night (1.0 = giorno, 0.0 = notte) per OGNI slot della griglia, usando la formula
    solare NOAA approssimata. Non richiede chiamate di rete.

    INPUT:
    df_grid   : DataFrame sulla griglia temporale regolare (modificato in-place).
                Deve contenere le colonne :day_night e :timestamp.
    lat_gradi : Vettore delle latitudini in gradi (lunghezza = nrow(df_grid)), NaN dove la posizione manca.
    lon_gradi : Vettore delle longitudini in gradi (lunghezza = nrow(df_grid)), NaN dove la posizione manca.

    OUTPUT:
    Modifica df_grid in-place.

    NOTE:
    day_night dipende dal tempo e solo debolmente dalla posizione (1° di longitudine sposta alba e tramonto di 4 minuti).
    Le righe senza posizione usano quindi le coordinate di supporto (coordinate_supporto): prima restavano NaN e il
    modello le trattava come covariate mancanti da imputare, pur essendo note.
    """

    lat_s, lon_s, gap = coordinate_supporto(lat_gradi, lon_gradi)

    n_supporto = 0
    for i in 1:nrow(df_grid)
        isnan(lat_s[i]) && continue
        df_grid[i, :day_night] = is_giorno(df_grid.timestamp[i], lat_s[i], lon_s[i])
        gap[i] > 0 && (n_supporto += 1)
    end

    n_nan = count(isnan, df_grid.day_night)
    println("day_night: calcolato localmente su $(nrow(df_grid) - n_nan)/$(nrow(df_grid)) righe ($n_supporto con coordinate di supporto, max gap $(maximum(gap; init = 0)) slot).")

end

# OK
function ora_locale_approx(t::DateTime, lon::Float64)::Int64
    
    """
    Approssima l'ora locale (0-23) di un timestamp UTC t in base alla longitudine,
    usando l'offset solare di 1 ora ogni 15°. Usata esclusivamente per i plot orari
    (pattern circadiani) - non incide sul calcolo di alcuna covariata, che resta
    internamente in UTC. Non tiene conto di fusi orari politici o ora legale.

    INPUT:
    t   : Timestamp UTC (DateTime).
    lon : Longitudine in gradi decimali (es. -81° per la Florida --> offset -5 ore).

    OUTPUT:
    Ora locale approssimata in [0, 23] (Int64).
    """

    # 1 ora ogni 15° di longitudine; mod(_, 24) gestisce il cambio di giorno
    return mod(Dates.hour(t) + round(Int, lon / 15), 24)
end

# ================================================================
# [DISTANZA DA ACQUA - VIA OVERPASS API]
# ================================================================

# OK
function fetch_corpi_idrici_overpass(lat_min::Float64, lat_max::Float64, lon_min::Float64, lon_max::Float64; cache_dir::Union{Nothing,String} = nothing, tentativi_per_mirror::Int = 3, attesa_s::Float64 = 10.0)
    
    """
    Scarica la geometria di tutti i corpi idrici nel bounding box specificato
    tramite Overpass API (OpenStreetMap), con fallback su mirror pubblici alternativi.

    INPUT:
    lat_min, lat_max : Limiti latitudine del bounding box (gradi).
    lon_min, lon_max : Limiti longitudine del bounding box (gradi).
    cache_dir        : Cartella della cache su disco della risposta JSON (nothing = nessuna cache). La geometria idrica
                       non cambia: con la cache un individuo già scaricato (o un nuovo lancio) non interroga più Overpass.
    tentativi_per_mirror, attesa_s : Ritentativi con attesa esponenziale (10, 20 s, ...) su ogni mirror prima di passare
                       al successivo: il 502 "server at capacity" di overpass-api.de chiede esplicitamente il backoff.

    OUTPUT:
    NamedTuple (punti, linee, chiuse):
      punti  : Vector{Tuple{Float64,Float64}} - tutti i vertici (lat, lon), per il plot mappa_territorio_acqua;
      linee  : Vector{Vector{Tuple{Float64,Float64}}} - una spezzata per way (o per membro di relation);
      chiuse : Vector{Bool} - true se la spezzata è il contorno chiuso di una superficie d'acqua
               (way natural=water chiusa, o membro "outer" chiuso di una relation natural=water).
    Tutto vuoto se tutti i mirror falliscono.

    NOTE:
    Con "out geom" le relation (multipoligoni: laghi grandi, fiumi larghi) NON hanno :geometry al primo livello:
    la geometria sta in members[i].geometry. Prima venivano saltate.
    """

    # Bounding box arrotondato verso l'esterno a 0.01°: la richiesta copre sempre quella originale e la chiave di cache
    # resta la stessa tra individui o lanci con traiettorie quasi uguali
    lat_min = floor(lat_min * 100) / 100;  lat_max = ceil(lat_max * 100) / 100
    lon_min = floor(lon_min * 100) / 100;  lon_max = ceil(lon_max * 100) / 100

    # Query Overpass QL:
    # way["natural"="water"]      --> laghi, stagni, paludi (poligoni)
    # way["waterway"]             --> fiumi, canali (linee)
    # relation["natural"="water"] --> corpi idrici complessi (multipoligoni)
    # out geom                    --> coordinate complete, non solo gli ID
    query = """
    [out:json][timeout:90];
    (
      way["natural"="water"]($lat_min,$lon_min,$lat_max,$lon_max);
      way["waterway"]($lat_min,$lon_min,$lat_max,$lon_max);
      relation["natural"="water"]($lat_min,$lon_min,$lat_max,$lon_max);
    );
    out geom;
    """

    # Tre mirror pubblici provati in ordine - passa al successivo solo se il precedente fallisce
    url_candidati = [
        "https://overpass-api.de/api/interpreter",
        "https://overpass.kumi.systems/api/interpreter",
        "https://overpass.openstreetmap.ru/api/interpreter",
    ]

    println("\nRichiesta corpi idrici a Overpass API (bounding box: lat [$lat_min, $lat_max], lon [$lon_min, $lon_max])")

    punti  = Tuple{Float64,Float64}[]
    linee  = Vector{Tuple{Float64,Float64}}[]
    chiuse = Bool[]

    # Aggiunge una spezzata dalla geometria JSON (vettore di {lat, lon}, eventualmente con null)
    function aggiungi_linea!(geom, superficie::Bool)
        linea = Tuple{Float64,Float64}[]
        for pt in geom
            (pt === nothing || !haskey(pt, :lat) || !haskey(pt, :lon)) && continue
            push!(linea, (Float64(pt.lat), Float64(pt.lon)))
        end
        isempty(linea) && return
        append!(punti, linea)
        push!(linee, linea)
        push!(chiuse, superficie && length(linea) >= 4 && linea[1] == linea[end])
    end

    # Lettura della risposta: dalla cache se presente, altrimenti dai mirror (con backoff) e poi scritta in cache
    path_cache = cache_dir === nothing ? nothing :
                 joinpath(cache_dir, "overpass_$(lat_min)_$(lat_max)_$(lon_min)_$(lon_max).json")

    for url in (path_cache !== nothing && isfile(path_cache) ? vcat(["cache"], url_candidati) : url_candidati)   # cache illeggibile --> si passa ai mirror
        try
            if url == "cache"
                println("  geometria idrica letta dalla cache: $path_cache")
                corpo = read(path_cache, String)
            else
                println("  tentativo su: $url")
                resp  = http_con_retry(() -> HTTP.post(url, ["Content-Type" => "text/plain"], query; readtimeout = 180),
                                       "Overpass $url"; tentativi = tentativi_per_mirror, attesa_s = attesa_s)
                corpo = String(resp.body)
            end
            dati = JSON3.read(corpo)

            for elemento in dati.elements
                tags        = haskey(elemento, :tags) ? elemento.tags : nothing
                e_superficie = tags !== nothing && haskey(tags, :natural) && String(tags.natural) == "water"

                if haskey(elemento, :geometry)
                    # way: geometria al primo livello
                    aggiungi_linea!(elemento.geometry, e_superficie)
                elseif haskey(elemento, :members)
                    # relation: geometria nei membri (solo i contorni "outer" delimitano l'acqua; gli "inner" sono isole)
                    for mem in elemento.members
                        haskey(mem, :geometry) || continue
                        ruolo = haskey(mem, :role) ? String(mem.role) : ""
                        aggiungi_linea!(mem.geometry, e_superficie && ruolo == "outer")
                    end
                end
            end

            # Scrittura in cache solo dopo un parsing riuscito (mai una risposta di errore)
            if url != "cache" && path_cache !== nothing
                mkpath(cache_dir)
                write(path_cache, corpo)
            end

            println("  Trovati $(length(punti)) vertici su $(length(linee)) elementi idrici ($(count(chiuse)) superfici chiuse) (via $url).")
            return (punti = punti, linee = linee, chiuse = chiuse)   # successo --> esce subito senza provare gli altri mirror
        catch e
            e isa InterruptException && rethrow()   # Ctrl-C interrompe davvero
            @warn "Fetch Overpass fallito su $url, provo il prossimo mirror se disponibile." exception=e
            empty!(punti); empty!(linee); empty!(chiuse)
        end
    end

    @warn "Tutti i mirror Overpass hanno fallito: distanza da acqua non calcolabile per questo individuo."
    return (punti = punti, linee = linee, chiuse = chiuse)   # vuoto
end

# OK
function distanza_km_da_acqua(lat::Float64, lon::Float64, linee::Vector{Vector{Tuple{Float64,Float64}}}, chiuse::Vector{Bool}, bbox::Vector{NTuple{4,Float64}})

    """
    Distanza minima in km da un punto geografico all'insieme dei corpi idrici, nella proiezione equirettangolare
    locale centrata nel punto (x = R·Δlon·cos(lat), y = R·Δlat).

    INPUT:
    lat, lon : Coordinate del punto di query (gradi).
    linee    : Spezzate dei corpi idrici (lat, lon).
    chiuse   : chiuse[j] = true se linee[j] è il contorno chiuso di una superficie d'acqua.
    bbox     : Bounding box in gradi di ogni spezzata (lat_min, lat_max, lon_min, lon_max), da bbox_linee.

    OUTPUT:
    Distanza minima in km (Float64): distanza dai SEGMENTI (non solo dai vertici: un fiume con vertici radi
    darebbe distanze sovrastimate); 0.0 se il punto è dentro una superficie chiusa. NaN se non ci sono corpi idrici.
    """

    isempty(linee) && return NaN

    R_terra = 6371.0                     # raggio terrestre in km
    k_lat   = R_terra * π / 180          # km per grado di latitudine
    k_lon   = k_lat * cos(deg2rad(lat))  # km per grado di longitudine alla latitudine del punto
    dmin    = Inf

    for (j, linea) in enumerate(linee)

        # Scarto rapido: se il bounding box della spezzata è più lontano di dmin, nessun suo segmento può migliorare
        la0, la1, lo0, lo1 = bbox[j]
        dx_b = max(lo0 - lon, 0.0, lon - lo1) * k_lon
        dy_b = max(la0 - lat, 0.0, lat - la1) * k_lat
        dx_b^2 + dy_b^2 >= dmin^2 && continue

        dentro = false
        for i in 1:length(linea)
            # Vertice i nel piano locale (punto di query nell'origine)
            ya = (linea[i][1] - lat) * k_lat
            xa = (linea[i][2] - lon) * k_lon

            if length(linea) == 1
                d = sqrt(xa^2 + ya^2)
                d < dmin && (dmin = d)
                break
            end
            i == length(linea) && break

            yb = (linea[i+1][1] - lat) * k_lat
            xb = (linea[i+1][2] - lon) * k_lon

            # Distanza dell'origine dal segmento [a, b]
            dx, dy = xb - xa, yb - ya
            L2 = dx^2 + dy^2
            s  = L2 > 0.0 ? clamp(-(xa*dx + ya*dy) / L2, 0.0, 1.0) : 0.0
            d  = sqrt((xa + s*dx)^2 + (ya + s*dy)^2)
            d < dmin && (dmin = d)

            # Ray casting (semiretta x > 0 dall'origine) per le superfici chiuse
            if chiuse[j] && ((ya > 0.0) != (yb > 0.0))
                x_int = xa + (0.0 - ya) * dx / dy
                x_int > 0.0 && (dentro = !dentro)
            end
        end

        dentro && return 0.0
    end

    return dmin
end

# OK
function bbox_linee(linee::Vector{Vector{Tuple{Float64,Float64}}})::Vector{NTuple{4,Float64}}
    """
    Bounding box in gradi (lat_min, lat_max, lon_min, lon_max) di ogni spezzata, per lo scarto rapido in distanza_km_da_acqua.
    """
    return [(minimum(p[1] for p in L), maximum(p[1] for p in L), minimum(p[2] for p in L), maximum(p[2] for p in L)) for L in linee]
end

# OK
function distanza_km_da_punti(lat::Float64, lon::Float64, punti_riferimento::Vector{Tuple{Float64,Float64}})
    
    """
    Distanza minima in km da un punto geografico a un insieme di punti (lat, lon), nella proiezione equirettangolare
    locale centrata nel punto di query. Mantenuta per compatibilità: riempi_water_dist! ora usa distanza_km_da_acqua.

    OUTPUT:
    Distanza minima in km (Float64). NaN se punti_riferimento è vuoto.
    """

    isempty(punti_riferimento) && return NaN

    R_terra = 6371.0   # raggio terrestre in km
    lat_r   = deg2rad(lat)
    dmin    = Inf

    for (lat_p, lon_p) in punti_riferimento
        # Proiezione equirettangolare locale centrata nel punto di query (cos della sua latitudine)
        dlat = deg2rad(lat_p - lat)
        dlon = deg2rad(lon_p - lon) * cos(lat_r)   # correzione distorsione longitudinale
        d    = R_terra * sqrt(dlat^2 + dlon^2)
        d < dmin && (dmin = d)
    end

    return dmin
end

# OK
function riempi_water_dist!(df_grid::DataFrame, lat_gradi::Vector{Float64}, lon_gradi::Vector{Float64}; margine_gradi::Float64=0.1, cache_dir::Union{Nothing,String}=nothing)
    
    """
    Calcola la distanza in km dal corpo idrico più vicino per ogni slot della griglia
    con coordinate valide. Usa una sola chiamata Overpass API per individuo - la
    geometria idrica è statica nel tempo, quindi non serve binning temporale né spaziale.

    INPUT:
    df_grid        : DataFrame sulla griglia temporale regolare (modificato in-place).
                     Deve contenere la colonna :water_dist.
    lat_gradi      : Vettore delle latitudini in gradi (lunghezza = nrow(df_grid)).
    lon_gradi      : Vettore delle longitudini in gradi (lunghezza = nrow(df_grid)).
    margine_gradi  : Margine aggiunto al bounding box in gradi (default: 0.1° ≈ 11 km),
                     per catturare corpi idrici vicini ai bordi della traiettoria.

    OUTPUT:
    Modifica df_grid in-place. Restituisce punti_acqua::Vector{Tuple{Float64,Float64}} -
    lista di coordinate (lat, lon) dei corpi idrici scaricati, utilizzabile per il plot
    mappa_territorio_acqua. Vuota se il fetch fallisce o se non ci sono punti da calcolare.
    """

    # Individua i punti da riempire: NaN in water_dist e coordinate valide
    idx_validi = findall(i -> isnan(df_grid[i, :water_dist]) && !isnan(lat_gradi[i]) && !isnan(lon_gradi[i]), 1:nrow(df_grid))
    if isempty(idx_validi)
        println("water_dist: nessun valore mancante da calcolare.")
        return Tuple{Float64,Float64}[]   # ← restituisce vettore vuoto
    end

    # Bounding box della traiettoria + margine per catturare corpi idrici ai bordi
    lat_min = minimum(lat_gradi[idx_validi]) - margine_gradi
    lat_max = maximum(lat_gradi[idx_validi]) + margine_gradi
    lon_min = minimum(lon_gradi[idx_validi]) - margine_gradi
    lon_max = maximum(lon_gradi[idx_validi]) + margine_gradi

    # Una sola chiamata API per tutta la traiettoria dell'individuo
    acqua = fetch_corpi_idrici_overpass(lat_min, lat_max, lon_min, lon_max; cache_dir = cache_dir)
    bbox  = bbox_linee(acqua.linee)

    # Calcola la distanza minima per ogni slot con coordinate valide
    n_riempiti = 0
    for i in idx_validi
        valore = distanza_km_da_acqua(lat_gradi[i], lon_gradi[i], acqua.linee, acqua.chiuse, bbox)
        df_grid[i, :water_dist] = valore
        !isnan(valore) && (n_riempiti += 1)
    end

    println("water_dist: $n_riempiti / $(length(idx_validi)) valori calcolati con successo.")
    return acqua.punti   # ← restituisce i punti per il plot
end

# ================================================================
# [REAL DATA HOURLY PATTERN]
# ================================================================

function hourly_pattern_plot(ora_giorno::Vector{Int64}, valore::Vector{Float64}, percorso::String, filename::String; ylab_str::String="Value", title_str::String="Hourly pattern")

    path_png = joinpath(percorso, filename)
    path_pdf = replace(path_png, ".png" => ".pdf")

    # Covariata tutta NaN (es. fetch fallito): R non può costruire gli assi, il grafico si salta
    if !any(isfinite, valore)
        @warn "hourly_pattern_plot: nessun valore finito per '$ylab_str', grafico $filename saltato."
        return nothing
    end

    @rput ora_giorno valore ylab_str title_str path_pdf

    R"""
    # Fattore con tutti i livelli 0:23: la posizione i del boxplot corrisponde sempre all'ora i-1, anche se alcune ore non sono campionate
    ora_giorno <- factor(ora_giorno, levels = 0:23)
    pdf(path_pdf, width=12, height=6)
    par(mar=c(4.5, 5, 3.5, 2), bg="white", font.main=1)

    boxplot(valore ~ ora_giorno,
            col      = adjustcolor("#4393C3", alpha.f=0.75),
            border   = adjustcolor("#2b6a9e", alpha.f=0.9),
            xlab     = "Hour of day",
            ylab     = ylab_str,
            main     = title_str,
            outline  = FALSE,
            axes     = FALSE,
            medlwd   = 1.8,
            whisklty = 1)

    axis(1, at=1:24, labels=0:23, cex.axis=0.85, col.axis="grey40")
    axis(2, cex.axis=0.85, col.axis="grey40", las=1)

    abline(h=pretty(range(valore, na.rm=TRUE), n=5), col="grey93", lwd=0.5)

    boxplot(valore ~ ora_giorno,
            col      = adjustcolor("#4393C3", alpha.f=0.75),
            border   = adjustcolor("#2b6a9e", alpha.f=0.9),
            outline  = FALSE,
            axes     = FALSE,
            medlwd   = 1.8,
            whisklty = 1,
            add      = TRUE)

    rect(0.5,  par("usr")[3], 5.5,  par("usr")[4], col=rgb(0,0,0.3,0.04), border=NA)
    rect(19.5, par("usr")[3], 24.5, par("usr")[4], col=rgb(0,0,0.3,0.04), border=NA)
    legend("topright", bty="n", cex=0.85,
           legend="Night hours",
           fill=rgb(0,0,0.3,0.08), border=NA)

    box(col="grey70", lwd=0.8)
    dev.off()
    """

    return path_png
end

# ================================================================
# [MAPPA TERRITORIO + CORPI IDRICI]
# ================================================================

# TODO
function mappa_territorio_temporale(lon_gradi::Vector{Float64}, lat_gradi::Vector{Float64}, percorso::String, filename::String; title_str::String="Trajectory over time")
    """
    Mappa geografica della traiettoria in coordinate lon/lat (gradi), con gradiente
    temporale blu --> giallo --> rosso. Non mostra i corpi idrici - per quello usare
    mappa_territorio_acqua.

    INPUT:
    lon_gradi : Vettore delle longitudini in gradi (lunghezza = nrow(df_grid)).
    lat_gradi : Vettore delle latitudini in gradi (lunghezza = nrow(df_grid)).
    percorso  : Cartella dove salvare il PNG.
    filename  : Nome del file PNG.
    title_str : Titolo del plot.

    OUTPUT:
    path_png : Percorso del file PNG salvato.
    """

    path_png   = joinpath(percorso, filename)
    idx_validi = .!isnan.(lon_gradi) .& .!isnan.(lat_gradi)
    lon_ok     = lon_gradi[idx_validi]
    lat_ok     = lat_gradi[idx_validi]
    n_ok       = length(lon_ok)
    col_idx    = n_ok > 1 ? round.(Int, range(1, 100, length=n_ok)) : [50]

    @rput lon_ok lat_ok col_idx n_ok title_str path_png

    R"""
    png(path_png, type="cairo", width=900, height=900)
    par(mar=c(5, 5, 4, 7), xpd=FALSE)

    cols_traj <- colorRampPalette(c("royalblue", "gold", "firebrick"))(100)

    xl <- range(lon_ok, na.rm=TRUE)
    yl <- range(lat_ok, na.rm=TRUE)
    xl <- xl + c(-1,1) * diff(xl) * 0.15
    yl <- yl + c(-1,1) * diff(yl) * 0.15

    plot(NULL, xlim=xl, ylim=yl,
         xlab="Longitude (deg)", ylab="Latitude (deg)",
         main=title_str, asp=1)

    # Segmenti colorati per tempo
    if (n_ok > 1) {
        for (i in 1:(n_ok-1)) {
            segments(lon_ok[i], lat_ok[i], lon_ok[i+1], lat_ok[i+1],
                     col=cols_traj[col_idx[i]], lwd=1.3)
        }
    }
    points(lon_ok, lat_ok, pch=16, cex=0.4, col=cols_traj[col_idx])

    # Inizio e fine
    points(lon_ok[1],    lat_ok[1],    pch=17, cex=2.2, col="darkgreen")
    points(lon_ok[n_ok], lat_ok[n_ok], pch=15, cex=2.2, col="firebrick")

    legend("topleft",
           legend = c("Start", "End"),
           col    = c("darkgreen", "firebrick"),
           pch    = c(17, 15), bty="n")

    # Colorbar temporale
    par(xpd=TRUE)
    n_cb  <- 50
    cb_y  <- seq(yl[1], yl[2], length.out=n_cb+1)
    cb_x0 <- xl[2] + diff(xl)*0.03
    cb_x1 <- xl[2] + diff(xl)*0.07
    cb_cols <- colorRampPalette(c("royalblue","gold","firebrick"))(n_cb)
    for (k in 1:n_cb) {
        rect(cb_x0, cb_y[k], cb_x1, cb_y[k+1], col=cb_cols[k], border=NA)
    }
    rect(cb_x0, cb_y[1], cb_x1, cb_y[n_cb+1], border="grey40")
    text(cb_x1 + diff(xl)*0.01, cb_y[n_cb+1], "End",    adj=0, cex=0.75)
    text(cb_x1 + diff(xl)*0.01, cb_y[1],       "Start",  adj=0, cex=0.75)

    dev.off()
    """

    return path_png
end

function mappa_territorio_acqua(lon_gradi::Vector{Float64}, lat_gradi::Vector{Float64}, percorso::String, filename::String; punti_acqua::Vector{Tuple{Float64,Float64}}=Tuple{Float64,Float64}[], title_str::String="Territory map and water bodies")

    path_png   = joinpath(percorso, filename)
    path_pdf   = replace(path_png, ".png" => ".pdf")
    idx_validi = .!isnan.(lon_gradi) .& .!isnan.(lat_gradi)
    lon_ok     = lon_gradi[idx_validi]
    lat_ok     = lat_gradi[idx_validi]
    n_ok       = length(lon_ok)

    has_acqua = !isempty(punti_acqua)
    acqua_lat = has_acqua ? [p[1] for p in punti_acqua] : Float64[]
    acqua_lon = has_acqua ? [p[2] for p in punti_acqua] : Float64[]

    @rput lon_ok lat_ok n_ok has_acqua acqua_lat acqua_lon title_str path_pdf

    R"""
    pdf(path_pdf, width=8, height=8)
    par(mar=c(4.5, 4.5, 3.5, 2), bg="white", font.main=1)

    xl <- range(lon_ok, na.rm=TRUE)
    yl <- range(lat_ok, na.rm=TRUE)
    xl <- xl + c(-1,1) * diff(xl) * 0.08
    yl <- yl + c(-1,1) * diff(yl) * 0.08

    plot(NULL, xlim=xl, ylim=yl,
         xlab="Longitude (deg)", ylab="Latitude (deg)",
         main=title_str, asp=1,
         cex.main=1.3, font.main=1, cex.lab=1.1,
         col.lab="grey20", axes=FALSE)

    axis(1, cex.axis=0.85, col.axis="grey40")
    axis(2, cex.axis=0.85, col.axis="grey40", las=1)
    abline(h=pretty(yl, n=5), v=pretty(xl, n=5), col="grey95", lwd=0.4)

    # Corpi idrici: punti blu ben visibili
    if (has_acqua && length(acqua_lon) > 0) {
        ok_acqua <- acqua_lon >= xl[1] & acqua_lon <= xl[2] &
                    acqua_lat >= yl[1] & acqua_lat <= yl[2]
        if (any(ok_acqua)) {
            points(acqua_lon[ok_acqua], acqua_lat[ok_acqua],
                pch=16, cex=0.35, col=adjustcolor("#1a6faf", alpha.f=0.63))
        }
    }

    # Traiettoria: molto trasparente per non coprire i corpi idrici
    if (n_ok > 1) {
        segments(lon_ok[-n_ok], lat_ok[-n_ok],
                 lon_ok[-1],    lat_ok[-1],
                 col=adjustcolor("grey40", alpha.f=0.25), lwd=0.7)
    }
    points(lon_ok, lat_ok, pch=16, cex=0.3,
           col=adjustcolor("grey40", alpha.f=0.45))

    # Inizio e fine
    points(lon_ok[1],    lat_ok[1],    pch=24, cex=1.6,
           col="darkgreen", bg=adjustcolor("darkgreen",0.85), lwd=1.4)
    points(lon_ok[n_ok], lat_ok[n_ok], pch=22, cex=1.6,
           col="firebrick", bg=adjustcolor("firebrick",0.85), lwd=1.4)

    leg_lab <- c("Start", "End", "Trajectory")
    leg_col <- c("darkgreen", "firebrick", "grey40")
    leg_pch <- c(24, 22, 16)
    leg_bg  <- c(adjustcolor("darkgreen",0.85), adjustcolor("firebrick",0.85), NA)
    if (has_acqua && length(acqua_lon) > 0) {
        leg_lab <- c(leg_lab, "Water bodies")
        leg_col <- c(leg_col, "#1a6faf")
        leg_pch <- c(leg_pch, 16)
        leg_bg  <- c(leg_bg, NA)
    }
    legend("topleft", legend=leg_lab, col=leg_col, pch=leg_pch,
           pt.bg=leg_bg, pt.lwd=1.4, bty="n", cex=0.90)

    box(col="grey70", lwd=0.8)
    dev.off()
    """

    return path_png
end

# ================================================================
# [TIMELINE DEI DATI MANCANTI]
# ================================================================

# TODO
function timeline_missing_plot(df_grid::DataFrame, lista_covariate::Vector{String}, percorso::String, filename::String; title_str::String="Missing-data timeline")
    
    """
    Visualizza, per ogni slot della griglia temporale, lo stato di completezza
    dei dati: coordinate GPS e ciascuna covariata. Verde = presente, rosso = mancante.
    Utile per valutare la qualita del dataset prima di lanciare MCMC.

    INPUT:
    df_grid        : DataFrame sulla griglia temporale regolare (post-riempimento covariate,
                     pre-standardizzazione - sezione 10).
    lista_covariate: Vettore dei nomi delle covariate da includere nel plot.
    percorso       : Cartella dove salvare il PNG.
    filename       : Nome del file PNG.
    title_str      : Titolo del plot.

    OUTPUT:
    path_png : Percorso del file PNG salvato.
    """

    path_png = joinpath(percorso, filename)
    T        = nrow(df_grid)

    # Riga 1: coordinate GPS (x_km/y_km mancanti --> slot vuoto o GPS invalido)
    miss_coords = isnan.(df_grid.x_km) .| isnan.(df_grid.y_km)

    # Righe 2+: una per covariata
    miss_cov = [isnan.(df_grid[!, Symbol(c)]) for c in lista_covariate]

    n_cov    = length(lista_covariate)
    n_layers = 1 + n_cov

    # Matrice n_layers x T: 1.0 = presente, 0.0 = mancante
    mat = ones(Float64, n_layers, T)
    mat[1, :] .= Float64.(.!miss_coords)
    for (j, mc) in enumerate(miss_cov)
        mat[1+j, :] .= Float64.(.!mc)
    end

    # Etichette righe (ordine invertito per image: prima riga in alto)
    layer_labels = ["coordinates", lista_covariate...]

    # Conteggi missing per diagnostica
    n_miss_coords = sum(miss_coords)
    n_miss_cov    = [sum(mc) for mc in miss_cov]

    @rput mat n_layers T layer_labels title_str path_png n_miss_coords n_miss_cov

    R"""
    h <- max(400, 120 * n_layers)
    png(path_png, type="cairo", width=1400, height=h)
    par(mar=c(5, 9, 4, 8))

    # image: righe = layer (y), colonne = slot (x)
    # t(mat[n_layers:1, ]) inverte l'ordine delle righe cosi la prima appare in alto
    image(1:T, 1:n_layers, t(mat[n_layers:1, ]),
          col   = c("#E74C3C", "#2ECC71"),   # rosso = mancante, verde = presente
          zlim  = c(0, 1),
          xlab  = "Time slot",
          ylab  = "",
          main  = title_str,
          axes  = FALSE)

    axis(1)
    axis(2, at=1:n_layers, labels=rev(layer_labels), las=1, cex.axis=0.9)

    # Annotazioni missing a destra
    n_miss_all <- c(n_miss_coords, n_miss_cov)
    par(xpd=TRUE)
    for (i in seq_len(n_layers)) {
        text(T * 1.01, n_layers - i + 1,
             paste0(n_miss_all[i], "/", T),
             adj=0, cex=0.75, col="grey30")
    }

    legend("topright", inset=c(-0.08, 0),
           legend=c("Observed", "Missing"),
           fill=c("#2ECC71", "#E74C3C"),
           bty="n", cex=0.85, xpd=TRUE)

    box()
    dev.off()
    """

    return path_png
end

# ================================================================
# [ROSA DEI BEARING]
# ================================================================

# TODO
function rosa_bearing_plot(bearing::Vector{Float64}, percorso::String, filename::String; n_settori::Int=16, title_str::String="Bearing rose (absolute direction)")
    
    """
    Rosa dei venti dei bearing angle: istogramma circolare delle direzioni assolute
    di movimento. Rivela se l'animale ha direzioni preferenziali (es. movimenti
    prevalentemente nord-sud, o verso l'acqua).
    Convenzione: 0 = Est, pi/2 = Nord (atan2 standard).

    INPUT:
    bearing   : Vettore dei bearing angle in radianti (da compute_movement_metrics).
                Puo contenere NaN: vengono filtrati.
    percorso  : Cartella dove salvare il PNG.
    filename  : Nome del file PNG.
    n_settori : Numero di settori del diagramma polare (default: 16).
    title_str : Titolo del plot.

    OUTPUT:
    path_png : Percorso del file PNG salvato.
    """

    path_png   = joinpath(percorso, filename)

    # Filtra NaN e valori non finiti
    bearing_ok = filter(isfinite, bearing)
    n_ok       = length(bearing_ok)

    @rput bearing_ok n_ok n_settori title_str path_png

    R"""
    png(path_png, type="cairo", width=800, height=800)
    par(mar=c(2, 2, 4, 2))

    if (n_ok < 2) {
        plot.new()
        title(main=paste0(title_str, " (insufficient data)"))
    } else {

        # Suddivisione in settori e conteggio
        breaks  <- seq(-pi, pi, length.out=n_settori+1)
        counts  <- hist(bearing_ok, breaks=breaks, plot=FALSE)$counts
        max_cnt <- max(counts)

        # Plot area vuota
        plot(NULL, xlim=c(-1.35, 1.35), ylim=c(-1.35, 1.35),
             asp=1, axes=FALSE, xlab="", ylab="", main=title_str)

        # Cerchi concentrici di riferimento (25%, 50%, 75%, 100%)
        for (r in c(0.25, 0.5, 0.75, 1.0)) {
            theta <- seq(0, 2*pi, length.out=300)
            lines(r*cos(theta), r*sin(theta), col="grey80", lwd=0.7)
            if (r < 1.0) {
                text(0, r + 0.03,
                     paste0(round(r * max_cnt), " obs"),
                     cex=0.55, col="grey50", adj=0.5)
            }
        }
        # Assi cardinali
        abline(h=0, col="grey70", lwd=0.5, lty=2)
        abline(v=0, col="grey70", lwd=0.5, lty=2)

        # Settori colorati (gradiente di frequenza)
        cols_rose <- colorRampPalette(c("#AED6F1", "#2980B9", "#1A5276"))(100)
        for (i in seq_along(counts)) {
            if (counts[i] == 0) next
            r        <- counts[i] / max_cnt
            theta1   <- breaks[i]
            theta2   <- breaks[i+1]
            theta_s  <- seq(theta1, theta2, length.out=30)
            x_poly   <- c(0, r*cos(theta_s), 0)
            y_poly   <- c(0, r*sin(theta_s), 0)
            col_idx  <- max(1, round(counts[i] / max_cnt * 100))
            polygon(x_poly, y_poly,
                    col=cols_rose[col_idx], border="white", lwd=0.5)
        }

        # Etichette cardinali (convenzione atan2: 0=E, pi/2=N)
        text( 1.2,  0,    "E", cex=1.1, font=2)
        text(-1.2,  0,    "W", cex=1.1, font=2)
        text( 0,    1.2,  "N", cex=1.1, font=2)
        text( 0,   -1.2,  "S", cex=1.1, font=2)

        # Statistiche circolari
        cos_mean <- mean(cos(bearing_ok))
        sin_mean <- mean(sin(bearing_ok))
        r_mean   <- sqrt(cos_mean^2 + sin_mean^2)   # concentrazione circolare
        mu_mean  <- atan2(sin_mean, cos_mean)        # direzione media

        # Freccia della direzione media
        arrows(0, 0, r_mean*cos(mu_mean), r_mean*sin(mu_mean),
               col="firebrick", lwd=2.5, length=0.12)

        mtext(paste0("n=", n_ok,
                    "   direzione media: ", round(mu_mean * 180 / pi, 1), "deg",
                    "   concentrazione: ", round(r_mean, 3)),
            side=3, cex=0.75)
    }
    dev.off()
    """

    return path_png
end

# ================================================================
# [PREPROCESSING INDIVIDUO]
# ================================================================

# OK
function assegna_griglia_nonostante_collisioni(timestamps, t_start, valore_moda, griglia; valido::Union{Nothing,AbstractVector{Bool}} = nothing, verbose::Bool = true)
    
    """
    Assegna ogni osservazione al suo slot più vicino nella griglia temporale regolare,
    risolvendo le collisioni: se è fornito valido, vince prima l'osservazione con coordinate valide,
    poi (a parità di validità) quella temporalmente più vicina al punto di griglia; le restanti si scartano.

    INPUT:
    timestamps  : Vettore di DateTime delle osservazioni reali.
    t_start     : DateTime di inizio della griglia.
    valore_moda : Passo della griglia in minuti interi (Int64).
    griglia     : Vettore di DateTime dei punti della griglia regolare.
    valido      : (opzionale) valido[i] = true se l'osservazione i ha coordinate utilizzabili. Con nothing tutte
                  le osservazioni valgono come valide (regola originale: vince solo la più vicina).
    verbose     : Stampa il numero di osservazioni scartate.

    OUTPUT:
    miglior_idx_riga : Vettore Int di lunghezza length(griglia) dove:
                         miglior_idx_riga[idx] = i  --> lo slot idx è occupato dall'osservazione i
                         miglior_idx_riga[idx] = 0  --> lo slot idx è vuoto (buco nella traiettoria)
    """

    # Lunghezza della griglia
    n_grid = length(griglia)

    # Proietta ogni timestamp sul suo slot più vicino, con clamp ai bordi
    idx_osservazioni = clamp.([indice_griglia(t, t_start, valore_moda) for t in timestamps], 1, n_grid)

    # Per ogni slot si tiene traccia dell'osservazione vincente, della sua validità e della sua distanza dal punto di griglia.
    miglior_idx_riga = fill(0, n_grid)
    miglior_distanza = fill(Inf, n_grid)
    miglior_valido   = fill(false, n_grid)
    n_scartate = 0

    for (i, idx) in enumerate(idx_osservazioni)
        dist = abs(Dates.value(timestamps[i] - griglia[idx])) / (1000 * 60)
        v_i  = valido === nothing ? true : valido[i]

        # Vince la validità, poi la vicinanza temporale
        vince = miglior_idx_riga[idx] == 0 ||
                (v_i && !miglior_valido[idx]) ||
                (v_i == miglior_valido[idx] && dist < miglior_distanza[idx])

        if vince
            miglior_idx_riga[idx] != 0 && (n_scartate += 1)
            miglior_distanza[idx] = dist
            miglior_valido[idx]   = v_i
            miglior_idx_riga[idx] = i
        else
            n_scartate += 1
        end
    end

    if verbose
        n_scartate > 0 ?
            println("\n⚠️  $n_scartate osservazioni scartate per collisione (tenuta per slot quella con coordinate valide più vicina al punto di griglia).") :
            println("\nNessuna collisione: ogni osservazione reale ha un punto di griglia unico.")
    end

    return miglior_idx_riga
end

# OK
function preprocess_individuo_movimento(df_raw::DataFrame, emissione_x::String, emissione_y::String, colonna_identificativa::String, individuo_target::String, covariate::Union{Vector{String},Nothing}, flag_covariata::Union{String,Nothing}=nothing; dir_output::String, nome_dataset::String="Dataset", interpola_meteo::Bool=true, dim_cella::Float64=0.05, cov_spaziali_da_supporto::Bool=false, max_gap_supporto::Int=2)

    """
    Costruisce, per un individuo, il DataFrame sulla griglia temporale regolare letto da Load_Data_Real_STAP:
    timestamp, lon_gradi, lat_gradi, x_km, y_km (NaN = posizione mancante) e le covariate richieste (NaN = mancante,
    standardizzate tranne day_night), e lo salva in CSV.

    INPUT (principali):
    flag_covariata           : colonna che marca i record anomali (coordinate invalidate, covariate mantenute).
    interpola_meteo          : interpolazione oraria lineare del meteo.
    dim_cella                : lato in gradi delle celle per le richieste Open-Meteo.
    cov_spaziali_da_supporto : se true, meteo e water_dist si calcolano anche nelle righe senza posizione, con le
                               coordinate di supporto (interpolate nel tempo), purché distino al più max_gap_supporto
                               slot da una posizione osservata. Default false: quelle righe restano NaN e il modello le
                               imputa come covariate mancanti (comportamento precedente).
                               day_night usa SEMPRE le coordinate di supporto (dipende quasi solo dal tempo).
    max_gap_supporto         : vedi sopra.

    OUTPUT:
    (df_grid, path_csv). Scrive anche <nome_dataset>_standardizzazione_<individuo>.csv con media e deviazione standard
    originali di ogni covariata standardizzata (per riportare i coefficienti alla scala originale).
    """

    nome_dataset = String(strip(nome_dataset))

    # Distingue le covariate desiderate che sono già presenti nel CSV grezzo da quelle invece da costruire ex novo:
    lista_covariate       = covariate === nothing ? String[] : covariate
    cols_covariate_grezze = filter(c -> c in names(df_raw), lista_covariate)            # le covariate già nel CSV
    cols_covariate_nuove  = filter(c -> !(c in cols_covariate_grezze), lista_covariate) # le covariate da aggiungere

    # Print di valutazione pre-processamento.
    println("\nIndividuo selezionato: $individuo_target")
    println("Covariate già presenti nel CSV grezzo: ", isempty(cols_covariate_grezze) ? "nessuna" : join(cols_covariate_grezze, ", "))
    println("Covariate da aggiungere ex novo: ", isempty(cols_covariate_nuove) ? "nessuna" : join(cols_covariate_nuove, ", "))

    # Costruzione del percorso dove verranno caricate le analisi grafiche
    percorso = joinpath(dir_output, "EDA_dataset", "EDA_$(nome_dataset)_$(individuo_target)")
    mkpath(percorso)
    all_plots = String[]

    # ============================================================
    # 4. ESTRAZIONE E SELEZIONE COLONNE
    # ============================================================

    # Estrazione del sotto-dataset contenente solamente le righe dell'individuo target
    df_ind = filter(row -> string(row[colonna_identificativa]) == individuo_target, df_raw)
    println("\nRighe per $individuo_target: ", nrow(df_ind))

    if nrow(df_ind) == 0
        error("Nessuna riga trovata per l'individuo '$individuo_target'. Controlla il nome (case-sensitive) nel riepilogo.")
    end

    # Costruzione della lista delle colonne da estrarre da df_raw, rinominandole con nomi standardizzati indipendenti dal dataset.
    # Il punto chiave è il rinominare la coppia: (emissione_x, emissione_y) che cambiano da dataset a dataset (Movebank, Argos, ecc.), in uno standard (:lon, :lat)
    # Così come sarà necessario convertire la colonna temporale in timestamp
    colonne_select = Pair[
        "timestamp" => :timestamp,   # colonna temporale --> sempre :timestamp
        emissione_x => :lon,         # es. "location-long" --> :lon
        emissione_y => :lat,         # es. "location-lat"  --> :lat
    ]

    # Aggiunge alla lista di estrazione le covariate già presenti nel CSV, mantenendo lo stesso nome
    for c in cols_covariate_grezze
        push!(colonne_select, c => Symbol(c))
    end

    # Se flag_covariata è stata fornita, aggiunge la colonna flag alla lista delle colonne da estrarre, rinominandola :flag.
    if flag_covariata !== nothing
        push!(colonne_select, flag_covariata => :flag)
    end

    # Estrazione da df_ind solo le colonne in colonne_select, applicando anche i rinominamenti definiti prima (emissione_x --> :lon, emissione_y --> :lat, flag_covariata --> :flag, ecc.).
    df = select(df_ind, colonne_select...)

    # Conversione della colonna :timestamp da String a DateTime, usando la funzione robusta che si adatta automaticamente al formato presente nel CSV.
    df.timestamp = parse_timestamp_robusto(df.timestamp)

    # Per ogni covariata non presente nel CSV grezzo, crea una colonna nuova nel dataframe riempita interamente di missing.
    for c in cols_covariate_nuove
        df[!, Symbol(c)] = Vector{Union{Missing,Float64}}(missing, nrow(df))
    end

    # ============================================================
    # 5. ORDINAMENTO E DUPLICATI
    # ============================================================

    # Verifica preliminare che i timestamp siano in ordine cronologico
    if !issorted(df.timestamp)
        sort!(df, :timestamp)
        println("Dataset riordinato.")
    end

    # Conta e stampa i timestamp duplicati presenti.
    println("Duplicati timestamp: ", sum(nonunique(select(df, :timestamp))))

    # ============================================================
    # 6. GESTIONE FLAG
    # ============================================================

    # Si convertono le colonne lon/lat in tipo Union{Missing,Float64}, questo è necessario perché se dopo si vuole assegnare missing a certe righe, con le colonne Float64 puro l'assegnazione di missing darebbe errore.
    # Oss: questa conversione è ridondante nel caso generale, ma funziona come difesa per il caso in cui, per qualche dataset, le colonne lon/lat non contengano alcun missing originale e vengano quindi caricate come Float64 puro. In quel caso, senza la conversione esplicita, l'assegnazione df.lon[idx_flag] .= missing darebbe errore.
    df.lon = Vector{Union{Missing,Float64}}(df.lon)
    df.lat = Vector{Union{Missing,Float64}}(df.lat)

    # Se è stata fornita una colonna flag, allora si invalidano le coordinate delle rilevazioni marcate come anomale e le si impostano a missing.
    if flag_covariata !== nothing
        idx_flag = findall(flag_vero, df.flag)
        println("\nImpostazione a NaN di lon/lat per $(length(idx_flag)) record con flag = true (covariate mantenute).")
        df.lon[idx_flag] .= missing
        df.lat[idx_flag] .= missing
    end

    # Print delle coordinate mancanti, o di natura o a seguito del flag:
    println("Righe con lon/lat mancanti: ", sum(ismissing.(df.lon) .| ismissing.(df.lat)))

    # ============================================================
    # 7. GRIGLIA TEMPORALE REGOLARE
    # ============================================================

    # Questa parte è identica a quanto fatto in analizza_individui_movimento:
    # si calcola il passo dominante e si costruisce la griglia regolare. 
    valore_moda, _, _, _ = passo_moda_minuti(df.timestamp)

    passo = Dates.Minute(valore_moda)
    t_start, t_end = df.timestamp[1], df.timestamp[end]
    griglia = collect(t_start:passo:t_end)
    println("\nGriglia regolare a $(valore_moda) min: ", length(griglia), " punti (osservazioni reali: $(nrow(df)))")

    # assegnazione_slot sarà un Vettore Int di lunghezza length(griglia) dove:
    #     miglior_idx_riga[idx] = i  --> lo slot idx è occupato dall'osservazione i
    #     miglior_idx_riga[idx] = 0  --> lo slot idx è vuoto (buco nella traiettoria)
    # In caso di collisione vince prima un record con coordinate valide, poi il più vicino al punto di griglia
    # (prima vinceva solo il più vicino, anche se senza coordinate, e la posizione valida dello stesso slot andava persa).
    valido_coord      = [!ismissing(df.lon[i]) && !ismissing(df.lat[i]) for i in 1:nrow(df)]
    assegnazione_slot = assegna_griglia_nonostante_collisioni(df.timestamp, t_start, valore_moda, griglia; valido = valido_coord)

    # NOTA: manteniamo sia le colonne (lon_gradi, lat_gradi) che la loro conversione in km, perché tutte le covariate spaziali (meteo, day_night, slope, water_dist) 
    # hanno bisogno di lat/lon in gradi, non delle coordinate proiettate x_km/y_km, che invece sono lo standard per le emissioni del modello HSMM (distanze euclidee in uno spazio piano localmente approssimato).
    
    # Definizione delle colonne del df il cui tempo è ora stato fornito dalla griglia.
    df_grid = DataFrame(timestamp = griglia,
                         lon_gradi = fill(NaN, length(griglia)),
                         lat_gradi = fill(NaN, length(griglia)),
                         lon = fill(NaN, length(griglia)),
                         lat = fill(NaN, length(griglia)))
    for c in lista_covariate
        df_grid[!, Symbol(c)] = fill(NaN, length(griglia))
    end

    # Per ogni slot della griglia, copia i valori dall'osservazione assegnata, se lo slot non è vuoto
    for idx in 1:length(griglia)
        i = assegnazione_slot[idx]
        if i != 0
            lon_val = coalesce(df.lon[i], NaN)
            lat_val = coalesce(df.lat[i], NaN)
            df_grid.lon_gradi[idx] = lon_val
            df_grid.lat_gradi[idx] = lat_val
            df_grid.lon[idx] = lon_val
            df_grid.lat[idx] = lat_val
            for c in lista_covariate
                df_grid[idx, Symbol(c)] = a_float(df[i, Symbol(c)])   # missing/Bool/String gestiti
            end
        end
    end

    # Conteggio delle righe senza coordinate:
    n_righe_vuote = sum(isnan.(df_grid.lon) .& isnan.(df_grid.lat))
    println("Righe vuote inserite (NaN): $n_righe_vuote / ", nrow(df_grid))

    # ============================================================
    # 8. CONVERSIONE lat/lon -> km (lon_gradi/lat_gradi restano intatte)
    # ============================================================

    # coalesce(x, y) restituisce il primo valore non-missing tra i suoi argomenti.
    lon_nan    = coalesce.(df.lon, NaN)     # missing --> NaN su df originale (non df_grid)
    lat_nan    = coalesce.(df.lat, NaN)     # missing --> NaN su df originale (non df_grid)
    
    lat_validi = filter(!isnan, lat_nan)
    lon_validi = filter(!isnan, lon_nan)
    
    lat0_medio = mean(lat_validi)           # latitudine media --> per la correzione della distorsione
    R_terra = 6371000.0                     # raggio terrestre in metri

    # L'origine della proiezione è idealmente la prima osservazione reale, così (0, 0) corrisponde al punto di partenza della traiettoria. 
    # Se la prima osservazione è NaN (GPS mancante), si usa la prima valida disponibile.
    lon0_origine = !isnan(lon_nan[1]) ? lon_nan[1] : first(lon_validi)
    lat0_origine = !isnan(lat_nan[1]) ? lat_nan[1] : first(lat_validi)

    # Proiezione equirettangolare locale, la quale approssima la superficie terrestre come un piano piatto centrato sull'origine. 
    # Il termine cosd(lat0) corregge la distorsione longitudinale: i meridiani si avvicinano all'aumentare della latitudine, quindi un grado di longitudine vale meno km a latitudini alte.
    
    # Spiegazione:
    # 1. y_km : Un grado di latitudine è sempre la stessa distanza fisica, indipendentemente da dove sei sulla Terra:
    # 2. x_km : Un grado di longitudine non è sempre la stessa distanza. Immagina i meridiani, essi si avvicinano andando verso i poli e si toccano ai poli. Alla latitudine lat0 i punti su un parallelo si trovano su un cerchio di raggio (probabilmente) minore rispetto all'equatore, e vale: r(lat0) = R * cosd(lat0)
    x_km = R_terra .* deg2rad.(df_grid.lon .- lon0_origine) .* cosd(lat0_medio) ./ 1000.0
    y_km = R_terra .* deg2rad.(df_grid.lat .- lat0_origine) ./ 1000.0

    df_grid.lon = x_km
    df_grid.lat = y_km
    rename!(df_grid, :lon => :x_km, :lat => :y_km) # rende esplicito che ora sono km, non gradi

    # Scrittura della traiettoria y_traj nel formato richiesto per il calcolo di bearing_angle (serve per i plot)
    y_traj :: Vector{Vector{Float64}} = [[df_grid.x_km[i], df_grid.y_km[i]] for i in 1:nrow(df_grid)]

    # Calcolo del bearing angle (serve per i plot): prime due posizioni valide (prima: y_traj[1], NaN se il primo slot è flaggato)
    idx_validi_traj = findall(p -> !any(isnan, p), y_traj)
    φ0_traj :: Float64 = length(idx_validi_traj) < 2 ? (2π*rand() - π) : bearing_angle(y_traj[idx_validi_traj[2]], y_traj[idx_validi_traj[1]])

    # ============================================================
    # 9. RIEMPIMENTO COVARIATE
    # ============================================================

    lat_gradi = df_grid.lat_gradi
    lon_gradi = df_grid.lon_gradi

    # Coordinate usate per le covariate spaziali: osservate, oppure (se richiesto) di supporto entro max_gap_supporto slot.
    # Le colonne x_km/y_km NON cambiano: le posizioni mancanti restano mancanti per il modello.
    if cov_spaziali_da_supporto
        lat_s, lon_s, gap = coordinate_supporto(lat_gradi, lon_gradi)
        lat_cov = [gap[i] <= max_gap_supporto ? lat_s[i] : NaN for i in eachindex(lat_s)]
        lon_cov = [gap[i] <= max_gap_supporto ? lon_s[i] : NaN for i in eachindex(lon_s)]
        println("Covariate spaziali anche su $(count(g -> 0 < g <= max_gap_supporto, gap)) righe senza posizione (coordinate di supporto, gap <= $max_gap_supporto slot).")
    else
        lat_cov, lon_cov = lat_gradi, lon_gradi
    end

    println("\n--- Riempimento covariate ---")

    # 9a. Meteo (Open-Meteo, una sola chiamata per cella per tutte le variabili)
    # Fatto per VARIABILI_OPENMETEO: ["temperature_2m" , "wind_speed_10m" , "shortwave_radiation" , "cloud_cover"]
    cov_meteo = filter(c -> c in keys(VARIABILI_OPENMETEO), lista_covariate)
    riempi_covariate_meteo!(df_grid, cov_meteo, lat_cov, lon_cov, t_start, t_end; dim_cella=dim_cella, interpola=interpola_meteo)

    # 9b. day_night (locale, nessuna API): su tutte le righe, con coordinate di supporto dove la posizione manca
    if "day_night" in lista_covariate
        riempi_day_night!(df_grid, lat_gradi, lon_gradi)
    end

    # 9c. water_dist (Overpass, un solo bounding box)
    punti_acqua_cache = Tuple{Float64,Float64}[]
    if "water_dist" in lista_covariate
        punti_acqua_cache = riempi_water_dist!(df_grid, lat_cov, lon_cov; cache_dir = joinpath(dir_output, "cache_overpass"))
    end

    println("\nRiepilogo finale valori mancanti per covariata:")
    for c in lista_covariate
        println("  $c: ", count(isnan, df_grid[!, Symbol(c)]), " / ", nrow(df_grid))
    end

    # ============================================================
    # 10. PLOT ESPLORATIVI E METRICHE DI MOVIMENTO
    # ============================================================

    println("\nGenerazione plot diagnostici...")

    # Traiettoria: scatter e linea colorata per stato (senza etichette di stato, solo EDA)
    push!(all_plots, scatter_y_2d(y_traj, percorso, "scatter_intero_periodo.png", title_str = "Observed positions - $individuo_target"))
    push!(all_plots, trajectory_plot_STAP(y_traj, percorso, "traiettoria_intero_periodo.png"; title_str = "Observed trajectory - $individuo_target", lab1 = "italic(y)[1]", lab2 = "italic(y)[2]", gen_pdf = true))

    # Metriche cinematiche: step length, turning angle, NSD
    metrics_full = compute_movement_metrics(y_traj, φ0_traj)

    push!(all_plots, step_length_plot_STAP(metrics_full.step, percorso, "step_length_intero_periodo.png"; title_str = "Step length distribution", gen_pdf = true))
    push!(all_plots, turning_angle_plot_STAP(metrics_full.turn, percorso, "turning_angle_intero_periodo.png"; title_str = "Turning angle distribution", gen_pdf = true))
    push!(all_plots, net_squared_displacement_plot(y_traj, percorso, "nsd_intero_periodo.png", title_str = "Net Squared Displacement"))

    # Ora locale approssimata per i boxplot orari (UTC + offset lon/15°)
    lon0_medio_plot = mean(filter(!isnan, df_grid.lon_gradi))
    ora_giorno_full = [ora_locale_approx(t, lon0_medio_plot) for t in df_grid.timestamp]

    # Boxplot orario: step length e covariate
    # (hourly_pattern_plot restituisce nothing se la serie non ha valori finiti: in quel caso non si aggiunge nulla)
    p_orario = hourly_pattern_plot(ora_giorno_full, metrics_full.step, percorso, "pattern_orario_step.png"; ylab_str = "Step length", title_str = "Hourly pattern of step length - $individuo_target")
    p_orario === nothing || push!(all_plots, p_orario)

    for c in lista_covariate
        p_orario = hourly_pattern_plot(ora_giorno_full, df_grid[!, Symbol(c)], percorso, "pattern_orario_$(c).png"; ylab_str = string(c), title_str = "Hourly pattern of $c - $individuo_target")
        p_orario === nothing || push!(all_plots, p_orario)
    end

    # [NEW] Mappa territorio con gradiente temporale
    push!(all_plots, mappa_territorio_temporale(df_grid.lon_gradi, df_grid.lat_gradi, percorso, "mappa_territorio_temporale.png"; title_str = "Trajectory over time - $individuo_target"))

    # [NEW] Mappa territorio + corpi idrici (traiettoria monocromatica)
    push!(all_plots, mappa_territorio_acqua(df_grid.lon_gradi, df_grid.lat_gradi, percorso, "mappa_territorio_acqua.png"; punti_acqua = punti_acqua_cache, title_str   = "Trajectory and water bodies - $individuo_target"))

    # [NEW] Timeline dei dati mancanti: coordinate e covariate slot per slot
    push!(all_plots, timeline_missing_plot(df_grid, lista_covariate, percorso, "timeline_missing.png"; title_str = "Missing-data timeline - $individuo_target"))

    # [NEW] Rosa dei bearing: distribuzione delle direzioni assolute di movimento
    push!(all_plots, rosa_bearing_plot(metrics_full.bearing, percorso, "rosa_bearing.png"; title_str = "Bearing rose - $individuo_target"))

    println("Plot diagnostici completati.")

    # ============================================================
    # 11. STANDARDIZZAZIONE COVARIATE (tolto day_night::Bool)
    # ============================================================

    stat_std = DataFrame(covariata = String[], media = Float64[], dev_std = Float64[])
    for c in lista_covariate
        c == "day_night" && continue
        vals = filter(!isnan, df_grid[!, Symbol(c)])
        if length(vals) >= 2 && std(vals) > 0
            m_cov, s_cov = mean(vals), std(vals)
            push!(stat_std, (c, m_cov, s_cov))
            df_grid[!, Symbol(c)] = (df_grid[!, Symbol(c)] .- m_cov) ./ s_cov
            println("Standardizzazione $c -> media originale: $(round(m_cov, digits=3)), std originale: $(round(s_cov, digits=3))")
        else
            println("Standardizzazione $c saltata: meno di due valori validi o varianza nulla.")
        end
    end

    # ============================================================
    # 12. SALVATAGGIO
    # ============================================================

    path_csv = joinpath(dir_output, "$(nome_dataset)_df_$(individuo_target).csv")
    CSV.write(path_csv, df_grid)
    println("DataFrame salvato in CSV: $path_csv")

    # Media e deviazione standard originali delle covariate standardizzate (non lette da Load_Data_Real_STAP)
    path_std = joinpath(dir_output, "$(nome_dataset)_standardizzazione_$(individuo_target).csv")
    CSV.write(path_std, stat_std)
    println("Statistiche di standardizzazione salvate in: $path_std")

    return df_grid, path_csv
end