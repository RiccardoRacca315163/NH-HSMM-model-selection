# ================================================================
# NP_NH_HSMM_returns_io.jl
# ================================================================
# Salvataggio compatto e lossless di out_ls in returns.jld2 e ricaricamento identico.
#
# Idea: in out_ls oltre il 95% dei byte sta in y (p×T×S), x (l×T×S), z (m×T×S) e u (T×S, Int64).
# Lungo la catena quasi tutte le entrate di y, x, z restano identiche (osservazioni e covariate osservate):
# cambiano solo le entrate imputate (y mancanti, x/z mancanti) e la riga del dwell-time di x.
#   - le entrate (j,t) costanti lungo la catena si salvano una sola volta (base);
#   - quelle che variano si salvano per ogni campione, in Float32 SOLO se ogni loro valore è rappresentabile
#     esattamente in Float32 (es. i dwell-time 0.5, 1.5, ...), altrimenti in Float64;
#   - u si salva in UInt8 se 0 ≤ u ≤ 255 (sempre vero con M ≤ 255).
# La ricostruzione dà un out_ls identico all'originale (stesse chiavi, stesso ordine, stessi tipi, stessi valori):
# lo si verifica al momento del salvataggio e, se il controllo fallisce, si salva out_ls intero come oggi.
#
# Uso:
#   main   : si toglie out_ls dalla lista di @save e subito dopo si chiama salva_out_ls!(nome_file, out_ls)
#   concat : out_ls = carica_out_ls(path)  al posto di  @load path out_ls
# I returns.jld2 già esistenti (con la chiave "out_ls") restano leggibili: carica_out_ls li riconosce.
#
# Richiede: JLD2 già caricato dallo script chiamante.
# NOTA: codice non eseguito in questo ambiente (Julia non disponibile): da testare con il controllo isequal incluso.

# OK
# Campi di out_ls trattati come catene p×T×S da compattare
const CAMPI_CATENA_3D = (:y, :x, :z)

# OK
function compatta_catena_3d(A::Array{Float64,3})

    """
    INPUT:
    A : Catena d1 × d2 × S (es. y_out p×T×S).

    OUTPUT:
    NamedTuple (dims, base, idx32, V32, idx64, V64):
      base  : A[:, :, 1], valori di tutte le entrate (usati per quelle costanti lungo la catena);
      idx32 : indici lineari (in d1×d2) delle entrate variabili rappresentabili esattamente in Float32;
      V32   : length(idx32) × S, loro valori;
      idx64 : indici lineari delle entrate variabili non rappresentabili in Float32;
      V64   : length(idx64) × S, loro valori.
    Un'entrata è "costante" se isequal(A[j,t,s], A[j,t,1]) per ogni s (NaN uguale a NaN).
    """

    d1, d2, S = size(A)
    S >= 1 || error("compatta_catena_3d: catena vuota (S = 0)")
    n_slice = d1 * d2

    base  = A[:, :, 1]
    idx32 = Int64[]
    idx64 = Int64[]

    # Classificazione delle entrate: costante, variabile esatta in Float32, variabile in Float64
    for lin in 1:n_slice
        a1       = A[lin]
        varia    = false
        esatto32 = true
        for s in 1:S
            a = A[lin + n_slice*(s-1)]
            varia    = varia || !isequal(a, a1)
            esatto32 = esatto32 && isequal(Float64(Float32(a)), a)
        end
        varia || continue
        esatto32 ? push!(idx32, lin) : push!(idx64, lin)
    end

    V32 = Matrix{Float32}(undef, length(idx32), S)
    V64 = Matrix{Float64}(undef, length(idx64), S)
    for s in 1:S
        off = n_slice * (s - 1)
        for (r, lin) in enumerate(idx32)
            V32[r, s] = Float32(A[off + lin])
        end
        for (r, lin) in enumerate(idx64)
            V64[r, s] = A[off + lin]
        end
    end

    return (dims = (d1, d2, S), base = base, idx32 = idx32, V32 = V32, idx64 = idx64, V64 = V64)
end

# OK
function espandi_catena_3d(C::NamedTuple)::Array{Float64,3}

    """
    Inversa di compatta_catena_3d: ricostruisce la catena d1 × d2 × S.
    """

    d1, d2, S = C.dims
    n_slice   = d1 * d2
    A         = Array{Float64,3}(undef, d1, d2, S)

    for s in 1:S
        off = n_slice * (s - 1)
        for lin in 1:n_slice
            A[off + lin] = C.base[lin]
        end
        for (r, lin) in enumerate(C.idx32)
            A[off + lin] = Float64(C.V32[r, s])
        end
        for (r, lin) in enumerate(C.idx64)
            A[off + lin] = C.V64[r, s]
        end
    end

    return A
end

# OK
compatta_u(U::Matrix{Int64}) = (all(v -> 0 <= v <= typemax(UInt8), U)) ? UInt8.(U) : U
espandi_u(U::Matrix{UInt8})  = Int64.(U)
espandi_u(U::Matrix{Int64})  = U

# OK
function compatta_out_ls(o::NamedTuple)::NamedTuple

    """
    INPUT:
    o : out_ls come prodotto da apply_label_switching (qualsiasi insieme di campi).

    OUTPUT:
    NamedTuple con le stesse chiavi nello stesso ordine: y, x, z compattati, u in UInt8, tutto il resto invariato.
    """

    chiavi = keys(o)
    valori = map(chiavi) do k
        if k in CAMPI_CATENA_3D
            compatta_catena_3d(o[k])
        elseif k === :u
            compatta_u(o[k])
        else
            o[k]
        end
    end
    return NamedTuple{chiavi}(valori)
end

# OK
function espandi_out_ls(c::NamedTuple)::NamedTuple

    """
    Inversa di compatta_out_ls: restituisce un NamedTuple identico all'out_ls originale.
    """

    chiavi = keys(c)
    valori = map(chiavi) do k
        if k in CAMPI_CATENA_3D
            espandi_catena_3d(c[k])
        elseif k === :u
            espandi_u(c[k])
        else
            c[k]
        end
    end
    return NamedTuple{chiavi}(valori)
end

# OK
function salva_out_ls!(nome_file::String, out_ls::NamedTuple; verifica::Bool = true, comprimi::Bool = false)

    """
    INPUT:
    nome_file : returns.jld2 GIA' scritto da @save (out_ls viene aggiunto in coda, modalità "a+").
    out_ls    : out_ls dopo il label switching.
    verifica  : se true ricostruisce e controlla che sia identico all'originale (raddoppia per un attimo la memoria di out_ls).
    comprimi  : compressione zlib del solo out_ls (richiede CodecZlib nell'ambiente; la lettura resta trasparente).

    OUTPUT:
    nothing. Scrive "out_ls_c" (compattato) se la ricostruzione è identica, altrimenti "out_ls" pieno come oggi.
    """

    out_ls_c = compatta_out_ls(out_ls)
    chiave   = "out_ls_c"
    valore   = out_ls_c

    if verifica
        ric = espandi_out_ls(out_ls_c)
        if !(typeof(ric) == typeof(out_ls) && isequal(ric, out_ls))
            @warn "Compattazione di out_ls non identica all'originale: si salva out_ls intero."
            chiave = "out_ls"
            valore = out_ls
        end
    end

    jldopen(nome_file, "a+"; compress = comprimi) do f
        f[chiave] = valore
    end

    byte_pieno = Base.summarysize(out_ls)
    byte_comp  = Base.summarysize(valore)
    println("out_ls salvato come \"$chiave\": $(round(byte_pieno / 2^20, digits=1)) MiB in memoria -> $(round(byte_comp / 2^20, digits=1)) MiB su disco (prima dell'eventuale zlib)")

    return nothing
end

# OK
function carica_out_ls(path::String)::NamedTuple

    """
    Legge out_ls da un returns.jld2, sia nel formato compatto ("out_ls_c") sia in quello pieno ("out_ls", file vecchi).
    """

    return jldopen(path, "r") do f
        haskey(f, "out_ls_c") ? espandi_out_ls(f["out_ls_c"]) : f["out_ls"]
    end
end