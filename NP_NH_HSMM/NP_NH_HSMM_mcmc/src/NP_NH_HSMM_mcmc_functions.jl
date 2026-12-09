# OK
@inline function next_dwell(x_prev::Float64, same_state::Bool)::Float64
    """
    INPUT: 
    x_prev     : Dwell-time precedente (d_{t-1}).

    OUTPUT: 
    Dwell-time successivo (d_t) calcolato come segue:
        - Se l'osservazione corrente è scelta nello stesso stato della precedente, allora d_t = d_{t-1}+1
        - Altrimenti, d_t = 0.5

    """
    same_state ? x_prev + 1.0 : 0.5
end

# OK
@inline function lin_pred_q(β::Vector{Float64}, x::Vector{Float64})::Float64
    """
    Predittore lineare dell'hazard: η = βᵀx.
    """
    acc = 0.0
    for i in eachindex(β, x)
        acc += β[i] * x[i]
    end
    return acc
end

# OK
@inline function q_fun(β::Vector{Float64}, x::Vector{Float64})::Float64
    """
    Hazard cloglog: q = 1 - exp(-exp(η)), calcolato come -expm1(-exp(η)) (accurato anche per η molto negativo).
    """
    return -expm1(-exp(lin_pred_q(β, x)))
end

# OK
@inline function log_q_fun(β::Vector{Float64}, x::Vector{Float64})::Float64
    """
    log q = log(1 - exp(-exp(η))): per η → -∞ tende a η, per η → +∞ tende a 0 (mai -Inf spurio).
    """
    return log(-expm1(-exp(lin_pred_q(β, x))))
end

# OK
@inline function log_1mq_fun(β::Vector{Float64}, x::Vector{Float64})::Float64
    """
    log(1 - q) = -exp(η), esatto (nessun underflow di 1 - q per dwell lunghi).
    """
    return -exp(lin_pred_q(β, x))
end

# OK
@inline function ω_fun(α::Vector{Float64}, z::Vector{Float64}, k::Int64, h::Int64; idx_K::Union{Nothing, Vector{Bool}}=nothing, exclude::Union{Nothing, Int64}=nothing)::Float64 
    """
    INPUT:
    α       : Vettore dei coefficienti per le covariate z   --> Tipicamente viene dato: α[u[i-1]] per ottenere il vettore dei coefficienti da usare al tempo i.
    z       : Vettore delle covariate per α                 --> Tipicamente viene dato z[i] per ottenere il vettore delle covariate di riferimento al tempo i.
    k       : Stato di partenza.
    h       : Stato di arrivo.
    idx_K   : Vettore di booleani che indica con true le componenti considerate. (deve essere specificato, dafault=nothing)
    exlcude : Stato da escludere. (Usato nel Metropolis_u! per evitare lo stato seguente)

    OUTPUT:
    Valore della probabilità di passare dallo stato k allo stato h sapendo di aver lasciato la stato k.
    """

    if h == k
        error("ω_fun: lo stato di arrivo h=$h non può coincidere con lo stato di partenza k=$k")
    end

    if !(exclude === nothing) && h == exclude
        error("ω_fun: h=$h coincide con lo stato escluso exclude=$exclude")
    end

    if !(idx_K === nothing) && !idx_K[h]
        error("ω_fun: h=$h non è uno stato attivo")
    end

    m = length(z)
    M = div(length(α), m)

    offset_h = m * (h - 1)
    acc_h = 0.0
    for i in 1:m
        acc_h += z[i] * α[offset_h + i]
    end

    # --- Prima passata: calcolo di tutti gli acc_j attivi per ottenere il massimo (log-sum-exp trick)
    max_acc = acc_h   # candidato iniziale al massimo: il termine h stesso partecipa sempre al numeratore

    for j in 1:M
        is_active = (idx_K === nothing) || idx_K[j]
        if j == k;                     continue; end             # lo stato di partenza NON partecipa alla somma a denominatore
        if !(exclude===nothing) && j == exclude; continue; end   # questo è stato aggiunto per evitare di campionare lo stato successivo alla sequenza, ecco perché il forced nella funzione nel NP.
        if !is_active;                 continue; end             # questo è stato aggiunto perché, talvolta, siamo interessati a campionare solamente fra gli stati attivi, ecco perché serve.
        offset_j = m * (j - 1)
        acc_j = 0.0
        @simd for i in 1:m
            acc_j += z[i] * α[offset_j + i]
        end
        if acc_j > max_acc
            max_acc = acc_j
        end
    end

    # --- Seconda passata: esponenziazione delle differenze (mai overflow, mai denom=0) ---
    num = exp(acc_h - max_acc)

    denom = 0.0
    for j in 1:M
        is_active = (idx_K === nothing) || idx_K[j]
        if j == k;                     continue; end
        if !(exclude===nothing) && j == exclude; continue; end
        if !is_active;                 continue; end
        offset_j = m * (j - 1)
        acc_j = 0.0
        @simd for i in 1:m
            acc_j += z[i] * α[offset_j + i]
        end
        denom += exp(acc_j - max_acc)
    end

    return num / denom
end

# OK
@inline function ω_lse(α::Vector{Float64}, z::Vector{Float64}, k::Int64, idx_K::Vector{Bool})::Tuple{Float64, Float64}
    """
    INPUT:
    α, z, k, idx_K : come in ω_fun (stato di partenza k, destinazioni attive diverse da k).

    OUTPUT:
    (max_acc, denom): massimo e denominatore del softmax di ω_fun per la riga k, calcolati con gli stessi loop di ω_fun.
    Non dipendono dalla destinazione h: in Gibbs_Sampler_u! si calcolano una volta per tempo t invece che una volta per h.
    Con log_ω_da_lse danno lo stesso valore di log(ω_fun(α, z, k, h, idx_K=idx_K)).
    """
    m = length(z)
    M = div(length(α), m)

    max_acc = -Inf
    for j in 1:M
        (j == k || !idx_K[j]) && continue
        offset_j = m * (j - 1)
        acc_j = 0.0
        @simd for i in 1:m
            acc_j += z[i] * α[offset_j + i]
        end
        if acc_j > max_acc
            max_acc = acc_j
        end
    end

    denom = 0.0
    for j in 1:M
        (j == k || !idx_K[j]) && continue
        offset_j = m * (j - 1)
        acc_j = 0.0
        @simd for i in 1:m
            acc_j += z[i] * α[offset_j + i]
        end
        denom += exp(acc_j - max_acc)
    end

    return max_acc, denom
end

# OK
@inline function log_ω_da_lse(α::Vector{Float64}, z::Vector{Float64}, h::Int64, max_acc::Float64, denom::Float64)::Float64
    """
    log ω_{k→h}(z) dato (max_acc, denom) = ω_lse(α, z, k, idx_K): stesso numeratore di ω_fun.
    """
    m = length(z)
    offset_h = m * (h - 1)
    acc_h = 0.0
    for i in 1:m
        acc_h += z[i] * α[offset_h + i]
    end
    return log(exp(acc_h - max_acc) / denom)
end

# OK
@inline function prob_u_prior(u_pre::Int64, β::Vector{Float64}, α::Vector{Float64}, x::Vector{Float64}, z::Vector{Float64}, h::Int64; idx_K::Union{Nothing, Vector{Bool}}=nothing)::Float64
    """
    INPUT:
    u_pre   : Stato di partenza.
    β       : Vettore colonna di lunghezza l per le covariate x --> β[u[i-1]] dà il vettore dei coefficienti da usare al tempo i.
    α       : Vettore di lunghezza m*M per le covariate z       --> α[u[i-1]] dà il vettore dei coefficienti da usare al tempo i.
    x       : Vettore di covariate di lunghezza l per β         --> x[i] dà le covariate di riferimento al tempo i.
    z       : Vettore di covariate di lunghezza m per α         --> z[i] dà le covariate di riferimento al tempo i.
    h       : Stato di arrivo.
    idx_K   : Vettore di booleani che indica con true le componenti considerate. (deve essere specificato, dafault=nothing)

    OUTPUT:
    Valore della probabilità a priori di passare dallo stato u[i-1] allo stato h (se h = u[i-1], allora è la probabilità di rimanere nello stato di partenza)
    """
    # Un solo stato attivo (K = 1): la catena non ha destinazioni, γ_{t,h,h}(1) = 1 (cfr. paper, Sez. 2.1)
    if !(idx_K === nothing) && count(idx_K) == 1
        return (h == u_pre) ? 1.0 : 0.0
    end

    if u_pre != h
        return q_fun(β, x) * ω_fun(α, z, u_pre, h, idx_K=idx_K)
    else
        return 1.0 - q_fun(β, x)
    end
end

# OK
@inline function log_prob_u_prior(u_pre::Int64, β::Vector{Float64}, α::Vector{Float64}, x::Vector{Float64}, z::Vector{Float64}, h::Int64; idx_K::Union{Nothing, Vector{Bool}}=nothing)::Float64
    """
    log γ_{t, u_pre, h}, calcolata in forma stabile:
      h == u_pre : log(1 - q) = -exp(η)
      h != u_pre : log q + log ω
    Con un solo stato attivo (K = 1): γ = 1, quindi 0 se h == u_pre, -Inf altrimenti.
    """
    if !(idx_K === nothing) && count(idx_K) == 1
        return (h == u_pre) ? 0.0 : -Inf
    end

    if u_pre != h
        return log_q_fun(β, x) + log(ω_fun(α, z, u_pre, h, idx_K=idx_K))
    else
        return log_1mq_fun(β, x)
    end
end

# OK
function log_like_fun_αβ(α::Vector{Float64}, β::Vector{Float64}, x::Vector{Vector{Float64}}, z::Vector{Vector{Float64}}, u::Vector{Int64}, u_0::Int64, k::Int64, idx_K::Vector{Bool}, prob_term::Vector{Float64})::Float64
    """
    INPUT:
    α         : Vettore dei coefficienti per le covariate z --> Tipicamente viene dato α[k] per ottenere il vettore dei coefficienti di transizione dello stato k.
    β         : Vettore dei coefficienti per le covariate x --> Tipicamente viene dato β[k] per ottenere il vettore dei coefficienti di hazard dello stato k.
    x         : T-vettori di covariate per β --> Tipicamente viene dato x[i] per ottenere il vettore delle covariate di riferimento al tempo i.
    z         : T-vettori di covariate per α --> Tipicamente viene dato z[i] per ottenere il vettore delle covariate di riferimento al tempo i.
    u         : T-vettore degli stati latenti assegnati.
    u_0       : Stato pre-osservazione: governa, tramite (β_{u_0}, α_{u_0}), la transizione al tempo t=1.
    k         : Stato di cui si vuole calcolare il contributo alla log-verosimiglianza.
    idx_K     : Vettore di booleani che indica con true le componenti attive.
    prob_term : Vettore di appoggio M-dimensionale pre-allocato, modificato in-place durante il calcolo (zero-alloc).

    OUTPUT:
    Log-verosimiglianza dei parametri α e β relativa allo stato k, calcolata come somma dei log( P(u[i+1] | u[i]=k, α, β, x[i+1], z[i+1]) ) per ogni i tale che u[i]=k,
    con in più il termine t=1 (transizione u_0 -> u_1) quando u_0 = k, coerentemente col prodotto ∏_{t=1}^{T} f(u_t | u_{t-1},…) della distribuzione congiunta.
    """
    
    # Variabile di dimensione:
    T = length(u)
    
        log_term = 0.0

    # --- Termine t = 1: transizione u_0 -> u_1, governata dai coefficienti dello stato u_0 ---
    if u_0 == k
        log_term += log_prob_u_prior(k, β, α, x[1], z[1], u[1], idx_K=idx_K)
    end

    # --- Transizioni u_i = k -> u_{i+1}, i = 1, …, T-1 ---
    for i in 1:T-1
        if u[i] == k
            log_term += log_prob_u_prior(k, β, α, x[i+1], z[i+1], u[i+1], idx_K=idx_K)
        end
    end

    return log_term
end

# OK - NOTE: Viene usata solo una volta, è nella definizione della struct, se non ti torna l'utilità sappi che serve solo lì, da tutte le altre parti usiamo tutta quella organizzazione con la Choleski cache.
function chol_inverse(Σ::AbstractMatrix{R})::AbstractMatrix{R} where R <: Real
    """
    INPUT:
    Σ: La matrice di input da decomporre tramite Cholesky.

    OUTPUT: 
    L'inversa della matrice input Σ.
    """
    F    = cholesky(Σ) # F.U è triang. sup., F.L è triang. inf.
    
    # Inversa della triangolare superiore: X = inv(U)
    U = F.U                                 # UpperTriangular view
    invU = UpperTriangular(copy(U.data))    # Copia dei dati
    
    # inversione: solve U * X = I
    LinearAlgebra.inv!(invU)    # funziona automatico, in-place

    # Inversa della covarianza: Σ⁻¹ = inv(U)' * inv(U)
    inv_Σ = similar(Σ)
    mul!(inv_Σ, invU', invU)

    return inv_Σ
end

# OK
function update_x_Nk_and_sequences!(Cluster::GenCluster)

    # Entità strutturale, la sequenza degli stati.
    u           = Cluster.u
    
    # Variabili da aggiornare:
    x           = Cluster.x

    N_k         = Cluster.N_k
    
    seq_start   = Cluster.seq_start
    seq_end     = Cluster.seq_end
    seq_state   = Cluster.seq_state

    # Variabili di dimensione:
    T = length(u)

    # 0. Reset delle entità precedenti
    fill!(N_k, 0)
    fill!(seq_start, 0)
    fill!(seq_end,   0)
    fill!(seq_state, 0)
    Cluster.n_seq_tot = 0

    # 1. Aggiornamento dei dwell-time nelle x:
    for t in 1:T-1
        u_pre = (t == 1) ? Cluster.u_0 : u[t-1]
        # x[i+1][2] = (u[i] == u_pre) ? x[i][2] + 1.0 : 0.5
        x[t+1][2] = next_dwell(x[t][2], u[t] == u_pre)
    end

    # 2. Aggiornamento numero di occorrenze degli stati:
    for i in 1:T
        state = u[i]
        N_k[state] += 1
    end

    # 3. Aggiornamento delle entità derivate dalle u, i.e. tutto ciò che è inerente alle sequenze
    j = 0
    i = 1
    while i <= T
        j += 1
        seq_start[j] = i
        seq_state[j] = u[i]
        while i <= T && u[i] == seq_state[j]
            i += 1
        end
        seq_end[j] = i - 1
    end
    Cluster.n_seq_tot = j
    
    return nothing
end

# OK
function emission_states(u::Vector{Int64}, u_0::Int64)::Vector{Int64}
    """
    INPUT:
    u   : T-vettore degli stati latenti.
    u_0 : Stato pre-osservazione, usato come SEGNAPOSTO per la prima entrata (default: u[1]).

    OUTPUT:
    Vettore v di lunghezza T con v[t] = u[t-1] per t = 2,…,T e v[1] = u_0, cioè il regime che GENERA ciascuna osservazione.
    """
    T = length(u)
    v = Vector{Int64}(undef, T)
    v[1] = u_0
    for t in 2:T
        v[t] = u[t-1]
    end
    return v
end

# OK
@inline function sojourn_block_end(u::Vector{Int64}, t::Int64, T::Int64)::Int64
    """
    INPUT:
    u : T-vettore degli stati latenti.
    t : Istante il cui stato u_t (t = 0,…,T; t=0 indica u_0) si sta aggiornando.
    T : Numero di istanti.

    OUTPUT:
    τ_t^+ troncato a T, cioè l'ultimo istante il cui fattore di transizione è influenzato da u_t.
    Restituisce 0 se non esiste alcun blocco (t = T).

    NOTA: τ_t^+ è il primo istante in cui la catena esce da u_{t+1}; la sequenza contenente t+1 è [t+1, τ_t^+ - 1]. 
    Modificare u_t modifica i dwell-time d_{t+1},…,d_{τ_t^+} (e quindi tutti gli hazard corrispondenti), oltre allo stato di partenza della transizione al tempo t+1.
    """
    t_next = t + 1
    if t_next > T
        return 0
    end
    e = t_next
    k_next = u[t_next]
    while e < T && u[e+1] == k_next
        e += 1
    end
    return min(e + 1, T)
end

# OK
function sample_next_state_forced(k_pre::Int64, k_post::Union{Int64, Nothing}, α_k::Vector{Float64}, z_t::Vector{Float64}, M::Int64, idx_K::Vector{Bool})::Union{Int64, Nothing}

    best_idx = -1
    best_val = -Inf

    for h in 1:M

        # Se è uguale allo stato passato
        if h == k_pre
            continue
        end
        
        # Se è uguale allo stato futuro
        if h == k_post
            continue
        end

        # Se non è attivo
        if !idx_K[h]
            continue
        end

        log_w = log(ω_fun(α_k, z_t, k_pre, h, idx_K=idx_K, exclude=k_post))
        g     = rand(Gumbel())
        val   = log_w + g
        if val > best_val
            best_val = val
            best_idx = h
        end
    end

    return best_idx == -1 ? nothing : best_idx
end

# OK
function log_lik_interval(t_start::Int64, t_end::Int64, u_seq::Vector{Int64}, u_pre_seq::Int64, x::Vector{Vector{Float64}}, idx_K::Vector{Bool}, Distr::Distr_STAP_Type, Cluster::ClusterObj)::Float64
    """
    Usata da Metropolis_u! per valutare, su un intervallo [t_start, t_end+1], 
    la log-verosimiglianza congiunta di emissione+transizione di una sequenza di stati candidata.
    """
    β = Cluster.β
    α = Cluster.α
    z = Cluster.z

    T = length(Distr.y)

    ll = 0.0

    # Un solo stato attivo: tutte le transizioni hanno probabilità 1 (contributo nullo in log)
    K_one = count(idx_K) == 1

    for i in t_start:min(t_end+1, T)

        if !idx_K[u_seq[i]]
            error("La catena è in uno stato non attivo: u_seq[$i] = ", u_seq[i])
        end

        k     = u_seq[i]
        u_pre = (i == t_start) ? u_pre_seq : u_seq[i-1]

        # Log-verosimiglianza dell'osservazione al tempo i: governata da u_{i-1}, inclusa solo
        # se u_{i-1} appartiene alla finestra proposta (i-1 >= t_start) ed esiste (i >= 2).
        if i >= 2 && (i - 1) >= t_start
            ll += logpdf_stap!(Distr, i, u_seq[i-1])
        end

        # Log-probabilità di transizione (nulla se K = 1: γ = 1)
        if !K_one
            # Log-probabilità di transizione (stabile; γ = 1 se K = 1)
            ll += log_prob_u_prior(u_pre, β[u_pre], α[u_pre], x[i], z[i], k, idx_K=idx_K)
        end

    end

    return ll
end

# OK
function log_lik_transitions(u::Vector{Int64}, u_0::Int64, x::Vector{Vector{Float64}}, idx_K::Vector{Bool}, Cluster::ClusterObj)::Float64
    """
    INPUT:
    u, u_0 : Percorso latente e stato pre-osservazione.
    x      : Covariate dell'hazard (dwell-time inclusi).
    idx_K  : Componenti attive con cui normalizzare ω.

    OUTPUT:
    Log-probabilità delle sole transizioni t = 1, …, T (u_0 -> u_1 inclusa), senza emissioni.
    Usata dalle mosse che non cambiano u (Birth/Death), dove le emissioni si cancellano esattamente.
    Con un solo stato attivo tutte le transizioni hanno probabilità 1 (contributo nullo).
    """
    count(idx_K) == 1 && return 0.0

    β = Cluster.β
    α = Cluster.α
    z = Cluster.z
    T = length(u)

    ll = 0.0
    for t in 1:T
        u_pre = (t == 1) ? u_0 : u[t-1]
        ll += log_prob_u_prior(u_pre, β[u_pre], α[u_pre], x[t], z[t], u[t], idx_K=idx_K)
    end
    return ll
end

# OK
@inline function logpdf_norm_1d(x::Float64, μ::Float64, v::Float64)::Float64
    """
    Log-densità di N(μ, v) valutata in x (v = varianza).
    """
    d = x - μ
    return -0.5 * (log(2π * v) + d * d / v)
end

# OK
@inline function log_sum_exp2(a::Float64, b::Float64)::Float64
    """
    log(e^a + e^b) in forma stabile.
    """
    mx = max(a, b)
    return mx + log(exp(a - mx) + exp(b - mx))
end

# OK
function centro_α_hl(α_h::Vector{Float64}, m::Int64, h::Int64, l::Int64, idx_K::Vector{Bool}, δ::Float64)::Float64
    """
    INPUT:
    α_h   : Riga α[h] dell'origine donatrice h.
    m     : Dimensione di z (intercetta inclusa).
    h, l  : Donatore e nuovo stato.
    idx_K : Componenti attive.
    δ     : Distanza del centro sotto il log-sum-exp.

    OUTPUT:
    Centro della proposta di α_{h,l,0}: log-sum-exp delle intercette di h verso le destinazioni attive diverse da h e da l, meno δ.
    Usa solo blocchi che la mossa non tocca: identico nella nascita e nella morte. Senza altre destinazioni attive restituisce 0.
    """
    M  = length(idx_K)
    mx = -Inf
    for j in 1:M
        (j == h || j == l || !idx_K[j]) && continue
        v = α_h[m*(j-1)+1]
        v > mx && (mx = v)
    end
    isfinite(mx) || return 0.0

    s = 0.0
    for j in 1:M
        (j == h || j == l || !idx_K[j]) && continue
        s += exp(α_h[m*(j-1)+1] - mx)
    end
    return mx + log(s) - δ
end

# OK
function scan_exits!(BD::BDState, u::Vector{Int64}, u_0::Int64)
    """
    INPUT:
    BD  : Stato preallocato del Birth/Death.
    u   : T-vettore degli stati latenti.
    u_0 : Stato pre-osservazione.

    OUTPUT:
    nothing. Lungo ũ = (u_0, u_1, …, u_T):
      BD.t_exit[1:n], BD.n_exit[1] = n : tempi delle uscite (u_{t-1} ≠ u_t), t = 1 incluso;
      BD.has_exit[o]                   : true se il percorso esce almeno una volta da o;
      BD.e_in[k]                       : numero di ingressi in k (pesi del donatore).
    t_exit si dimensiona una sola volta, alla prima chiamata.
    """
    T = length(u)
    length(BD.t_exit) < T && resize!(BD.t_exit, T)

    fill!(BD.has_exit, false)
    fill!(BD.e_in, 0.0)

    n_e = 0
    @inbounds for t in 1:T
        u_pre = (t == 1) ? u_0 : u[t-1]
        u_cur = u[t]
        if u_cur != u_pre
            n_e += 1
            BD.t_exit[n_e]     = t
            BD.has_exit[u_pre] = true
            BD.e_in[u_cur]    += 1.0
        end
    end
    BD.n_exit[1] = n_e
    return nothing
end

# OK
function entries_into!(BD::BDState, u::Vector{Int64}, u_0::Int64, h::Int64)
    """
    OUTPUT:
    nothing. BD.n_in[o] = numero di uscite da o che entrano in h, letto dalla lista delle uscite di scan_exits!.
    """
    fill!(BD.n_in, 0.0)
    @inbounds for i in 1:BD.n_exit[1]
        t = BD.t_exit[i]
        if u[t] == h
            u_pre = (t == 1) ? u_0 : u[t-1]
            BD.n_in[u_pre] += 1.0
        end
    end
    return nothing
end

# OK
function log_lik_exits(BD::BDState, u::Vector{Int64}, u_0::Int64, α::Vector{Vector{Float64}}, z::Vector{Vector{Float64}}, idx_K::Vector{Bool})::Float64
    """
    OUTPUT:
    Σ_{t ∈ uscite} log ω_{u_{t-1} → u_t}(z_t), con ω normalizzata su idx_K.
    Per K ≥ 2 è la sola parte della verosimiglianza delle transizioni che il Birth/Death cambia
    (gli hazard dipendono solo da β). Costo O(#uscite · M · m) invece di O(T).
    """
    ll = 0.0
    @inbounds for i in 1:BD.n_exit[1]
        t     = BD.t_exit[i]
        u_pre = (t == 1) ? u_0 : u[t-1]
        ll   += log(ω_fun(α[u_pre], z[t], u_pre, u[t], idx_K=idx_K))
    end
    return ll
end

# OK
@inline function devianza_pendenze(α_k::Vector{Float64}, k::Int64, j_α::Int64, m::Int64, idx_K::Vector{Bool})::Tuple{Float64, Float64}
    """
    INPUT:
    α_k   : Riga α[k].
    k     : Origine.
    j_α   : Posizione della pendenza dentro ciascun blocco (2, …, m).
    m     : Dimensione di z (intercetta inclusa).
    idx_K : Componenti attive.

    OUTPUT:
    (b̄, S): media e devianza Σ_j (b_j - b̄)² delle pendenze in posizione j_α sulle destinazioni attive j ≠ k.
    Il softmax della riga k vede solo gli scarti b_j - b̄: il livello b̄ non entra nella verosimiglianza.
    Senza destinazioni attive restituisce (0, 0).
    """
    M  = length(idx_K)
    n  = 0
    s1 = 0.0
    for j in 1:M
        (j == k || !idx_K[j]) && continue
        n  += 1
        s1 += α_k[m*(j-1) + j_α]
    end
    n == 0 && return (0.0, 0.0)

    b̄ = s1 / n
    S  = 0.0
    for j in 1:M
        (j == k || !idx_K[j]) && continue
        d  = α_k[m*(j-1) + j_α] - b̄
        S += d * d
    end
    return (b̄, S)
end

# OK
function pmf_prior_K(K::Int64, prior_K::DiscreteUnivariateDistribution; flag_log=false)::Float64
    """
    INPUT:
    K        : Numero di cluster corrente.
    prior_K  : Distribuzione a priori su K.+
    flag_log : flag per scegliere se si vuole la log pmf oppure no

    OUTPUT:
    La pmf in formato selezionato dal flag
    """
    if flag_log
        return logpdf(prior_K, K)
    else
        return pdf(prior_K, K)
    end
end

# TODO
function invert_e!(e::Dict{String,Vector{Int64}}, E::Int64, inv_e::Dict{Tuple{Int64,String}, Vector{Int64}})
    """
    INPUT:
    e     : Dizionario con due chiavi ("beta", "alpha") e valori, rispettivamente, i vettori
            e["beta"] (lunghezza l) ed e["alpha"] (lunghezza m), con elementi ∈ {1, …, E} che
            indicano l'effetto a cui appartiene la covariata in quella posizione.
    E     : Numero totale di effetti distinti (cardinalità dell'immagine di e).
    inv_e : Dizionario di appoggio pre-allocato con chiavi (g, type), per g ∈ {1,…,E} e
            type ∈ {"beta","alpha"}, modificato in-place durante il calcolo.

    OUTPUT:
    Nessuno, inv_e viene aggiornato in-place.
    """
    for type in ("beta", "alpha")
        for g in 1:E
            inv_e[(g, type)] = findall(==(g), e[type])
        end
    end
    return nothing
end

# TODO
function set_α_block!(α::Vector{Vector{Float64}}, m::Int64, k::Int64, h::Int64, vals::Vector{Float64})
    offset = m * (h - 1)
    α[k][offset+1 : offset+m] .= vals
    return nothing
end

# OK
@inline function nearest_observed_time(col::Vector{Float64}, t::Int64)::Int64
    """
    INPUT:
    col : Istantanea di una colonna di covariata (x[:,j] oppure z[:,i]) PRIMA di qualunque filling, con eventuali componenti mancanti codificate come NaN.
    t   : Istante mancante di cui si cerca il vicino osservato più prossimo.

    OUTPUT:
    L'indice temporale t' tale che col[t'] è osservato (non-NaN) ed è il più vicino a t; a parità di distanza si preferisce l'istante precedente (t' < t).
    """
    T = length(col)
    for δ in 1:T
        t_prev = t - δ
        if t_prev >= 1 && !isnan(col[t_prev])
            return t_prev   # controllato per primo: a parità di distanza vince il precedente
        end
        t_next = t + δ
        if t_next <= T && !isnan(col[t_next])
            return t_next
        end
    end
    error("nearest_observed_time: nessun valore osservato per questa colonna (tutti i valori sono NaN)")
end

# ================================================================
# MISSINGNESS
# ================================================================

# OK
function init_missing_covariates!(x::Vector{Vector{Float64}}, z::Vector{Vector{Float64}}, l::Int64, m::Int64, T::Int64, link_z_to_x::Vector{Int64}, ind_miss_x::Vector{Tuple{Int64,Int64}}, ind_miss_z::Vector{Tuple{Int64,Int64}}, support_x::Vector{Vector{Float64}}, support_z::Vector{Vector{Float64}}, rank_x::Vector{Int64}, rank_z::Vector{Int64})
    """
    INPUT:
    x, z        : T-vettori con eventuali componenti mancanti codificate come NaN. Modificati in-place.
    l, m, T     : dimensioni di x, z e numero di istanti
    link_z_to_x : m-vettore, link_z_to_x[i] = j (>0) se la colonna i di z è strutturalmente identica alla colonna j di x (z_t[i] ≡ x_t[j] ∀t, cfr. HSMM_di_mingione, "Joint update"), 0 se indipendente.
    ind_miss_x, ind_miss_z, support_x, support_z, rank_x, rank_z : campi di GenCluster, pre-allocati vuoti, riempiti in-place.

    OUTPUT:
    Nessuno. 
    
    Struttura finale:
      - le colonne di z legate a x vengono sincronizzate (z[t][i] = x[t][j] ∀t);
      - ogni componente mancante (NaN) INDIPENDENTE viene riempita con l'osservazione più vicina in tempo nella stessa colonna;
      - support_x[j], support_z[i] vengono popolati con il supporto ordinato crescente dei valori OSSERVATI;
      - ind_miss_x, ind_miss_z, rank_x, rank_z vengono popolati con le coppie mancanti indipendenti e il rango di
        partenza del valore riempito nel rispettivo supporto ordinato.
    """

    # 1. Sincronizzazione delle colonne di z legate a x
    # E' SUPERFLUA: non dà problemi, rifà un'operazione che è già stata fatta in GenTest e ne anticipa un'altra fatta poco sotto.
    for i in 2:m
        j = link_z_to_x[i]
        if j > 0
            for t in 1:T
                z[t][i] = x[t][j]
            end
        end
    end

    # 2. Colonne di x (j = 3,…,l): Per ogni t con x[t][j] mancante (NaN): riempie con l'osservazione più vicina in tempo, ne registra il rango nel supporto ordinato (per la RW ±1) e la coppia (t,j) in ind_miss_x.
    for j in 3:l
        col = [x[t][j] for t in 1:T]
        support_x[j] = sort!(filter(!isnan, col))
        for t in 1:T
            if isnan(col[t])
                x[t][j] = col[nearest_observed_time(col, t)]
                push!(ind_miss_x, (t, j))
                push!(rank_x, searchsortedfirst(support_x[j], x[t][j]))
            end
        end
    end

    # 3. Colonne di z: Come sopra più pre logica di accoppiamento tra x e z
    for i in 2:m
        j = link_z_to_x[i]
        if j > 0
            for t in 1:T
                z[t][i] = x[t][j]
            end
            continue
        end
        col = [z[t][i] for t in 1:T]
        support_z[i] = sort!(filter(!isnan, col))
        for t in 1:T
            if isnan(col[t])
                z[t][i] = col[nearest_observed_time(col, t)]
                push!(ind_miss_z, (t, i))
                push!(rank_z, searchsortedfirst(support_z[i], z[t][i]))
            end
        end
    end

    return nothing
end

# OK
@inline function update_chol_prop!(AM::AM_State)
    """
    INPUT:
    AM : Stato adattivo.

    OUTPUT:
    Nessuno. Ricalcola il fattore di Cholesky inferiore L (L Lᵀ = AM.cov) con formule esplicite 2x2.
    Un piccolo "ridge" numerico (1e-10) previene errori di dominio se AM.cov degenera.
    """
    a11 = AM.cov[1,1]
    a21 = AM.cov[2,1]
    a22 = AM.cov[2,2]
    
    l11 = sqrt(max(a11, 1e-10))
    l21 = a21 / l11
    l22 = sqrt(max(a22 - l21*l21, 1e-10))
    
    AM.chol_prop[1,1] = l11
    AM.chol_prop[1,2] = 0.0
    AM.chol_prop[2,1] = l21
    AM.chol_prop[2,2] = l22
    
    return nothing
end

# ================================================================
# EFFECTIVE SAMPLE SIZE
# ================================================================

# OK
function ess_iact(chain::AbstractVector{<:Real}; max_lag::Int = min(length(chain) ÷ 3, 1000))::Float64
    """
    Stima l'Effective Sample Size di una catena MCMC tramite l'Integrated
    AutoCorrelation Time (metodo Geyer, sequenza monotona iniziale).
    Nessuna dipendenza da R/coda: usabile in loop ad alta frequenza.
    """
    n = length(chain)
    (n < 4 || any(!isfinite, chain) || var(chain) == 0) && return NaN   # catena costante o non valida: ESS non definito
 
    # Autocorrelazioni normalizzate per lag 1:max_lag: 

    # ρ[1] → correlazione tra chain[1:n-1] e chain[2:n], cioè tra tutti i punti e i loro successivi a distanza 1
    # ρ[2] → correlazione tra chain[1:n-2] e chain[3:n], cioè tra tutti i punti e i loro successivi a distanza 2
    # ...
    # ρ[h] → correlazione tra chain[1:n-h] e chain[1+h:n], cioè tra tutti i punti e i loro successivi a distanza h

    ρ = [cor(view(chain, 1:n-h), view(chain, 1+h:n)) for h in 1:max_lag]
 
    # IACT tramite somma di coppie consecutive finché positive (Geyer)
    iact = 1.0
    h    = 1
    while h < length(ρ) - 1
        Γ = ρ[h] + ρ[h + 1] # Non sommo due volte, perché l'incremento di h è di 2 non di 1.
        Γ ≤ 0.0 && break
        iact += 2Γ
        h    += 2
    end
    return n / max(iact, 1.0)
end

# ================================================================
# STAP
# ================================================================

# OK
@inline function bearing_angle(s_to::Vector{Float64}, s_from::Vector{Float64})::Float64
    """
    INPUT:
    s_to, s_from : Vettori posizione 2-dim.

    OUTPUT:
    Angolo di bearing atan2(s_to - s_from) ∈ (-π, π], cioè la direzione del segmento s_from → s_to.
    """
    return atan(s_to[2] - s_from[2], s_to[1] - s_from[1])
end

# OK
@inline function rotate!(out::Vector{Float64}, v::Vector{Float64}, φ::Float64)
    """
    INPUT:
    out : Vettore 2-dim di output (può coincidere con v: i valori originali vengono letti prima di scrivere).
    v   : Vettore 2-dim da ruotare.
    φ   : Angolo di rotazione, in radianti.

    OUTPUT:
    Nessuno; out viene sovrascritto con R(φ) * v (rotazione antioraria), zero-alloc.
    """
    c = cos(φ)
    s = sin(φ)
    
    v1 = v[1]
    v2 = v[2]
    
    out[1] = c*v1 - s*v2
    out[2] = s*v1 + c*v2
    
    return nothing
end

# OK
function rotate_cov!(out::Matrix{Float64}, A::Matrix{Float64}, φ::Float64)
    """
    INPUT:
    out : Matrice 2x2 di output (NON deve coincidere con A).
    A   : Matrice 2x2 da ruotare (tipicamente Σ_k^{-1}, per le FC di μ_k/η_k).
    φ   : Angolo di rotazione, in radianti.

    OUTPUT:
    Nessuno; out viene sovrascritto con R(φ) * A * R(φ)ᵀ, zero-alloc.
    """
    c = cos(φ)
    s = sin(φ)
    a11 = A[1,1]
    a12 = A[1,2]
    a21 = A[2,1]
    a22 = A[2,2]
    
    # R * A
    r11 = c*a11 - s*a21
    r12 = c*a12 - s*a22
    r21 = s*a11 + c*a21
    r22 = s*a12 + c*a22
    
    # (R * A) * Rᵀ
    out[1,1] = r11*c - r12*s
    out[1,2] = r11*s + r12*c
    out[2,1] = r21*c - r22*s
    out[2,2] = r21*s + r22*c

    return nothing
end

# OK
function update_φ_prev_after_change!(Distr::Distr_STAP_Type, r::Int64)
    """
    INPUT:
    Distr : Struct dell'emissione STAP --> Distr.φ_prev viene aggiornato in-place.
    r     : Indice dell'osservazione mancante appena modificata, r=2,…,T.

    OUTPUT:
    Nessuno. Aggiorna in-place le UNICHE due entrate della cache φ_prev che dipendono da s_r: φ_prev[r+1] e φ_prev[r+2]
    """
    T = length(Distr.y)
    φ_prev = Distr.φ_prev

    if 2 <= r <= T-1
        φ_prev[r+1] = bearing_angle(Distr.y[r], Distr.y[r-1])
    end

    if 2 <= r <= T-2
        φ_prev[r+2] = bearing_angle(Distr.y[r+1], Distr.y[r])
    end

    return nothing
end

# OK
@inline function stap_mean_residual!(a::Vector{Float64}, s_t::Vector{Float64}, s_prev::Vector{Float64}, μ_k::Vector{Float64}, η_k::Vector{Float64}, τ_k::Float64, ρ_k::Float64, φ::Float64, tmp::Vector{Float64})::Vector{Float64}
    """
    INPUT:
    a      : Buffer 2-dim di output (tipicamente Distr.a_buf), sovrascritto in-place.
    s_t    : Osservazione al tempo t (o candidato, nel caso del Metropolis sulle osservazioni mancanti).
    s_prev : Osservazione al tempo t-1.
    μ_k, η_k, τ_k, ρ_k : Parametri STAP dello stato k.
    φ      : Bearing angle "precedente" φ_{t-2}.
    tmp    : Buffer 2-dim di appoggio (tipicamente Distr.tmp_p), usato per R(φ)η_k.

    OUTPUT:
    Il buffer a, sovrascritto con il residuo (1.a)_t = s_t - s_{t-1} - (1-ρ_k)τ_k(μ_k - s_{t-1}) - ρ_k R(φ)η_k
    """
    rotate!(tmp, η_k, φ)
    c = (1.0 - ρ_k) * τ_k
    @inbounds for i in 1:2
        a[i] = s_t[i] - s_prev[i] - ρ_k*tmp[i] - c*(μ_k[i] - s_prev[i]) 
    end
    return a
end

# OK
function logpdf_mvn_resid!(chol::Cholesky{Float64, Matrix{Float64}}, logdet_Σ::Float64, r::Vector{Float64}, scratch::Vector{Float64})::Float64
    """
    INPUT:
    chol     : Fattorizzazione di Cholesky di Σ (tipicamente chol_Σ[k]).
    logdet_Σ : Log-determinante di Σ (tipicamente logdet_Σ[k]).
    r        : Residuo GIA' CALCOLATO (vedasi logpdf_stap!) su cui valutare la forma quadratica.
    scratch  : Vettore di appoggio p-dimensionale pre-allocato, modificato in-place (zero-alloc).

    OUTPUT:
    Log-densità della Normale multivariata N_p(0, Σ) valutata in r, cioè -1/2( p log(2π) + log|Σ| + rᵀΣ^{-1}r ).
    
    NOTE:
    rᵀΣ⁻¹r viene calcolato senza invertire Σ esplicitamente. Con Σ = UᵀU (Cholesky), si ha rᵀΣ⁻¹r = rᵀU⁻¹U⁻ᵀr = ‖U⁻ᵀr‖². 
    Si risolve quindi U ᵀw = r via forward substitution (loop su i: w_i = (r_i - Σ_{j<i} U_{ji} w_j) / U_{ii}), ottenendo w = U⁻ᵀr in-place su scratch. Infine dot(scratch, scratch) = ‖w‖² = rᵀΣ⁻¹r, zero-alloc.
    """
    p = length(r)
    copyto!(scratch, r)

    # forward substitution sul fattore triangolare superiore U = chol.factors
    F = chol.factors
    for i in 1:p
        s = scratch[i]
        for j in 1:(i-1)
            s -= F[j, i] * scratch[j]
        end
        scratch[i] = s / F[i, i]
    end
    return -(p * log(2π) + logdet_Σ + dot(scratch, scratch)) * 0.5
end

# OK
function logpdf_stap!(Distr::Distr_STAP_Type, t::Int64, k::Int64)::Float64
    """
    INPUT:
    Distr : Struct dell'emissione STAP.
    t     : Istante temporale dell'osservazione da valutare (2 ≤ t ≤ T).
    k     : Stato/regime rispetto a cui valutare la densità.

    OUTPUT:
    Log-densità di s_t | s_{t-1}, s_{t-2}, u_{t-1}=k, calcolata SFRUTTANDO la Cholesky cache di Σ_k (nessuna rotazione di Σ_k: si ruota il residuo).

    ATTENZIONE: u_{t-1} è lo stato che GOVERNA l'emissione al tempo t.
    """
    s_t    = Distr.y[t]
    s_prev = Distr.y[t-1]
    φ      = Distr.φ_prev[t]
    ρ_k    = Distr.ρ[k]

    stap_mean_residual!(Distr.a_buf, s_t, s_prev, Distr.μ[k], Distr.η[k], Distr.τ[k], ρ_k, φ, Distr.tmp_p)
    rotate!(Distr.diff_rot, Distr.a_buf, -ρ_k*φ)   # Rᵀ(ρ_k φ) = R(-ρ_k φ)

    return logpdf_mvn_resid!(Distr.chol_Σ[k], Distr.logdet_Σ[k], Distr.diff_rot, Distr.lpdf_scratch)
end

# OK
function prepara_ρ_cache!(RC::ρCacheState, u::Vector{Int64}, M::Int64)
    """
    INPUT:
    RC : Buffer del blocco ρ.
    u  : Sequenza degli stati (fissa per tutto il blocco ρ).
    M  : Numero di componenti.

    OUTPUT:
    nothing. Indicizza i tempi t ∈ 2:T per stato u_{t-1} (counting sort, t crescente dentro lo stato) e invalida le ll in cache.
    Da chiamare all'inizio di ogni blocco ρ, perché u e gli altri parametri cambiano tra un blocco e l'altro.
    """
    T   = length(u)
    ptr = RC.ptr
    ord = RC.ord
    cur = RC.cur

    fill!(ptr, 0)
    for t in 2:T
        ptr[u[t-1] + 1] += 1
    end
    ptr[1] = 1
    for k in 1:M
        ptr[k+1] += ptr[k]
    end
    for k in 1:M
        cur[k] = ptr[k]
    end
    for t in 2:T
        k = u[t-1]
        ord[cur[k]] = t
        cur[k] += 1
    end

    fill!(RC.ok, false)
    return nothing
end

# OK
@inline function ll_stato_ρ(Distr::Distr_STAP_Type, RC::ρCacheState, k::Int64)::Float64
    """
    Σ_{t ∈ 2:T, u_{t-1} = k} log f(s_t | s_{t-1}, s_{t-2}, u_{t-1} = k): stessa somma, nello stesso ordine di t, del ciclo
    "for t in 2:T; u[t-1] == k && ...; end" dei campionatori di ρ, senza scorrere tutti i T tempi.
    """
    ll = 0.0
    @inbounds for i in RC.ptr[k]:(RC.ptr[k+1] - 1)
        ll += logpdf_stap!(Distr, RC.ord[i], k)
    end
    return ll
end

# OK
function stap_local_loglik(Distr::Distr_STAP_Type, Cluster::ClusterObj, r::Int64, s_r::Vector{Float64})::Float64
    """
    INPUT:
    Distr : Struct dell'emissione STAP.
    Cluster : Struct del cluster (serve solo Cluster.u, la sequenza di stati).
    r     : Indice da valutare, per un'osservazione mancante: r=2,…,T
    s_r   : Valore (corrente o candidato)

    OUTPUT:
    Somma delle log-densità di emissione di tutti e soli i tempi la cui verosimiglianza dipende da s_r:
      • t = r     (s_r è l'osservazione stessa),        valido se 2 ≤ r ≤ T
      • t = r+1   (s_r nel ruolo di s_{t-1}),            valido se 2 ≤ r ≤ T-1
      • t = r+2   (s_r nel ruolo di s_{t-2}, solo tramite l'angolo φ_{t-2}), valido se 2 ≤ r ≤ T-2

    Ciascuno dei tre termini è valutato con lo stato che lo governa, cioè u_{t-1}.
    """
    T  = length(Distr.y)
    u  = Cluster.u
    ll = 0.0

    # --- t = r: s_r è l'osservazione emessa, governata da u_{r-1} ---
    if 2 <= r <= T
        k      = u[r-1]
        ρ_k    = Distr.ρ[k]
        s_prev = Distr.y[r-1]
        φ      = Distr.φ_prev[r]   # non dipende da s_r (dipende da s_{r-1}, s_{r-2})
        stap_mean_residual!(Distr.a_buf, s_r, s_prev, Distr.μ[k], Distr.η[k], Distr.τ[k], ρ_k, φ, Distr.tmp_p)
        rotate!(Distr.diff_rot, Distr.a_buf, -ρ_k*φ)
        ll += logpdf_mvn_resid!(Distr.chol_Σ[k], Distr.logdet_Σ[k], Distr.diff_rot, Distr.lpdf_scratch)
    end

    # --- t = r+1: s_r nel ruolo di s_{t-1} (compare nella media E nell'angolo φ_{t-2}=bearing(s_r, s_{r-1})) ---
    t1 = r + 1
    if 2 <= r <= T-1
        k      = u[t1-1]
        ρ_k    = Distr.ρ[k]
        s_tm2  = Distr.y[r-1]
        φ_eff  = bearing_angle(s_r, s_tm2)
        s_t1   = Distr.y[t1]
        stap_mean_residual!(Distr.a_buf, s_t1, s_r, Distr.μ[k], Distr.η[k], Distr.τ[k], ρ_k, φ_eff, Distr.tmp_p)
        rotate!(Distr.diff_rot, Distr.a_buf, -ρ_k*φ_eff)
        ll += logpdf_mvn_resid!(Distr.chol_Σ[k], Distr.logdet_Σ[k], Distr.diff_rot, Distr.lpdf_scratch)
    end

    # --- t = r+2: s_r nel ruolo di s_{t-2} (compare SOLO nell'angolo φ_{t-2}=bearing(s_{t-1}, s_r)) ---
    t2 = r + 2
    if 2 <= r <= T-2
        k      = u[t2-1]   # = u[r+1]
        ρ_k    = Distr.ρ[k]
        s_tm1  = Distr.y[t2-1]
        φ_eff  = bearing_angle(s_tm1, s_r)
        s_t2   = Distr.y[t2]
        stap_mean_residual!(Distr.a_buf, s_t2, s_tm1, Distr.μ[k], Distr.η[k], Distr.τ[k], ρ_k, φ_eff, Distr.tmp_p)
        rotate!(Distr.diff_rot, Distr.a_buf, -ρ_k*φ_eff)
        ll += logpdf_mvn_resid!(Distr.chol_Σ[k], Distr.logdet_Σ[k], Distr.diff_rot, Distr.lpdf_scratch)
    end

    return ll
end

# OK
@inline function rand_ρ_prior(prior::ρ_Prior)::Float64
    """
    INPUT:
    prior : ρ_Prior (w0, w1, w_at_1).

    OUTPUT:
    Un campione dalla prior mista di ρ coerente con la CDF:
    - 0.0 con probabilità w0 (massa in 0)
    - Un valore Uniforme(0,1) con probabilità w1 (componente continua)
    - 1.0 con probabilità w_at_1 = 1 - w0 - w1 (massa in 1)
    """
    v = rand()
    if v < prior.w0
        return 0.0
    elseif v < prior.w0 + prior.w1
        return rand()  # Genera un valore Uniforme(0,1)
    else
        return 1.0     # Cade nell'ultimo intervallo di ampiezza w_at_1
    end
end

# OK
@inline function logpdf_ρ_prior(ρ::Float64, prior::ρ_Prior)::Float64
    """
    INPUT:
    ρ     : Valore di ρ_k ∈ [0, 1].
    prior : ρ_Prior (w0, w1, w_at_1, c0).

    OUTPUT:
    Log della densità MISTA di ρ_k rispetto alla misura di riferimento
    (conteggio su {0,1} + Lebesgue su (0,1)), cfr. Remark 2 del PDF:
        P(ρ = 0) = w0,   f(ρ) = w1 per ρ ∈ (0,1),   P(ρ = 1) = w_at_1 = 1 - w0 - w1.

    NOTA: è la prior VERA di ρ (con i due atomi), non la densità π̃(ψ) della vecchia
    parametrizzazione latente: quest'ultima è stata rimossa perché il PDF (§11) prescrive un
    Metropolis DIRETTO su ρ, con proposta capace di proporre esattamente i valori di bordo 0 e 1.
    """
    if ρ <= 0.0
        return log(prior.w0)
    elseif ρ >= 1.0
        return log(prior.w_at_1)
    else
        return log(prior.w1)
    end
end

# OK
@inline function ρ_proposal_bounds(ρ::Float64, ε::Float64, c0::Float64)::Tuple{Float64, Float64}
    """
    INPUT:
    ρ  : Valore corrente (o proposto) di ρ_k.
    ε  : Semi-ampiezza corrente della proposta (adattata da Andrieu-Thoms).
    c0 : Ampiezza dell'inflazione del supporto (0.1 nel PDF).

    OUTPUT:
    La coppia (a(ρ), b(ρ)) = ( max(-c0, ρ-ε), min(ρ+ε, 1+c0) ), cfr. eq. (82).
    """
    return (max(-c0, ρ - ε), min(ρ + ε, 1.0 + c0))
end

# OK
@inline function round_ρ_proposal(U::Float64)::Float64
    """
    INPUT:
    U : Valore estratto da Uniform(a(ρ), b(ρ)).

    OUTPUT:
    ρ* = g(U) di eq. (83): 0 se U ≤ 0, 1 se U ≥ 1, U altrimenti. È la mappa di arrotondamento ai bordi
    che permette di proporre ESATTAMENTE i due atomi 0 e 1 della prior mista.
    """
    return U <= 0.0 ? 0.0 : (U >= 1.0 ? 1.0 : U)
end

# OK
@inline function logpdf_q_ρ(ρ_to::Float64, ρ_from::Float64, ε::Float64, c0::Float64)::Float64
    """
    INPUT:
    ρ_to   : Valore di arrivo, di cui si vuole la densità/massa di proposta.
    ρ_from : Valore di partenza (condizionante).
    ε      : Semi-ampiezza corrente della proposta.
    c0     : Ampiezza dell'inflazione del supporto.

    OUTPUT:
    log q(ρ_to | ρ_from), rispetto alla stessa misura mista usata per la
    prior (conteggio su {0,1} + Lebesgue su (0,1)):
        q(ρ*|ρ)    = 1 / L(ρ)                                  per ρ* ∈ (0,1) ∩ (a(ρ), b(ρ))
        q({0}|ρ)   = [min(0, b(ρ)) - a(ρ)] / L(ρ) · 1{a(ρ)<0}
        q({1}|ρ)   = [b(ρ) - max(1, a(ρ))] / L(ρ) · 1{b(ρ)>1}
    Restituisce -Inf se ρ_to non è raggiungibile da ρ_from.

    NOTA: poiché L(ρ) e le troncature dipendono dal punto corrente, la proposta NON è simmetrica:
    il rapporto q(ρ|ρ*)/q(ρ*|ρ) va mantenuto nel rapporto di Hastings.
    """
    a, b = ρ_proposal_bounds(ρ_from, ε, c0)
    L = b - a
    if L <= 0.0
        return -Inf
    end

    if ρ_to <= 0.0
        mass = (a < 0.0) ? (min(0.0, b) - a) / L : 0.0
        return mass > 0.0 ? log(mass) : -Inf
    elseif ρ_to >= 1.0
        mass = (b > 1.0) ? (b - max(1.0, a)) / L : 0.0
        return mass > 0.0 ? log(mass) : -Inf
    else
        return (a < ρ_to < b) ? -log(L) : -Inf
    end
    
end

# GENERAZIONE DATI STAP (ANIMAL MOVEMENT) - START #

    # OK
    # Gen_Starting_Data_STAP - START #
    
        function Gen_Starting_Data_STAP(T::Int64, p::Int64, M::Int64, K::Int64, l::Int64, m::Int64, e::Dict{String, Vector{Int64}}, x::Vector{Vector{Float64}}, z::Vector{Vector{Float64}}, idx_miss::Vector{Bool}, D_lower::Vector{Float64}, D_upper::Vector{Float64}; λ_0_μ::Real=100.0, λ_0_η::Real=100.0, w0::Float64=1/3, w1::Float64=1/3, c0::Float64=0.025, link_z_to_x::Vector{Int64}=zeros(Int64, m), ind_miss_x::Vector{Tuple{Int64,Int64}}=Tuple{Int64,Int64}[], ind_miss_z::Vector{Tuple{Int64,Int64}}=Tuple{Int64,Int64}[])::@NamedTuple{Distr::Distr_Obj, Cluster::ClusterObj}
 
            # ======== 0. Cluster attivi ========
            idx_K = zeros(Bool, M)
            indices = sample(1:M, K, replace=false)
            idx_K[indices] .= true

            # ======== 1. Generazione di β ========
            β :: Vector{Vector{Float64}} = [0.01 .* randn(l) for _ in 1:M]

            # ======== 2. Generazione di α =========
            α :: Vector{Vector{Float64}} = [0.01 .* randn(m * M) for _ in 1:M]
 
            # ======== 3. Covariate x, z ricevute in input ========
            x = deepcopy(x)
            x[1][2] = 2.0 + 0.5
 
            z = deepcopy(z)
 
            # ======== 4. Generazione della sequenza u ========
            prob :: Vector{Vector{Float64}} = [zeros(Float64, M) for _ in 1:T]
            u    :: Vector{Int64}           = ones(Int64, T)
 
            u_0::Int64 = 0
            active_idx::Int64 = rand(Categorical(fill(1/K, K)))
            i_active_count = 0
            for j in eachindex(idx_K)
                if idx_K[j]
                    i_active_count += 1
                    if i_active_count == active_idx
                        u_0 = j
                        break
                    end
                end
            end
 
            for i in 1:T
                u_pre = (i == 1) ? u_0 : u[i-1]
                for (h, h_is_active) in enumerate(idx_K)
                    if h_is_active
                        prob[i][h] = prob_u_prior(u_pre, β[u_pre], α[u_pre], x[i], z[i], h, idx_K=idx_K)
                    end
                end
                u[i] = rand(Categorical(prob[i]))
                if i < T
                    # x[i+1][2] = (u[i] == u_pre) ? x[i][2] + 1.0 : 0.5
                    x[i+1][2] = next_dwell(x[i][2], u[i] == u_pre)
                end
            end
 
            # ======== 5. Applicazione della missingness ricevuta in input (stessi (t,j)/(t,i) della "verità") ========
            for (t, j) in ind_miss_x
                x[t][j] = NaN
            end
            for (t, i) in ind_miss_z
                z[t][i] = NaN
            end
 
            # ======== 6. Creazione oggetto GenCluster ========
            logprob  :: Vector{Vector{Float64}} = [zeros(Float64, M) for _ in 1:T]
            prob_u_0 :: Vector{Float64}         = zeros(Float64, M)
            println("idx_K: ", idx_K)
            Cluster  :: GenCluster              = GenCluster(u, u_0, x, z, β, α, e, logprob, prob_u_0; link_z_to_x = link_z_to_x, idx_K_forced = idx_K)

            # ======== 7. Generazione dei parametri STAP (dalle rispettive prior) ========
            μ :: Vector{Vector{Float64}} = [zeros(Float64, p) for _ in 1:M]
            η :: Vector{Vector{Float64}} = [zeros(Float64, p) for _ in 1:M]
            Σ :: Vector{Matrix{Float64}} = [Matrix{Float64}(I, p, p) for _ in 1:M]
            ρ :: Vector{Float64}         = zeros(Float64, M)
            τ :: Vector{Float64}         = zeros(Float64, M)
 
            ν_0     :: Float64                        = Float64(p + 2)
            Ψ_0     :: Matrix{Float64}                = Matrix{Float64}(I, p, p)
            prior_Σ :: ContinuousMatrixDistribution   = InverseWishart(ν_0, Ψ_0)
 
            prior_μ :: ContinuousMultivariateDistribution = MvNormal(zeros(Float64, p), Matrix{Float64}(I * λ_0_μ, p, p))
            prior_η :: ContinuousMultivariateDistribution = MvNormal(zeros(Float64, p), Matrix{Float64}(I * λ_0_η, p, p))
            prior_ρ :: ρ_Prior                      = ρ_Prior(w0, w1; c0=c0)
 
            for k in 1:M
                rand!(prior_μ, μ[k])
                rand!(prior_η, η[k])
                rand!(prior_Σ, Σ[k])
                ρ[k] = 0.5 + rand()*0.4 - 0.2
                τ[k] = 0.5 + rand()*0.4 - 0.2
            end
 
            # ======== 8. Generazione ricorsiva della traiettoria ========
            φ0_sim :: Float64 = 2π*rand() - π        # angolo pre-campionario "vero", usato solo per generare y[2] (sostituisce s0)
            y      :: Vector{Vector{Float64}} = [zeros(Float64, p) for _ in 1:T]
            y[1] .= 0.1 .* randn(p)                  # piccolo spostamento iniziale attorno all'origine
 
            Rη :: Vector{Float64} = zeros(Float64, p)   # buffer per R(φ)η[k]
            for t in 2:T
                k      = u[t-1]                          # s_t è emessa dal regime u_{t-1}
                s_prev = y[t-1]
                φ      = (t == 2) ? φ0_sim : atan(y[t-1][2]-y[t-2][2], y[t-1][1]-y[t-2][1])
 
                rotate!(Rη, η[k], φ)
                mean_t = s_prev .+ (1.0-ρ[k])*τ[k].*(μ[k] .- s_prev) .+ ρ[k].*Rη
 
                c, s  = cos(ρ[k]*φ), sin(ρ[k]*φ)
                R     = [c -s; s c]
                cov_t = Symmetric(R * Σ[k] * R')
 
                y[t] .= rand(MvNormal(mean_t, cov_t))
            end
 
            # ======== 9. Creazione oggetto Distr_STAP_Type ========
            Distr :: Distr_STAP_Type = Distr_STAP_Type(y, idx_miss, μ, η, Σ, ρ, τ, prior_μ, prior_Σ, prior_η, prior_ρ, D_lower, D_upper)
 
            return (Distr = Distr, Cluster = Cluster)
        end
    
    # Gen_Starting_Data_STAP - END #

    # OK
    # Gen_Data_Test_STAP - START #

        function Gen_Data_Test_STAP(T::Int64, M::Int64; step::Float64=1.00, flag_hsmm::Bool=true, flag_cov::Bool=true, difficolta_dwell::Bool=false, λ_0_μ::Real=1000.0, λ_0_η::Real=1000.0, w0::Float64=1/3, w1::Float64=1/3, c0::Float64=0.1, frac_missing_personal_obs::Float64=0.0, frac_missing_personal_cov::Float64=0.0, frac_missing_joint::Float64=0.0, link_z_to_x::Vector{Int64}=[0, 3], seed_xz::Union{Int64,Nothing}=nothing, seed_u::Union{Int64,Nothing}=nothing, seed_y::Union{Int64,Nothing}=nothing)::@NamedTuple{Distr::Distr_Obj, Cluster::ClusterObj, mappa::Vector{Int64}, mappa_inv::Vector{Int64}, idx_miss::Vector{Bool}, ind_miss_x::Vector{Tuple{Int64,Int64}}, ind_miss_z::Vector{Tuple{Int64,Int64}}, e::Dict{String,Vector{Int64}}}
            
            p :: Int64 = 2
 
            # ======== 0. Mappa per mescolare i cluster attivi ========
            mappa = collect(1:4) # shuffle(1:4)
            println("Mappa classi (cluster_reale = i -> cluster_mappato = mappa[i] ): ", mappa)
 
            mappa_inv = zeros(Int64, 4)
            for (i, k) in enumerate(mappa)
                mappa_inv[k] = i
            end
 
            idx_K = zeros(Bool, M)
            for index in 1:4
                idx_K[mappa[index]] = true
            end
 
            # ======== 1. Generazione di β e α ========
            l :: Int64 = 3
            m :: Int64 = 2
 
            β :: Vector{Vector{Float64}} = [zeros(Float64, l) for _ in 1:M]
            α :: Vector{Vector{Float64}} = [zeros(Float64, m * M) for _ in 1:M]
 
            if !difficolta_dwell
 
                if flag_hsmm && flag_cov
 
                    β[mappa[1]][1]=-2.0;
                    β[mappa[2]][1]=-4.0;
                    β[mappa[3]][1]=-3.0;
                    β[mappa[4]][1]=-5.0;
                
                    β[mappa[1]][2]=0.20;
                    β[mappa[2]][2]=0.10;
                    β[mappa[3]][2]=0.15;
                    β[mappa[4]][2]=0.05;

                    β[mappa[1]][3]=1.0
                    β[mappa[2]][3]=0.5
                    β[mappa[3]][3]=-1.0
                    β[mappa[4]][3]=1.5

                    set_α_block!(α, m, mappa[1], mappa[1], [NaN, NaN]);              set_α_block!(α, m, mappa[1], mappa[2], [2.0, 1.0]);            set_α_block!(α, m, mappa[1], mappa[3], [2.5, -1.5]);         set_α_block!(α, m, mappa[1], mappa[4], [0.0, 0.0])
                    set_α_block!(α, m, mappa[2], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[2], mappa[2], [NaN, NaN]);            set_α_block!(α, m, mappa[2], mappa[3], [1.0, -2.0]);        set_α_block!(α, m, mappa[2], mappa[4], [-1.5, 0.5])
                    set_α_block!(α, m, mappa[3], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[3], mappa[2], [-2.5, 1.5]);          set_α_block!(α, m, mappa[3], mappa[3], [NaN, NaN]);         set_α_block!(α, m, mappa[3], mappa[4], [-1.5, -0.5])
                    set_α_block!(α, m, mappa[4], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[4], mappa[2], [-2.5, 1.0]);           set_α_block!(α, m, mappa[4], mappa[3], [-3.5, -0.5]);       set_α_block!(α, m, mappa[4], mappa[4], [NaN, NaN])

                end
    
                if flag_hsmm && !flag_cov

                    β[mappa[1]][1]=-2.0;
                    β[mappa[2]][1]=-4.0;
                    β[mappa[3]][1]=-3.0;
                    β[mappa[4]][1]=-5.0;
                
                    β[mappa[1]][2]=0.20;
                    β[mappa[2]][2]=0.10;
                    β[mappa[3]][2]=0.15;
                    β[mappa[4]][2]=0.05;

                    set_α_block!(α, m, mappa[1], mappa[1], [NaN, NaN]);              set_α_block!(α, m, mappa[1], mappa[2], [2.0, 0.0]);            set_α_block!(α, m, mappa[1], mappa[3], [2.5, 0.0]);         set_α_block!(α, m, mappa[1], mappa[4], [0.0, 0.0])
                    set_α_block!(α, m, mappa[2], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[2], mappa[2], [NaN, NaN]);            set_α_block!(α, m, mappa[2], mappa[3], [1.0, 0.0]);        set_α_block!(α, m, mappa[2], mappa[4], [-1.5, 0.0])
                    set_α_block!(α, m, mappa[3], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[3], mappa[2], [-2.5, 0.0]);          set_α_block!(α, m, mappa[3], mappa[3], [NaN, NaN]);         set_α_block!(α, m, mappa[3], mappa[4], [-1.5, 0.0])
                    set_α_block!(α, m, mappa[4], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[4], mappa[2], [-2.5, 0.0]);           set_α_block!(α, m, mappa[4], mappa[3], [-3.5, 0.0]);       set_α_block!(α, m, mappa[4], mappa[4], [NaN, NaN])

                end
    
                if !flag_hsmm && flag_cov

                    β[mappa[1]][1]=-2.0;
                    β[mappa[2]][1]=-4.0;
                    β[mappa[3]][1]=-3.0;
                    β[mappa[4]][1]=-5.0;

                    β[mappa[1]][3]=1.0
                    β[mappa[2]][3]=0.5
                    β[mappa[3]][3]=-1.0
                    β[mappa[4]][3]=1.5

                    set_α_block!(α, m, mappa[1], mappa[1], [NaN, NaN]);              set_α_block!(α, m, mappa[1], mappa[2], [2.0, 1.0]);            set_α_block!(α, m, mappa[1], mappa[3], [2.5, -1.5]);         set_α_block!(α, m, mappa[1], mappa[4], [0.0, 0.0])
                    set_α_block!(α, m, mappa[2], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[2], mappa[2], [NaN, NaN]);            set_α_block!(α, m, mappa[2], mappa[3], [1.0, -2.0]);        set_α_block!(α, m, mappa[2], mappa[4], [-1.5, 0.5])
                    set_α_block!(α, m, mappa[3], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[3], mappa[2], [-2.5, 1.5]);          set_α_block!(α, m, mappa[3], mappa[3], [NaN, NaN]);         set_α_block!(α, m, mappa[3], mappa[4], [-1.5, -0.5])
                    set_α_block!(α, m, mappa[4], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[4], mappa[2], [-2.5, 1.0]);           set_α_block!(α, m, mappa[4], mappa[3], [-3.5, -0.5]);       set_α_block!(α, m, mappa[4], mappa[4], [NaN, NaN])

                end
    
                if !flag_hsmm && !flag_cov

                    β[mappa[1]][1]=-2.0;
                    β[mappa[2]][1]=-4.0;
                    β[mappa[3]][1]=-3.0;
                    β[mappa[4]][1]=-5.0;

                    set_α_block!(α, m, mappa[1], mappa[1], [NaN, NaN]);              set_α_block!(α, m, mappa[1], mappa[2], [2.0, 0.0]);            set_α_block!(α, m, mappa[1], mappa[3], [2.5, 0.0]);         set_α_block!(α, m, mappa[1], mappa[4], [0.0, 0.0])
                    set_α_block!(α, m, mappa[2], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[2], mappa[2], [NaN, NaN]);            set_α_block!(α, m, mappa[2], mappa[3], [1.0, 0.0]);        set_α_block!(α, m, mappa[2], mappa[4], [-1.5, 0.0])
                    set_α_block!(α, m, mappa[3], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[3], mappa[2], [-2.5, 0.0]);          set_α_block!(α, m, mappa[3], mappa[3], [NaN, NaN]);         set_α_block!(α, m, mappa[3], mappa[4], [-1.5, 0.0])
                    set_α_block!(α, m, mappa[4], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[4], mappa[2], [-2.5, 0.0]);           set_α_block!(α, m, mappa[4], mappa[3], [-3.5, 0.0]);       set_α_block!(α, m, mappa[4], mappa[4], [NaN, NaN])

                end
    
            end
    
            if difficolta_dwell

                if flag_hsmm && flag_cov
 
                    β[mappa[1]][1]=-3.0;
                    β[mappa[2]][1]=-3.0;
                    β[mappa[3]][1]=-4.0;
                    β[mappa[4]][1]=-4.0;
                
                    β[mappa[1]][2]=0.20;
                    β[mappa[2]][2]=0.10;
                    β[mappa[3]][2]=0.15;
                    β[mappa[4]][2]=0.05;

                    β[mappa[1]][3]=1.0
                    β[mappa[2]][3]=0.5
                    β[mappa[3]][3]=-1.0
                    β[mappa[4]][3]=1.5

                    set_α_block!(α, m, mappa[1], mappa[1], [NaN, NaN]);              set_α_block!(α, m, mappa[1], mappa[2], [2.0, 1.0]);            set_α_block!(α, m, mappa[1], mappa[3], [2.5, -1.5]);         set_α_block!(α, m, mappa[1], mappa[4], [0.0, 0.0])
                    set_α_block!(α, m, mappa[2], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[2], mappa[2], [NaN, NaN]);            set_α_block!(α, m, mappa[2], mappa[3], [1.0, -2.0]);        set_α_block!(α, m, mappa[2], mappa[4], [-1.5, 0.5])
                    set_α_block!(α, m, mappa[3], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[3], mappa[2], [-2.5, 1.5]);          set_α_block!(α, m, mappa[3], mappa[3], [NaN, NaN]);         set_α_block!(α, m, mappa[3], mappa[4], [-1.5, -0.5])
                    set_α_block!(α, m, mappa[4], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[4], mappa[2], [-2.5, 1.0]);           set_α_block!(α, m, mappa[4], mappa[3], [-3.5, -0.5]);       set_α_block!(α, m, mappa[4], mappa[4], [NaN, NaN])

                end
    
                if flag_hsmm && !flag_cov

                    β[mappa[1]][1]=-3.0;
                    β[mappa[2]][1]=-3.0;
                    β[mappa[3]][1]=-4.0;
                    β[mappa[4]][1]=-4.0;
                
                    β[mappa[1]][2]=0.20;
                    β[mappa[2]][2]=0.10;
                    β[mappa[3]][2]=0.15;
                    β[mappa[4]][2]=0.05;

                    set_α_block!(α, m, mappa[1], mappa[1], [NaN, NaN]);              set_α_block!(α, m, mappa[1], mappa[2], [2.0, 0.0]);            set_α_block!(α, m, mappa[1], mappa[3], [2.5, 0.0]);         set_α_block!(α, m, mappa[1], mappa[4], [0.0, 0.0])
                    set_α_block!(α, m, mappa[2], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[2], mappa[2], [NaN, NaN]);            set_α_block!(α, m, mappa[2], mappa[3], [1.0, 0.0]);        set_α_block!(α, m, mappa[2], mappa[4], [-1.5, 0.0])
                    set_α_block!(α, m, mappa[3], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[3], mappa[2], [-2.5, 0.0]);          set_α_block!(α, m, mappa[3], mappa[3], [NaN, NaN]);         set_α_block!(α, m, mappa[3], mappa[4], [-1.5, 0.0])
                    set_α_block!(α, m, mappa[4], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[4], mappa[2], [-2.5, 0.0]);           set_α_block!(α, m, mappa[4], mappa[3], [-3.5, 0.0]);       set_α_block!(α, m, mappa[4], mappa[4], [NaN, NaN])

                end
    
                if !flag_hsmm && flag_cov

                    β[mappa[1]][1]=-3.0;
                    β[mappa[2]][1]=-3.0;
                    β[mappa[3]][1]=-4.0;
                    β[mappa[4]][1]=-4.0;

                    β[mappa[1]][3]=1.0
                    β[mappa[2]][3]=0.5
                    β[mappa[3]][3]=-1.0
                    β[mappa[4]][3]=1.5

                    set_α_block!(α, m, mappa[1], mappa[1], [NaN, NaN]);              set_α_block!(α, m, mappa[1], mappa[2], [2.0, 1.0]);            set_α_block!(α, m, mappa[1], mappa[3], [2.5, -1.5]);         set_α_block!(α, m, mappa[1], mappa[4], [0.0, 0.0])
                    set_α_block!(α, m, mappa[2], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[2], mappa[2], [NaN, NaN]);            set_α_block!(α, m, mappa[2], mappa[3], [1.0, -2.0]);        set_α_block!(α, m, mappa[2], mappa[4], [-1.5, 0.5])
                    set_α_block!(α, m, mappa[3], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[3], mappa[2], [-2.5, 1.5]);          set_α_block!(α, m, mappa[3], mappa[3], [NaN, NaN]);         set_α_block!(α, m, mappa[3], mappa[4], [-1.5, -0.5])
                    set_α_block!(α, m, mappa[4], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[4], mappa[2], [-2.5, 1.0]);           set_α_block!(α, m, mappa[4], mappa[3], [-3.5, -0.5]);       set_α_block!(α, m, mappa[4], mappa[4], [NaN, NaN])

                end
    
                if !flag_hsmm && !flag_cov

                    β[mappa[1]][1]=-3.0;
                    β[mappa[2]][1]=-3.0;
                    β[mappa[3]][1]=-4.0;
                    β[mappa[4]][1]=-4.0;

                    set_α_block!(α, m, mappa[1], mappa[1], [NaN, NaN]);              set_α_block!(α, m, mappa[1], mappa[2], [2.0, 0.0]);            set_α_block!(α, m, mappa[1], mappa[3], [2.5, 0.0]);         set_α_block!(α, m, mappa[1], mappa[4], [0.0, 0.0])
                    set_α_block!(α, m, mappa[2], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[2], mappa[2], [NaN, NaN]);            set_α_block!(α, m, mappa[2], mappa[3], [1.0, 0.0]);        set_α_block!(α, m, mappa[2], mappa[4], [-1.5, 0.0])
                    set_α_block!(α, m, mappa[3], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[3], mappa[2], [-2.5, 0.0]);          set_α_block!(α, m, mappa[3], mappa[3], [NaN, NaN]);         set_α_block!(α, m, mappa[3], mappa[4], [-1.5, 0.0])
                    set_α_block!(α, m, mappa[4], mappa[1], [0.0, 0.0]);              set_α_block!(α, m, mappa[4], mappa[2], [-2.5, 0.0]);           set_α_block!(α, m, mappa[4], mappa[3], [-3.5, 0.0]);       set_α_block!(α, m, mappa[4], mappa[4], [NaN, NaN])

                end

            end
 
            # ======== 2. Generazione di x, z ========
            seed_xz !== nothing && Random.seed!(seed_xz)

            x :: Vector{Vector{Float64}} = [randn(l) for _ in 1:T]
            for i in 1:T
                x[i][1] = 1.0
            end
            x[1][2] = 1.0 + 0.5
 
            z :: Vector{Vector{Float64}} = [randn(m) for _ in 1:T]
            for i in 1:T
                z[i][1] = 1.0
            end

            # Sincronizzazione delle colonne di z strutturalmente legate a x
            for i in 2:m
                j = link_z_to_x[i]
                if j > 0
                    for t in 1:T
                        z[t][i] = x[t][j]
                    end
                end
            end
 
            # ======== 3. Definizione degli effetti condivisi per la Horseshoe ========
            e = Dict{String, Vector{Int64}}(
                "beta"  => [1, 2],   # jj=1 -> dwell-time (effetto proprio), jj=2 -> covariata esogena (effetto condiviso)
                "alpha" => [2]       # jj=1 -> covariata esogena (stesso effetto 2 di sopra)
            )
            
            # ======== 4. Generazione della sequenza u ========
            seed_u !== nothing && Random.seed!(seed_u)

            prob :: Vector{Vector{Float64}} = [zeros(Float64, M) for _ in 1:T]
            u    :: Vector{Int64}           = ones(Int64, T)
            u_0  :: Int64                   = mappa[1]
 
            for i in 1:T
                u_pre = (i == 1) ? u_0 : u[i-1]
                for (h, h_is_active) in enumerate(idx_K)
                    if h_is_active
                        prob[i][h] = prob_u_prior(u_pre, β[u_pre], α[u_pre], x[i], z[i], h, idx_K=idx_K)
                    end
                end
                u[i] = rand(Categorical(prob[i]))
                if i < T
                    # x[i+1][2] = (u[i] == u_pre) ? x[i][2] + 1.0 : 0.5
                    x[i+1][2] = next_dwell(x[i][2], u[i] == u_pre)
                end
            end
 
            # ======== 5. Creazione oggetto GenCluster ========
            logprob  :: Vector{Vector{Float64}} = [zeros(Float64, M) for _ in 1:T]
            prob_u_0 :: Vector{Float64}         = zeros(Float64, M)
            Cluster  :: GenCluster              = GenCluster(u, u_0, x, z, β, α, e, logprob, prob_u_0; link_z_to_x = link_z_to_x)
 
            # ======== 6. Parametri STAP veri per i 4 comportamenti, scalati dalla "difficoltà in distribuzione" ========
            
            μ :: Vector{Vector{Float64}} = [zeros(Float64, p) for _ in 1:M]
            η :: Vector{Vector{Float64}} = [zeros(Float64, p) for _ in 1:M]
            Σ :: Vector{Matrix{Float64}} = [Matrix{Float64}(I, p, p) for _ in 1:M]
            ρ :: Vector{Float64}         = zeros(Float64, M)
            τ :: Vector{Float64}         = zeros(Float64, M)
            
            d_corner :: Float64 = 1.0 * step

            # -- Comportamento 1 (mappa[1]): BRW forte, attrattore in posizione fissa (angolo irregolare) --
            θ1 = deg2rad(75)
            μ[mappa[1]] .= d_corner .* [cos(θ1), sin(θ1)]
            η[mappa[1]] .= [0.0, 0.0]
            ρ[mappa[1]] = 0.0
            τ[mappa[1]] = 0.75

            Σ[mappa[1]] .= [0.04 0.02; 0.02 0.04]
 
            # -- Comportamento 2 (mappa[2]): CRW puro, step lunghi, deviazione piccola (spostamento direzionale) --
            θ_dir2 = deg2rad(15)
            μ[mappa[2]] .= [0.0, 0.0]
            η[mappa[2]] .= 0.25 .* step .* [cos(θ_dir2), sin(θ_dir2)]
            ρ[mappa[2]] = 1.0
            τ[mappa[2]] = 0.5 # TODO: messo a 0.5, ma tanto non conta e solo per una questione di risultati nel momento dell'aggregazione, probabilmente va fatta una maschera per bene per saltare quel valore nel momento in cui la stima di ρ è ben presa e ρ_true = 1.
            Σ[mappa[2]] .= [0.10 0.05; 0.05 0.10]
 
            # -- Comportamento 3 (mappa[3]): BCRW misto, step medi, deviazione moderata (foraggiamento con fedeltà al sito) --
            θ3 = deg2rad(270)
            θ_dir3 = deg2rad(60)
            μ[mappa[3]] .= d_corner .* [cos(θ3), sin(θ3)]
            η[mappa[3]] .= 0.65 .* step .* [cos(θ_dir3), sin(θ_dir3)]
            ρ[mappa[3]] = 0.65
            τ[mappa[3]] = 0.55
            Σ[mappa[3]] .= [0.08 0.04; 0.04 0.08]
 
            # -- Comportamento 4 (mappa[4]): BCRW misto, step corti, deviazione ampia (ricerca esplorativa, moto tortuoso) --
            θ4 = deg2rad(315)
            θ_dir4 = deg2rad(135)
            μ[mappa[4]] .= d_corner .* [cos(θ4), sin(θ4)]
            η[mappa[4]] .= 0.30 .* step .* [cos(θ_dir4), sin(θ_dir4)]
            ρ[mappa[4]] = 0.35
            τ[mappa[4]] = 0.25
            Σ[mappa[4]] .= [0.06 0.03; 0.03 0.06]

            # ======== 7. Generazione ricorsiva della traiettoria ========
            seed_y !== nothing && Random.seed!(seed_y)

            φ0_sim :: Float64 = π           # angolo pre-campionario "vero", usato solo per generare y[2]
            y      :: Vector{Vector{Float64}} = [zeros(Float64, p) for _ in 1:T]
            y[1] .= 0.1 .* randn(p)         # piccolo spostamento iniziale attorno all'origine
 
            Rη :: Vector{Float64} = zeros(Float64, p)    # buffer per R(φ)η[k]
            for t in 2:T
                k      = u[t-1]                          # s_t è emessa dal regime u_{t-1}
                s_prev = y[t-1]
                φ      = (t == 2) ? φ0_sim : atan(y[t-1][2]-y[t-2][2], y[t-1][1]-y[t-2][1])
 
                rotate!(Rη, η[k], φ)
                mean_t = s_prev .+ (1.0-ρ[k])*τ[k].*(μ[k] .- s_prev) .+ ρ[k].*Rη
 
                c, s  = cos(ρ[k]*φ), sin(ρ[k]*φ)
                R     = [c -s; s c]
                cov_t = Symmetric(R * Σ[k] * R')
 
                y[t] .= rand(MvNormal(mean_t, cov_t))
            end

            D_lower :: Vector{Float64} = copy(y[1])
            D_upper :: Vector{Float64} = copy(y[1])
            for t in 1:T
                D_lower .= min.(D_lower, y[t])
                D_upper .= max.(D_upper, y[t])
            end
 
            # ======== 8. Missingness artificiale: personale e congiunta========
            idx_miss   :: Vector{Bool}               = zeros(Bool, T)
            ind_miss_x :: Vector{Tuple{Int64,Int64}} = Tuple{Int64,Int64}[]
            ind_miss_z :: Vector{Tuple{Int64,Int64}} = Tuple{Int64,Int64}[]

            if frac_missing_joint > 0.0 || frac_missing_personal_obs > 0.0 || frac_missing_personal_cov > 0.0

                exo_x_cols :: Vector{Int64} = collect(3:l)                                    # colonne esogene di x (1=intercetta, 2=dwell-time, mai mancanti)
                exo_z_cols :: Vector{Int64} = [i for i in 2:m if link_z_to_x[i] == 0]         # colonne esogene INDIPENDENTI di z (1=intercetta; le colonne legate a x sono escluse)

                # -- Missingness congiunta:
                n_joint   :: Int64        = round(Int64, frac_missing_joint * (T - 1))
                idx_joint :: Vector{Int64} = n_joint > 0 ? sample(2:T, n_joint, replace=false) : Int64[]

                for t in idx_joint
                    idx_miss[t] = true
                    for j in exo_x_cols
                        push!(ind_miss_x, (t, j))
                    end
                    for i in exo_z_cols
                        push!(ind_miss_z, (t, i))
                    end
                end

                # -- Missingness personale:
                pool           :: Vector{Int64} = setdiff(2:T, idx_joint)
                n_personal_obs :: Int64         = round(Int64, frac_missing_personal_obs * length(pool))
                n_personal_cov :: Int64         = round(Int64, frac_missing_personal_cov * length(pool))

                if n_personal_obs > 0
                    for t in sample(pool, n_personal_obs, replace=false)
                        idx_miss[t] = true
                    end
                end

                if n_personal_cov > 0

                    for j in exo_x_cols
                        for t in sample(pool, n_personal_cov, replace=false)
                            push!(ind_miss_x, (t, j))
                        end
                    end

                    for i in exo_z_cols
                        for t in sample(pool, n_personal_cov, replace=false)
                            push!(ind_miss_z, (t, i))
                        end
                    end

                end

            end

            # ======== 9. Priors e costruzione dell'oggetto Distr_STAP_Type ========
            # Filler
            ν_0     :: Float64                              = Float64(p + 2)
            Ψ_0     :: Matrix{Float64}                      = Matrix{Float64}(I, p, p)
            prior_Σ :: ContinuousMatrixDistribution         = InverseWishart(ν_0, Ψ_0)
            prior_μ :: ContinuousMultivariateDistribution   = MvNormal(zeros(Float64, p), Matrix{Float64}(I * λ_0_μ, p, p))
            prior_η :: ContinuousMultivariateDistribution   = MvNormal(zeros(Float64, p), Matrix{Float64}(I * λ_0_η, p, p))
            prior_ρ :: ρ_Prior                              = ρ_Prior(w0, w1; c0=c0)
            
            # prima era: idx_miss ora è stato sostituito con zeros(Bool, T)
            Distr :: Distr_STAP_Type = Distr_STAP_Type(y, zeros(Bool, T), μ, η, Σ, ρ, τ, prior_μ, prior_Σ, prior_η, prior_ρ, D_lower, D_upper)
 
            return (Distr = Distr, Cluster = Cluster, mappa = mappa, mappa_inv = mappa_inv, idx_miss = idx_miss, ind_miss_x = ind_miss_x, ind_miss_z = ind_miss_z, e=e)
        end
        
    # Gen_Data_Test_STAP - END #

    # OK
    # Load_Data_Real_STAP - START #

        function Load_Data_Real_STAP(path_csv::String, individuo_target::String; covariate_cols::Vector{Symbol} = [:temperature], link_z_to_x::Vector{Int64} = [0, 3], w0::Float64 = 1/3, w1::Float64 = 1/3, c0::Float64 = 0.025, subsample_step::Int64=1)::@NamedTuple{Distr::Distr_Obj, Cluster::ClusterObj, ind_miss_x::Vector{Tuple{Int64,Int64}}, ind_miss_z::Vector{Tuple{Int64,Int64}}, e::Dict{String,Vector{Int64}}}
            
            # ======== 0. Caricamento del CSV ========
            df_full = NP_NH_HSMM_mcmc.CSV.read(path_csv, NP_NH_HSMM_mcmc.DataFrame; missingstring=["", "NA"])

            # Subsampling: prende una riga ogni subsample_step, mantenendo la costanza temporale
            if subsample_step < 1
                error("Load_Data_Real_STAP: subsample_step deve essere >= 1, ricevuto $subsample_step")
            end
            idx_sub = collect(1:subsample_step:NP_NH_HSMM_mcmc.nrow(df_full))
            df      = df_full[idx_sub, :]

            if subsample_step > 1
                println("Subsampling: $(NP_NH_HSMM_mcmc.nrow(df_full)) → $(NP_NH_HSMM_mcmc.nrow(df)) osservazioni (step=$(subsample_step))")
            end

            T :: Int64 = NP_NH_HSMM_mcmc.nrow(df)
            n_cov = length(covariate_cols)
            
            # filling
            p :: Int64 = 2
            M :: Int64 = 3
            l = n_cov + 2
            m = n_cov + 1
            
            # A. Ciascuna covariata ha il suo effetto:
            # e = Dict{String, Vector{Int64}}(
            #     "beta"  => vcat([1], collect(2:(1 + n_cov))),
            #     "alpha" => collect(2:(1 + n_cov))
            # )

            # B. Due effetti solamente, intercetta, covariata.
            e = Dict{String, Vector{Int64}}(
                "beta"  => vcat([1], fill(2, n_cov)),   # dwell-time --> eff. 1, tutte le esogene --> eff. 2
                "alpha" => fill(2, n_cov)               # tutte le esogene --> eff. 2
            )

            for c in covariate_cols
                if !hasproperty(df, c)
                    error("Load_Data_Real_STAP: colonna covariata '$c' non presente nel CSV '$path_csv'. Colonne disponibili: $(names(df))")
                end
            end

            # ======== 1. Generazione di β e α ========
            β :: Vector{Vector{Float64}} = [zeros(Float64, l) for _ in 1:M]
            α :: Vector{Vector{Float64}} = [zeros(Float64, m * M) for _ in 1:M]

            # ======== 2. Generazione di x, z  ========
            x :: Vector{Vector{Float64}} = [zeros(Float64, l) for _ in 1:T]
            cov_matrice = [Float64.(getproperty(df, c)) for c in covariate_cols]
            for t in 1:T
                x[t][1] = 1.0
                for (k, cov) in enumerate(cov_matrice)
                    x[t][2 + k] = cov[t]
                end
            end
            x[1][2] = 2.0 + 0.5

            z :: Vector{Vector{Float64}} = [zeros(Float64, m) for _ in 1:T]
            for t in 1:T
                z[t][1] = 1.0
            end
            for i in 2:m
                j = link_z_to_x[i]
                if j > 0
                    for t in 1:T
                        z[t][i] = x[t][j]
                    end
                else
                    error("Load_Data_Real_STAP: colonna z indipendente (link_z_to_x[$i]=0) non gestita.")
                end
            end

            # ======== 3. Generazione della sequenza u ========
            # (filler)
            u    :: Vector{Int64}           = ones(Int64, T)
            u_0::Int64 = 1

            # ======== 4. Creazione oggetto GenCluster ========
            # (filler)
            logprob  :: Vector{Vector{Float64}} = [zeros(Float64, M) for _ in 1:T]
            prob_u_0 :: Vector{Float64}         = zeros(Float64, M)
            Cluster  :: GenCluster              = GenCluster(u, u_0, x, z, β, α, e, logprob, prob_u_0; link_z_to_x = link_z_to_x)

            # ======== 5. Definizione y ========
            y :: Vector{Vector{Float64}} = [[df.x_km[i], df.y_km[i]] for i in 1:T]
            idx_miss :: Vector{Bool} = [any(isnan, y[t]) for t in 1:T]
    
            D_lower :: Vector{Float64} = copy(y[1])
            D_upper :: Vector{Float64} = copy(y[1])
            for t in 1:T
                idx_miss[t] && continue
                D_lower .= min.(D_lower, y[t])
                D_upper .= max.(D_upper, y[t])
            end

            # ======== 6. Priors e costruzione di Distr_STAP_Type ========
            # (filler)
            μ :: Vector{Vector{Float64}} = [zeros(Float64, p) for _ in 1:M]
            η :: Vector{Vector{Float64}} = [zeros(Float64, p) for _ in 1:M]
            Σ :: Vector{Matrix{Float64}} = [Matrix{Float64}(I, p, p) for _ in 1:M]
            ρ :: Vector{Float64}         = zeros(Float64, M)
            τ :: Vector{Float64}         = zeros(Float64, M)

            ν_0     :: Float64                              = Float64(p + 2)
            Ψ_0     :: Matrix{Float64}                      = Matrix{Float64}(I, p, p)
            prior_Σ :: ContinuousMatrixDistribution         = InverseWishart(ν_0, Ψ_0)
            prior_μ :: ContinuousMultivariateDistribution   = MvNormal(zeros(Float64, p), Matrix{Float64}(I, p, p))
            prior_η :: ContinuousMultivariateDistribution   = MvNormal(zeros(Float64, p), Matrix{Float64}(I, p, p))
            prior_ρ :: ρ_Prior                              = ρ_Prior(w0, w1; c0=c0)

            Distr :: Distr_STAP_Type = Distr_STAP_Type(y, idx_miss, μ, η, Σ, ρ, τ, prior_μ, prior_Σ, prior_η, prior_ρ, D_lower, D_upper)

            return (Distr = Distr, Cluster = Cluster, ind_miss_x = Cluster.ind_miss_x, ind_miss_z = Cluster.ind_miss_z, e = e)
        end

    # Load_Data_Real_STAP - END #

# GENERAZIONE DATI STAP (ANIMAL MOVEMENT) - END #

# ================================================================
# SPLIT-AND-MERGE DI JAIN-NEAL PER SEQUENZE INTERE: FUNZIONI DI SUPPORTO
# ================================================================

@inline _sm3(v::Real) = round(v, digits = 3)

# OK
@inline function sm_p_split(K::Int64, M::Int64, p_s::Float64)::Float64
    """
    Probabilità di tentare lo split con K componenti attive: 1 se K = 1, 0 se K = M, p_s altrimenti.
    """
    return (K == 1) ? 1.0 : ( (K == M) ? 0.0 : p_s )
end

# OK
@inline function sm_log1pexp(d::Float64)::Float64
    """
    log(1 + e^d) in forma stabile.
    """
    return d > 0.0 ? d + log1p(exp(-d)) : log1p(exp(d))
end

# ---------------------------------------------------------------
# Pacchetti di parametri
# ---------------------------------------------------------------

# OK
function sm_set_Σ!(P::ParSTAP)
    """
    Simmetrizza P.Σ (2x2) e ne aggiorna inversa P.Σi e log-determinante P.ld in forma chiusa.
    """
    s11 = P.Σ[1, 1]
    s22 = P.Σ[2, 2]
    s12 = 0.5 * (P.Σ[1, 2] + P.Σ[2, 1])
    P.Σ[1, 2] = s12
    P.Σ[2, 1] = s12
    d = s11 * s22 - s12 * s12
    P.Σi[1, 1] =  s22 / d
    P.Σi[2, 2] =  s11 / d
    P.Σi[1, 2] = -s12 / d
    P.Σi[2, 1] = -s12 / d
    P.ld = log(d)
    return nothing
end

# OK
function sm_copy!(D::ParSTAP, S::ParSTAP)
    """
    Copia il pacchetto S in D (Σ^{-1} e log|Σ| compresi).
    """
    copyto!(D.μ, S.μ)
    copyto!(D.η, S.η)
    copyto!(D.Σ, S.Σ)
    copyto!(D.Σi, S.Σi)
    D.ld = S.ld
    D.ρ  = S.ρ
    D.τ  = S.τ
    copyto!(D.β, S.β)
    return nothing
end

# OK
function sm_load!(P::ParSTAP, Distr::Distr_STAP_Type, Cluster::GenCluster, k::Int64)
    """
    Carica in P i parametri correnti dello stato k.
    """
    copyto!(P.μ, Distr.μ[k])
    copyto!(P.η, Distr.η[k])
    copyto!(P.Σ, Distr.Σ[k])
    P.ρ = Distr.ρ[k]
    P.τ = Distr.τ[k]
    copyto!(P.β, Cluster.β[k])
    sm_set_Σ!(P)
    return nothing
end

# OK
function sm_store!(Distr::Distr_STAP_Type, Cluster::GenCluster, k::Int64, P::ParSTAP)
    """
    Scrive P come parametri dello stato k, con aggiornamento della Cholesky cache di Σ_k.
    """
    copyto!(Distr.μ[k], P.μ)
    copyto!(Distr.η[k], P.η)
    copyto!(Distr.Σ[k], P.Σ)
    Distr.ρ[k] = P.ρ
    Distr.τ[k] = P.τ
    copyto!(Cluster.β[k], P.β)

    copy!(Distr.chol_Σ[k].factors, Distr.Σ[k])
    _, info = LAPACK.potrf!('U', Distr.chol_Σ[k].factors)
    info == 0 || error("sm_store!: Σ[$k] non definita positiva (info=$info)")
    ld = 0.0
    for j in 1:2
        ld += log(Distr.chol_Σ[k].factors[j, j])
    end
    Distr.logdet_Σ[k] = 2.0 * ld
    return nothing
end

# ---------------------------------------------------------------
# Densità elementari (p = 2)
# ---------------------------------------------------------------

# OK
function sm_mvn2_draw!(x::Vector{Float64}, Pq::Matrix{Float64}, hq::Vector{Float64})
    """
    x ~ N(Pq^{-1} hq, Pq^{-1}) (forma canonica 2-dim), via Cholesky Pq = L Lᵀ in forma chiusa.
    """
    p12 = 0.5 * (Pq[1, 2] + Pq[2, 1])
    L11 = sqrt(Pq[1, 1])
    L21 = p12 / L11
    L22 = sqrt(Pq[2, 2] - L21 * L21)
    # media: L y = h, Lᵀ m = y
    y1 = hq[1] / L11
    y2 = (hq[2] - L21 * y1) / L22
    m2 = y2 / L22
    m1 = (y1 - L21 * m2) / L11
    # rumore: Lᵀ v = z
    v2 = randn() / L22
    v1 = (randn() - L21 * v2) / L11
    x[1] = m1 + v1
    x[2] = m2 + v2
    return nothing
end

# OK
function sm_mvn2_logpdf(x::Vector{Float64}, Pq::Matrix{Float64}, hq::Vector{Float64})::Float64
    """
    log N(x; Pq^{-1} hq, Pq^{-1}) (forma canonica 2-dim).
    """
    p12 = 0.5 * (Pq[1, 2] + Pq[2, 1])
    L11 = sqrt(Pq[1, 1])
    L21 = p12 / L11
    L22 = sqrt(Pq[2, 2] - L21 * L21)
    y1 = hq[1] / L11
    y2 = (hq[2] - L21 * y1) / L22
    m2 = y2 / L22
    m1 = (y1 - L21 * m2) / L11
    d1 = x[1] - m1
    d2 = x[2] - m2
    q  = Pq[1, 1] * d1 * d1 + 2.0 * p12 * d1 * d2 + Pq[2, 2] * d2 * d2
    return -log(2π) + log(L11) + log(L22) - 0.5 * q
end

# OK
function sm_mvn2_lprior(x::Vector{Float64}, x0::Vector{Float64}, inv_Λ::Matrix{Float64}, ld_Λ::Float64)::Float64
    """
    log N(x; x0, Λ) con Λ^{-1} e log|Λ| dati (prior di μ e di η).
    """
    d1 = x[1] - x0[1]
    d2 = x[2] - x0[2]
    q  = inv_Λ[1, 1] * d1 * d1 + (inv_Λ[1, 2] + inv_Λ[2, 1]) * d1 * d2 + inv_Λ[2, 2] * d2 * d2
    return -log(2π) - 0.5 * ld_Λ - 0.5 * q
end

# OK
function sm_iw2_draw!(Σ::Matrix{Float64}, ν::Float64, Ψ::Matrix{Float64})
    """
    Σ ~ IW(ν, Ψ) 2x2 (parametrizzazione di Distributions.InverseWishart), via Bartlett su W = Σ^{-1} ~ Wishart(ν, Ψ^{-1}).
    """
    ψ12 = 0.5 * (Ψ[1, 2] + Ψ[2, 1])
    dΨ  = Ψ[1, 1] * Ψ[2, 2] - ψ12 * ψ12
    S11 =  Ψ[2, 2] / dΨ
    S22 =  Ψ[1, 1] / dΨ
    S12 = -ψ12 / dΨ
    # S = L Lᵀ
    L11 = sqrt(S11)
    L21 = S12 / L11
    L22 = sqrt(S22 - L21 * L21)
    # A di Bartlett (triangolare inferiore)
    a11 = sqrt(rand(Chisq(ν)))
    a22 = sqrt(rand(Chisq(ν - 1.0)))
    a21 = randn()
    # B = L A, W = B Bᵀ
    B11 = L11 * a11
    B21 = L21 * a11 + L22 * a21
    B22 = L22 * a22
    W11 = B11 * B11
    W12 = B11 * B21
    W22 = B21 * B21 + B22 * B22
    dW  = W11 * W22 - W12 * W12
    Σ[1, 1] =  W22 / dW
    Σ[2, 2] =  W11 / dW
    Σ[1, 2] = -W12 / dW
    Σ[2, 1] = -W12 / dW
    return nothing
end

# OK
function sm_iw2_logpdf(P::ParSTAP, ν::Float64, Ψ::Matrix{Float64})::Float64
    """
    log IW(P.Σ; ν, Ψ) 2x2, usando P.Σi e P.ld (aggiornati da sm_set_Σ!):
        (ν/2) log|Ψ| - ν log 2 - log Γ_2(ν/2) - ((ν+3)/2) log|Σ| - tr(Ψ Σ^{-1})/2,   log Γ_2(a) = log(π)/2 + log Γ(a) + log Γ(a - 1/2).
    """
    ψ12 = 0.5 * (Ψ[1, 2] + Ψ[2, 1])
    ldΨ = log(Ψ[1, 1] * Ψ[2, 2] - ψ12 * ψ12)
    tr  = Ψ[1, 1] * P.Σi[1, 1] + 2.0 * ψ12 * P.Σi[1, 2] + Ψ[2, 2] * P.Σi[2, 2]
    lΓ2 = 0.5 * log(π) + loggamma(0.5 * ν) + loggamma(0.5 * ν - 0.5)
    return 0.5 * ν * ldΨ - ν * log(2.0) - lΓ2 - 0.5 * (ν + 3.0) * P.ld - 0.5 * tr
end

# OK
function sm_lprior(SM::SMJNState, Distr::Distr_STAP_Type, HS::HorseshoePrior, P::ParSTAP, k::Int64)::NTuple{3, Float64}
    """
    Log-prior del pacchetto P come parametri dello stato k, divisa in (emissione: μ, η, Σ, τ;  ρ;  β).
    τ ~ U(0,1) contribuisce 0. Le pendenze di β hanno varianza var_β0[j] · HS.var_β[k, j-1].
    """
    le  = sm_mvn2_lprior(P.μ, SM.μ0, Distr.inv_Λ_0_μ, SM.ld_Λμ)
    le += sm_mvn2_lprior(P.η, SM.η0, Distr.inv_Λ_0_η, SM.ld_Λη)
    le += sm_iw2_logpdf(P, SM.ν0, SM.Ψ0)
    lr  = logpdf_ρ_prior(P.ρ, Distr.prior_ρ)
    lb  = logpdf_norm_1d(P.β[1], 0.0, SM.var_β0[1])
    for j in 2:length(P.β)
        lb += logpdf_norm_1d(P.β[j], 0.0, SM.var_β0[j] * HS.var_β[k, j-1])
    end
    return (le, lr, lb)
end

# OK
function sm_fill_Dβ!(SM::SMJNState, HS::HorseshoePrior, k::Int64)
    """
    SM.dβ = varianze a priori di β_k.
    """
    SM.dβ[1] = SM.var_β0[1]
    for j in 2:length(SM.dβ)
        SM.dβ[j] = SM.var_β0[j] * HS.var_β[k, j-1]
    end
    return nothing
end

# ---------------------------------------------------------------
# Sequenze di ũ
# ---------------------------------------------------------------

# OK
function sm_scan_runs!(SM::SMJNState, u_ext::Vector{Int64})
    """
    Sequenze massimali di ũ, numero di sequenze per stato e adiacenze (u_0 -> u_1 compreso).
    """
    fill!(SM.n_seq_k, 0)
    fill!(SM.adj, false)
    n = length(u_ext)
    j = 0
    p = 1
    while p <= n
        j += 1
        s = u_ext[p]
        SM.sq_start[j] = p
        SM.sq_state[j] = s
        while p <= n && u_ext[p] == s
            p += 1
        end
        SM.sq_end[j]    = p - 1
        SM.n_seq_k[s]  += 1
        if j > 1
            a = SM.sq_state[j-1]
            SM.adj[a, s] = true
            SM.adj[s, a] = true
        end
    end
    SM.n_sq = j
    return nothing
end

# OK
@inline function sm_n_split_ok(SM::SMJNState, idx_K::Vector{Bool})::Int64
    """
    A(x): stati attivi con almeno 2 sequenze in ũ.
    """
    c = 0
    for k in eachindex(idx_K)
        (idx_K[k] && SM.n_seq_k[k] >= 2) && (c += 1)
    end
    return c
end

# OK
@inline function sm_n_merge_ok(SM::SMJNState, idx_K::Vector{Bool})::Int64
    """
    B(x): coppie ORDINATE (sopravvissuto, eliminato) di stati attivi con almeno una sequenza ciascuno e mai adiacenti in ũ.
    """
    M = length(idx_K)
    c = 0
    for a in 1:M
        (idx_K[a] && SM.n_seq_k[a] >= 1) || continue
        for b in 1:M
            (b != a && idx_K[b] && SM.n_seq_k[b] >= 1 && !SM.adj[a, b]) && (c += 1)
        end
    end
    return c
end

# OK
function sm_conta_ingressi!(SM::SMJNState, u::Vector{Int64}, u_0::Int64, lab::Vector{Int64})
    """
    SM.n_oh[o], SM.n_ol[o]: ingressi dall'origine o nelle sequenze con etichetta 1 (h) e 2 (l).
    La sequenza che inizia al tempo a ≥ 1 è preceduta da u_{a-1} (u_0 se a = 1); quella che contiene u_0 non ha ingresso.
    """
    fill!(SM.n_oh, 0.0)
    fill!(SM.n_ol, 0.0)
    for i in 1:SM.nR
        a = SM.r_a[i]
        a >= 1 || continue
        o = (a == 1) ? u_0 : u[a-1]
        if lab[i] == 1
            SM.n_oh[o] += 1.0
        else
            SM.n_ol[o] += 1.0
        end
    end
    return nothing
end

# OK
function sm_escono(SM::SMJNState, lab::Vector{Int64}, T::Int64)::Tuple{Bool, Bool}
    """
    (h esce, l esce) nel percorso diviso: una sequenza con etichetta g esce se finisce prima di T.
    """
    eh = false
    el = false
    for i in 1:SM.nR
        if SM.r_b[i] < T
            lab[i] == 1 ? (eh = true) : (el = true)
        end
    end
    return (eh, el)
end

# ---------------------------------------------------------------
# Verosimiglianze di emissione e hazard con un pacchetto
# ---------------------------------------------------------------

# OK
@inline function sm_ll_em(Distr::Distr_STAP_Type, t::Int64, P::ParSTAP, a::Vector{Float64}, r::Vector{Float64}, tmp::Vector{Float64})::Float64
    """
    log f(s_t | s_{t-1}, s_{t-2}) con i parametri del pacchetto P (stesso calcolo di logpdf_stap!), t ≥ 2.
    """
    φ = Distr.φ_prev[t]
    stap_mean_residual!(a, Distr.y[t], Distr.y[t-1], P.μ, P.η, P.τ, P.ρ, φ, tmp)
    rotate!(r, a, -P.ρ * φ)
    q = P.Σi[1, 1] * r[1] * r[1] + 2.0 * P.Σi[1, 2] * r[1] * r[2] + P.Σi[2, 2] * r[2] * r[2]
    return -log(2π) - 0.5 * P.ld - 0.5 * q
end

# OK
function sm_ll_run_em(SM::SMJNState, Distr::Distr_STAP_Type, i::Int64, P::ParSTAP)::Float64
    """
    Emissioni governate dalla sequenza i (tempi u in [a, b]): s_t per t ∈ [max(a+1, 2), min(b+1, T)].
    """
    T = length(Distr.y)
    ll = 0.0
    for t in max(SM.r_a[i] + 1, 2):min(SM.r_b[i] + 1, T)
        ll += sm_ll_em(Distr, t, P, SM.v1, SM.v2, SM.v3)
    end
    return ll
end

# OK
function sm_ll_run_hz(SM::SMJNState, x::Vector{Vector{Float64}}, i::Int64, β::Vector{Float64})::Float64
    """
    Hazard della sequenza i (tempi u in [a, b]): prove t ∈ [a+1, min(b+1, T)], permanenza per t ≤ b, uscita in t = b+1 (se b < T).
    I dwell-time x non cambiano con le mosse per sequenze intere.
    """
    T = length(x)
    b = SM.r_b[i]
    ll = 0.0
    for t in (SM.r_a[i] + 1):min(b + 1, T)
        ll += (t == b + 1) ? log_q_fun(β, x[t]) : log_1mq_fun(β, x[t])
    end
    return ll
end

# OK
function sm_ll_em_sel(SM::SMJNState, Distr::Distr_STAP_Type, lab::Vector{Int64}, g::Int64, P::ParSTAP)::Float64
    """
    Emissioni delle sequenze con etichetta g (g = 0: tutte).
    """
    ll = 0.0
    for i in 1:SM.nR
        (g == 0 || lab[i] == g) || continue
        ll += sm_ll_run_em(SM, Distr, i, P)
    end
    return ll
end

# OK
function sm_ll_hz_sel(SM::SMJNState, x::Vector{Vector{Float64}}, lab::Vector{Int64}, g::Int64, β::Vector{Float64})::Float64
    """
    Hazard delle sequenze con etichetta g (g = 0: tutte).
    """
    ll = 0.0
    for i in 1:SM.nR
        (g == 0 || lab[i] == g) || continue
        ll += sm_ll_run_hz(SM, x, i, β)
    end
    return ll
end

# ---------------------------------------------------------------
# Full conditional dei parametri di emissione su un insieme di sequenze
# ---------------------------------------------------------------

# OK
function sm_post_Σ!(SM::SMJNState, Distr::Distr_STAP_Type, lab::Vector{Int64}, g::Int64, P::ParSTAP)::Float64
    """
    FC di Σ dato (μ, η, τ, ρ) di P: SM.Ψp = Ψ_0 + Σ r_t r_tᵀ (residui ruotati), ritorna ν_0 + N.
    """
    T = length(Distr.y)
    copyto!(SM.Ψp, SM.Ψ0)
    N = 0
    for i in 1:SM.nR
        (g == 0 || lab[i] == g) || continue
        for t in max(SM.r_a[i] + 1, 2):min(SM.r_b[i] + 1, T)
            φ = Distr.φ_prev[t]
            stap_mean_residual!(SM.v1, Distr.y[t], Distr.y[t-1], P.μ, P.η, P.τ, P.ρ, φ, SM.v3)
            rotate!(SM.v2, SM.v1, -P.ρ * φ)
            SM.Ψp[1, 1] += SM.v2[1] * SM.v2[1]
            SM.Ψp[1, 2] += SM.v2[1] * SM.v2[2]
            SM.Ψp[2, 1] += SM.v2[1] * SM.v2[2]
            SM.Ψp[2, 2] += SM.v2[2] * SM.v2[2]
            N += 1
        end
    end
    return SM.ν0 + N
end

# OK
function sm_post_μ!(SM::SMJNState, Distr::Distr_STAP_Type, lab::Vector{Int64}, g::Int64, P::ParSTAP)
    """
    FC di μ dato (η, τ, ρ, Σ) di P, in forma canonica: SM.Pq (precisione), SM.hq. Stesse formule di Gibbs_Sampler_μ_STAP!.
    """
    T = length(Distr.y)
    fill!(SM.Pq, 0.0)
    fill!(SM.hq, 0.0)
    ρ = P.ρ
    for i in 1:SM.nR
        (g == 0 || lab[i] == g) || continue
        for t in max(SM.r_a[i] + 1, 2):min(SM.r_b[i] + 1, T)
            φ = Distr.φ_prev[t]
            stap_mean_residual!(SM.v1, Distr.y[t], Distr.y[t-1], Distr.zero_p, P.η, P.τ, ρ, φ, SM.v3)
            rotate!(SM.v2, SM.v1, -ρ * φ)
            w1 = P.Σi[1, 1] * SM.v2[1] + P.Σi[1, 2] * SM.v2[2]
            w2 = P.Σi[2, 1] * SM.v2[1] + P.Σi[2, 2] * SM.v2[2]
            SM.v3[1] = w1
            SM.v3[2] = w2
            rotate!(SM.v2, SM.v3, ρ * φ)
            SM.hq[1] += SM.v2[1]
            SM.hq[2] += SM.v2[2]
            rotate_cov!(SM.Vt, P.Σi, ρ * φ)
            SM.Pq[1, 1] += SM.Vt[1, 1]
            SM.Pq[1, 2] += SM.Vt[1, 2]
            SM.Pq[2, 1] += SM.Vt[2, 1]
            SM.Pq[2, 2] += SM.Vt[2, 2]
        end
    end
    c = (1.0 - ρ) * P.τ
    for r in 1:2
        for s in 1:2
            SM.Pq[r, s] = c * c * SM.Pq[r, s] + Distr.inv_Λ_0_μ[r, s]
        end
        SM.hq[r] = c * SM.hq[r] + Distr.inv_Λ_0_μ_μ0[r]
    end
    return nothing
end

# OK
function sm_post_η!(SM::SMJNState, Distr::Distr_STAP_Type, lab::Vector{Int64}, g::Int64, P::ParSTAP)
    """
    FC di η dato (μ, τ, ρ, Σ) di P, in forma canonica: SM.Pq, SM.hq. Stesse formule di Gibbs_Sampler_η_STAP!.
    """
    T = length(Distr.y)
    fill!(SM.Pq, 0.0)
    fill!(SM.hq, 0.0)
    ρ = P.ρ
    ψ = ρ - 1.0
    for i in 1:SM.nR
        (g == 0 || lab[i] == g) || continue
        for t in max(SM.r_a[i] + 1, 2):min(SM.r_b[i] + 1, T)
            φ = Distr.φ_prev[t]
            stap_mean_residual!(SM.v1, Distr.y[t], Distr.y[t-1], P.μ, Distr.zero_p, P.τ, ρ, φ, SM.v3)
            rotate!(SM.v2, SM.v1, -ρ * φ)
            w1 = P.Σi[1, 1] * SM.v2[1] + P.Σi[1, 2] * SM.v2[2]
            w2 = P.Σi[2, 1] * SM.v2[1] + P.Σi[2, 2] * SM.v2[2]
            SM.v3[1] = w1
            SM.v3[2] = w2
            rotate!(SM.v2, SM.v3, ψ * φ)
            SM.hq[1] += SM.v2[1]
            SM.hq[2] += SM.v2[2]
            rotate_cov!(SM.Vt, P.Σi, ψ * φ)
            SM.Pq[1, 1] += SM.Vt[1, 1]
            SM.Pq[1, 2] += SM.Vt[1, 2]
            SM.Pq[2, 1] += SM.Vt[2, 1]
            SM.Pq[2, 2] += SM.Vt[2, 2]
        end
    end
    for r in 1:2
        for s in 1:2
            SM.Pq[r, s] = ρ * ρ * SM.Pq[r, s] + Distr.inv_Λ_0_η[r, s]
        end
        SM.hq[r] = ρ * SM.hq[r] + Distr.inv_Λ_0_η_η0[r]
    end
    return nothing
end

# OK
function sm_post_τ(SM::SMJNState, Distr::Distr_STAP_Type, lab::Vector{Int64}, g::Int64, P::ParSTAP)::Tuple{Bool, Float64, Float64}
    """
    FC di τ dato (μ, η, ρ, Σ) di P: (true, media, dev. std.) della normale troncata a (0, 1),
    oppure (false, 0, 0) se l'informazione è nulla (es. ρ = 1): si ricade sulla prior U(0, 1). Stesse formule di Gibbs_Sampler_τ_STAP!.
    """
    T = length(Distr.y)
    ρ = P.ρ
    sum_VV = 0.0
    sum_Va = 0.0
    for i in 1:SM.nR
        (g == 0 || lab[i] == g) || continue
        for t in max(SM.r_a[i] + 1, 2):min(SM.r_b[i] + 1, T)
            φ      = Distr.φ_prev[t]
            s_prev = Distr.y[t-1]
            stap_mean_residual!(SM.v1, Distr.y[t], s_prev, P.μ, P.η, 0.0, ρ, φ, SM.v3)
            rotate!(SM.v2, SM.v1, -ρ * φ)
            SM.v3[1] = P.μ[1] - s_prev[1]
            SM.v3[2] = P.μ[2] - s_prev[2]
            rotate!(SM.v3, SM.v3, -ρ * φ)
            w1 = P.Σi[1, 1] * SM.v2[1] + P.Σi[1, 2] * SM.v2[2]
            w2 = P.Σi[2, 1] * SM.v2[1] + P.Σi[2, 2] * SM.v2[2]
            sum_Va += SM.v3[1] * w1 + SM.v3[2] * w2
            z1 = P.Σi[1, 1] * SM.v3[1] + P.Σi[1, 2] * SM.v3[2]
            z2 = P.Σi[2, 1] * SM.v3[1] + P.Σi[2, 2] * SM.v3[2]
            sum_VV += SM.v3[1] * z1 + SM.v3[2] * z2
        end
    end
    c = 1.0 - ρ
    if c * c * sum_VV > 1e-14
        V = 1.0 / (c * c * sum_VV)
        return (true, V * c * sum_Va, sqrt(V))
    end
    return (false, 0.0, 0.0)
end

# ---------------------------------------------------------------
# ρ: Metropolis del lancio e proposta finale
# ---------------------------------------------------------------

# OK
function sm_mh_ρ!(SM::SMJNState, Distr::Distr_STAP_Type, lab::Vector{Int64}, g::Int64, P::ParSTAP, n_passi::Int64)
    """
    n_passi di Metropolis su P.ρ (emissioni delle sequenze con etichetta g), senza adattamento.
    Finestra scelta a caso: ε_fin con prob. 0.4, poi 0.1, 0.3, 0.5 con prob. 0.2 ciascuna (salti grandi per lasciare il donatore).
    """
    prior  = Distr.prior_ρ
    ll_cur = sm_ll_em_sel(SM, Distr, lab, g, P)
    for _ in 1:n_passi
        U = rand()
        ε = (U < 0.4) ? SM.ε_fin : ( (U < 0.6) ? 0.1 : ( (U < 0.8) ? 0.3 : 0.5 ) )
        ρ_cur = P.ρ
        a, b  = ρ_proposal_bounds(ρ_cur, ε, prior.c0)
        ρ_new = round_ρ_proposal(a + (b - a) * rand())
        P.ρ   = ρ_new
        ll_new = sm_ll_em_sel(SM, Distr, lab, g, P)
        log_A  = (ll_new - ll_cur) +
                 (logpdf_ρ_prior(ρ_new, prior) - logpdf_ρ_prior(ρ_cur, prior)) +
                 (logpdf_q_ρ(ρ_cur, ρ_new, ε, prior.c0) - logpdf_q_ρ(ρ_new, ρ_cur, ε, prior.c0))
        if log(rand()) < log_A
            ll_cur = ll_new
        else
            P.ρ = ρ_cur
        end
    end
    return nothing
end

# OK
function sm_draw_ρ_fin(ρ_L::Float64, ε::Float64, π0::Float64, prior::ρ_Prior)::Float64
    """
    ρ' ~ (1 - π0) · finestra(ρ_L, ε) + π0 · prior.
    """
    rand() < π0 && return rand_ρ_prior(prior)
    a, b = ρ_proposal_bounds(ρ_L, ε, prior.c0)
    return round_ρ_proposal(a + (b - a) * rand())
end

# OK
function sm_lq_ρ_fin(ρ_to::Float64, ρ_L::Float64, ε::Float64, π0::Float64, prior::ρ_Prior)::Float64
    """
    log q(ρ_to | ρ_L) della proposta finale, rispetto alla misura mista della prior (conteggio su {0,1} + Lebesgue).
    """
    lw = log1p(-π0) + logpdf_q_ρ(ρ_to, ρ_L, ε, prior.c0)
    lp = log(π0) + logpdf_ρ_prior(ρ_to, prior)
    lw == -Inf && return lp
    lp == -Inf && return lw
    return log_sum_exp2(lw, lp)
end

# ---------------------------------------------------------------
# β: ESS del lancio e perturbazione finale
# ---------------------------------------------------------------

# OK
function sm_ess_β!(SM::SMJNState, x::Vector{Vector{Float64}}, lab::Vector{Int64}, g::Int64, P::ParSTAP)
    """
    Un passo di Elliptical Slice Sampling su P.β con la sola verosimiglianza dell'hazard (le ω non dipendono da β) e prior N(0, diag(SM.dβ)).
    """
    l = length(P.β)
    for j in 1:l
        SM.ι[j] = sqrt(SM.dβ[j]) * randn()
    end
    log_y = sm_ll_hz_sel(SM, x, lab, g, P.β) + log(rand())
    θ     = 2π * rand()
    θ_min = θ - 2π
    θ_max = θ
    while true
        c = cos(θ)
        s = sin(θ)
        for j in 1:l
            SM.β_prop[j] = P.β[j] * c + SM.ι[j] * s
        end
        if sm_ll_hz_sel(SM, x, lab, g, SM.β_prop) >= log_y
            copyto!(P.β, SM.β_prop)
            break
        end
        if θ < 0.0
            θ_min = θ
        else
            θ_max = θ
        end
        θ = θ_min + (θ_max - θ_min) * rand()
    end
    return nothing
end

# OK
function sm_hess_β!(SM::SMJNState, x::Vector{Vector{Float64}}, lab::Vector{Int64}, g::Int64, β::Vector{Float64})
    """
    SM.Hβ = - ∂² [log-verosimiglianza dell'hazard + log-prior] / ∂β² in β (precisione locale, definita positiva):
        permanenza: f'' = -λ;   uscita: f'' = γ (1 - λ - γ),   λ = e^{xᵀβ}, γ = λ / (e^λ - 1).
    """
    T = length(x)
    l = length(β)
    fill!(SM.Hβ, 0.0)
    for i in 1:SM.nR
        (g == 0 || lab[i] == g) || continue
        b = SM.r_b[i]
        for t in (SM.r_a[i] + 1):min(b + 1, T)
            xt = x[t]
            λ  = exp(min(lin_pred_q(β, xt), 700.0))
            if t == b + 1
                γ  = (λ < 1e-12) ? (1.0 - 0.5 * λ) : λ / expm1(λ)
                f2 = γ * (1.0 - λ - γ)
            else
                f2 = -λ
            end
            for c in 1:l
                for r in 1:l
                    SM.Hβ[r, c] -= f2 * xt[r] * xt[c]
                end
            end
        end
    end
    for j in 1:l
        SM.Hβ[j, j] += 1.0 / SM.dβ[j]
    end
    return nothing
end

# OK
function sm_chol_l!(H::Matrix{Float64})::Bool
    """
    Cholesky in place H = L Lᵀ: il triangolo inferiore di H diventa L. Ritorna false se H non è definita positiva.
    """
    n = size(H, 1)
    for j in 1:n
        s = H[j, j]
        for k in 1:j-1
            s -= H[j, k] * H[j, k]
        end
        s > 0.0 || return false
        H[j, j] = sqrt(s)
        for i in j+1:n
            s2 = H[i, j]
            for k in 1:j-1
                s2 -= H[i, k] * H[j, k]
            end
            H[i, j] = s2 / H[j, j]
        end
    end
    return true
end

# OK
function sm_pert_β!(SM::SMJNState, β_L::Vector{Float64}, β_F::Vector{Float64}, modo_eval::Bool)::Float64
    """
    Perturbazione finale β_F ~ N(β_L, κ_β² H^{-1}), con H = SM.Hβ (da sm_hess_β!, fattorizzata qui).
    modo_eval = true: β_F è dato e se ne valuta solo la densità. Ritorna log q(β_F | β_L) (-Inf se H non è definita positiva).
    """
    l = length(β_L)
    κ = SM.κ_β
    if !sm_chol_l!(SM.Hβ)
        modo_eval || copyto!(β_F, β_L)
        return -Inf
    end
    if !modo_eval
        # Lᵀ v = z, β_F = β_L + κ v
        for i in 1:l
            SM.ι[i] = randn()
        end
        for i in l:-1:1
            s = SM.ι[i]
            for k in i+1:l
                s -= SM.Hβ[k, i] * SM.β_prop[k]
            end
            SM.β_prop[i] = s / SM.Hβ[i, i]
        end
        for i in 1:l
            β_F[i] = β_L[i] + κ * SM.β_prop[i]
        end
    end
    # log N(β_F; β_L, κ² (L Lᵀ)^{-1}) = -l/2 log 2π - l log κ + Σ log L_ii - ‖Lᵀ d‖² / (2κ²)
    lq = -0.5 * l * log(2π) - l * log(κ)
    q  = 0.0
    for i in 1:l
        lq += log(SM.Hβ[i, i])
        s = 0.0
        for k in i:l
            s += SM.Hβ[k, i] * (β_F[k] - β_L[k])
        end
        q += s * s
    end
    return lq - 0.5 * q / (κ * κ)
end

# ---------------------------------------------------------------
# Scale horseshoe locali dello stato nuovo
# ---------------------------------------------------------------

# OK
@inline function sm_lp_hc2(s::Float64)::Float64
    """
    log-densità di s = ζ² con ζ ~ C⁺(0, 1): p(s) = 1 / (π (1 + s) √s).
    È la marginale della gerarchia usata da Gibbs_Sampler_Horseshoe!: ζ² | ξ ~ IG(1/2, 1/ξ), ξ ~ IG(1/2, 1).
    """
    return -log(π) - log1p(s) - 0.5 * log(s)
end

# OK
@inline function sm_lq_lognorm(x::Float64, x0::Float64, s::Float64)::Float64
    """
    log-densità di x quando log x ~ N(log x0, s²).
    """
    return logpdf_norm_1d(log(x), log(x0), s * s) - log(x)
end

# OK
function sm_proponi_scale!(SM::SMJNState, HS::HorseshoePrior, Cluster::GenCluster, h::Int64, l::Int64)::Tuple{Float64, Float64}
    """
    Split: scale horseshoe locali di l proposte come copia di quelle di h con rumore log-normale,
        log ζ²_l = log ζ²_h + s_hs ε,   log λ²_l = log λ²_h + s_hs ε,
    con le ausiliarie dalla loro condizionata, ξ_l ~ IG(1, 1 + 1/ζ²_l), v_l ~ IG(1, 1 + 1/λ²_l), e var_α[l], var_β[l] aggiornate.
    I valori di l vengono salvati in SM.hs_bak e HS è aggiornato in place (sm_ripristina_scale! se la mossa è rifiutata).
    Poiché ξ e v sono estratte dalla loro condizionata, p(ζ² | ξ) p(ξ) / q(ξ | ζ²) = p_C⁺(ζ²): ritorna
        (T5, P) = ( Σ log p_C⁺(scale nuove),  -Σ log q(scale nuove | h) ).
    I valori inattivi scartati si cancellano con la loro rigenerazione dalla prior nel merge.
    """
    ma = size(HS.ζ_quadro, 2)
    lb = size(HS.λ_quadro, 2)
    b  = SM.hs_bak
    s  = SM.s_hs
    t_pr = 0.0
    t_q  = 0.0
    for jj in 1:ma
        b[jj]          = HS.ζ_quadro[l, jj]
        b[ma + jj]     = HS.ξ[l, jj]
        b[2 * ma + jj] = HS.var_α[l, jj]
        z2 = HS.ζ_quadro[h, jj] * exp(s * randn())
        HS.ζ_quadro[l, jj] = z2
        HS.ξ[l, jj]        = rand(InverseGamma(1.0, 1.0 + 1.0 / z2))
        HS.var_α[l, jj]    = z2 * HS.τ_quadro[Cluster.e["alpha"][jj]]
        t_pr += sm_lp_hc2(z2)
        t_q  -= sm_lq_lognorm(z2, HS.ζ_quadro[h, jj], s)
    end
    o = 3 * ma
    for jj in 1:lb
        b[o + jj]          = HS.λ_quadro[l, jj]
        b[o + lb + jj]     = HS.v[l, jj]
        b[o + 2 * lb + jj] = HS.var_β[l, jj]
        λ2 = HS.λ_quadro[h, jj] * exp(s * randn())
        HS.λ_quadro[l, jj] = λ2
        HS.v[l, jj]        = rand(InverseGamma(1.0, 1.0 + 1.0 / λ2))
        HS.var_β[l, jj]    = λ2 * HS.τ_quadro[Cluster.e["beta"][jj]]
        t_pr += sm_lp_hc2(λ2)
        t_q  -= sm_lq_lognorm(λ2, HS.λ_quadro[h, jj], s)
    end
    return (t_pr, t_q)
end

# OK
function sm_ripristina_scale!(SM::SMJNState, HS::HorseshoePrior, l::Int64)
    """
    Split rifiutato: rimette le scale horseshoe di l salvate da sm_proponi_scale!.
    """
    ma = size(HS.ζ_quadro, 2)
    lb = size(HS.λ_quadro, 2)
    b  = SM.hs_bak
    for jj in 1:ma
        HS.ζ_quadro[l, jj] = b[jj]
        HS.ξ[l, jj]        = b[ma + jj]
        HS.var_α[l, jj]    = b[2 * ma + jj]
    end
    o = 3 * ma
    for jj in 1:lb
        HS.λ_quadro[l, jj] = b[o + jj]
        HS.v[l, jj]        = b[o + lb + jj]
        HS.var_β[l, jj]    = b[o + 2 * lb + jj]
    end
    return nothing
end

# OK
function sm_valuta_scale(SM::SMJNState, HS::HorseshoePrior, h::Int64, l::Int64)::Tuple{Float64, Float64}
    """
    Merge: termini delle scale horseshoe di l, inversi di quelli di sm_proponi_scale! valutati nelle scale correnti:
        (T5, P) = ( -Σ log p_C⁺(scale correnti di l),  Σ log q(scale correnti di l | scale correnti di h) ).
    """
    ma = size(HS.ζ_quadro, 2)
    lb = size(HS.λ_quadro, 2)
    s  = SM.s_hs
    t_pr = 0.0
    t_q  = 0.0
    for jj in 1:ma
        z2 = HS.ζ_quadro[l, jj]
        t_pr -= sm_lp_hc2(z2)
        t_q  += sm_lq_lognorm(z2, HS.ζ_quadro[h, jj], s)
    end
    for jj in 1:lb
        λ2 = HS.λ_quadro[l, jj]
        t_pr -= sm_lp_hc2(λ2)
        t_q  += sm_lq_lognorm(λ2, HS.λ_quadro[h, jj], s)
    end
    return (t_pr, t_q)
end

# OK
function sm_rigenera_scale!(HS::HorseshoePrior, Cluster::GenCluster, l::Int64)
    """
    Merge accettato: scale horseshoe di l (appena disattivato) dalla prior, ξ ~ IG(1/2, 1), ζ² | ξ ~ IG(1/2, 1/ξ)
    (lo stesso per v, λ²), con var_α[l] e var_β[l] aggiornate.
    """
    for jj in 1:size(HS.ζ_quadro, 2)
        HS.ξ[l, jj]        = rand(InverseGamma(0.5, 1.0))
        HS.ζ_quadro[l, jj] = rand(InverseGamma(0.5, 1.0 / HS.ξ[l, jj]))
        HS.var_α[l, jj]    = HS.ζ_quadro[l, jj] * HS.τ_quadro[Cluster.e["alpha"][jj]]
    end
    for jj in 1:size(HS.λ_quadro, 2)
        HS.v[l, jj]        = rand(InverseGamma(0.5, 1.0))
        HS.λ_quadro[l, jj] = rand(InverseGamma(0.5, 1.0 / HS.v[l, jj]))
        HS.var_β[l, jj]    = HS.λ_quadro[l, jj] * HS.τ_quadro[Cluster.e["beta"][jj]]
    end
    return nothing
end