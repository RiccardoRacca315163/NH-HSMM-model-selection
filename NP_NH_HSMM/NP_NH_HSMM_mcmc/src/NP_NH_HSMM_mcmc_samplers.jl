# OK
function Gibbs_Sampler_u!(Cluster::GenCluster, Distr::Distr_STAP_Type)

    u           = Cluster.u
    x           = Cluster.x
    z           = Cluster.z
    β           = Cluster.β
    α           = Cluster.α

    logprob     = Cluster.logprob
    prob_u_0    = Cluster.prob_u_0
    w           = Cluster.w_buf
    g           = Cluster.g_buf
    logweights  = Cluster.logweights_buf
    blk_val     = Cluster.blk_val
    blk_ok      = Cluster.blk_ok

    idx_K       = Cluster.idx_K
    M           = Cluster.M

    # Variabili di dimensione:
    T::Int64 = length(Distr.y)

    # Un solo stato attivo: u_0 = u_1 = … = u_T sono determinati, non c'è nulla da campionare
    if Cluster.K == 1
        return nothing
    end

    # OK
    # u[0] - START #
        τ_0_plus = sojourn_block_end(u, 0, T)

        for (k, k_is_active) in enumerate(idx_K)

            if !k_is_active
                prob_u_0[k] = -Inf
                continue
            end

            # t' = 1: transizione u_0 = k -> u_1, valutata con d_1 (invariato)
            lp = log_prob_u_prior(k, β[k], α[k], x[1], z[1], u[1], idx_K=idx_K)

            # t' = 2, …, τ_0^+: dwell-time ricalcolati e fattori di transizione espliciti
            d = 0.0
            for tp in 2:τ_0_plus

                # Spiegazione: dopo la prima transizione ora bisogna sommare tutte le probabilità seguenti nel blocco di clusterizzazioni influenzate dal possibile cambio di u_t
                # Perché? Se la u[t] proposta è = k e vale che k != u[t+1] quando anche prima si aveva un u[t] = k' != u[t+1] allora basterebbe solo questa, ma siccome ci possono essere diversi scenari tra cui: 1. il nuovo k == u[t+1] o il vecchio k' == u[t+1], allora dobbiamo tenere in considerazione tutto il τ_t^+
                # Dinamica: se u[t+1] = al k proposto, allora il suo dwell-time è dato dal precedente + 1.0, altrimenti nullo etc... .
                # d = (tp == 2) ? ((u[1] == k) ? x[1][2] + 1.0 : 0.5) : ((u[tp-1] == u[tp-2]) ? d + 1.0 : 0.5)
                d = (tp == 2) ? next_dwell(x[1][2], u[1] == k) : next_dwell(d, u[tp-1] == u[tp-2])
                x[tp][2] = d
                u_a = u[tp-1]
                lp += log_prob_u_prior(u_a, β[u_a], α[u_a], x[tp], z[tp], u[tp], idx_K=idx_K)

            end
            
            # Ora vengono assegnate le log-probabilità a prob_u_0, ma dopo verrà fatto il log-sum-exp e saranno probabilità come suggerisce il nome.
            prob_u_0[k] = lp
        
        end

        # Normalizzazione in log-scala (log-sum-exp) sugli stati attivi
        # Siamo ancora in log-scala
        maxlp0 = -Inf
        for (k, k_is_active) in enumerate(idx_K)
            if k_is_active && prob_u_0[k] > maxlp0
                maxlp0 = prob_u_0[k]
            end
        end
        isfinite(maxlp0) || error("Gibbs_Sampler_u!: tutte le log-probabilità di u_0 sono -Inf/NaN")

        s = 0.0
        for (k, k_is_active) in enumerate(idx_K)
            if k_is_active
                # Ora siamo tornati tra [0.0, 1.0]
                prob_u_0[k] = exp(prob_u_0[k] - maxlp0)
                s += prob_u_0[k]
            else
                prob_u_0[k] = 0.0
            end
        end
        inv_s = 1.0 / s

        for (k, k_is_active) in enumerate(idx_K)
            if k_is_active
                prob_u_0[k] *= inv_s
            end
        end

        # Sampling
        r = rand()
        acc = 0.0
        u0 = 1
        for (k, k_is_active) in enumerate(idx_K)
            if k_is_active
                acc += prob_u_0[k]
                if r <= acc
                    u0 = k
                    break
                end
            end
        end
        Cluster.u_0 = u0

        # Ripristino dei dwell-time del blocco coerentemente con u_0 appena estratto
        for tp in 2:τ_0_plus
            # x[tp][2] = (tp == 2) ? ((u[1] == u0) ? x[1][2] + 1.0 : 0.5) : ((u[tp-1] == u[tp-2]) ? x[tp-1][2] + 1.0 : 0.5)
            x[tp][2] = (tp == 2) ? next_dwell(x[1][2], u[1] == u0) : next_dwell(x[tp-1][2], u[tp-1] == u[tp-2])
        end
    # u[0] - END #

    # Gumbel()
    gumbel_dist = Gumbel()

    # ---- u[t] per t = 1:T ----
    for t in 1:T

        u_pre = (t == 1) ? Cluster.u_0 : u[t-1]

        # Estremo destro del blocco influenzato da u_t: τ_t^+ troncato a T (0 se t = T).
        τ_t_plus = sojourn_block_end(u, t, T)

        log_q_curr   = log_q_fun(β[u_pre], x[t])
        log_1mq_curr = log_1mq_fun(β[u_pre], x[t])

        # Massimo e denominatore del softmax della riga u_pre al tempo t: non dipendono dallo stato proposto h
        ω_max_t, ω_den_t = ω_lse(α[u_pre], z[t], u_pre, idx_K)

        u_next = (t < T) ? u[t+1] : 0

        # Determinazione del caso in cui si ricade:
        # 1. Lo stato proposto h non è né uguale al precedente (b1 = 0) né al successivo (b2 = 0)
        # 2. Lo stato proposto h è uguale al precedente (b1 = 1) ma non al successivo (b2 = 0)
        # 3. Lo stato proposto h non è uguale al precedente (b1 = 0) ma è uguale al successivo (b2 = 1)
        # 4. Lo stato proposto h è sia uguale al precedente (b1 = 1) che al successivo (b2 = 1)
        blk_ok[1] = false
        blk_ok[2] = false
        blk_ok[3] = false
        blk_ok[4] = false

        for (h, h_is_active) in enumerate(idx_K)

            if !h_is_active
                logprob[t][h] = -Inf
                continue
            end

            # Lo stato proposto, h, è uguale al precedente? → flag b1
            b1 = (h == u_pre)

            # --- Transizione entrante u_{t-1} -> u_t = h al tempo t
            lp = b1 ? log_1mq_curr : log_q_curr + log_ω_da_lse(α[u_pre], z[t], h, ω_max_t, ω_den_t)

            # --- Emissione di s_{t+1}, governata da u_t = h
            if t < T
                lp += logpdf_stap!(Distr, t+1, h)
            end

            # --- Prodotto esplicito delle transizioni sul blocco [t+1, τ_t^+]
            if t < T

                # Calcolo del dwell-time al tempo t+1 tenendo in considerazione b1
                # d_next = b1 ? x[t][2] + 1.0 : 0.5
                d_next = next_dwell(x[t][2], b1)
                x[t+1][2] = d_next
                lp += log_prob_u_prior(h, β[h], α[h], x[t+1], z[t+1], u[t+1], idx_K=idx_K)

                # t' = t+2, …, τ_t^+: stati fissi, dipendenza da h solo via dwell-time
                if t + 2 <= τ_t_plus

                    # Lo stato proposto, h, è uguale al successivo? → flag b2
                    b2   = (h == u_next)

                    # Determinazione del caso in cui si ricade:
                    # 1. Lo stato proposto h non è né uguale al precedente (b1 = 0) né al successivo (b2 = 0)
                    # 2. Lo stato proposto h è uguale al precedente (b1 = 1) ma non al successivo (b2 = 0)
                    # 3. Lo stato proposto h non è uguale al precedente (b1 = 0) ma è uguale al successivo (b2 = 1)
                    # 4. Lo stato proposto h è sia uguale al precedente (b1 = 1) che al successivo (b2 = 1)
                    case = 1 + (b1 ? 1 : 0) + (b2 ? 2 : 0)

                    if !blk_ok[case]
                        acc_blk = 0.0
                        # d = b2 ? d_next + 1.0 : 0.5
                        d = next_dwell(d_next, b2)
                        for tp in (t+2):τ_t_plus
                            if tp > t + 2
                                # d = (u[tp-1] == u[tp-2]) ? d + 1.0 : 0.5
                                d = next_dwell(d, u[tp-1] == u[tp-2])
                            end
                            x[tp][2] = d
                            u_a = u[tp-1]
                            acc_blk += log_prob_u_prior(u_a, β[u_a], α[u_a], x[tp], z[tp], u[tp], idx_K=idx_K)
                        end
                        blk_val[case] = acc_blk
                        blk_ok[case]  = true
                    end

                    lp += blk_val[case]

                end
            end

            logprob[t][h] = lp
        end

        # log-sum-exp
        lp_t  = logprob[t]
        maxlp = -Inf

        for j in 1:M
            if lp_t[j] > maxlp
                maxlp = lp_t[j]
            end
        end
        isfinite(maxlp) || error("Gibbs_Sampler_u!: tutte le log-probabilità di u[$t] sono -Inf/NaN")

        Z = 0.0
        for j in 1:M
            w[j] = exp(lp_t[j] - maxlp)
            Z   += w[j]
        end

        for h in 1:M
            logweights[h] = lp_t[h] - (maxlp + log(Z))
        end

        # Gumbel-Max trick
        rand!(gumbel_dist, g)
        best_idx = 1
        for (kk, kk_is_active) in enumerate(idx_K)
            if kk_is_active
                best_idx = kk
                break
            end
        end

        best_val = -Inf
        for h in 1:M
            val = logweights[h] + g[h]
            if val > best_val
                best_val = val
                best_idx = h
            end
        end
        u[t] = best_idx

        # Ripristino dei dwell-time sull'intero blocco [t+1, τ_t^+], coerentemente con lo stato appena estratto: garantisce che lo step t+1 dello sweep legga il d_{t+1} corretto.
        if t < T
            # x[t+1][2] = (u[t] == u_pre) ? x[t][2] + 1.0 : 0.5
            x[t+1][2] = next_dwell(x[t][2], u[t] == u_pre)
            for tp in (t+2):τ_t_plus
                # x[tp][2] = (u[tp-1] == u[tp-2]) ? x[tp-1][2] + 1.0 : 0.5
                x[tp][2] = next_dwell(x[tp-1][2], u[tp-1] == u[tp-2])
            end
        end

    end

    # Aggiornamento delle quantità derivanti da u:
    update_x_Nk_and_sequences!(Cluster)

    return nothing
end

# OK
function Metropolis_u!(Cluster::GenCluster, Distr_μΣ::Distr_μΣ_Type, u_acc::Vector{Int64}, u_att::Vector{Int64}) where {GenCluster <: ClusterObj, Distr_μΣ_Type <: Distr_Obj}

    # Entità strutturali:
    u           = Cluster.u
    idx_K       = Cluster.idx_K
    M           = Cluster.M
    α           = Cluster.α
    z           = Cluster.z

    # 0. 
    # Se vi sono meno di 3 stati attivi, non si applica questo passo
    if Cluster.K < 3
        return nothing
    end

    # Se uno stato ha tutte le osservazioni, non si applica questo passo
    for c in 1:M
        if Cluster.N_k[c] == length(u)
            return nothing
        end
    end

    # ---- 1. Scelta uniforme del segmento da modificare ----
    # Tutti fuorché il primo.
    j_seq   = rand(2:Cluster.n_seq_tot)
    t_start = Cluster.seq_start[j_seq]
    t_end   = Cluster.seq_end[j_seq]
    k_curr  = Cluster.seq_state[j_seq]

    # Stato del segmento precedente
    k_pre  = Cluster.seq_state[j_seq - 1]

    # Stato del segmento successivo (nothing se è l'ultimo segmento)
    k_post = (j_seq < Cluster.n_seq_tot) ? Cluster.seq_state[j_seq + 1] : nothing

    # ---- 2. Campionamento di h con la prior al primo istante del segmento ----
    h_chosen = sample_next_state_forced(k_pre, k_post, α[k_pre], z[t_start], M, idx_K)
    
    # Qua dobbiamo tenerlo il nothing, perché può capitare che non vi siano stati possibili da selezionare.
    if h_chosen === nothing
        return nothing
    end

    # h = k_curr: proposta identica allo stato corrente, accettata con probabilità 1 → nessun cambiamento
    if h_chosen == k_curr
        return nothing
    end

    # Contatore: solo proposte che modificano davvero u
    u_att[1] += 1

    # ---- 3. Costruisce u_prop: copia u e sostituisce il segmento j_seq con h_chosen ----
    u_prop = Cluster.u_prop
    copyto!(u_prop, u)
    for i in t_start:t_end
        u_prop[i] = h_chosen
    end

    # ---- 4. Calcolo del ratio MH ----

    # Verosimiglianza del periodo di tempo:
    ll_prop = log_lik_interval(t_start, t_end, u_prop, k_pre, Cluster.x, idx_K, Distr_μΣ, Cluster)
    ll_curr = log_lik_interval(t_start, t_end, u,      k_pre, Cluster.x, idx_K, Distr_μΣ, Cluster)

    # Densità delle proposte:
    # idx_K: denominatore solo sulle destinazioni attive (identico in aritmetica esatta, ma senza underflow dovuti ai blocchi inattivi)
    log_q_prop_given_curr = log(ω_fun(α[k_pre], z[t_start], k_pre, h_chosen, idx_K=idx_K, exclude=k_post))
    log_q_curr_given_prop = log(ω_fun(α[k_pre], z[t_start], k_pre, k_curr, idx_K=idx_K, exclude=k_post))

    # Il rapporto MH:
    log_α = (ll_prop - ll_curr) + (log_q_curr_given_prop - log_q_prop_given_curr)

    # ---- 5. Accept / reject ----
    if log(rand()) < log_α
        u_acc[1] += 1   # contatore dei successi
        copyto!(u, u_prop)

        # Aggiornamento delle quantità derivanti da u:
        update_x_Nk_and_sequences!(Cluster)
    end
    return nothing
end

# OK
function Metropolis_d1!(Cluster::GenCluster) where {GenCluster <: ClusterObj}
    
    u           = Cluster.u
    u_0         = Cluster.u_0
    x           = Cluster.x
    z           = Cluster.z
    β           = Cluster.β
    α           = Cluster.α
    x_prop      = Cluster.x_prop
    idx_K       = Cluster.idx_K

    # Variabili di dimensione
    T = length(u)

    p_d1 = 0.5 

    # ---- Blocco influenzato da d_1 ----
    τ_0_plus = sojourn_block_end(u, 0, T)

    # d_1 ∈ {0,1,2,…}:
    x_curr_d1 = x[1][2] - 0.5
    
    # riflessione in 0:                
    step = (x_curr_d1 > 0.0) ? (rand() > 0.5 ? 1 : -1) : 1        
    x_prop_d1 = x_curr_d1 + step

    # Proposta di x_prop:
    x_prop[1][2] = x_prop_d1 + 0.5

    # Cascata dei dwell-time proposti, ristretta al solo blocco [2, τ_0^+]:
    # fuori dal blocco x_prop coincide già con x, per invarianza mantenuta da tutti i sampler.
    for tp in 2:τ_0_plus
        u_a = (tp == 2) ? u_0 : u[tp-2]
        # x_prop[tp][2] = (u[tp-1] == u_a) ? x_prop[tp-1][2] + 1.0 : 0.5
        x_prop[tp][2] = next_dwell(x_prop[tp-1][2], u[tp-1] == u_a)
    end

    # ---- Rapporto di Metropolis ----

    # (i) rapporto della prior Geometrica: (1-p)^{d_1* - d_1}
    log_acc = (x_prop_d1 - x_curr_d1) * log(1.0 - p_d1)

    # (ii) rapporto delle proposte q(d_1 | d_1*) / q(d_1* | d_1): la RW ±1 su {0,1,2,…} è simmetrica
    #      all'interno, ma NON al bordo (da d_1 = 0 l'unica mossa ammissibile ha probabilità 1)
    log_acc += log(x_prop_d1 > 0.0 ? 0.5 : 1.0) - log(x_curr_d1 > 0.0 ? 0.5 : 1.0)

    # (iii) prodotto esplicito dei fattori di transizione su t' = 1, …, τ_0^+
    for tp in 1:τ_0_plus
        u_a = (tp == 1) ? u_0 : u[tp-1]
        log_acc += log_prob_u_prior(u_a, β[u_a], α[u_a], x_prop[tp], z[tp], u[tp], idx_K=idx_K)
        log_acc -= log_prob_u_prior(u_a, β[u_a], α[u_a], x[tp],      z[tp], u[tp], idx_K=idx_K)
    end

    if log(rand()) < log_acc

        # Proposta accettata: si allinea x al blocco proposto
        for tp in 1:τ_0_plus
            x[tp][2] = x_prop[tp][2]
        end

    else

        # Proposta rifiutata: si re-imposta x_prop a x sul blocco
        for tp in 1:τ_0_plus
            x_prop[tp][2] = x[tp][2]
        end

    end

    return nothing
end

# OK
function AlgESS_α!(Cluster::GenCluster, Alg::AlgESS, HS::HorseshoePrior) where {GenCluster <: ClusterObj, AlgESS <: AlgorithmObj}

    u           = Cluster.u         # u: Vettore di dimensione T, assegnatario dei gruppi
    x           = Cluster.x         # x: T-vettori di covariate di lunghezza l
    z           = Cluster.z         # z: T-vettori di covariate di lunghezza m
    β           = Cluster.β         # β: M-vettori colonna di lunghezza l 
    α           = Cluster.α         # α: M-vettori di dimensione m*M
    N_k         = Cluster.N_k       # N_k: vettore di lunghezza M che conta il numero di osservazioni in ogni compoenente
    idx_K       = Cluster.idx_K     # idx_K: vettore M-dimensionale di valori booleani corrispondente alle componenti attivi (e.g. [true, false, true, false, false, ..., false] se solo le componenti 1 e 3 sono attive)

    u_0         = Cluster.u_0       # u_0: stato pre-osservazione (governa la transizione al tempo t=1)

    α_prop      = Alg.η_prop        # v.a. proposta
    ι           = Alg.ι             # v.a. che definisce l'ellisse.
    log_y       = Alg.log_y         # Soglia
    log_Lf      = Alg.log_Lf        # Log-Lf
    prob_term   = Alg.prob_term     # Vettore delle probabilità per il calcolo della log-likelihood.
    prior_α     = Alg.prior_η       # Distribuzione a priori di α.
    θ           = Alg.θ             # Angolo campionato.
    θ_min       = Alg.θ_min         # Angolo minimo dell'intervallo.
    θ_max       = Alg.θ_max         # Angolo massimo dell'intervallo.

    # Variabili di dimensione
    M :: Int64 = length(β)
    m :: Int64 = length(z[1])
    
    for k in 1:M

        # Offset per fissare le entrate NaN:
        offset_k = m * (k - 1)

        # ESS anche se k è occupato solo da u_0: (β_k, α_k) governano la transizione u_0 -> u_1
        if N_k[k] > 0 || u_0 == k

            # sample ι
            rand!(prior_α, ι)

            # Reminder: se Z ~ N(0,1) allora σ·Z ~ N(0, σ²)
            if m > 1
                for h in 1:M
                    if h == k
                        continue    # blocco inutilizzato, verrà messo a NaN
                    end
                    offset_h = m * (h - 1)
                    for jj in 1:m-1
                        j_α = jj + 1
                        ι[offset_h + j_α] *= sqrt(HS.var_α[k, jj])
                    end
                end
            end

            # --- Compute log threshold
            log_Lf = log_like_fun_αβ(α[k], β[k], x, z, u, u_0, k, idx_K, prob_term)
            log_y  = log_Lf + log(rand())

            # --- angle init
            θ     = rand() * 2π
            θ_min = θ - 2π
            θ_max = θ

            # --- Set to NaN the ellipse 
            for i in 1:m
                ι[offset_k + i] = NaN
            end

            n_try = 0
            while true

                n_try += 1
                if n_try > 200_000
                    println("AlgESS_α: k=$k  n_try=$n_try  θ=$θ  Δθ=$(θ_max-θ_min)  log_Lf=$log_Lf  log_y=$log_y  HS.var_α[k,:]=$(HS.var_α[k,:])")
                end

                # Avoid temporary allocations
                c = cos(θ)
                s = sin(θ)

                @simd for i in eachindex(α_prop)
                    α_prop[i] = α[k][i] * c + ι[i] * s
                end

                log_Lf = log_like_fun_αβ(α_prop, β[k], x, z, u, u_0, k, idx_K, prob_term)

                if log_Lf >= log_y
                    α[k] .= α_prop
                    for i in 1:m
                        α[k][offset_k + i] = NaN
                    end
                    break
                else
                    if θ < 0
                        θ_min = θ
                    else
                        θ_max = θ
                    end
                    θ = rand() * (θ_max - θ_min) + θ_min
                end
            end

        else    # aggiornamento prior per i parametri delle componenti non popolate
            
            rand!(prior_α, α[k])

            if m > 1
                for h in 1:M
                    if h == k
                        continue
                    end
                    offset_h = m * (h - 1)
                    for jj in 1:m-1
                        j_α = jj + 1
                        α[k][offset_h + j_α] *= sqrt(HS.var_α[k, jj])
                    end
                end
            end

            for i in 1:m
                α[k][offset_k + i] = NaN
            end

        end
    end

    return nothing
end

# OK
function AlgESS_β!(Cluster::GenCluster, Alg::AlgESS, HS::HorseshoePrior) where {GenCluster <: ClusterObj, AlgESS <: AlgorithmObj}

    u               = Cluster.u         # u: Vettore di dimensione T, assegnatario dei gruppi
    x               = Cluster.x         # x: T-vettori di covariate di lunghezza l
    z               = Cluster.z         # z: T-vettori di covariate di lunghezza m
    β               = Cluster.β         # β: M-vettori colonna di lunghezza l 
    α               = Cluster.α         # α: M-vettori di dimensione m*M
    N_k             = Cluster.N_k       # N_k: vettore di lunghezza M che conta il numero di osservazioni in ogni compoenente
    idx_K           = Cluster.idx_K     # idx_K: vettore M-dimensionale di valori booleani corrispondente alle componenti attivi (e.g. [true, false, true, false, false, ..., false] se solo le componenti 1 e 3 sono attive)

    u_0             = Cluster.u_0       # u_0: stato pre-osservazione (governa la transizione al tempo t=1)

    β_prop          = Alg.η_prop        # v.a. proposta
    ι               = Alg.ι             # v.a. che definisce l'ellisse.
    log_y           = Alg.log_y         # Soglia
    log_Lf          = Alg.log_Lf        # Log-Lf
    prob_term       = Alg.prob_term     # Vettore delle probabilità per il calcolo della log-likelihood.
    prior_β         = Alg.prior_η       # Distribuzione a priori di β.
    θ               = Alg.θ             # Angolo campionato.
    θ_min           = Alg.θ_min         # Angolo minimo dell'intervallo.
    θ_max           = Alg.θ_max         # Angolo massimo dell'intervallo.

    M::Int64 = length(β)
    l::Int64 = length(β[1])

    for k in 1:M
        
        # ESS anche se k è occupato solo da u_0: (β_k, α_k) governano la transizione u_0 -> u_1
        if N_k[k] > 0 || u_0 == k
            
            # sample ι
            rand!(prior_β, ι)

            # Reminder: se Z ~ N(0,1) allora σ·Z ~ N(0, σ²)
            if l>1
                for jj in 1:l-1
                    j_β = jj+1
                    ι[j_β] *= sqrt(HS.var_β[k, jj])
                end
            end

            # --- Compute log threshold
            log_Lf = log_like_fun_αβ(α[k], β[k], x, z, u, u_0, k, idx_K, prob_term)
            log_y  = log_Lf + log(rand())

            # --- angle init
            θ     = rand() * 2π
            θ_min = θ - 2π
            θ_max = θ

            while true

                # Avoid temporary allocations
                c = cos(θ)
                s = sin(θ)

                @simd for i in eachindex(β_prop)
                    β_prop[i] = β[k][i] * c + ι[i] * s
                end

                log_Lf = log_like_fun_αβ(α[k], β_prop, x, z, u, u_0, k, idx_K, prob_term)

                if log_Lf >= log_y
                    β[k] .= β_prop
                    break
                else
                    if θ < 0
                        θ_min = θ
                    else
                        θ_max = θ
                    end
                    θ = rand() * (θ_max - θ_min) + θ_min
                end

            end
        
        else    # aggiornamento prior per i parametri delle componenti non popolate
            
            rand!(prior_β, β[k])
            
            if l >1
                for jj in 1:l-1
                    j_β=jj+1
                    β[k][j_β] *= sqrt(HS.var_β[k, jj])
                end
            end

        end
    end
end

# OK
function Birth_Death_empty!(Cluster::GenCluster, BD::BDState, b_att::Vector{Int64}, b_acc::Vector{Int64}, d_att::Vector{Int64}, d_acc::Vector{Int64}) where {GenCluster<:ClusterObj}
    """
    Birth/Death di stati VUOTI con divisione della massa di ingresso (u, u_0, x e dati invariati).

    Insiemi (identici nei due versi, perché u non cambia e l è vuoto):
      D = { k attivo : k compare in ũ }                                          donatori, C_D = |D|
      O = { o attivo, o ≠ h, o ≠ l : il percorso ũ esce almeno una volta da o }  righe in cui si divide la massa

    NASCITA (K -> K+1): l tra gli M-K inattivi, h in D. Per ogni o ∈ O:
        w_o ~ Beta(n_{o→h} + 1, b_w),  α*_{o,h,0} = α_{o,h,0} + log w_o,  α_{o,l,0} = α_{o,h,0} + log(1 - w_o)
    (e^{α*_{o,h,0}} + e^{α_{o,l,0}} = e^{α_{o,h,0}}: i denominatori di ω non cambiano). Se il percorso esce da h:
        α_{h,l,0} ~ N(c_hl, s_hl²),  c_hl = LSE_{j≠h,l} α_{h,j,0} - δ_hl.
    Covariate di α ed ogni altro parametro di l invariati.

    MORTE (K -> K-1): l tra gli n_E attivi vuoti, h in D. Per ogni o ∈ O (inversa deterministica):
        α_{o,h,0} = log(e^{α*_{o,h,0}} + e^{α_{o,l,0}}),  w_o = e^{α*_{o,h,0} - α_{o,h,0}}
    Se accettata, le intercette α_{o,l,0} (o ∈ O) e α_{h,l,0} (se il percorso esce da h) si ri-estraggono dalla prior.

    RAPPORTO DELLA NASCITA (la morte ne è l'inverso):
        Δℓ (solo transizioni) + log P_K(K+1)/P_K(K) + log K - log(n_E + 1) + log p_d(K+1)/p_b(K)
        + Σ_{o∈O} [ log p(α*_{o,h,0}) + log p(α_{o,l,0}) - log p(α_{o,h,0}) - log w_o - log(1 - w_o) - log Beta(w_o) ]
        + [ log p(α_{h,l,0}) - log N(α_{h,l,0}; c_hl, s_hl²) ]   (solo se il percorso esce da h)
    1/(M-K) e la prior su I^K, 1/C_D, K+1 (prior su I^K e su u_0) e le prior dei valori scartati si cancellano.
    """

    # Variabili di dimensione:
    K = Cluster.K
    M = Cluster.M
    m = length(Cluster.z[1])

    # Entità strutturali (u, u_0, x e N_k non vengono modificati da questa mossa):
    u          = Cluster.u
    u_0        = Cluster.u_0
    x          = Cluster.x
    N_k        = Cluster.N_k
    α          = Cluster.α
    idx_K      = Cluster.idx_K
    idx_K_prop = Cluster.idx_K_prop

    # Buffer e iperparametri della mossa:
    has_exit = BD.has_exit
    n_in     = BD.n_in
    old_h    = BD.old_h
    old_l    = BD.old_l
    v_int    = BD.var_int
    b_w      = BD.b_w
    s_hl     = BD.s_hl

    # Probabilità di proposta: p_b(K) = 1 se K = 1, 0 se K = M, 1/2 altrimenti
    p_birth  = (K == 1) ? 1.0 : ( (K == M) ? 0.0 : 0.5 )
    p_death  = 1.0 - p_birth
    do_birth = rand() < p_birth

    # n_E: attivi vuoti in ũ;  C_D: donatori, cioè attivi presenti in ũ
    n_E = 0
    C_D = 0
    for k in 1:M
        idx_K[k] || continue
        if N_k[k] == 0 && k != u_0
            n_E += 1
        else
            C_D += 1
        end
    end

    # Contatori dei tentativi; morte impossibile senza stati vuoti: la catena resta ferma
    if do_birth
        b_att[1] += 1
    else
        d_att[1] += 1
        if n_E == 0
            return nothing
        end
    end

    # ---- Scelta di l: tra gli inattivi (nascita) o tra gli attivi vuoti (morte) ----
    r_l = do_birth ? rand(1:(M - K)) : rand(1:n_E)
    cnt = 0
    l   = 0
    for j in 1:M
        if (do_birth && !idx_K[j]) || (!do_birth && idx_K[j] && N_k[j] == 0 && j != u_0)
            cnt += 1
            if cnt == r_l
                l = j
                break
            end
        end
    end

    # Uscite lungo ũ (tempi, origini con uscite, ingressi in ciascuno stato)
    scan_exits!(BD, u, u_0)

    # ---- Scelta del donatore h ∈ D con pesi π_h ∝ (1 + e_h)^(-γ_h) ----
    # D ed e_h dipendono solo da ũ, che la mossa non cambia, e l ∉ D in entrambi i versi:
    # π_h è identico nella nascita e nella morte inversa e si cancella nel rapporto
    tot_p = 0.0
    for j in 1:M
        if idx_K[j] && (N_k[j] > 0 || j == u_0)
            BD.peso_h[j] = (1.0 + BD.e_in[j])^(-BD.γ_h)
            tot_p       += BD.peso_h[j]
        else
            BD.peso_h[j] = 0.0
        end
    end
    r_h   = rand() * tot_p
    acc_p = 0.0
    h     = 0
    for j in 1:M
        BD.peso_h[j] == 0.0 && continue
        acc_p += BD.peso_h[j]
        h      = j
        r_h <= acc_p && break
    end

    # Ingressi in h da ciascuna origine
    entries_into!(BD, u, u_0, h)

    # Posizione delle intercette delle destinazioni h e l dentro ciascuna riga α[o]
    off_h = m * (h - 1) + 1
    off_l = m * (l - 1) + 1

    # α_{h,l,0} entra nella verosimiglianza solo se il percorso esce da h
    tocca_hl = has_exit[h]
    old_hl   = α[h][off_l]

    # Log-probabilità delle sole uscite: per K ≥ 2 è l'unica parte che la mossa cambia (gli hazard dipendono solo da β)
    ll_curr = log_lik_exits(BD, u, u_0, α, Cluster.z, idx_K)

    c_hl = 0.0      # centro della proposta di α_{h,l,0} (resta 0 se il percorso non esce da h)
    t_hl = 0.0      # contributo di α_{h,l,0} al rapporto

    copyto!(idx_K_prop, idx_K)
    log_param = 0.0
    ok        = true            # false se un w_o cade numericamente sul bordo: proposta rifiutata (stessa regola nei due versi)

    if do_birth

        # ==================================================================
        # NASCITA: l diventa attivo e vuoto, K* = K+1
        # ==================================================================
        idx_K_prop[l] = true
        K_prop        = K + 1

        # Divisione della massa di ingresso in h, per ogni o ∈ O (l ∉ I^K, quindi o ≠ l è automatico)
        for o in 1:M
            (idx_K[o] && o != h && has_exit[o]) || continue

            a        = α[o][off_h]
            old_h[o] = a
            old_l[o] = α[o][off_l]

            dist_w = Beta(n_in[o] + 1.0, b_w)
            w      = rand(dist_w)

            if 1e-12 < w < 1.0 - 1e-12
                a_h = a + log(w)
                a_l = a + log1p(-w)
                α[o][off_h] = a_h
                α[o][off_l] = a_l

                # prior delle intercette toccate + Jacobiano 1/(w(1-w)) - densità di proposta di w
                t_pr = logpdf_norm_1d(a_h, 0.0, v_int[h]) + logpdf_norm_1d(a_l, 0.0, v_int[l]) - logpdf_norm_1d(a, 0.0, v_int[h])
                t_jc = -log(w) - log1p(-w)
                t_be = -logpdf(dist_w, w)
                log_param += t_pr + t_jc + t_be
            else
                ok = false
            end
        end

        # Intercetta dall'origine donatrice h verso l, molto bassa: h quasi non "vede" l
        if tocca_hl
            c_hl = centro_α_hl(α[h], m, h, l, idx_K, BD.δ_hl)
            a_hl = c_hl + s_hl * randn()
            α[h][off_l] = a_hl
            t_hl        = logpdf_norm_1d(a_hl, 0.0, v_int[l]) - logpdf_norm_1d(a_hl, c_hl, s_hl^2)
            log_param  += t_hl
        end

        # Parte strutturale (la scelta del donatore si cancella)
        p_death_prop = (K_prop == M) ? 1.0 : 0.5
        log_struct   = pmf_prior_K(K_prop, Cluster.prior_K, flag_log=true) - pmf_prior_K(K, Cluster.prior_K, flag_log=true) +
                       log(K) - log(n_E + 1) + log(p_death_prop) - log(p_birth)

    else

        # ==================================================================
        # MORTE: l (attivo e vuoto) viene disattivato, K* = K-1
        # ==================================================================
        idx_K_prop[l] = false
        K_prop        = K - 1

        # Ricomposizione della massa di ingresso in h, per ogni o ∈ O (inversa della nascita)
        for o in 1:M
            (idx_K[o] && o != h && o != l && has_exit[o]) || continue

            a_h      = α[o][off_h]
            a_l      = α[o][off_l]
            old_h[o] = a_h
            old_l[o] = a_l

            a = log_sum_exp2(a_h, a_l)
            w = exp(a_h - a)

            if 1e-12 < w < 1.0 - 1e-12
                α[o][off_h] = a

                # termini inversi di quelli della nascita
                dist_w = Beta(n_in[o] + 1.0, b_w)
                t_pr   = logpdf_norm_1d(a, 0.0, v_int[h]) - logpdf_norm_1d(a_h, 0.0, v_int[h]) - logpdf_norm_1d(a_l, 0.0, v_int[l])
                t_jc   = log(w) + log1p(-w)
                t_be   = logpdf(dist_w, w)
                log_param += t_pr + t_jc + t_be
            else
                ok = false
            end
        end

        # Intercetta da h verso l: termine inverso della sua proposta nella nascita
        if tocca_hl
            c_hl       = centro_α_hl(α[h], m, h, l, idx_K, BD.δ_hl)
            t_hl       = logpdf_norm_1d(old_hl, c_hl, s_hl^2) - logpdf_norm_1d(old_hl, 0.0, v_int[l])
            log_param += t_hl
        end

        # Parte strutturale (la scelta del donatore si cancella)
        p_birth_prop = (K_prop == 1) ? 1.0 : 0.5
        log_struct   = pmf_prior_K(K_prop, Cluster.prior_K, flag_log=true) - pmf_prior_K(K, Cluster.prior_K, flag_log=true) -
                       log(K_prop) + log(n_E) + log(p_birth_prop) - log(p_death)

    end

    # ==================================================================
    # PARTE COMUNE: rapporto MH e accettazione
    # ==================================================================
    # Δℓ sulle sole uscite. Passando tra K = 1 e K = 2 cambiano anche gli hazard (con K = 1 γ ≡ 1):
    # in quei casi il percorso non ha uscite, α non è stato toccato e si usa la verosimiglianza completa delle transizioni
    if K == 1 || K_prop == 1
        Δℓ = ok ? log_lik_transitions(u, u_0, x, idx_K_prop, Cluster) - log_lik_transitions(u, u_0, x, idx_K, Cluster) : -Inf
    else
        Δℓ = ok ? log_lik_exits(BD, u, u_0, α, Cluster.z, idx_K_prop) - ll_curr : -Inf
    end
    log_α = Δℓ + log_struct + log_param
    accetta = log(rand()) < log_α

    if accetta

        if do_birth
            b_acc[1] += 1
        else
            d_acc[1] += 1

            # l torna destinazione inattiva: le intercette modificate dalla nascita si ri-estraggono dalla prior
            for o in 1:M
                (idx_K[o] && o != h && o != l && has_exit[o]) || continue
                α[o][off_l] = sqrt(v_int[l]) * randn()
            end
            if tocca_hl
                α[h][off_l] = sqrt(v_int[l]) * randn()
            end
        end

        copyto!(idx_K, idx_K_prop)
        Cluster.K = K_prop
        # u, u_0, x, N_k e sequenze invariati: nessun aggiornamento necessario

    else

        # Ripristino delle intercette toccate e dell'insieme attivo proposto
        for o in 1:M
            (idx_K[o] && o != h && o != l && has_exit[o]) || continue
            α[o][off_h] = old_h[o]
            α[o][off_l] = old_l[o]
        end
        α[h][off_l] = old_hl
        copyto!(idx_K_prop, idx_K)

    end

    return nothing
end

# ================================================================
# Pólya-Gamma
# ================================================================

# OK
function Gibbs_Sampler_PG_α!(Cluster::GenCluster, PG::PGState_α, HS::HorseshoePrior) where {GenCluster <: ClusterObj}

    u     = Cluster.u
    u_0   = Cluster.u_0
    z     = Cluster.z
    α     = Cluster.α
    N_k   = Cluster.N_k
    idx_K = Cluster.idx_K

    T :: Int64 = length(u)
    M :: Int64 = Cluster.M
    m :: Int64 = length(z[1])

    @inbounds for h in 1:M

        # Blocchi verso destinazioni inattive: non entrano nella verosimiglianza (ω si normalizza solo sugli attivi),
        # quindi la loro full conditional è la prior date le scale della horseshoe: estrazione esatta.
        # Senza questo passo li muove solo l'ESS dell'origine, con angoli minuscoli, e restano fermi vicino all'inizializzazione.
        for j in 1:M
            if j == h || idx_K[j]
                continue
            end
            offset_j = m * (j - 1)
            α[h][offset_j + 1] = sqrt(PG.var_intercept[j]) * randn()
            for jj in 1:m-1
                α[h][offset_j + 1 + jj] = sqrt(HS.var_α[h, jj]) * randn()
            end
        end

        if !idx_K[h]
            for j in 1:M
                if j == h || !idx_K[j]
                    continue
                end
                offset_j = m * (j - 1)
                α[h][offset_j + 1] = sqrt(PG.var_intercept[j]) * randn()
                for jj in 1:m-1
                    α[h][offset_j + 1 + jj] = sqrt(HS.var_α[h, jj]) * randn()
                end
            end
            continue
        end

        # Prior solo se h non compare né in u né come u_0
        if N_k[h] == 0 && u_0 != h
            for j in 1:M
                if j == h || !idx_K[j]
                    continue
                end
                offset_j = m * (j - 1)
                α[h][offset_j + 1] = sqrt(PG.var_intercept[j]) * randn()
                for jj in 1:m-1
                    α[h][offset_j + 1 + jj] = sqrt(HS.var_α[h, jj]) * randn()
                end
            end
            continue
        end

        n_Th :: Int64 = 0

        if u_0 == h && u[1] != h && idx_K[u[1]]
            n_Th += 1
            PG.t_Th[n_Th] = 1
            PG.dest[n_Th] = u[1]
            for r in 1:m
                PG.Z_Th[r, n_Th] = z[1][r]
            end
        end

        for t in 2:T
            if u[t-1] == h && u[t] != h && idx_K[u[t]]
                n_Th += 1
                PG.t_Th[n_Th] = t
                PG.dest[n_Th] = u[t]
                for r in 1:m
                    PG.Z_Th[r, n_Th] = z[t][r]
                end
            end
        end

        PG.n_Th = n_Th

        if n_Th == 0
            for j in 1:M
                if j == h || !idx_K[j]
                    continue
                end
                offset_j = m * (j - 1)
                α[h][offset_j + 1] = sqrt(PG.var_intercept[j]) * randn()
                for jj in 1:m-1
                    α[h][offset_j + 1 + jj] = sqrt(HS.var_α[h, jj]) * randn()
                end
            end
            continue
        end

        n_dest_active :: Int64 = 0
        for l in 1:M
            if l != h && idx_K[l]
                n_dest_active += 1
            end
        end
        if n_dest_active <= 1
            continue
        end

        for l in 1:M
            if l == h || !idx_K[l]
                continue
            end
            offset_l = m * (l - 1)
            for i in 1:n_Th
                acc = 0.0
                for r in 1:m
                    acc += α[h][offset_l + r] * PG.Z_Th[r, i]
                end
                PG.inner_buf[l, i] = acc
            end
        end

        for j in 1:M

            if j == h || !idx_K[j]
                continue
            end

            offset_j = m * (j - 1)

            for i in 1:n_Th

                max_c = -Inf
                for l in 1:M
                    if (l == h || l == j || !idx_K[l]) 
                        continue
                    end
                    v = PG.inner_buf[l, i]
                    if v > max_c
                        max_c = v
                    end
                end

                sum_c = 0.0
                for l in 1:M
                    if (l == h || l == j || !idx_K[l]) 
                        continue
                    end
                    sum_c += exp(PG.inner_buf[l, i] - max_c)
                end
                c_jt = max_c + log(sum_c)

                ψ_jt = PG.inner_buf[j, i] - c_jt

                # ω ~ PG(1, ψ_jt)  —  una riga invece di ~50
                PG.ω_buf[i] = rand(PolyaGammaHybridSampler(1, ψ_jt))

                y_jt        = (PG.dest[i] == j) ? 1.0 : 0.0
                PG.ỹ_buf[i] = (y_jt - 0.5) / PG.ω_buf[i] + c_jt

            end

            fill!(PG.ZtΩZ, 0.0)
            fill!(PG.ZtΩỹ, 0.0)

            for i in 1:n_Th
                ω_i = PG.ω_buf[i]
                ỹ_i = PG.ỹ_buf[i]
                for r in 1:m
                    z_ri = PG.Z_Th[r, i]
                    PG.ZtΩỹ[r] += ω_i * z_ri * ỹ_i
                    for c in 1:m
                        PG.ZtΩZ[r, c] += ω_i * z_ri * PG.Z_Th[c, i]
                    end
                end
            end

            PG.ZtΩZ[1, 1] += 1.0 / PG.var_intercept[j]
            for jj in 1:m-1
                PG.ZtΩZ[jj+1, jj+1] += 1.0 / HS.var_α[h, jj]
            end

            copy!(PG.Chol_buf, PG.ZtΩZ)
            _, info = LAPACK.potrf!('U', PG.Chol_buf)
            info == 0 || error("Gibbs_Sampler_PG_α!: precisione non definita positiva (h=$h, j=$j, info=$info)")

            copy!(PG.μ_post, PG.ZtΩỹ)
            LAPACK.potrs!('U', PG.Chol_buf, PG.μ_post)

            for r in 1:m
                PG.ZtΩỹ[r] = randn()
            end
            LAPACK.trtrs!('U', 'N', 'N', PG.Chol_buf, PG.ZtΩỹ)

            for r in 1:m
                α[h][offset_j + r] = PG.μ_post[r] + PG.ZtΩỹ[r]
            end

            for i in 1:n_Th
                acc = 0.0
                for r in 1:m
                    acc += α[h][offset_j + r] * PG.Z_Th[r, i]
                end
                PG.inner_buf[j, i] = acc
            end

        end

    end

    return nothing
end

# OK
function Gibbs_Sampler_livello_intercette_α!(Cluster::GenCluster, PG::PGState_α) where {GenCluster <: ClusterObj}
    """
    Livello comune delle intercette di ciascuna riga attiva: è la direzione non identificata del softmax.
    Per la riga k con destinazioni attive A_k = {j attivo, j ≠ k}, la traslazione α_{k,j,0} → α_{k,j,0} + c, j ∈ A_k,
    non cambia nessuna ω; la condizionata di c è quindi la prior lungo la retta:
        c ~ N( -Σ_j (α_{k,j,0}/v_j) / Σ_j (1/v_j) ,  1 / Σ_j (1/v_j) ),   v_j = var_intercept[j].
    Traslazione con Jacobiano 1: passo di Gibbs esatto. Gli scarti, e quindi tutti i contrasti, restano invariati.
    """
    α     = Cluster.α
    idx_K = Cluster.idx_K
    M     = Cluster.M
    m     = length(Cluster.z[1])
    v     = PG.var_intercept

    for k in 1:M
        idx_K[k] || continue

        prec = 0.0
        s    = 0.0
        for j in 1:M
            (j == k || !idx_K[j]) && continue
            prec += 1.0 / v[j]
            s    += α[k][m*(j-1) + 1] / v[j]
        end
        prec > 0.0 || continue

        c = -s / prec + randn() / sqrt(prec)
        for j in 1:M
            (j == k || !idx_K[j]) && continue
            α[k][m*(j-1) + 1] += c
        end
    end

    return nothing
end

# ================================================================
# HORSESHOE
# ================================================================

# OK
function Gibbs_Sampler_Horseshoe!(Cluster::GenCluster, HS::HorseshoePrior) where {GenCluster <: ClusterObj}
    """
    Gibbs parzialmente collassato per la horseshoe di β e α (stessa posterior, mixing delle scale molto migliore).

    Coefficienti informati (entrano nella verosimiglianza):
      β_k                : stati che compaiono in ũ (N_k > 0 oppure u_0 = k)
      α_{k,j}, j ∈ A_k   : righe attive che compaiono in ũ, A_k = {j attivo, j ≠ k}, n_k = |A_k| ≥ 1
    Nella riga α_k il softmax è invariante a una traslazione comune delle pendenze su A_k: la verosimiglianza vede solo
    gli scarti d_{k,j} = α_{k,j,jj} - ᾱ_{k,jj}; il livello ᾱ_{k,jj} ha come condizionata la prior.

    Le variabili collassate (livelli, blocchi verso inattivi, righe e stati non informati) si estraggono per ultime:
      1. ζ²_{k,jj} ~ IG(n_k/2, 1/ξ + S_{k,jj}/(2τ²))   (righe informate, S = Σ_{j∈A_k} d²)
         ζ²_{k,jj} ~ IG(1/2, 1/ξ)                      (righe non informate)          ξ | ζ² ~ IG(1, 1 + 1/ζ²)
      2. λ²_{k,jj} ~ IG(1, 1/v + β²/(2τ²))             (stati informati)
         λ²_{k,jj} ~ IG(1/2, 1/v)                      (stati non informati)          v | λ² ~ IG(1, 1 + 1/λ²)
      3. τ²_e ~ IG((n_e + 1)/2, 1/Χ + ½ Σ β²/λ² + ½ Σ S/ζ²),  n_e = #β informati + Σ_k (n_k - 1)    Χ | τ² ~ IG(1, 1 + 1/τ²)
      4. livelli ᾱ_{k,jj} ~ N(0, ζ²τ²/n_k) con scarti invariati (righe informate);
         pendenze di α verso inattivi, di righe non informate e pendenze di β non informate ~ N(0, scala).
    """

    M     = length(Cluster.β)
    l     = length(Cluster.β[1])
    m     = length(Cluster.α[1]) ÷ M
    E     = Cluster.E
    α     = Cluster.α
    β     = Cluster.β
    N_k   = Cluster.N_k
    idx_K = Cluster.idx_K
    u_0   = Cluster.u_0

    # Destinazioni attive di ogni riga attiva
    n_dest = count(idx_K) - 1

    # ------------------------------------------------------------------
    # 1. ζ², ξ (pendenze di α): solo scarti delle righe informate, livelli e blocchi verso inattivi integrati via
    # ------------------------------------------------------------------
    for jj in 1:m-1
        j_α        = jj + 1
        τ_quadro_j = HS.τ_quadro[Cluster.e["alpha"][jj]]
        for k in 1:M
            if idx_K[k] && (N_k[k] > 0 || u_0 == k) && n_dest >= 1
                _, S = devianza_pendenze(α[k], k, j_α, m, idx_K)
                HS.ζ_quadro[k, jj] = rand(InverseGamma(n_dest / 2.0, 1.0 / HS.ξ[k, jj] + S / (2.0 * τ_quadro_j)))
            else
                HS.ζ_quadro[k, jj] = rand(InverseGamma(0.5, 1.0 / HS.ξ[k, jj]))
            end
            HS.ξ[k, jj] = rand(InverseGamma(1.0, 1.0 + 1.0 / HS.ζ_quadro[k, jj]))
        end
    end

    # ------------------------------------------------------------------
    # 2. λ², v (covariate di β): stati non informati integrati via
    # ------------------------------------------------------------------
    for jj in 1:l-1
        j_β        = jj + 1
        τ_quadro_j = HS.τ_quadro[Cluster.e["beta"][jj]]
        for k in 1:M
            if N_k[k] > 0 || u_0 == k
                HS.λ_quadro[k, jj] = rand(InverseGamma(1.0, 1.0 / HS.v[k, jj] + β[k][j_β]^2 / (2.0 * τ_quadro_j)))
            else
                HS.λ_quadro[k, jj] = rand(InverseGamma(0.5, 1.0 / HS.v[k, jj]))
            end
            HS.v[k, jj] = rand(InverseGamma(1.0, 1.0 + 1.0 / HS.λ_quadro[k, jj]))
        end
    end

    # ------------------------------------------------------------------
    # 3. τ², Χ per effetto: solo β informati e scarti delle righe informate
    # ------------------------------------------------------------------
    for e in 1:E
        idx_β = Cluster.inv_e[(e, "beta")]
        idx_α = Cluster.inv_e[(e, "alpha")]

        n_e      = 0
        sum_term = 0.0
        for jj in idx_β
            j_β = jj + 1
            for k in 1:M
                (N_k[k] > 0 || u_0 == k) || continue
                n_e      += 1
                sum_term += β[k][j_β]^2 / HS.λ_quadro[k, jj]
            end
        end
        for jj in idx_α
            j_α = jj + 1
            for k in 1:M
                (idx_K[k] && (N_k[k] > 0 || u_0 == k) && n_dest >= 1) || continue
                _, S = devianza_pendenze(α[k], k, j_α, m, idx_K)
                n_e      += n_dest - 1
                sum_term += S / HS.ζ_quadro[k, jj]
            end
        end

        HS.τ_quadro[e] = rand(InverseGamma((n_e + 1) / 2.0, 1.0 / HS.Χ[e] + 0.5 * sum_term))
        HS.Χ[e]        = rand(InverseGamma(1.0, 1.0 + 1.0 / HS.τ_quadro[e]))
    end

    # Varianze effettive per ESS, PG e prior
    for jj in 1:m-1
        e = Cluster.e["alpha"][jj]
        for k in 1:M
            HS.var_α[k, jj] = HS.ζ_quadro[k, jj] * HS.τ_quadro[e]
        end
    end
    for jj in 1:l-1
        e = Cluster.e["beta"][jj]
        for k in 1:M
            HS.var_β[k, jj] = HS.λ_quadro[k, jj] * HS.τ_quadro[e]
        end
    end

    # ------------------------------------------------------------------
    # 4. Variabili collassate, estratte per ultime dalla loro condizionata (la prior con le nuove scale)
    # ------------------------------------------------------------------
    for k in 1:M
        inf_k = idx_K[k] && (N_k[k] > 0 || u_0 == k) && n_dest >= 1

        for jj in 1:m-1
            j_α = jj + 1
            sd  = sqrt(HS.var_α[k, jj])
            if inf_k
                # nuovo livello delle pendenze attive (scarti invariati); blocchi verso inattivi dalla prior
                b̄, _ = devianza_pendenze(α[k], k, j_α, m, idx_K)
                liv   = sd / sqrt(n_dest) * randn()
                for j in 1:M
                    j == k && continue
                    off = m*(j-1) + j_α
                    if idx_K[j]
                        α[k][off] += liv - b̄
                    else
                        α[k][off] = sd * randn()
                    end
                end
            else
                # riga non informata: tutte le pendenze dalla prior
                for j in 1:M
                    j == k && continue
                    α[k][m*(j-1) + j_α] = sd * randn()
                end
            end
        end

        # covariate di β degli stati non informati dalla prior (l'intercetta non dipende dalle scale e resta)
        if !(N_k[k] > 0 || u_0 == k)
            for jj in 1:l-1
                β[k][jj + 1] = sqrt(HS.var_β[k, jj]) * randn()
            end
        end
    end

    return nothing
end

# ================================================================
# MISSING VARIABLES
# ================================================================

# OK
function Metropolis_missing_obs!(Distr::Distr_STAP_Type, Cluster::GenCluster)::Int64

    ind_miss = Distr.ind_miss
    AM_miss  = Distr.AM_miss
    D_lower  = Distr.D_lower
    D_upper  = Distr.D_upper

    n_accepted = 0

    for idx in eachindex(ind_miss)

        t  = ind_miss[idx]
        AM = AM_miss[idx]
        X  = Distr.y[t]
        p  = length(X)

        AM.n_iter += 1
        A = 500
        B = 1000
        γ = A / (B+AM.n_iter)
        λ = exp(AM.log_λ)

        # 1. Proposta: Y = X + √λ * L * z,  con L = AM.chol_prop (fattore di Cholesky di AM.cov)

        # Campiona z ~ N(0, I) in diff_buf (libero in questo punto)
        for i in 1:p
            AM.diff_buf[i] = randn()
        end

        # Proposta: Y = X + √λ * L * z
        for i in 1:p
            acc = 0.0
            for j in 1:i
                acc += AM.chol_prop[i,j] * AM.diff_buf[j]
            end
            AM.prop_buf[i] = X[i] + sqrt(λ) * acc
        end

        # 2. Indicatrice di dominio 1_D(Y) (prior Uniforme(D) su s_t mancanti)
        in_domain = true
        for i in 1:p
            if AM.prop_buf[i] < D_lower[i] || AM.prop_buf[i] > D_upper[i]
                in_domain = false
                break
            end
        end

        α :: Float64 = 0.0

        if in_domain
            log_num = stap_local_loglik(Distr, Cluster, t, AM.prop_buf)
            log_den = stap_local_loglik(Distr, Cluster, t, X)
            α = min(1.0, exp(log_num - log_den))     # proposta simmetrica (Normale in X): il rapporto delle proposte si semplifica a 1

            if rand() < α
                copyto!(X, AM.prop_buf)
                update_φ_prev_after_change!(Distr, t)
                n_accepted += 1
            end
        end

        # 3. Aggiornamento adattivo, usando X_{i+1} = X (già post accept/reject)
        for i in 1:p
            AM.diff_buf[i] = X[i] - AM.mean[i]
        end
        for i in 1:p
            for j in 1:p
                AM.cov[i,j] += γ * (AM.diff_buf[i]*AM.diff_buf[j] - AM.cov[i,j])
            end
        end
        for i in 1:p
            AM.mean[i] += γ * AM.diff_buf[i]
        end
        AM.log_λ += γ * (α - AM.target_acc)

        # 4. Ricostruzione della Cholesky della proposta, pronta per la prossima chiamata
        update_chol_prop!(AM)
    end

    return n_accepted
end

# OK
function Metropolis_missing_covariates!(Cluster::GenCluster)::Int64

    u           = Cluster.u
    u_0         = Cluster.u_0
    x           = Cluster.x
    x_prop      = Cluster.x_prop
    z           = Cluster.z
    β           = Cluster.β
    α           = Cluster.α
    idx_K       = Cluster.idx_K
    link_z_to_x = Cluster.link_z_to_x

    n_accepted = 0

    # ---- Componenti mancanti di x ----
    ind_miss_x = Cluster.ind_miss_x
    support_x  = Cluster.support_x
    rank_x     = Cluster.rank_x

    for idx in eachindex(ind_miss_x)
        t, j  = ind_miss_x[idx]
        sup   = support_x[j]
        n_sup = length(sup)

        # Con un supporto degenere non esiste alcuna mossa ammissibile
        if n_sup < 2
            continue
        end

        r = rank_x[idx]

        if r == 1
            r_new = 2                     # riflessione: unica mossa ammissibile, proposta con probabilità 1
        elseif r == n_sup
            r_new = n_sup - 1             # riflessione simmetrica all'altro estremo
        else
            r_new = rand() < 0.5 ? r - 1 : r + 1
        end

        # log H(corrente) e log H(proposto): log(1/2) se il rango è interno, 0 se è di bordo
        log_H_curr = (1 < r     < n_sup) ? -log(2.0) : 0.0
        log_H_prop = (1 < r_new < n_sup) ? -log(2.0) : 0.0

        # Stato di partenza/arrivo della transizione governata da x_t (u_{t-1} -> u_t, u_0 per t=1)
        u_pre  = (t == 1) ? u_0 : u[t-1]
        u_post = u[t]

        log_γ_curr = log_prob_u_prior(u_pre, β[u_pre], α[u_pre], x[t], z[t], u_post, idx_K=idx_K)

        # Sostituzione in-place col valore candidato (zero-alloc: se rifiutato si ripristina il valore precedente)
        x_old   = x[t][j]
        x[t][j] = sup[r_new]

        # Se la colonna j di x è legata ad una colonna i di z (z_t[i] ≡ x_t[j] ∀t), applica la stessa modifica
        # su z PRIMA di valutare γ_prop: la proposta diventa così effettivamente congiunta su (x_t[j], z_t[i])
        i_linked = findfirst(==(j), link_z_to_x)
        z_old    = NaN
        if i_linked !== nothing
            z_old               = z[t][i_linked]
            z[t][i_linked]      = x[t][j]
        end

        log_γ_prop = log_prob_u_prior(u_pre, β[u_pre], α[u_pre], x[t], z[t], u_post, idx_K=idx_K)

        # Rapporto (54)/(58): verosimiglianza locale × correzione di riflessione H(prop)/H(curr)
        log_acc = log_γ_prop - log_γ_curr + (log_H_prop - log_H_curr)

        if log(rand()) < log_acc
            rank_x[idx] = r_new
            x_prop[t][j] = x[t][j] 
            n_accepted += 1
        else
            x[t][j] = x_old
            if i_linked !== nothing
                z[t][i_linked] = z_old
            end
        end
    end

    # ---- Componenti mancanti di z indipendenti (colonne i = 2,…,m con link_z_to_x[i] == 0) ----
    ind_miss_z = Cluster.ind_miss_z
    support_z  = Cluster.support_z
    rank_z     = Cluster.rank_z

    for idx in eachindex(ind_miss_z)
        t, i  = ind_miss_z[idx]
        sup   = support_z[i]
        n_sup = length(sup)

        if n_sup < 2
            continue
        end

        r = rank_z[idx]

        if r == 1
            r_new = 2
        elseif r == n_sup
            r_new = n_sup - 1
        else
            r_new = rand() < 0.5 ? r - 1 : r + 1
        end

        log_H_curr = (1 < r     < n_sup) ? -log(2.0) : 0.0
        log_H_prop = (1 < r_new < n_sup) ? -log(2.0) : 0.0

        u_pre  = (t == 1) ? u_0 : u[t-1]
        u_post = u[t]

        log_γ_curr = log_prob_u_prior(u_pre, β[u_pre], α[u_pre], x[t], z[t], u_post, idx_K=idx_K)

        z_old   = z[t][i]
        z[t][i] = sup[r_new]

        log_γ_prop = log_prob_u_prior(u_pre, β[u_pre], α[u_pre], x[t], z[t], u_post, idx_K=idx_K)

        log_acc = log_γ_prop - log_γ_curr + (log_H_prop - log_H_curr)

        if log(rand()) < log_acc
            rank_z[idx] = r_new
            n_accepted += 1
        else
            z[t][i] = z_old
        end
    end

    return n_accepted
end

# ================================================================
# STAP-HMM (ANIMAL MOVEMENT) — SAMPLER DELL'EMISSIONE
# ================================================================

# OK
function Gibbs_Sampler_μ_STAP!(Distr::Distr_STAP_Type, Cluster::GenCluster)

    y            = Distr.y
    μ            = Distr.μ
    η            = Distr.η
    τ            = Distr.τ
    ρ            = Distr.ρ
    φ_prev       = Distr.φ_prev
    zero_p       = Distr.zero_p
    a_buf        = Distr.a_buf
    tmp_p        = Distr.tmp_p
    diff_rot     = Distr.diff_rot
    Vt_buf       = Distr.Vt_buf
    tmp_pp       = Distr.tmp_pp
    V_inv_μ      = Distr.V_inv_μ
    M_μ          = Distr.M_μ
    inv_Λ_0_μ    = Distr.inv_Λ_0_μ
    inv_Λ_0_μ_μ0 = Distr.inv_Λ_0_μ_μ0

    u   = Cluster.u
    N_k = Cluster.N_k

    T :: Int64 = length(y)
    M :: Int64 = length(μ)

    for k in 1:M

        if N_k[k] > 0

            # Σ_k^{-1} dalla Cholesky cache, in tmp_pp:
            copy!(tmp_pp, Distr.chol_Σ[k].factors)
            LAPACK.potri!('U', tmp_pp)
            tmp_pp[2, 1] = tmp_pp[1, 2]   # simmetrizza (p=2)

            fill!(V_inv_μ, 0.0)
            fill!(M_μ, 0.0)

            ρk = ρ[k]
            τk = τ[k]
            ηk = η[k]

            for t in 2:T

                # s_t è emessa dal regime u_{t-1}
                if u[t-1] != k
                    continue
                end

                s_t    = y[t]
                s_prev = y[t-1]
                φ      = φ_prev[t]

                # (1.a)_t^(μ): residuo con μ_k "silenziato" (μ_k = 0)
                stap_mean_residual!(a_buf, s_t, s_prev, zero_p, ηk, τk, ρk, φ, tmp_p)

                # w_t = R(-ρ_kφ)(1.a)_t^(μ)  →  v_t = Σ_k^{-1} w_t  →  result_t = R(ρ_kφ) v_t = (1.V)_t (1.a)_t^(μ)
                rotate!(diff_rot, a_buf, -ρk*φ)

                v1 = tmp_pp[1,1]*diff_rot[1] + tmp_pp[1,2]*diff_rot[2]
                v2 = tmp_pp[2,1]*diff_rot[1] + tmp_pp[2,2]*diff_rot[2]
                tmp_p[1] = v1
                tmp_p[2] = v2

                rotate!(diff_rot, tmp_p, ρk*φ)
                M_μ[1] += diff_rot[1]
                M_μ[2] += diff_rot[2]

                # (1.V)_t = R(ρ_kφ) Σ_k^{-1} R(ρ_kφ)ᵀ, accumulato in V_inv_μ (somma grezza, si scala dopo il loop)
                rotate_cov!(Vt_buf, tmp_pp, ρk*φ)
                V_inv_μ[1,1] += Vt_buf[1,1]
                V_inv_μ[1,2] += Vt_buf[1,2]
                
                V_inv_μ[2,1] += Vt_buf[2,1]
                V_inv_μ[2,2] += Vt_buf[2,2]
            end

            # Finalizzazione: V_inv_μk = (1-ρ_k)^2τ_k^2 Σ(1.V)_t + Λ_μ^{-1};  M_μk = c Σ(1.V)_t(1.a)_t^(μ) + Λ_μ^{-1}μ_0
            c = (1.0 - ρk) * τk
            for i in 1:2
                for j in 1:2
                    V_inv_μ[i,j] = c*c*V_inv_μ[i,j] + inv_Λ_0_μ[i,j]
                end
            end
            for i in 1:2
                M_μ[i] = c*M_μ[i] + inv_Λ_0_μ_μ0[i]
            end

            rand!(MvNormalCanon(M_μ, Symmetric(V_inv_μ)), μ[k])

        else # cluster non attivo: si campiona dalla prior

            rand!(Distr.prior_μ, μ[k])

        end
    end

    return nothing
end

# OK
function Gibbs_Sampler_η_STAP!(Distr::Distr_STAP_Type, Cluster::GenCluster)

    y            = Distr.y
    μ            = Distr.μ
    η            = Distr.η
    τ            = Distr.τ
    ρ            = Distr.ρ
    φ_prev       = Distr.φ_prev
    zero_p       = Distr.zero_p
    a_buf        = Distr.a_buf
    tmp_p        = Distr.tmp_p
    diff_rot     = Distr.diff_rot
    Vt_buf       = Distr.Vt_buf
    tmp_pp       = Distr.tmp_pp
    V_inv_η      = Distr.V_inv_η
    M_η          = Distr.M_η
    inv_Λ_0_η    = Distr.inv_Λ_0_η
    inv_Λ_0_η_η0 = Distr.inv_Λ_0_η_η0

    u   = Cluster.u
    N_k = Cluster.N_k

    T :: Int64 = length(y)
    M :: Int64 = length(μ)

    for k in 1:M

        if N_k[k] > 0

            copy!(tmp_pp, Distr.chol_Σ[k].factors)
            LAPACK.potri!('U', tmp_pp)
            tmp_pp[2, 1] = tmp_pp[1, 2]

            fill!(V_inv_η, 0.0)
            fill!(M_η, 0.0)

            ρk = ρ[k]
            τk = τ[k]
            μk = μ[k]
            ψk  = ρk - 1.0   # angolo composto R^T(φ)R(ρ_kφ) = R((ρ_k-1)φ)

            for t in 2:T

                # s_t è emessa dal regime u_{t-1}
                if u[t-1] != k
                    continue
                end

                s_t    = y[t]
                s_prev = y[t-1]
                φ      = φ_prev[t]

                # (1.a)_t^(η): residuo con η_k "silenziato" (η_k = 0)
                stap_mean_residual!(a_buf, s_t, s_prev, μk, zero_p, τk, ρk, φ, tmp_p)

                rotate!(diff_rot, a_buf, -ρk*φ)      # w_t = R(-ρ_kφ)(1.a)_t^(η)

                v1 = tmp_pp[1,1]*diff_rot[1] + tmp_pp[1,2]*diff_rot[2]
                v2 = tmp_pp[2,1]*diff_rot[1] + tmp_pp[2,2]*diff_rot[2]
                tmp_p[1] = v1
                tmp_p[2] = v2

                rotate!(diff_rot, tmp_p, ψk*φ)        # result_t = R((ρ_k-1)φ) v_t = Rᵀ(φ)(1.V)_t(1.a)_t^(η)
                M_η[1] += diff_rot[1]
                M_η[2] += diff_rot[2]

                rotate_cov!(Vt_buf, tmp_pp, ψk*φ)     # Rᵀ(φ)(1.V)_tR(φ) = R((ρ_k-1)φ)Σ_k^{-1}R((ρ_k-1)φ)ᵀ
                V_inv_η[1,1] += Vt_buf[1,1]
                V_inv_η[1,2] += Vt_buf[1,2]
                
                V_inv_η[2,1] += Vt_buf[2,1]
                V_inv_η[2,2] += Vt_buf[2,2]
            end

            # Finalizzazione: V_inv_ηk = ρ_k^2 Σ(...) + Λ_η^{-1};  M_ηk = ρ_k Σ(...) + Λ_η^{-1}η_0
            for i in 1:2
                for j in 1:2
                    V_inv_η[i,j] = ρk*ρk*V_inv_η[i,j] + inv_Λ_0_η[i,j]
                end
            end
            for i in 1:2
                M_η[i] = ρk*M_η[i] + inv_Λ_0_η_η0[i]
            end

            rand!(MvNormalCanon(M_η, Symmetric(V_inv_η)), η[k])

        else

            rand!(Distr.prior_η, η[k])

        end
    end

    return nothing
end

# OK
function Gibbs_Sampler_τ_STAP!(Distr::Distr_STAP_Type, Cluster::GenCluster)

    y        = Distr.y
    μ        = Distr.μ
    η        = Distr.η
    τ        = Distr.τ
    ρ        = Distr.ρ
    φ_prev   = Distr.φ_prev
    a_buf    = Distr.a_buf
    tmp_p    = Distr.tmp_p
    diff_rot = Distr.diff_rot
    tmp_pp   = Distr.tmp_pp

    u   = Cluster.u
    N_k = Cluster.N_k

    T :: Int64 = length(y)
    M :: Int64 = length(μ)

    for k in 1:M

        if N_k[k] > 0

            copy!(tmp_pp, Distr.chol_Σ[k].factors)
            LAPACK.potri!('U', tmp_pp)
            tmp_pp[2, 1] = tmp_pp[1, 2]

            ρk = ρ[k]
            ηk = η[k]
            μk = μ[k]
            c  = 1.0 - ρk

            sum_VV = 0.0   # sommatoria per varianza
            sum_Va = 0.0   # sommatoria per media

            for t in 2:T

                # s_t è emessa dal regime u_{t-1}
                if u[t-1] != k
                    continue
                end

                s_t    = y[t]
                s_prev = y[t-1]
                φ      = φ_prev[t]

                # (1.a)_t^(τ): residuo con τ_k "silenziato" (τ_k = 0); usa tmp_p come scratch interno (poi libero)
                stap_mean_residual!(a_buf, s_t, s_prev, μk, ηk, 0.0, ρk, φ, tmp_p)
                rotate!(diff_rot, a_buf, -ρk*φ)     # diff_rot = R(-ρ_kφ)(1.a)_t^(τ)

                # x_t = μ_k - s_{t-1}, ruotato in-place da -ρ_kφ (tmp_p ora libero, riusato)
                tmp_p[1] = μk[1] - s_prev[1]
                tmp_p[2] = μk[2] - s_prev[2]
                rotate!(tmp_p, tmp_p, -ρk*φ)

                # Forme bilineari con Σ_k^{-1} (tmp_pp): x_tᵀ(1.V)_t y = [R(-ρ_kφ)x_t]ᵀ Σ_k^{-1} [R(-ρ_kφ)y]
                w1 = tmp_pp[1,1]*diff_rot[1] + tmp_pp[1,2]*diff_rot[2]
                w2 = tmp_pp[2,1]*diff_rot[1] + tmp_pp[2,2]*diff_rot[2]
                sum_Va += tmp_p[1]*w1 + tmp_p[2]*w2
                
                z1 = tmp_pp[1,1]*tmp_p[1]    + tmp_pp[1,2]*tmp_p[2]
                z2 = tmp_pp[2,1]*tmp_p[1]    + tmp_pp[2,2]*tmp_p[2]
                sum_VV += tmp_p[1]*z1 + tmp_p[2]*z2

            end

            if (c*c*sum_VV) > 1e-14   # protezione numerica: se la somma è ~0 (nessun vincolo informativo), si ricade sulla prior

                V_τk2 = 1.0 / (c*c*sum_VV)
                M_τk  = V_τk2 * c * sum_Va

                τ[k] = rand(truncated(Normal(M_τk, sqrt(V_τk2)), 0.0, 1.0))

            else

                τ[k] = rand(Distr.prior_τ)

            end

        else # cluster non attivo: si campiona dalla prior Uniforme(0,1)

            τ[k] = rand(Distr.prior_τ)

        end
    end

    return nothing
end

# OK
function Gibbs_Sampler_Σ_STAP!(Distr::Distr_STAP_Type, Cluster::GenCluster)

    y           = Distr.y
    μ           = Distr.μ
    η           = Distr.η
    τ           = Distr.τ
    ρ           = Distr.ρ
    φ_prev      = Distr.φ_prev
    a_buf       = Distr.a_buf
    tmp_p       = Distr.tmp_p
    diff_rot    = Distr.diff_rot
    Ψ_data      = Distr.Ψ_data
    Ψ_posterior = Distr.Ψ_posterior
    N_k_emit    = Distr.N_k_emit
    Σ           = Distr.Σ

    u   = Cluster.u

    T :: Int64 = length(y)
    M :: Int64 = length(μ)

    for k in 1:M
        fill!(Ψ_data[k], 0.0)
    end
    fill!(N_k_emit, 0)

    # Un solo passaggio su t=2,…,T: accumula Ψ_data,k = Σ Rᵀ(ρ_kφ_{t-2})(1.a)_t(1.a)_tᵀR(ρ_kφ_{t-2})
    # e conta le osservazioni EFFETTIVAMENTE emesse per stato perché N_k conta anche il t = T, che qua non deve essere contato.
    for t in 2:T

        k      = u[t-1]   # s_t è emessa dal regime u_{t-1}
        s_t    = y[t]
        s_prev = y[t-1]
        φ      = φ_prev[t]
        ρk     = ρ[k]

        stap_mean_residual!(a_buf, s_t, s_prev, μ[k], η[k], τ[k], ρk, φ, tmp_p)
        rotate!(diff_rot, a_buf, -ρk*φ)   # diff_rot = Rᵀ(ρ_kφ)(1.a)_t

        Ψ_data[k][1,1] += diff_rot[1]*diff_rot[1]
        Ψ_data[k][1,2] += diff_rot[1]*diff_rot[2]
        Ψ_data[k][2,1] += diff_rot[2]*diff_rot[1]
        Ψ_data[k][2,2] += diff_rot[2]*diff_rot[2]

        N_k_emit[k] += 1
    end

    prior_df, prior_scale = params(Distr.prior_Σ)

    for k in 1:M

        if N_k_emit[k] > 0

            Ψ_posterior .= prior_scale
            for r in 1:2, c in 1:2
                Ψ_posterior[r, c] += Ψ_data[k][r, c]
            end
            rand!(InverseWishart(prior_df + N_k_emit[k], Ψ_posterior), Σ[k])

        else

            rand!(InverseWishart(prior_df, prior_scale), Σ[k])

        end
    end

    # Cholesky cache:
    for k in 1:M

        copy!(Distr.chol_Σ[k].factors, Σ[k])
        _, info = LAPACK.potrf!('U', Distr.chol_Σ[k].factors)
        info == 0 || error("Gibbs_Sampler_Σ_STAP!: Σ[$k] non definita positiva (info=$info)")

        ld = 0.0
        for j in 1:2
            ld += log(Distr.chol_Σ[k].factors[j, j])
        end
        Distr.logdet_Σ[k] = 2.0 * ld

    end

    return nothing
end

# OK
function Metropolis_ρ_STAP!(Distr::Distr_STAP_Type, Cluster::GenCluster; ε_min::Float64=1e-3, ε_max::Float64=0.25)::Tuple{Int64, Int64}

    y     = Distr.y
    ρ     = Distr.ρ
    u     = Cluster.u
    N_k   = Cluster.N_k
    prior = Distr.prior_ρ

    T :: Int64 = length(y)
    M :: Int64 = length(Distr.μ)

    # Tasso di accettazione obiettivo per RW-Metropolis scalare (Roberts & Rosenthal, 2001)
    target_acc :: Float64 = 0.44

    # Costanti dello schedule di Robbins–Monro, eq. (89)
    A :: Int64 = 500
    B :: Int64 = 1000

    # Contatori
    att = 0
    acc = 0

    for k in 1:M

        if N_k[k] == 0
            # Nessuna osservazione assegnata: si campiona dalla prior mista
            ρ[k] = rand_ρ_prior(prior)
            continue
        end

        att += 1

        # ---- 1-3. Proposta: uniforme troncata sul supporto esteso + arrotondamento ai bordi ----
        ε     = Distr.ρ_ε[k]
        ρ_cur = ρ[k]

        a_cur, b_cur = ρ_proposal_bounds(ρ_cur, ε, prior.c0)
        U      = a_cur + (b_cur - a_cur) * rand()
        ρ_prop = round_ρ_proposal(U)

        # ---- 4. Rapporto di accettazione (87) ----

        # Verosimiglianza corrente
        ll_cur = 0.0
        for t in 2:T
            if u[t-1] == k
                ll_cur += logpdf_stap!(Distr, t, k)
            end
        end

        # Sostituzione temporanea per valutare la verosimiglianza della proposta
        ρ[k] = ρ_prop

        ll_prop = 0.0
        for t in 2:T
            if u[t-1] == k
                ll_prop += logpdf_stap!(Distr, t, k)
            end
        end

        log_A = (ll_prop - ll_cur) +
                (logpdf_ρ_prior(ρ_prop, prior) - logpdf_ρ_prior(ρ_cur, prior)) +
                (logpdf_q_ρ(ρ_cur, ρ_prop, ε, prior.c0) - logpdf_q_ρ(ρ_prop, ρ_cur, ε, prior.c0))

        # ---- 5-10. Accept / reject ----
        α_acc = min(1.0, exp(log_A))

        if rand() < α_acc
            # accettata: ρ[k] resta ρ_prop
            acc += 1
        else
            # rifiutata: ripristina ρ
            ρ[k] = ρ_cur
        end

        # ---- 11-13. Adattamento della scala (Andrieu-Thoms) + contenimento ----
        Distr.ρ_n_iter[k] += 1
        γ = A / (B + Distr.ρ_n_iter[k])
        Distr.ρ_ε[k] = min(max(exp(log(ε) + γ * (α_acc - target_acc)), ε_min), ε_max)

    end
    
    return att, acc
end

# OK
function Metropolis_ρ_mixture_STAP!(Distr::Distr_STAP_Type, Cluster::GenCluster)::Tuple{Int64, Int64}

    """
    Campionatore Metropolis-Hastings per ρ con proposta a mistura di uniformi.
    Ad ogni iterazione e per ogni cluster k attivo:
      - Si estrae U ~ Uniform(0,1) per scegliere la finestra della proposta:
          U <= 0.33        → ε = 0.1  (passo piccolo)
          0.33 < U <= 0.66 → ε = 0.3  (passo medio)
          0.66  < U <= 1   → ε = 0.5  (passo grande)
    """

    y     = Distr.y
    ρ     = Distr.ρ
    u     = Cluster.u
    N_k   = Cluster.N_k
    prior = Distr.prior_ρ

    T :: Int64 = length(y)
    M :: Int64 = length(Distr.μ)

    att = 0
    acc = 0

    for k in 1:M

        if N_k[k] == 0
            ρ[k] = rand_ρ_prior(prior)
            continue
        end

        att += 1

        ρ_cur = ρ[k]

        # ---- Scelta casuale della finestra ----
        U = rand()
        if U <= 0.33
            ε = 0.1
        elseif U < 0.66
            ε = 0.3
        else
            ε = 0.5
        end

        # ---- Proposta uniforme troncata ----
        a_cur, b_cur = ρ_proposal_bounds(ρ_cur, ε, prior.c0)
        U_prop       = a_cur + (b_cur - a_cur) * rand()
        ρ_prop       = round_ρ_proposal(U_prop)

        # ---- Verosimiglianza corrente ----
        ll_cur = 0.0
        for t in 2:T
            if u[t-1] == k
                ll_cur += logpdf_stap!(Distr, t, k)
            end
        end

        # ---- Verosimiglianza proposta ----
        ρ[k] = ρ_prop
        ll_prop = 0.0
        for t in 2:T
            if u[t-1] == k
                ll_prop += logpdf_stap!(Distr, t, k)
            end
        end

        # ---- Rapporto di accettazione ----
        log_A = (ll_prop - ll_cur) +
                (logpdf_ρ_prior(ρ_prop, prior) - logpdf_ρ_prior(ρ_cur, prior)) +
                (logpdf_q_ρ(ρ_cur, ρ_prop, ε, prior.c0) - logpdf_q_ρ(ρ_prop, ρ_cur, ε, prior.c0))

        # ---- Accept / reject ----
        if rand() < min(1.0, exp(log_A))
            acc += 1
        else
            ρ[k] = ρ_cur
        end

    end

    return att, acc

end

# OK
function Metropolis_ρ_STAP!(Distr::Distr_STAP_Type, Cluster::GenCluster, RC::ρCacheState; ε_min::Float64=1e-3, ε_max::Float64=0.25)::Tuple{Int64, Int64}

    """
    Stesso kernel di Metropolis_ρ_STAP!(Distr, Cluster) (proposta, rapporto (87), adattamento), con due accorgimenti di solo calcolo:
      - i tempi governati da k si leggono da RC (prepara_ρ_cache! all'inizio del blocco) invece di scorrere 2:T;
      - la log-verosimiglianza corrente di k è quella lasciata dal passo precedente del blocco (RC.ll[k]): dentro il blocco cambia solo ρ,
        quindi coincide con quella che si ricalcolerebbe (stessa somma, stesso ordine dei t).
    A parità di seme la catena è identica a quella del metodo senza cache.
    """

    ρ     = Distr.ρ
    N_k   = Cluster.N_k
    prior = Distr.prior_ρ

    M :: Int64 = length(Distr.μ)

    # Tasso di accettazione obiettivo per RW-Metropolis scalare (Roberts & Rosenthal, 2001)
    target_acc :: Float64 = 0.44

    # Costanti dello schedule di Robbins–Monro, eq. (89)
    A :: Int64 = 500
    B :: Int64 = 1000

    # Contatori
    att = 0
    acc = 0

    for k in 1:M

        if N_k[k] == 0
            # Nessuna osservazione assegnata: si campiona dalla prior mista
            ρ[k] = rand_ρ_prior(prior)
            RC.ok[k] = false
            continue
        end

        att += 1

        # ---- 1-3. Proposta: uniforme troncata sul supporto esteso + arrotondamento ai bordi ----
        ε     = Distr.ρ_ε[k]
        ρ_cur = ρ[k]

        a_cur, b_cur = ρ_proposal_bounds(ρ_cur, ε, prior.c0)
        U      = a_cur + (b_cur - a_cur) * rand()
        ρ_prop = round_ρ_proposal(U)

        # ---- 4. Rapporto di accettazione (87) ----

        # Verosimiglianza corrente (dalla cache se valida)
        ll_cur = RC.ok[k] ? RC.ll[k] : ll_stato_ρ(Distr, RC, k)

        # Sostituzione temporanea per valutare la verosimiglianza della proposta
        ρ[k]    = ρ_prop
        ll_prop = ll_stato_ρ(Distr, RC, k)

        log_A = (ll_prop - ll_cur) +
                (logpdf_ρ_prior(ρ_prop, prior) - logpdf_ρ_prior(ρ_cur, prior)) +
                (logpdf_q_ρ(ρ_cur, ρ_prop, ε, prior.c0) - logpdf_q_ρ(ρ_prop, ρ_cur, ε, prior.c0))

        # ---- 5-10. Accept / reject ----
        α_acc = min(1.0, exp(log_A))

        if rand() < α_acc
            # accettata: ρ[k] resta ρ_prop
            acc += 1
            RC.ll[k] = ll_prop
        else
            # rifiutata: ripristina ρ
            ρ[k]     = ρ_cur
            RC.ll[k] = ll_cur
        end
        RC.ok[k] = true

        # ---- 11-13. Adattamento della scala (Andrieu-Thoms) + contenimento ----
        Distr.ρ_n_iter[k] += 1
        γ = A / (B + Distr.ρ_n_iter[k])
        Distr.ρ_ε[k] = min(max(exp(log(ε) + γ * (α_acc - target_acc)), ε_min), ε_max)

    end

    return att, acc
end

# OK
function Metropolis_ρ_mixture_STAP!(Distr::Distr_STAP_Type, Cluster::GenCluster, RC::ρCacheState)::Tuple{Int64, Int64}

    """
    Stesso kernel di Metropolis_ρ_mixture_STAP!(Distr, Cluster), con la cache RC del blocco ρ (vedi Metropolis_ρ_STAP! con RC).
    A parità di seme la catena è identica a quella del metodo senza cache.
    """

    ρ     = Distr.ρ
    N_k   = Cluster.N_k
    prior = Distr.prior_ρ

    M :: Int64 = length(Distr.μ)

    att = 0
    acc = 0

    for k in 1:M

        if N_k[k] == 0
            ρ[k] = rand_ρ_prior(prior)
            RC.ok[k] = false
            continue
        end

        att += 1

        ρ_cur = ρ[k]

        # ---- Scelta casuale della finestra ----
        U = rand()
        if U <= 0.33
            ε = 0.1
        elseif U < 0.66
            ε = 0.3
        else
            ε = 0.5
        end

        # ---- Proposta uniforme troncata ----
        a_cur, b_cur = ρ_proposal_bounds(ρ_cur, ε, prior.c0)
        U_prop       = a_cur + (b_cur - a_cur) * rand()
        ρ_prop       = round_ρ_proposal(U_prop)

        # ---- Verosimiglianza corrente (dalla cache se valida) ----
        ll_cur = RC.ok[k] ? RC.ll[k] : ll_stato_ρ(Distr, RC, k)

        # ---- Verosimiglianza proposta ----
        ρ[k]    = ρ_prop
        ll_prop = ll_stato_ρ(Distr, RC, k)

        # ---- Rapporto di accettazione ----
        log_A = (ll_prop - ll_cur) +
                (logpdf_ρ_prior(ρ_prop, prior) - logpdf_ρ_prior(ρ_cur, prior)) +
                (logpdf_q_ρ(ρ_cur, ρ_prop, ε, prior.c0) - logpdf_q_ρ(ρ_prop, ρ_cur, ε, prior.c0))

        # ---- Accept / reject ----
        if rand() < min(1.0, exp(log_A))
            acc += 1
            RC.ll[k] = ll_prop
        else
            ρ[k]     = ρ_cur
            RC.ll[k] = ll_cur
        end
        RC.ok[k] = true

    end

    return att, acc

end

# OK
function Metropolis_φ0_STAP!(Distr::Distr_STAP_Type, Cluster::GenCluster)::Bool

    u = Cluster.u

    # Costanti adattive (identiche a quelle usate per ψ)
    A :: Int64 = 500
    B :: Int64 = 1000
    target_acc :: Float64 = 0.44
    φ0_var_floor :: Float64 = 1e-15

    Distr.φ0_n_iter += 1
    γ = A / (B + Distr.φ0_n_iter)

    λ = exp(Distr.φ0_log_λ)
    σ = sqrt(λ * Distr.φ0_var)

    φ0_cur = Distr.φ_prev[2]

    # ---- 1. Proposta random-walk con wrap-around su [-π, π) ----
    φ0_prop = φ0_cur + σ * randn()
    φ0_prop = mod2pi(φ0_prop + π) - π   # riporta in [-π, π)

    # ---- 2. Aggiorna φ_prev[2] con la proposta e valuta la verosimiglianza ----
    k2 = u[1]

    # salva il valore corrente di φ_prev[2] per poterlo ripristinare se rifiutato
    ll_cur = logpdf_stap!(Distr, 2, k2)
    φ_prev_cur = Distr.φ_prev[2]

    Distr.φ_prev[2] = φ0_prop
    ll_prop = logpdf_stap!(Distr, 2, k2)

    # Prior uniforme su [-π,π): si cancella nel rapporto (costante), proposta simmetrica sotto wrap
    log_α = ll_prop - ll_cur
    α_acc = min(1.0, exp(log_α))

    accepted = false
    if rand() < α_acc
        accepted = true
    else
        # ripristina
        Distr.φ_prev[2] = φ_prev_cur
    end

    # ---- 3. Aggiornamento adattivo di media/varianza/scala ----
    d = Distr.φ_prev[2] - Distr.φ0_mean

    # wrap della differenza per evitare salti spuri di ±2π nella statistica adattiva
    d = mod2pi(d + π) - π

    Distr.φ0_var  = max(Distr.φ0_var + γ * (d*d - Distr.φ0_var), φ0_var_floor)
    Distr.φ0_mean = Distr.φ0_mean + γ * d
    Distr.φ0_log_λ = Distr.φ0_log_λ + γ * (α_acc - target_acc)

    return accepted
end

# ================================================================
# SPLIT-AND-MERGE DI JAIN-NEAL PER SEQUENZE INTERE
# ================================================================

# Colonne di SM.dbg (termini del rapporto MH della proposta corrente):
#   5-7 T1 (emissioni, hazard, ω) | 8 T2 | 9 T3 | 10 T4 | 11 T5 θ | 12 T5 α
#   13 P1 | 14 P2 | 15 P3 | 16 P4 ancore | 17 P5 assegnazione | 18-20 P6 (emissione, ρ, β) | 21 P7 ausiliari α | 22 J
#   30 T5 scale horseshoe di l | 31 P8 proposta delle scale horseshoe di l   (log α = Σ colonne 5-22 + 30 + 31)
#   33-36 T5 θ: emissione (μ, η, Σ), ρ, β, β di l | 37-40 T5 α: ingressi, h→l, riga di l, l→h | 41-44 P7: stesse quattro parti

# ---------------------------------------------------------------
# Lancio e scansione finale
# ---------------------------------------------------------------

# OK
function sm_gibbs_stato!(SM::SMJNState, Distr::Distr_STAP_Type, lab::Vector{Int64}, g::Int64, P::ParSTAP)
    """
    Una passata di Gibbs su (Σ, μ, η, τ) del pacchetto P, sulle sequenze con etichetta g (g = 0: tutte).
    """
    ν = sm_post_Σ!(SM, Distr, lab, g, P)
    sm_iw2_draw!(P.Σ, ν, SM.Ψp)
    sm_set_Σ!(P)
    sm_post_μ!(SM, Distr, lab, g, P)
    sm_mvn2_draw!(P.μ, SM.Pq, SM.hq)
    sm_post_η!(SM, Distr, lab, g, P)
    sm_mvn2_draw!(P.η, SM.Pq, SM.hq)
    ok, Mτ, sτ = sm_post_τ(SM, Distr, lab, g, P)
    P.τ = ok ? rand(truncated(Normal(Mτ, sτ), 0.0, 1.0)) : rand()
    return nothing
end

# OK
function sm_aggiorna_stato!(SM::SMJNState, Distr::Distr_STAP_Type, x::Vector{Vector{Float64}}, HS::HorseshoePrior,
                            lab::Vector{Int64}, g::Int64, P::ParSTAP, k_var::Int64)
    """
    Una scansione di lancio per uno stato: Gibbs su (Σ, μ, η, τ), n_ρ passi MH su ρ, n_β passi ESS su β (prior dello stato k_var).
    """
    sm_gibbs_stato!(SM, Distr, lab, g, P)
    sm_mh_ρ!(SM, Distr, lab, g, P, SM.n_ρ)
    sm_fill_Dβ!(SM, HS, k_var)
    for _ in 1:SM.n_β
        sm_ess_β!(SM, x, lab, g, P)
    end
    return nothing
end

# OK
function sm_alloca!(SM::SMJNState, Distr::Distr_STAP_Type, x::Vector{Vector{Float64}}, P1::ParSTAP, P2::ParSTAP,
                    r1::Int64, r2::Int64, lab::Vector{Int64}, modo_eval::Bool)::Float64
    """
    Assegnazione delle sequenze non ancora fissate a h (1) o l (2), con probabilità proporzionali a emissioni + hazard della sequenza
    sotto P1 e P2 (le ancore r1 → 1, r2 → 2 restano fisse). Dati i parametri le sequenze sono indipendenti.
    modo_eval = true: lab è dato e se ne valuta la probabilità. Ritorna la log-probabilità dell'assegnazione.
    """
    lq = 0.0
    for i in 1:SM.nR
        if i == r1
            lab[i] = 1
            continue
        elseif i == r2
            lab[i] = 2
            continue
        end
        L1  = sm_ll_run_em(SM, Distr, i, P1) + sm_ll_run_hz(SM, x, i, P1.β)
        L2  = sm_ll_run_em(SM, Distr, i, P2) + sm_ll_run_hz(SM, x, i, P2.β)
        lp1 = -sm_log1pexp(L2 - L1)
        lp2 = -sm_log1pexp(L1 - L2)
        if !modo_eval
            lab[i] = (log(rand()) < lp1) ? 1 : 2
        end
        lp_i = (lab[i] == 1) ? lp1 : lp2
        lq  += lp_i

    end
    return lq
end

# OK
function sm_lancio_split!(SM::SMJNState, Distr::Distr_STAP_Type, x::Vector{Vector{Float64}}, HS::HorseshoePrior,
                          P0::ParSTAP, h::Int64, l::Int64, r1::Int64, r2::Int64)
    """
    Lancio dello split, funzione del solo stato fuso (P0, sequenze) e delle ancore:
      1. h e l partono dai parametri P0 dello stato fuso;
      2. l si inizializza sulla sola ancora r2 (Gibbs + MH di ρ; β resta quello di P0);
      3. assegnazione delle altre sequenze, poi n_launch scansioni (parametri di h e l, assegnazione).
    Risultato in SM.PL_h, SM.PL_l (SM.lab è il buffer di lavoro).
    """
    sm_copy!(SM.PL_h, P0)
    sm_copy!(SM.PL_l, P0)
    lab = SM.lab
    for i in 1:SM.nR
        lab[i] = 0
    end
    lab[r1] = 1
    lab[r2] = 2

    for _ in 1:SM.n_init
        sm_gibbs_stato!(SM, Distr, lab, 2, SM.PL_l)
        sm_mh_ρ!(SM, Distr, lab, 2, SM.PL_l, SM.n_ρ)
    end
    sm_alloca!(SM, Distr, x, SM.PL_h, SM.PL_l, r1, r2, lab, false)

    for _ in 1:SM.n_launch
        sm_aggiorna_stato!(SM, Distr, x, HS, lab, 1, SM.PL_h, h)
        sm_aggiorna_stato!(SM, Distr, x, HS, lab, 2, SM.PL_l, l)
        sm_alloca!(SM, Distr, x, SM.PL_h, SM.PL_l, r1, r2, lab, false)
    end
    return nothing
end

# OK
function sm_lancio_merge!(SM::SMJNState, Distr::Distr_STAP_Type, x::Vector{Vector{Float64}}, HS::HorseshoePrior, P0::ParSTAP, h::Int64)
    """
    Lancio del merge: parte dal sopravvissuto P0 dello stato diviso, n_launch scansioni su tutte le sequenze. Risultato in SM.PL_m.
    """
    sm_copy!(SM.PL_m, P0)
    for _ in 1:SM.n_launch
        sm_aggiorna_stato!(SM, Distr, x, HS, SM.lab, 0, SM.PL_m, h)
    end
    return nothing
end

# OK
function sm_finale_stato!(SM::SMJNState, Distr::Distr_STAP_Type, x::Vector{Vector{Float64}}, HS::HorseshoePrior,
                          lab::Vector{Int64}, g::Int64, PL::ParSTAP, PF::ParSTAP, k_var::Int64, modo_eval::Bool)::NTuple{3, Float64}
    """
    Scansione finale per uno stato (sequenze con etichetta g), dal lancio PL al valore finale PF, nell'ordine
        ρ' ~ finestra(ρ^L) + prior,  μ' | Σ^L, η^L, τ^L, ρ',  η' | Σ^L, μ', τ^L, ρ',  τ' | Σ^L, μ', η', ρ',  Σ' | μ', η', τ', ρ',  β' ~ N(β^L, κ² H^{-1}).
    modo_eval = true: PF è dato (stato corrente) e se ne valuta la densità. Ritorna (log q emissione [Σ, μ, η, τ], log q ρ, log q β).
    """
    W     = SM.W
    prior = Distr.prior_ρ
    sm_copy!(W, PL)

    # ρ
    if !modo_eval
        PF.ρ = sm_draw_ρ_fin(PL.ρ, SM.ε_fin, SM.π0_ρ, prior)
    end
    lq_ρ = sm_lq_ρ_fin(PF.ρ, PL.ρ, SM.ε_fin, SM.π0_ρ, prior)
    W.ρ  = PF.ρ

    # μ | Σ^L, η^L, τ^L, ρ'
    sm_post_μ!(SM, Distr, lab, g, W)
    modo_eval || sm_mvn2_draw!(PF.μ, SM.Pq, SM.hq)
    lqμ = sm_mvn2_logpdf(PF.μ, SM.Pq, SM.hq)
    copyto!(W.μ, PF.μ)

    # η | Σ^L, μ', τ^L, ρ'
    sm_post_η!(SM, Distr, lab, g, W)
    modo_eval || sm_mvn2_draw!(PF.η, SM.Pq, SM.hq)
    lqη = sm_mvn2_logpdf(PF.η, SM.Pq, SM.hq)
    copyto!(W.η, PF.η)

    # τ | Σ^L, μ', η', ρ' (prior U(0,1) se l'informazione è nulla: densità 1)
    ok, Mτ, sτ = sm_post_τ(SM, Distr, lab, g, W)
    lqτ = 0.0
    if ok
        dτ = truncated(Normal(Mτ, sτ), 0.0, 1.0)
        modo_eval || (PF.τ = rand(dτ))
        lqτ = logpdf(dτ, PF.τ)
    else
        modo_eval || (PF.τ = rand())
    end
    W.τ = PF.τ

    # Σ | μ', η', τ', ρ' per ultima: è il blocco più informativo, e nel verso inverso così si valuta condizionato ai valori correnti
    ν = sm_post_Σ!(SM, Distr, lab, g, W)
    modo_eval || sm_iw2_draw!(PF.Σ, ν, SM.Ψp)
    sm_set_Σ!(PF)
    lqΣ = sm_iw2_logpdf(PF, ν, SM.Ψp)

    lq_e = lqΣ + lqμ + lqη + lqτ


    # β
    sm_fill_Dβ!(SM, HS, k_var)
    sm_hess_β!(SM, x, lab, g, PL.β)
    lq_β = sm_pert_β!(SM, PL.β, PF.β, modo_eval)

    return (lq_e, lq_ρ, lq_β)
end

# OK
function sm_finale_split!(SM::SMJNState, Distr::Distr_STAP_Type, x::Vector{Vector{Float64}}, HS::HorseshoePrior,
                          h::Int64, l::Int64, r1::Int64, r2::Int64, modo_eval::Bool)::NTuple{4, Float64}
    """
    Scansione finale dello split: assegnazione in SM.lab_F dal lancio (SM.PL_h, SM.PL_l), poi parametri finali SM.PF_h, SM.PF_l.
    Ritorna (log q assegnazione, log q emissione, log q ρ, log q β).
    """
    lq_al = sm_alloca!(SM, Distr, x, SM.PL_h, SM.PL_l, r1, r2, SM.lab_F, modo_eval)
    e1, ρ1, b1 = sm_finale_stato!(SM, Distr, x, HS, SM.lab_F, 1, SM.PL_h, SM.PF_h, h, modo_eval)
    e2, ρ2, b2 = sm_finale_stato!(SM, Distr, x, HS, SM.lab_F, 2, SM.PL_l, SM.PF_l, l, modo_eval)
    return (lq_al, e1 + e2, ρ1 + ρ2, b1 + b2)
end

# OK
function sm_prior_stato!(Distr::Distr_STAP_Type, Cluster::GenCluster, SM::SMJNState, HS::HorseshoePrior, k::Int64)
    """
    Parametri di emissione e hazard dello stato k (appena disattivato) estratti dalla prior, con Cholesky cache.
    """
    rand!(Distr.prior_μ, Distr.μ[k])
    rand!(Distr.prior_η, Distr.η[k])
    sm_iw2_draw!(Distr.Σ[k], SM.ν0, SM.Ψ0)
    Distr.ρ[k] = rand_ρ_prior(Distr.prior_ρ)
    Distr.τ[k] = rand()
    sm_fill_Dβ!(SM, HS, k)
    for j in eachindex(Cluster.β[k])
        Cluster.β[k][j] = sqrt(SM.dβ[j]) * randn()
    end
    copy!(Distr.chol_Σ[k].factors, Distr.Σ[k])
    _, info = LAPACK.potrf!('U', Distr.chol_Σ[k].factors)
    info == 0 || error("sm_prior_stato!: Σ[$k] non definita positiva (info=$info)")
    Distr.logdet_Σ[k] = 2.0 * (log(Distr.chol_Σ[k].factors[1, 1]) + log(Distr.chol_Σ[k].factors[2, 2]))
    return nothing
end

# ---------------------------------------------------------------
# La mossa
# ---------------------------------------------------------------

# OK
function Split_and_Merge_JN!(Cluster::GenCluster, Distr::Distr_STAP_Type, SM::SMJNState, BD::BDState, HS::HorseshoePrior,
                             s_att::Vector{Int64}, s_acc::Vector{Int64}, s_imp::Vector{Int64},
                             m_att::Vector{Int64}, m_acc::Vector{Int64}, m_imp::Vector{Int64};
                             forza::Symbol = :no, solo_proposta::Bool = false) where {GenCluster<:ClusterObj}
    """
    Split-and-Merge di Jain-Neal (non coniugato) per SEQUENZE INTERE di ũ = (u_0, u_1, …, u_T).

    SPLIT (K -> K+1): h tra gli A(x) attivi con almeno 2 sequenze, l tra gli M-K inattivi; ancore r2 ∝ lunghezza (→ l), r1 uniforme tra le altre (→ h).
      Lancio dallo stato fuso (sm_lancio_split!), scansione finale con densità registrata: assegnazione delle sequenze, poi per h e l
      ρ (finestra + prior), Σ, μ, η, τ (full conditional), β (perturbazione N(β^L, κ² H^{-1})).
      α: per ogni origine o con uscite, w_o ~ Beta(n'_{o→h} + a_w, n'_{o→l} + a_w), a'_h = a + log w, a'_l = a + log(1-w),
         pendenze b'_h = b - (1-w)ε, b'_l = b + wε; se h esce: α_{h,l,0} ~ N(c_hl, s_hl²); se l esce: riga di l = riga di h + rumore, α_{l,h,0} ~ N(c_lh, s_hl²).
      Densità del merge inverso: lancio del merge dallo stato diviso proposto, valutazione dei parametri correnti di h.

    MERGE (K -> K-1): coppia ordinata (h sopravvissuto, l eliminato) tra le B(x) ammissibili (attive, occupate, mai adiacenti).
      Parametri fusi da lancio + scansione finale; α ricomposto (log-sum-exp, media pesata delle pendenze);
      densità dello split inverso: lancio dello split dallo stato fuso proposto, valutazione dello stato corrente.
      Se accettato, i parametri di l e i blocchi di α che lo split avrebbe proposto si ri-estraggono dalla prior.

    Le sequenze cambiano etichetta intere e h, l non sono adiacenti: i dwell-time non cambiano.
    Rapporto (split; il merge è l'inverso):
      T1 Δℓ + T2 log P_K(K+1)/P_K(K) + T3 log (K+1)/(M-K) + T4 log K/(K+1) + T5 prior dei parametri nuovi o cambiati
      + P1 log p_m(K+1)/p_s(K) + P2 log(M-K) + P3 log A(x)/B(x') + P4 log P_m(ancore)/P_s(ancore)
      - P5 log q(assegnazione) + P6 [log q_merge(θ_h) - log q_split(θ'_h, θ'_l)] + P7 ausiliari di α + J Σ_o -log(w_o(1-w_o)).
    """

    # Variabili di dimensione:
    K = Cluster.K
    M = Cluster.M
    T = length(Cluster.u)
    m = length(Cluster.z[1])

    # Entità strutturali:
    u          = Cluster.u
    u_0        = Cluster.u_0
    x          = Cluster.x
    z          = Cluster.z
    α          = Cluster.α
    idx_K      = Cluster.idx_K
    idx_K_prop = Cluster.idx_K_prop
    v_int      = BD.var_int
    d          = SM.dbg

    # Tipo di mossa
    p_split = sm_p_split(K, M, SM.p_s)
    if forza == :split
        p_split == 0.0 && return nothing
        do_split = true
    elseif forza == :merge
        p_split == 1.0 && return nothing
        do_split = false
    else
        do_split = rand() < p_split
    end

    # Sequenze di ũ corrente
    SM.u_ext[1] = u_0
    for t in 1:T
        SM.u_ext[t+1] = u[t]
    end
    sm_scan_runs!(SM, SM.u_ext)
    fill!(d, 0.0)

    h  = 0
    l  = 0
    r1 = 0
    r2 = 0

    if do_split

        # ==================================================================
        # SPLIT
        # ==================================================================
        s_att[1] += 1
        A = sm_n_split_ok(SM, idx_K)
        if A == 0
            s_imp[1] += 1
            return nothing
        end
        K_prop = K + 1

        # 1. h uniforme tra gli A(x) divisibili, l uniforme tra gli M-K inattivi
        r_k = rand(1:A)
        cnt = 0
        for j in 1:M
            if idx_K[j] && SM.n_seq_k[j] >= 2
                cnt += 1
                if cnt == r_k
                    h = j
                    break
                end
            end
        end
        r_l = rand(1:(M - K))
        cnt = 0
        for j in 1:M
            if !idx_K[j]
                cnt += 1
                if cnt == r_l
                    l = j
                    break
                end
            end
        end

        # Scale horseshoe locali di l: copia di quelle di h con rumore (HS aggiornato in place, ripristinato se si rifiuta)
        d[30], d[31] = sm_proponi_scale!(SM, HS, Cluster, h, l)

        # 2. Sequenze di h nell'ordine di ũ (tempi in u: indice su ũ meno 1)
        nR    = 0
        W_tot = 0
        for j in 1:SM.n_sq
            SM.sq_state[j] == h || continue
            nR += 1
            SM.r_a[nR] = SM.sq_start[j] - 1
            SM.r_b[nR] = SM.sq_end[j] - 1
            W_tot     += SM.r_b[nR] - SM.r_a[nR] + 1
        end
        SM.nR = nR

        # 3. Ancore: r2 ∝ lunghezza (va a l), r1 uniforme tra le altre (resta a h)
        U   = rand() * W_tot
        acc = 0
        for i in 1:nR
            acc += SM.r_b[i] - SM.r_a[i] + 1
            if U <= acc
                r2 = i
                break
            end
        end
        r2 == 0 && (r2 = nR)
        r1 = rand(1:(nR - 1))
        r1 >= r2 && (r1 += 1)
        len_r2   = SM.r_b[r2] - SM.r_a[r2] + 1
        lP_s_anc = log(len_r2) - log(W_tot) - log(nR - 1)

        # 4. Lancio e scansione finale dello split
        SM.ε_fin = max(SM.κ_ρ * Distr.ρ_ε[h], SM.ε_ρ_min)
        sm_load!(SM.Pc_h, Distr, Cluster, h)
        sm_lancio_split!(SM, Distr, x, HS, SM.Pc_h, h, l, r1, r2)
        lq_al, lq_e, lq_ρ, lq_β = sm_finale_split!(SM, Distr, x, HS, h, l, r1, r2, false)

        # 5. Percorso proposto: le sequenze con etichetta 2 passano a l
        copyto!(SM.u_prop, u)
        SM.u0_prop = u_0
        n_h_new = 0
        W_l_new = 0
        for i in 1:nR
            if SM.lab_F[i] == 2
                W_l_new += SM.r_b[i] - SM.r_a[i] + 1
                for t in SM.r_a[i]:SM.r_b[i]
                    t == 0 ? (SM.u0_prop = l) : (SM.u_prop[t] = l)
                end
            else
                n_h_new += 1
            end
        end
        lP_m_anc = -log(n_h_new) + log(len_r2) - log(W_l_new)

        # 6. Densità del merge inverso: lancio del merge dallo stato diviso proposto, valutazione dei parametri correnti di h
        sm_lancio_merge!(SM, Distr, x, HS, SM.PF_h, h)
        sm_copy!(SM.PF_m, SM.Pc_h)
        lqm_e, lqm_ρ, lqm_β = sm_finale_stato!(SM, Distr, x, HS, SM.lab, 0, SM.PL_m, SM.PF_m, h, true)

        # 7. B(x'): coppie fondibili nello stato proposto
        SM.u_ext[1] = SM.u0_prop
        for t in 1:T
            SM.u_ext[t+1] = SM.u_prop[t]
        end
        copyto!(idx_K_prop, idx_K)
        idx_K_prop[l] = true
        sm_scan_runs!(SM, SM.u_ext)
        B_prop = sm_n_merge_ok(SM, idx_K_prop)

        # 8. α: copia di sicurezza, verosimiglianza corrente delle uscite, divisione della massa
        # (ok nasce qui sotto: il controllo sulla densità della scansione finale in avanti viene subito dopo la sua inizializzazione)
        for k in 1:M
            copyto!(SM.α_bak[k], α[k])
        end
        scan_exits!(BD, u, u_0)
        ll_ω_curr = log_lik_exits(BD, u, u_0, α, z, idx_K)
        sm_conta_ingressi!(SM, u, u_0, SM.lab_F)
        h_esce, l_esce = sm_escono(SM, SM.lab_F, T)

        off_h = m * (h - 1)
        off_l = m * (l - 1)
        ok    = true
        # Scansione finale in avanti non definita (es. H non definita positiva in sm_pert_β!): mossa rifiutata, mai +Inf in log_α
        isfinite(lq_al + lq_e + lq_ρ + lq_β) || (ok = false)
        t_J   = 0.0
        for o in 1:M
            (idx_K[o] && o != h && o != l && BD.has_exit[o]) || continue
            dist_w = Beta(SM.n_oh[o] + SM.a_w, SM.n_ol[o] + SM.a_w)
            w      = rand(dist_w)
            if !(1e-12 < w < 1.0 - 1e-12)
                ok = false
                continue
            end
            a   = α[o][off_h + 1]
            a_h = a + log(w)
            a_l = a + log1p(-w)
            d[37] += logpdf_norm_1d(a_h, 0.0, v_int[h]) + logpdf_norm_1d(a_l, 0.0, v_int[l]) - logpdf_norm_1d(a, 0.0, v_int[h])
            d[41] -= logpdf(dist_w, w)
            t_J   += -log(w) - log1p(-w)
            α[o][off_h + 1] = a_h
            α[o][off_l + 1] = a_l
            for jj in 1:m-1
                b   = α[o][off_h + 1 + jj]
                ε   = SM.s_ε * randn()
                b_h = b - (1.0 - w) * ε
                b_l = b + w * ε
                v   = HS.var_α[o, jj]
                d[37] += logpdf_norm_1d(b_h, 0.0, v) + logpdf_norm_1d(b_l, 0.0, v) - logpdf_norm_1d(b, 0.0, v)
                d[41] -= logpdf_norm_1d(ε, 0.0, SM.s_ε^2)
                α[o][off_h + 1 + jj] = b_h
                α[o][off_l + 1 + jj] = b_l
            end
        end

        # Intercetta da h verso l, bassa (solo se h esce nel percorso diviso)
        if h_esce
            c_hl  = centro_α_hl(α[h], m, h, l, idx_K, BD.δ_hl)
            a_hl  = c_hl + BD.s_hl * randn()
            d[38] += logpdf_norm_1d(a_hl, 0.0, v_int[l])
            d[42] -= logpdf_norm_1d(a_hl, c_hl, BD.s_hl^2)
            α[h][off_l + 1] = a_hl
        end

        # Pendenze della riga di l verso ogni destinazione dalla prior con le scale nuove (rapporto prior/proposta = 1;
        # quelle verso le destinazioni attive diverse da h vengono poi sostituite dalla copia della riga di h)
        for j in 1:M
            j == l && continue
            off_j = m * (j - 1)
            for jj in 1:m-1
                α[l][off_j + 1 + jj] = sqrt(HS.var_α[l, jj]) * randn()
            end
        end

        # Riga di l = riga di h + rumore; intercetta da l verso h bassa (solo se l esce nel percorso diviso)
        if l_esce
            for j in 1:M
                (idx_K[j] && j != h && j != l) || continue
                off_j = m * (j - 1)
                for r in 1:m
                    e     = SM.s_row * randn()
                    v_new = α[h][off_j + r] + e
                    α[l][off_j + r] = v_new
                    d[39] += logpdf_norm_1d(v_new, 0.0, (r == 1) ? v_int[j] : HS.var_α[l, r-1])
                    d[43] -= logpdf_norm_1d(e, 0.0, SM.s_row^2)
                end
            end
            c_lh  = centro_α_hl(α[l], m, l, h, idx_K, BD.δ_hl)
            a_lh  = c_lh + BD.s_hl * randn()
            d[40] += logpdf_norm_1d(a_lh, 0.0, v_int[h])
            d[44] -= logpdf_norm_1d(a_lh, c_lh, BD.s_hl^2)
            α[l][off_h + 1] = a_lh
        end

        # 9. Verosimiglianza: emissioni e hazard sulle sequenze coinvolte, transizioni ω su tutte le uscite
        Δ_em = 0.0
        Δ_hz = 0.0
        for i in 1:nR
            Pn    = (SM.lab_F[i] == 1) ? SM.PF_h : SM.PF_l
            Δ_em += sm_ll_run_em(SM, Distr, i, Pn) - sm_ll_run_em(SM, Distr, i, SM.Pc_h)
            Δ_hz += sm_ll_run_hz(SM, x, i, Pn.β) - sm_ll_run_hz(SM, x, i, SM.Pc_h.β)
        end
        Δ_ω = ok ? log_lik_exits(BD, SM.u_prop, SM.u0_prop, α, z, idx_K_prop) - ll_ω_curr : -Inf

        # 10. Prior dei parametri di emissione e hazard
        pe_h, pr_h, pb_h = sm_lprior(SM, Distr, HS, SM.PF_h, h)
        pe_l, pr_l, pb_l = sm_lprior(SM, Distr, HS, SM.PF_l, l)
        pe_c, pr_c, pb_c = sm_lprior(SM, Distr, HS, SM.Pc_h, h)

        # 11. Termini del rapporto
        d[5]  = Δ_em
        d[6]  = Δ_hz
        d[7]  = Δ_ω
        d[8]  = pmf_prior_K(K_prop, Cluster.prior_K, flag_log=true) - pmf_prior_K(K, Cluster.prior_K, flag_log=true)
        d[9]  = log(K + 1) - log(M - K)
        d[10] = log(K) - log(K + 1)
        d[33] = pe_h + pe_l - pe_c
        d[34] = pr_h + pr_l - pr_c
        d[35] = pb_h + pb_l - pb_c
        d[36] = pb_l
        d[11] = d[33] + d[34] + d[35]
        d[12] = d[37] + d[38] + d[39] + d[40]
        d[13] = log(1.0 - sm_p_split(K_prop, M, SM.p_s)) - log(p_split)
        d[14] = log(M - K)
        d[15] = log(A) - log(B_prop)
        d[16] = lP_m_anc - lP_s_anc
        d[17] = -lq_al
        d[18] = lqm_e - lq_e
        d[19] = lqm_ρ - lq_ρ
        d[20] = lqm_β - lq_β
        d[21] = d[41] + d[42] + d[43] + d[44]
        d[22] = t_J

    else

        # ==================================================================
        # MERGE
        # ==================================================================
        m_att[1] += 1
        B = sm_n_merge_ok(SM, idx_K)
        if B == 0 || K < 3
            m_imp[1] += 1
            return nothing
        end
        K_prop = K - 1

        # 1. Coppia ordinata (h sopravvissuto, l eliminato) tra le B(x) ammissibili
        r_c = rand(1:B)
        cnt = 0
        for a in 1:M
            (idx_K[a] && SM.n_seq_k[a] >= 1) || continue
            for b in 1:M
                if b != a && idx_K[b] && SM.n_seq_k[b] >= 1 && !SM.adj[a, b]
                    cnt += 1
                    if cnt == r_c
                        h = a
                        l = b
                        break
                    end
                end
            end
            l != 0 && break
        end

        # 2. Sequenze di h e l nell'ordine di ũ, con l'etichetta corrente (1 = h, 2 = l): è lo stato che lo split inverso deve valutare
        nR    = 0
        n_h   = 0
        W_tot = 0
        W_l   = 0
        for j in 1:SM.n_sq
            s = SM.sq_state[j]
            (s == h || s == l) || continue
            nR += 1
            SM.r_a[nR]   = SM.sq_start[j] - 1
            SM.r_b[nR]   = SM.sq_end[j] - 1
            SM.lab_F[nR] = (s == h) ? 1 : 2
            len          = SM.r_b[nR] - SM.r_a[nR] + 1
            W_tot       += len
            if s == h
                n_h += 1
            else
                W_l += len
            end
        end
        SM.nR = nR

        # 3. Ancore come le sceglie il merge: r1 uniforme tra le sequenze di h, r2 ∝ lunghezza tra quelle di l
        r_h = rand(1:n_h)
        cnt = 0
        for i in 1:nR
            if SM.lab_F[i] == 1
                cnt += 1
                if cnt == r_h
                    r1 = i
                    break
                end
            end
        end
        U   = rand() * W_l
        acc = 0
        for i in 1:nR
            SM.lab_F[i] == 2 || continue
            acc += SM.r_b[i] - SM.r_a[i] + 1
            r2 = i
            U <= acc && break
        end
        len_r2   = SM.r_b[r2] - SM.r_a[r2] + 1
        lP_m_anc = -log(n_h) + log(len_r2) - log(W_l)
        lP_s_anc = log(len_r2) - log(W_tot) - log(nR - 1)

        # 4. Parametri fusi: lancio dal sopravvissuto e scansione finale su tutte le sequenze
        SM.ε_fin = max(SM.κ_ρ * Distr.ρ_ε[h], SM.ε_ρ_min)
        sm_load!(SM.Pc_h, Distr, Cluster, h)
        sm_load!(SM.Pc_l, Distr, Cluster, l)
        sm_lancio_merge!(SM, Distr, x, HS, SM.Pc_h, h)
        lqm_e, lqm_ρ, lqm_β = sm_finale_stato!(SM, Distr, x, HS, SM.lab, 0, SM.PL_m, SM.PF_m, h, false)

        # 5. Densità dello split inverso: lancio dallo stato fuso proposto, valutazione dello stato corrente (SM.lab_F, Pc_h, Pc_l)
        sm_lancio_split!(SM, Distr, x, HS, SM.PF_m, h, l, r1, r2)
        sm_copy!(SM.PF_h, SM.Pc_h)
        sm_copy!(SM.PF_l, SM.Pc_l)
        lq_al, lq_e, lq_ρ, lq_β = sm_finale_split!(SM, Distr, x, HS, h, l, r1, r2, true)

        # 6. Percorso proposto: ogni occorrenza di l (u_0 compreso) diventa h
        copyto!(SM.u_prop, u)
        SM.u0_prop = (u_0 == l) ? h : u_0
        for t in 1:T
            SM.u_prop[t] == l && (SM.u_prop[t] = h)
        end

        # 7. A(x'): stati divisibili nello stato fuso
        SM.u_ext[1] = SM.u0_prop
        for t in 1:T
            SM.u_ext[t+1] = SM.u_prop[t]
        end
        copyto!(idx_K_prop, idx_K)
        idx_K_prop[l] = false
        sm_scan_runs!(SM, SM.u_ext)
        A_prop = sm_n_split_ok(SM, idx_K_prop)

        # 8. α: copia di sicurezza, verosimiglianza corrente delle uscite, ricomposizione della massa (inversa dello split)
        for k in 1:M
            copyto!(SM.α_bak[k], α[k])
        end
        scan_exits!(BD, u, u_0)
        ll_ω_curr = log_lik_exits(BD, u, u_0, α, z, idx_K)
        sm_conta_ingressi!(SM, u, u_0, SM.lab_F)
        h_esce, l_esce = sm_escono(SM, SM.lab_F, T)

        off_h = m * (h - 1)
        off_l = m * (l - 1)
        ok    = true
        # Scansione finale in avanti non definita (es. H non definita positiva in sm_pert_β!): mossa rifiutata, mai +Inf in log_α
        isfinite(lqm_e + lqm_ρ + lqm_β) || (ok = false)
        t_J   = 0.0
        for o in 1:M
            (idx_K[o] && o != h && o != l && BD.has_exit[o]) || continue
            a_h = α[o][off_h + 1]
            a_l = α[o][off_l + 1]
            a   = log_sum_exp2(a_h, a_l)
            w   = exp(a_h - a)
            if !(1e-12 < w < 1.0 - 1e-12)
                ok = false
                continue
            end
            dist_w = Beta(SM.n_oh[o] + SM.a_w, SM.n_ol[o] + SM.a_w)
            d[37] += logpdf_norm_1d(a, 0.0, v_int[h]) - logpdf_norm_1d(a_h, 0.0, v_int[h]) - logpdf_norm_1d(a_l, 0.0, v_int[l])
            d[41] += logpdf(dist_w, w)
            t_J   += log(w) + log1p(-w)
            α[o][off_h + 1] = a
            for jj in 1:m-1
                b_h = α[o][off_h + 1 + jj]
                b_l = α[o][off_l + 1 + jj]
                ε   = b_l - b_h
                b   = w * b_h + (1.0 - w) * b_l
                v   = HS.var_α[o, jj]
                d[37] += logpdf_norm_1d(b, 0.0, v) - logpdf_norm_1d(b_h, 0.0, v) - logpdf_norm_1d(b_l, 0.0, v)
                d[41] += logpdf_norm_1d(ε, 0.0, SM.s_ε^2)
                α[o][off_h + 1 + jj] = b
            end
        end

        if h_esce
            c_hl  = centro_α_hl(α[h], m, h, l, idx_K, BD.δ_hl)
            a_hl  = α[h][off_l + 1]
            d[38] -= logpdf_norm_1d(a_hl, 0.0, v_int[l])
            d[42] += logpdf_norm_1d(a_hl, c_hl, BD.s_hl^2)
        end

        if l_esce
            for j in 1:M
                (idx_K[j] && j != h && j != l) || continue
                off_j = m * (j - 1)
                for r in 1:m
                    v_cur = α[l][off_j + r]
                    d[39] -= logpdf_norm_1d(v_cur, 0.0, (r == 1) ? v_int[j] : HS.var_α[l, r-1])
                    d[43] += logpdf_norm_1d(v_cur - α[h][off_j + r], 0.0, SM.s_row^2)
                end
            end
            c_lh  = centro_α_hl(α[l], m, l, h, idx_K, BD.δ_hl)
            a_lh  = α[l][off_h + 1]
            d[40] -= logpdf_norm_1d(a_lh, 0.0, v_int[h])
            d[44] += logpdf_norm_1d(a_lh, c_lh, BD.s_hl^2)
        end

        # Scale horseshoe di l: termini inversi della loro proposta nello split
        d[30], d[31] = sm_valuta_scale(SM, HS, h, l)

        # 9. Verosimiglianza
        Δ_em = 0.0
        Δ_hz = 0.0
        for i in 1:nR
            Pc    = (SM.lab_F[i] == 1) ? SM.Pc_h : SM.Pc_l
            Δ_em += sm_ll_run_em(SM, Distr, i, SM.PF_m) - sm_ll_run_em(SM, Distr, i, Pc)
            Δ_hz += sm_ll_run_hz(SM, x, i, SM.PF_m.β) - sm_ll_run_hz(SM, x, i, Pc.β)
        end
        Δ_ω = ok ? log_lik_exits(BD, SM.u_prop, SM.u0_prop, α, z, idx_K_prop) - ll_ω_curr : -Inf

        # 10. Prior
        pe_m, pr_m, pb_m = sm_lprior(SM, Distr, HS, SM.PF_m, h)
        pe_h, pr_h, pb_h = sm_lprior(SM, Distr, HS, SM.Pc_h, h)
        pe_l, pr_l, pb_l = sm_lprior(SM, Distr, HS, SM.Pc_l, l)

        # 11. Termini del rapporto (inversi di quelli dello split)
        d[5]  = Δ_em
        d[6]  = Δ_hz
        d[7]  = Δ_ω
        d[8]  = pmf_prior_K(K_prop, Cluster.prior_K, flag_log=true) - pmf_prior_K(K, Cluster.prior_K, flag_log=true)
        d[9]  = log(M - K_prop) - log(K)
        d[10] = log(K) - log(K_prop)
        d[33] = pe_m - pe_h - pe_l
        d[34] = pr_m - pr_h - pr_l
        d[35] = pb_m - pb_h - pb_l
        d[36] = -pb_l
        d[11] = d[33] + d[34] + d[35]
        d[12] = d[37] + d[38] + d[39] + d[40]
        d[13] = log(sm_p_split(K_prop, M, SM.p_s)) - log(1.0 - p_split)
        d[14] = -log(M - K_prop)
        d[15] = log(B) - log(A_prop)
        d[16] = lP_s_anc - lP_m_anc
        d[17] = lq_al
        d[18] = lq_e - lqm_e
        d[19] = lq_ρ - lqm_ρ
        d[20] = lq_β - lqm_β
        d[21] = d[41] + d[42] + d[43] + d[44]
        d[22] = t_J

    end

    # ==================================================================
    # PARTE COMUNE: rapporto MH e accettazione
    # ==================================================================
    log_α = d[30] + d[31]
    for c in 5:22
        log_α += d[c]
    end
    ok || (log_α = -Inf)
    accetta = ok && !solo_proposta && (log(rand()) < log_α)

    if accetta

        if do_split
            s_acc[1] += 1
            sm_store!(Distr, Cluster, h, SM.PF_h)
            sm_store!(Distr, Cluster, l, SM.PF_l)
            Distr.ρ_ε[l]      = Distr.ρ_ε[h]
            Distr.ρ_n_iter[l] = Distr.ρ_n_iter[h]
        else
            m_acc[1] += 1
            sm_store!(Distr, Cluster, h, SM.PF_m)

            # l torna inattivo: scale horseshoe, emissione, hazard e blocchi di α che lo split avrebbe proposto si ri-estraggono dalla prior
            sm_rigenera_scale!(HS, Cluster, l)
            sm_prior_stato!(Distr, Cluster, SM, HS, l)
            off_h = m * (h - 1)
            off_l = m * (l - 1)
            for o in 1:M
                (idx_K[o] && o != h && o != l && BD.has_exit[o]) || continue
                α[o][off_l + 1] = sqrt(v_int[l]) * randn()
                for jj in 1:m-1
                    α[o][off_l + 1 + jj] = sqrt(HS.var_α[o, jj]) * randn()
                end
            end
            h_esce, l_esce = sm_escono(SM, SM.lab_F, T)
            h_esce && (α[h][off_l + 1] = sqrt(v_int[l]) * randn())
            for j in 1:M
                j == l && continue
                off_j = m * (j - 1)
                for jj in 1:m-1
                    α[l][off_j + 1 + jj] = sqrt(HS.var_α[l, jj]) * randn()
                end
            end
            if l_esce
                for j in 1:M
                    (idx_K[j] && j != h && j != l) || continue
                    α[l][m * (j - 1) + 1] = sqrt(v_int[j]) * randn()
                end
                α[l][off_h + 1] = sqrt(v_int[h]) * randn()
            end
        end

        # Stati (u_0 compreso), componenti attive, N_k e sequenze (i dwell-time vengono ricalcolati ma restano uguali)
        copyto!(u, SM.u_prop)
        Cluster.u_0 = SM.u0_prop
        copyto!(idx_K, idx_K_prop)
        Cluster.K = K_prop
        update_x_Nk_and_sequences!(Cluster)

    else

        # Ripristino di α, delle scale horseshoe di l (solo split) e dell'insieme attivo proposto (Distr e β non sono stati toccati)
        for k in 1:M
            copyto!(α[k], SM.α_bak[k])
        end
        do_split && sm_ripristina_scale!(SM, HS, l)
        copyto!(idx_K_prop, idx_K)

    end

    return nothing
end