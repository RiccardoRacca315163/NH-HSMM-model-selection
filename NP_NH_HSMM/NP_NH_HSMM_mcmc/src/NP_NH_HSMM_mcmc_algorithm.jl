function hsmm_mcmc_model_STAP(
    Distr    :: Distr_STAP_Type,
    Cluster  :: GenCluster,
    Alg_α    :: AlgorithmObj,
    Alg_β    :: AlgorithmObj,
    HS       :: HorseshoePrior,
    PG_α     :: PGState_α,
    mcmc_par :: @NamedTuple{iter::Int64, burnin::Int64, thin::Int64} = (iter = 50_000, burnin = 40_000, thin = 10);
    SMJN     :: Union{Nothing, SMJNState} = nothing) where {GenCluster <: ClusterObj}

    # ---- Variabili di dimensione ----
    T  :: Int64 = length(Distr.y)
    p  :: Int64 = length(Distr.y[1])
    M  :: Int64 = Cluster.M
    l  :: Int64 = length(Cluster.β[1])
    m  :: Int64 = length(Cluster.α[1]) ÷ M
    E  :: Int64 = Cluster.E
    n_miss :: Int64 = length(Distr.ind_miss)
    n_miss_cov :: Int64 = length(Cluster.ind_miss_x) + length(Cluster.ind_miss_z)
    sample_to_save :: Int64 = floor(Int64, (mcmc_par.iter - mcmc_par.burnin) / mcmc_par.thin)

    # ---- Buffer di output preallocati ----

    # Parametri dell'emissione STAP
    μ_out    :: Array{Float64, 3} = zeros(Float64, p, M, sample_to_save)
    η_out    :: Array{Float64, 3} = zeros(Float64, p, M, sample_to_save)
    Σ_out    :: Array{Float64, 4} = zeros(Float64, p, p, M, sample_to_save)
    ρ_out    :: Array{Float64, 2} = zeros(Float64, M, sample_to_save)
    τ_out    :: Array{Float64, 2} = zeros(Float64, M, sample_to_save)
    φ0_out   :: Vector{Float64} = zeros(Float64, sample_to_save)   # φ0_out: traccia scalare dell'angolo pre-campionario (sostituisce il vecchio s0_out, p×sample_to_save)

    # Traiettoria ricostruita (include l'imputazione corrente delle osservazioni mancanti)
    y_out    :: Array{Float64, 3} = zeros(Float64, p, T, sample_to_save)

    # Processo latente NH-HSMM
    u_0_out         :: Vector{Int64}        = zeros(Int64, sample_to_save)
    u_out           :: Array{Int64, 2}      = zeros(Int64, T, sample_to_save)
    x_out           :: Array{Float64, 3}    = zeros(Float64, l, T, sample_to_save)
    z_out           :: Array{Float64, 3}    = zeros(Float64, m, T, sample_to_save)

    β_out           :: Array{Float64, 3}    = zeros(Float64, l, M, sample_to_save)
    α_out           :: Array{Float64, 4}    = zeros(Float64, m, M, M, sample_to_save)

    idx_K_out       :: Array{Bool, 2}       = zeros(Bool, M, sample_to_save)
    N_k_out         :: Array{Int64, 2}      = zeros(Int64, M, sample_to_save)
    K_out           :: Vector{Int64}        = zeros(Int64, sample_to_save)
    C_out           :: Vector{Int64}        = zeros(Int64, sample_to_save)

    τ_quadro_out    :: Array{Float64, 2}    = zeros(Float64, E, sample_to_save)

    thin_burnin :: Int64 = mcmc_par.burnin

    # Questi funzionano come dei "puntatori" ai tuoi contatori
    u_acc = [0]; u_att = [0]
    s_acc = [0]; s_att = [0]; s_acc_t = [0]
    m_acc = [0]; m_att = [0]; m_acc_t = [0]
    b_acc = [0]; b_att = [0]
    d_acc = [0]; d_att = [0]
    ρ_acc = [0]; ρ_att = [0]
    ρ_m_acc = [0]; ρ_m_att = [0]
    φ0_acc = [0]; φ0_att = [0]
    miss_acc = [0]; miss_att = [0]
    miss_cov_acc = [0]; miss_cov_att = [0]

    # Birth/Death di stati vuoti con divisione della massa di ingresso: stato preallocato
    BD = BDState(M; T = T, var_intercept_vec = PG_α.var_intercept)

    # Split-and-Merge di Jain-Neal per sequenze intere: stato preallocato (dal main se passato, altrimenti iperparametri di default) e contatori delle mosse impossibili
    SM_JN = (SMJN === nothing) ? SMJNState(Distr, Cluster, Alg_β) : SMJN

    # Blocco ρ: indice dei tempi per stato e log-verosimiglianze correnti in cache (preallocati, nessuna allocazione nel ciclo)
    RC_ρ = ρCacheState(length(Distr.μ), T)
    s_imp = [0]; m_imp = [0]

    println("Inizio MCMC (STAP-HMM)")

    timed_result = @timed for iMCMC in 1:sample_to_save
    step_order = collect(1:16)
        for _ in 1:thin_burnin

            for idx in step_order

                if idx == 1
                    # u e i parametri diversi da ρ sono fissi per tutto il blocco: indice dei tempi costruito una volta, cache invalidata
                    prepara_ρ_cache!(RC_ρ, Cluster.u, length(Distr.μ))
                    for _ in 1:50
                        att_ρ, acc_ρ = Metropolis_ρ_STAP!(Distr, Cluster, RC_ρ)
                        ρ_att[1] += att_ρ
                        ρ_acc[1] += acc_ρ
                        att_ρ_m, acc_ρ_m = Metropolis_ρ_mixture_STAP!(Distr, Cluster, RC_ρ)
                        ρ_m_att[1] += att_ρ_m
                        ρ_m_acc[1] += acc_ρ_m
                    end

                elseif idx == 2
                    Gibbs_Sampler_Σ_STAP!(Distr, Cluster)

                elseif idx == 3
                    Gibbs_Sampler_μ_STAP!(Distr, Cluster)

                elseif idx == 4
                    Gibbs_Sampler_η_STAP!(Distr, Cluster)

                elseif idx == 5
                    Gibbs_Sampler_τ_STAP!(Distr, Cluster)

                elseif idx == 6
                    φ0_att[1] += 1
                    φ0_acc[1] += Metropolis_φ0_STAP!(Distr, Cluster)

                elseif idx == 7
                    if n_miss > 0
                        for _ in 1:50
                            miss_att[1] += n_miss
                            miss_acc[1] += Metropolis_missing_obs!(Distr, Cluster)
                        end
                    end

                elseif idx == 8
                    if n_miss_cov > 0
                        for _ in 1:50
                            miss_cov_att[1] += n_miss_cov
                            miss_cov_acc[1] += Metropolis_missing_covariates!(Cluster)
                        end
                    end

                elseif idx == 9
                    AlgESS_β!(Cluster, Alg_β, HS)

                elseif idx == 10
                    Gibbs_Sampler_PG_α!(Cluster, PG_α, HS)
                    Gibbs_Sampler_livello_intercette_α!(Cluster, PG_α)
                    AlgESS_α!(Cluster, Alg_α, HS)

                elseif idx == 11
                    Gibbs_Sampler_Horseshoe!(Cluster, HS)

                elseif idx == 12
                    Metropolis_d1!(Cluster)

                elseif idx == 13
                    Gibbs_Sampler_u!(Cluster, Distr)

                elseif idx == 14
                    # for _ in 1:50
                        # Metropolis_u!(Cluster, Distr, u_acc, u_att)
                    # end

                elseif idx == 15
                    for _ in 1:SM_JN.n_att
                        Split_and_Merge_JN!(Cluster, Distr, SM_JN, BD, HS, s_att, s_acc, s_imp, m_att, m_acc, m_imp)
                    end

                elseif idx == 16
                    Birth_Death_empty!(Cluster, BD, b_att, b_acc, d_att, d_acc)
                end            
            end
            
            step_order = shuffle(1:16)

        end
        thin_burnin = mcmc_par.thin

        # ---- Salvataggio campione iMCMC ----
        @views begin

            for k in 1:M
                μ_out[:, k, iMCMC]    .= Distr.μ[k]
                η_out[:, k, iMCMC]    .= Distr.η[k]
                Σ_out[:, :, k, iMCMC] .= Distr.Σ[k]
                ρ_out[k, iMCMC]        = Distr.ρ[k]
                τ_out[k, iMCMC]        = Distr.τ[k]
            end

            φ0_out[iMCMC] = Distr.φ_prev[2]
            for i in 1:T
                y_out[:, i, iMCMC] .= Distr.y[i]
            end

            for k in 1:M
                β_out[:, k, iMCMC] .= Cluster.β[k]
                for h in 1:M
                    if h==k
                        continue
                    end

                    for j in 1:m
                        α_out[j, h, k, iMCMC] = Cluster.α[k][m*(h-1)+j]
                    end
                end
            end

            u_0_out[iMCMC]     = Cluster.u_0
            u_out[:, iMCMC]   .= Cluster.u
            for i in 1:T
                x_out[:, i, iMCMC] .= Cluster.x[i]
                z_out[:, i, iMCMC] .= Cluster.z[i]
            end

            idx_K_out[:, iMCMC] .= Cluster.idx_K
            N_k_out[:, iMCMC]   .= Cluster.N_k
            K_out[iMCMC]         = Cluster.K

            for i in 1:M
                if Cluster.N_k[i] > 0
                    C_out[iMCMC] += 1
                end
            end

            if l > 1 || m > 1
                τ_quadro_out[:, iMCMC] .= HS.τ_quadro
            end

            # Controllo rate di accettazione
            r_s = s_att[1] > 0 ? round(s_acc[1]/s_att[1]*100, digits=4) : 0.0
            r_m = m_att[1] > 0 ? round(m_acc[1]/m_att[1]*100, digits=4) : 0.0
            r_u = u_att[1] > 0 ? round(u_acc[1]/u_att[1]*100, digits=4) : 0.0

            r_s_t = s_acc[1] > 0 ? round(s_acc_t[1]/s_acc[1]*100, digits=4) : 0.0
            r_m_t = m_acc[1] > 0 ? round(m_acc_t[1]/m_acc[1]*100, digits=4) : 0.0

            r_φ0   = φ0_att[1] > 0   ? round(φ0_acc[1]/φ0_att[1]*100, digits=4)     : 0.0
            r_miss = miss_att[1] > 0 ? round(miss_acc[1]/miss_att[1]*100, digits=4) : 0.0
            r_miss_cov = miss_cov_att[1] > 0 ? round(miss_cov_acc[1]/miss_cov_att[1]*100, digits=4) : 0.0
            
            r_ρ      = ρ_att[1] > 0 ? round(ρ_acc[1]/ρ_att[1]*100, digits=4) : 0.0
            r_ρ_m      = ρ_m_att[1] > 0 ? round(ρ_m_acc[1]/ρ_m_att[1]*100, digits=4) : 0.0

            r_b = b_att[1] > 0 ? round(b_acc[1]/b_att[1]*100, digits=4) : 0.0
            r_d = d_att[1] > 0 ? round(d_acc[1]/d_att[1]*100, digits=4) : 0.0



            print("iMCMC: ", iMCMC, "   K: ", K_out[iMCMC], "   C: ", C_out[iMCMC], "   [")
            for (i, val) in enumerate(Cluster.N_k)
                print(val, i < length(Cluster.N_k) ? ", " : "")
            end
            println("]    Split: $r_s% ($(s_acc[1])/$(s_att[1]), imposs. $(s_imp[1])) | Merge: $r_m% ($(m_acc[1])/$(m_att[1]), imposs. $(m_imp[1])) | Birth: $r_b% ($(b_acc[1])/$(b_att[1])) | Death: $r_d% ($(d_acc[1])/$(d_att[1])) | u: $r_u% ($(u_acc[1])/$(u_att[1])) | ρ: $r_ρ% | ρ_m: $r_ρ_m% | φ_prev[2]: $r_φ0% | missing_obs: $r_miss% | missing_cov: $r_miss_cov%")

        end

    end

    alloc = timed_result.bytes  # byte allocati, equivalente a @allocated

    println(timed_result.time, " seconds, ", (timed_result.gcstats.malloc + timed_result.gcstats.poolalloc + timed_result.gcstats.bigalloc) / 1e3, " K allocations, ", timed_result.bytes / 1e9, " memory in GiB.")

    println("\n===== ALLOCAZIONI LOOP =====")
    println("Totale          : ", round(alloc / 1e9, digits=3), " GiB")
    println("Per iterazione  : ", round(alloc / sample_to_save / 1e3, digits=2), " KB")
    println("Per step MCMC   : ", round(alloc / sample_to_save / mcmc_par.thin / 1e3, digits=2), " KB  (thin=$(mcmc_par.thin))")

    return (
        μ               = μ_out,
        η               = η_out,
        Σ               = Σ_out,
        ρ               = ρ_out,
        τ               = τ_out,
        φ0              = φ0_out,
        y               = y_out,
        u               = u_out,
        u_0             = u_0_out,
        x               = x_out,
        z               = z_out,
        β               = β_out,
        α               = α_out,
        idx_K_out       = idx_K_out,
        N_k_out         = N_k_out,
        K_out           = K_out,
        C_out           = C_out,
        τ_quadro_out    = τ_quadro_out,
        r_Split         = s_att[1] > 0 ? s_acc[1] / s_att[1] * 100 : NaN,
        r_Merge         = m_att[1] > 0 ? m_acc[1] / m_att[1] * 100 : NaN,
        r_Birth         = b_att[1] > 0 ? b_acc[1] / b_att[1] * 100 : NaN,
        r_Death         = d_att[1] > 0 ? d_acc[1] / d_att[1] * 100 : NaN,
        r_Split_imp     = s_att[1] > 0 ? s_imp[1] / s_att[1] * 100 : NaN,
        r_Merge_imp     = m_att[1] > 0 ? m_imp[1] / m_att[1] * 100 : NaN,
        r_u_MH          = u_att[1] > 0 ? u_acc[1] / u_att[1] * 100 : NaN,
        r_ρ_MH          = ρ_att[1] > 0 ? (ρ_acc[1] / ρ_att[1] * 100) : NaN,
        r_φ0_MH         = φ0_att[1] > 0 ? φ0_acc[1] / φ0_att[1] * 100 : NaN,
        r_missing_MH    = miss_att[1] > 0 ? miss_acc[1] / miss_att[1] * 100 : NaN,
        r_missing_cov_MH = miss_cov_att[1] > 0 ? miss_cov_acc[1] / miss_cov_att[1] * 100 : NaN,
        time_s          = timed_result.time,
        alloc_K         = (timed_result.gcstats.malloc + timed_result.gcstats.poolalloc + timed_result.gcstats.bigalloc) / 1e3,
        memory_GiB      = timed_result.bytes / 1e9
    )

end