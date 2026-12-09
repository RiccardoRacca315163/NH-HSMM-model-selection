abstract type Distr_Obj end

abstract type ClusterObj end

mutable struct GenCluster <: ClusterObj
 
  # Entità strutturali
  u         :: Vector{Int64}                                # u: T-vettore degli stati latenti assegnati
  u_0       :: Int64                                        # u_0: stato pre-osservazione
  x         :: Vector{Vector{Float64}}                      # x: T-vettori di covariate di lunghezza l (per β, hazard)
  z         :: Vector{Vector{Float64}}                      # z: T-vettori di covariate di lunghezza m (per α, transizione)
  β         :: Vector{Vector{Float64}}                      # β: M-vettori di lunghezza l (coefficienti hazard)
  α         :: Vector{Vector{Float64}}                      # α: M-vettori di lunghezza m*M (coefficienti per le transizioni)
  e         :: Dict{String, Vector{Int64}}                  # e: Dizionario con due chiavi: (α, β) con valori, rispettivamente, due vettori di lunghezza m-1 ed l-1, con elementi ∈ {1, …, E} indicanti l'effetto della variabile di interesse posizionale del vettore.
  inv_e     :: Dict{Tuple{Int64,String}, Vector{Int64}}     # inv_e: Dizionario con chiavi: ( (1,"alpha"), (2, "alpha"), …, (E, "alpha"), (1, "beta"), (2, "beta"), …, (E, "beta") ) --> per chiave (e, "stringa") si ha come valore la lista di indici di "lettera" con effetto e.
  
  # Funzioni e probabilità:
  logprob   :: Vector{Vector{Float64}}                      # logprob: T-vettori delle log-prob non normalizzate per i M cluster
  prob_u_0  :: Vector{Float64}                              # prob_u_0: M-vettore per la posterior di u_0

  # Campi per le proposte:
  x_prop    :: Vector{Vector{Float64}}                      # x_prop: T-vettori di covariate di lunghezza l (per β, hazard) assegnati alla proposta
  u_prop    :: Vector{Int64}                                # u_prop: T-vettore degli stati latenti assegnati alla proposta

  # Campi per il filling delle covariate mancanti:
  link_z_to_x :: Vector{Int64}                 # link_z_to_x: m-vettore, link_z_to_x[i] = j (>0) se la colonna i di z coincide strutturalmente con la colonna j di x (z_t[i] ≡ x_t[j] ∀t); 0 se la colonna i è indipendente. La colonna 1 (intercetta) non è mai legata.
  ind_miss_x  :: Vector{Tuple{Int64,Int64}}    # ind_miss_x: lista compatta delle coppie (t, j) con x[t][j] mancante, j ∈ {3,…,l} (intercetta e dwell-time, j=1,2, non sono mai mancanti)
  ind_miss_z  :: Vector{Tuple{Int64,Int64}}    # ind_miss_z: lista compatta delle coppie (t, i) con z[t][i] mancante e indipendente da x (link_z_to_x[i] == 0), i ∈ {2,…,m} (intercetta, i=1, non è mai mancante)
  support_x   :: Vector{Vector{Float64}}       # support_x[j]: supporto ordinato crescente {x_s,j}_{s∈O_x,j} dei valori OSSERVATI della colonna j di x, j ∈ {3,…,l} (vuoto per j=1,2)
  support_z   :: Vector{Vector{Float64}}       # support_z[i]: supporto ordinato crescente {z_s,i}_{s∈O_z,i} dei valori OSSERVATI della colonna i di z, i ∈ {2,…,m} (vuoto per i=1 e per le colonne legate a x)
  rank_x      :: Vector{Int64}                 # rank_x: rango corrente (indice in support_x[j]) di ciascun elemento di ind_miss_x, stesso ordine/lunghezza
  rank_z      :: Vector{Int64}                 # rank_z: rango corrente (indice in support_z[i]) di ciascun elemento di ind_miss_z, stesso ordine/lunghezza

  # Campi per dimensione e cluster:
  M               :: Int64                  # M: numero massimo di componenti
  K               :: Int64                  # K: numero di cluster attualmente attivi
  E               :: Int64                  # E: numero di effetti
  N_k             :: Vector{Int64}          # N_k: M-vettore con il numero di osservazioni per componenti
  idx_K           :: Vector{Bool}           # idx_K: vettore M-dimensionale di valori booleani corrispondente alle componenti attivi (e.g. [true, false, true, false, false, ..., false] se solo le componenti 1 e 3 sono attive)
  idx_K_prop      :: Vector{Bool}           # idx_K_prop: vettore M-dimensionale di valori booleani corrispondente alle componenti attivi nella proposta (e.g. [true, false, true, false, false, ..., false] se solo le componenti 1 e 3 sono attive)

  # Campi per sequenze:
  seq_start :: Vector{Int64}                # seq_start: vettore (al più T dimensionale) che alloca i tempi di inizio delle sequenze
  seq_end   :: Vector{Int64}                # seq_end: vettore (al più T dimensionale) che alloca i tempi di fine delle sequenze
  seq_state :: Vector{Int64}                # seq_state: vettore (al più T dimensionale) che alloca il regime/stato in vigore nella sequenza
  n_seq_tot :: Int64                        # n_seq_tot: numero corrente di sequenze totali

  # Buffer:
  w_buf            :: Vector{Float64}       # w_buf: buffer per exp(logprob - max)
  g_buf            :: Vector{Float64}       # g_buf: buffer per campioni Gumbel
  logweights_buf   :: Vector{Float64}       # logweights_buf: buffer per log-pesi normalizzati
  cuts_buf         :: Vector{Int64}         # buffer per i punti di taglio nello Split (lunghezza T+1)
  u_ext            :: Vector{Int64}         # sequenza estesa corrente ũ = (u_0, u_1, …, u_T): u_ext[1] = u_0, u_ext[t+1] = u_t
  u_ext_prop       :: Vector{Int64}         # sequenza estesa proposta ũ* nello Split-and-Merge
  blk_val          :: Vector{Float64}       # blk_val: 4-vettore, memoizzazione del contributo del blocco [t+2, τ_t^+] nella FC di u_t (dipende da h solo tramite la coppia di indicatori (h == u_{t-1}, h == u_{t+1}))
  blk_ok           :: Vector{Bool}          # blk_ok: 4-vettore, flag "slot già calcolato" associati a blk_val, resettati ad ogni istante t

  # Distribuzione dei tagli:
  prior_K    :: Truncated{Geometric{Float64}, Discrete, Float64, Float64, Float64}
  dist_tagli :: Geometric{Float64}
 
  function GenCluster(
                  u        :: Vector{Int64},
                  u_0      :: Int64,
                  x        :: Vector{Vector{Float64}},
                  z        :: Vector{Vector{Float64}},
                  β        :: Vector{Vector{Float64}},
                  α        :: Vector{Vector{Float64}},
                  e        :: Dict{String, Vector{Int64}},
                  logprob  :: Vector{Vector{Float64}},
                  prob_u_0 :: Vector{Float64};
                  link_z_to_x :: Vector{Int64} = zeros(Int64, length(z[1])),   # default: nessuna colonna di z legata a x
                  idx_K_forced :: Vector{Bool} = zeros(Bool, length(β))
                  )
 
      M               :: Int64         = length(β)
      T               :: Int64         = length(u)
      N_k             :: Vector{Int64} = counts(u, 1:M)
      idx_K           :: Vector{Bool}  = zeros(Bool, M)
      idx_K_prop      :: Vector{Bool}  = zeros(Bool, M)
      l               :: Int64         = length(β[1])
      m               :: Int64         = length(z[1])
      
      dist_tagli = Geometric(0.5)
      prior_K = truncated(Geometric(0.5), 1, M)
      
      # Inizializzazione delle entità per le componenti attive
      K::Int64 = 0
      for k in 1:M
          if N_k[k] > 0 || idx_K_forced[k]
              K += 1
              idx_K[k] = true
              idx_K_prop[k] = true
          end
      end

      # Costruzione di inv_e (inversa di e)
      E     :: Int64 = max(maximum(e["beta"]), maximum(e["alpha"]))
      inv_e :: Dict{Tuple{Int64,String}, Vector{Int64}} = Dict{Tuple{Int64,String}, Vector{Int64}}()
      invert_e!(e, E, inv_e)

      # Serve per allocare le sequenze: nel caso peggiore ogni istante è una sequenza distinta
      seq_start = zeros(Int64, T)
      seq_end   = zeros(Int64, T)
      seq_state = zeros(Int64, T)
      n_seq_tot = 0
      
      jj = 0
      ii = 1
      while ii <= T
          jj += 1
          seq_start[jj] = ii
          seq_state[jj] = u[ii]
          while ii <= T && u[ii] == seq_state[jj]
              ii += 1
          end
          seq_end[jj] = ii - 1
      end
      n_seq_tot = jj

      # Covariates
      ind_miss_x :: Vector{Tuple{Int64,Int64}} = Tuple{Int64,Int64}[]
      ind_miss_z :: Vector{Tuple{Int64,Int64}} = Tuple{Int64,Int64}[]
      support_x  :: Vector{Vector{Float64}}    = [Float64[] for _ in 1:l]
      support_z  :: Vector{Vector{Float64}}    = [Float64[] for _ in 1:m]
      rank_x     :: Vector{Int64}              = Int64[]
      rank_z     :: Vector{Int64}              = Int64[]
      init_missing_covariates!(x, z, l, m, T, link_z_to_x, ind_miss_x, ind_miss_z, support_x, support_z, rank_x, rank_z)

      u_prop    = copy(u)       # copy è sufficiente perché u_prop è un vettore di entità immutable.
      x_prop    = deepcopy(x)   # qua serve deepcopy invece, per il motivo opposto.
      
      for i in 1:T
        for j in 1:l
          x_prop[i][j] = x[i][j]
        end
      end

      w_buf             = zeros(Float64, M)
      g_buf             = zeros(Float64, M)
      logweights_buf    = zeros(Float64, M)
      cuts_buf          = zeros(Int64, T + 1)
      u_ext             = zeros(Int64, T + 1)
      u_ext_prop        = zeros(Int64, T + 1)
      blk_val           = zeros(Float64, 4)
      blk_ok            = zeros(Bool, 4)
 
      new(u, u_0, x, z, β, α, e, inv_e, logprob, prob_u_0, x_prop, u_prop, link_z_to_x, ind_miss_x, ind_miss_z, support_x, support_z, rank_x, rank_z, M, K, E, N_k, idx_K, idx_K_prop, seq_start, seq_end, seq_state, n_seq_tot, w_buf, g_buf, logweights_buf, cuts_buf, u_ext, u_ext_prop, blk_val, blk_ok, prior_K, dist_tagli)
  end
end

abstract type AlgorithmObj end

mutable struct AlgESS{TypeDistr_η<:ContinuousMultivariateDistribution} <: AlgorithmObj

  η_prop::Vector{Float64}                     # v.a. proposta
  ι::Vector{Float64}                          # v.a. che definisce l'ellisse.
  log_y::Float64                              # Soglia.
  log_Lf::Float64                             # log_Lf
  prob_term::Union{Vector{Float64}, Nothing}  # Vettore delle probabilità per il calcolo della log-likelihood.
  prior_η::TypeDistr_η                        # Distribuzione a priori di η.
  θ::Float64                                  # Angolo campionato.
  θ_min::Float64                              # Angolo minimo dell'intervallo.
  θ_max::Float64                              # Angolo massimo dell'intervallo.

  function AlgESS(η_prop::Vector{Float64},
            ι::Vector{Float64},
            log_y::Float64,
            log_Lf::Float64,
            prob_term::Union{Vector{Float64}, Nothing},
            prior_η::TypeDistr_η,
            θ::Float64,
            θ_min::Float64,
            θ_max::Float64
            ) where {TypeDistr_η<:ContinuousMultivariateDistribution} 
    new{TypeDistr_η}(η_prop, ι, log_y, log_Lf, prob_term, prior_η, θ, θ_min, θ_max)
  end

end

# ================================================================
# HORSESHOE PRIOR
# ================================================================

mutable struct HorseshoePrior

  λ_quadro    :: Matrix{Float64}  # M x (l-1)
  v           :: Matrix{Float64}  # M x (l-1)
  ζ_quadro    :: Matrix{Float64}  # M x (m-1)
  ξ           :: Matrix{Float64}  # M x (m-1)

  τ_quadro    :: Vector{Float64}  # E
  Χ           :: Vector{Float64}  # E

  var_β       :: Matrix{Float64}  # M x (l-1)
  var_α       :: Matrix{Float64}  # M x (m-1)

  function HorseshoePrior(M::Int64, l::Int64, m::Int64, E::Int64)
    
    # Inizializzazione a 1 → prior horseshoe non-informativa all'avvio
    λ_quadro    = ones(Float64, M, l-1)
    v           = ones(Float64, M, l-1)
    
    ζ_quadro    = ones(Float64, M, m-1)
    ξ           = ones(Float64, M, m-1)

    τ_quadro    = ones(Float64, E)
    Χ           = ones(Float64, E)

    var_β       = ones(Float64, M, l-1)
    var_α       = ones(Float64, M, m-1)
    
    new(λ_quadro, v, ζ_quadro, ξ, τ_quadro, Χ, var_β, var_α)
  
  end

end

# ================================================================
# STAP-HMM (ANIMAL MOVEMENT: Step-and-Turn with Attractive Point)
# ================================================================

struct ρ_Prior

  w0     :: Float64     # w0:     massa puntuale su ρ_k = 0 (BRW puro)
  w1     :: Float64     # w1:     coefficiente della componente Uniforme(0,1) nell'immagine
  w_at_1 :: Float64     # w_at_1: massa puntuale su ρ_k = 1 (CRW puro) -> pari a 1 - w0 - w1
  c0     :: Float64     # c0:     ampiezza dell'inflazione del supporto della PROPOSTA: [-c0, 0] e [1, 1+c0] sono le fasce da cui si arrotonda agli atomi 0 e 1 (cfr. §11.1 del PDF, dove c0 = 0.1). NON modifica la prior, che resta la mista di Remark 2.

  function ρ_Prior(w0::Float64, w1::Float64; c0::Float64 = 0.025)
    if w0 < 0.0 || w1 < 0.0 || (w0 + w1) > 1.0
      error("ρ_Prior: pesi non validi (w0=$w0, w1=$w1)")
    end
    if c0 <= 0.0
      error("ρ_Prior: c0 deve essere positivo (c0=$c0)")
    end
    new(w0, w1, 1.0 - w0 - w1, c0)
  end

end

mutable struct AM_State

  mean      :: Vector{Float64}   # mean: media corrente (running mean) µ_i della catena adattiva
  cov       :: Matrix{Float64}   # cov: covarianza corrente (running covariance) Σ_i della catena adattiva
  log_λ     :: Float64           # log_λ: log-scala corrente log(λ_i) (target di accettazione α*)
  chol_prop :: Matrix{Float64}   # chol_prop: fattore "sqrt" (Cholesky inferiore) della proposta corrente √λ_i·Σ_i, ricalcolato ad ogni iterazione e riusato per campionare Y_{i+1} = X_i + chol_prop*z, z~N(0,I), senza allocare
  n_iter    :: Int64             # n_iter: contatore di iterazioni (serve per il passo di adattamento γ_{i+1} = 1/n_iter)
  prop_buf  :: Vector{Float64}   # prop_buf: buffer p-dim per la proposta Y_{i+1}
  diff_buf  :: Vector{Float64}   # diff_buf: buffer p-dim per (X_{i+1} - mean_i) nell'update della covarianza
  target_acc:: Float64           # target_acc: tasso di accettazione obiettivo α* (tipicamente 0.234 per random-walk multivariato, Andrieu & Thoms 2008)

  function AM_State(p::Int64; λ0::Float64=1.0, target_acc::Float64=0.234)
    mean      = zeros(Float64, p)
    cov       = Matrix{Float64}(I, p, p)
    log_λ     = log(λ0)
    chol_prop = Matrix{Float64}(I, p, p)
    n_iter    = 0
    prop_buf  = zeros(Float64, p)
    diff_buf  = zeros(Float64, p)
    new(mean, cov, log_λ, chol_prop, n_iter, prop_buf, diff_buf, target_acc)
  end
end

abstract type Distr_Obj_STAP <: Distr_Obj end

mutable struct Distr_STAP_Type{TypeDistrMu<:ContinuousMultivariateDistribution, TypeDistrSigma<:ContinuousMatrixDistribution, TypeDistrEta<:ContinuousMultivariateDistribution} <: Distr_Obj_STAP

  # Entità strutturali: dati e dominio
  y             :: Vector{Vector{Float64}}   # y: T-vettori di osservazione (posizioni s_t), p=2. Gli slot t ∈ 𝓜 sono PARAMETRI, aggiornati in-place dal sampler.
  φ_prev        :: Vector{Float64}           # φ_prev[t] = φ_{t-2} (bearing angle tra s_{t-2} ed s_{t-1}), usato per l'emissione di s_t (governata da u_{t-1}), t=2,…,T. φ_prev[1] non è utilizzato (placeholder). φ_prev[2] coincide SEMPRE con φ_prev[2] (cfr. sotto). NB: la cache è INDIPENDENTE dalla convenzione sullo stato, perché dipende solo dalle posizioni.
  idx_miss      :: Vector{Bool}              # idx_miss[t] = true se l'osservazione al tempo t è mancante (t ∈ 𝓜)
  ind_miss      :: Vector{Int64}             # Lista compatta degli indici t ∈ 𝓜 (stesso ordine di AM_miss)
  D_lower       :: Vector{Float64}           # Estremo inferiore del dominio spaziale D (box), per l'indicatrice 1_D(·) nel Metropolis delle s_t mancanti
  D_upper       :: Vector{Float64}           # Estremo superiore del dominio spaziale D (box)

  # Parametri dell'emissione STAP, per stato k = 1,…,M
  μ             :: Vector{Vector{Float64}}   # μ_k: attrattore (BRW), p-vettore
  η             :: Vector{Vector{Float64}}   # η_k: vettore di direzione persistente (CRW), p-vettore
  Σ             :: Vector{Matrix{Float64}}   # Σ_k: covarianza di base (non ruotata), pxp
  ρ             :: Vector{Float64}           # ρ_k: parametro ∈ [0, 1] che definisce la natura del RW, se BRW, CRW o BCRW
  τ             :: Vector{Float64}           # τ_k: forza di attrazione, τ_k ∈ (0,1)

  # Priors
  prior_μ       :: TypeDistrMu               # prior_μ: prior a-priori di μ_k, N(μ_0, Λ_μ)
  prior_Σ       :: TypeDistrSigma            # prior_Σ: prior a-priori di Σ_k, IW(Ψ_0, ν_0)
  prior_η       :: TypeDistrEta              # prior_η: prior a-priori di η_k, N(η_0, Λ_η)
  prior_ρ       :: ρ_Prior                   # prior_ρ: prior mista di ρ_k (atomi + Uniforme continua)
  prior_τ       :: Uniform{Float64}          # prior_τ: Uniform(0,1), fissa (salvata per coerenza di stile con le altre prior)

  inv_Λ_0_μ     :: Matrix{Float64}           # inv_Λ_0_μ: inversa della varianza a priori di μ (Λ_μ^{-1})
  inv_Λ_0_η     :: Matrix{Float64}           # inv_Λ_0_η: inversa della varianza a priori di η (Λ_η^{-1})
  inv_Λ_0_μ_μ0  :: Vector{Float64}           # inv_Λ_0_μ_μ0: Λ_μ^{-1} * μ_0, precalcolato
  inv_Λ_0_η_η0  :: Vector{Float64}           # inv_Λ_0_η_η0: Λ_η^{-1} * η_0, precalcolato

  # Buffer per la FC di μ_k (Normale multivariata): accumulo di (1.a)_t, (1.V)_t sui tempi di emissione di k, cioè {t ∈ 2:T : u_{t-1}=k}
  V_inv_μ       :: Matrix{Float64}           # V_inv_μ: precisione a-posteriori corrente per μ_k, pxp
  M_μ           :: Vector{Float64}           # M_μ: vettore "h" a-posteriori corrente per μ_k, p-dim

  # Buffer per la FC di η_k (Normale multivariata)
  V_inv_η       :: Matrix{Float64}           # V_inv_η: precisione a-posteriori corrente per η_k, pxp
  M_η           :: Vector{Float64}           # M_η: vettore "h" a-posteriori corrente per η_k, p-dim

  # Buffer per la FC di Σ_k (Inverse-Wishart)
  Ψ_data        :: Vector{Matrix{Float64}}   # Ψ_data: M matrici pxp, accumulo di Rᵀ(ρ_k φ_{t-2})(1.a)_t(1.a)_tᵀR(ρ_k φ_{t-2}) sui tempi di emissione di k, cioè {t ∈ 2:T : u_{t-1}=k}
  Ψ_posterior   :: Matrix{Float64}           # Ψ_posterior: buffer per Ψ_0 + Ψ_data[k] (somma element-wise, zero-alloc)
  N_k_emit      :: Vector{Int64}             # N_k_emit: conteggio di t ∈ {2,…,T} con u_{t-1}=k, i.e. il numero di emissioni EFFETTIVAMENTE governate dal regime k (≠ Cluster.N_k, che conta le occorrenze di k in u su 1:T, incluso t=T che non emette nulla); usato nei gradi di libertà della IW di Σ_k

  # Buffer generici, riusati nelle FC di μ_k, η_k, τ_k, Σ_k (evitano allocazioni nel loop sui tempi di emissione di k)
  a_buf         :: Vector{Float64}           # a_buf: buffer p-dim per il residuo (1.a)_t corrente
  Vt_buf        :: Matrix{Float64}           # Vt_buf: buffer pxp per (1.V)_t = R(ρ_k φ_{t-2}) Σ_k^{-1} R(ρ_k φ_{t-2})ᵀ corrente
  diff_rot      :: Vector{Float64}           # diff_rot: buffer p-dim per il residuo RUOTATO Rᵀ(ρ_k φ_{t-2})(1.a)_t (usato nella logpdf e nella FC di Σ_k)
  tmp_p         :: Vector{Float64}           # tmp_p: scratch p-dim generico
  tmp_pp        :: Matrix{Float64}           # tmp_pp: scratch pxp generico
  zero_p        :: Vector{Float64}           # zero_p: vettore nullo p-dim COSTANTE (mai modificato), usato per "silenziare" μ_k oppure η_k nella formula di stap_mean_residual! quando si calcola il residuo parziale per la FC dell'altro parametro (μ_k, η_k, τ_k)

  # Cholesky cache:
  chol_Σ        :: Vector{Cholesky{Float64, Matrix{Float64}}}   # M fattori di Cholesky di Σ[k]
  logdet_Σ      :: Vector{Float64}                              # M log-determinanti log|Σ[k]|
  lpdf_scratch  :: Vector{Float64}                              # scratch p-dim per logpdf zero-alloc (residuo ruotato)

  # Adaptive Metropolis per le osservazioni mancanti {s_t}_{t∈𝓜}
  AM_miss       :: Vector{AM_State}                      # stati adattivi per ciascun t ∈ 𝓜 (stesso ordine di ind_miss)

  # Metropolis adattivo su ρ_k
  ρ_ε           :: Vector{Float64}           # ρ_ε: M-vettore, semi-ampiezza corrente ε_n della proposta uniforme troncata di ρ_k (adattata sulla scala log verso il tasso di accettazione 0.44)
  ρ_n_iter      :: Vector{Int64}             # ρ_n_iter: M-vettore, contatore n di iterazioni per cluster (passo di adattamento γ_{n+1} = A/(B+n+1), A=500, B=1000)

  # Variabile scalare φ_prev[2] e relativa catena adattiva
  φ0_mean       :: Float64                   # φ0_mean: media corrente (running mean) della catena adattiva di φ_prev[2]
  φ0_var        :: Float64                   # φ0_var: varianza corrente (running variance) della catena adattiva di φ_prev[2]
  φ0_log_λ      :: Float64                   # φ0_log_λ: log-scala corrente (target di accettazione 0.44)
  φ0_n_iter     :: Int64                     # φ0_n_iter: contatore di iterazioni (passo di adattamento γ=1/φ0_n_iter)

  function Distr_STAP_Type(
                        y        :: Vector{Vector{Float64}},
                        idx_miss :: Vector{Bool},
                        μ        :: Vector{Vector{Float64}},
                        η        :: Vector{Vector{Float64}},
                        Σ        :: Vector{Matrix{Float64}},
                        ρ        :: Vector{Float64},
                        τ        :: Vector{Float64},
                        prior_μ  :: TypeDistrMu,
                        prior_Σ  :: TypeDistrSigma,
                        prior_η  :: TypeDistrEta,
                        prior_ρ  :: ρ_Prior,
                        D_lower  :: Vector{Float64},
                        D_upper  :: Vector{Float64},
                        ) where {TypeDistrMu<:ContinuousMultivariateDistribution, TypeDistrSigma<:ContinuousMatrixDistribution, TypeDistrEta<:ContinuousMultivariateDistribution}

      # Variabili dimensionali:
      p :: Int64 = length(y[1])
      M :: Int64 = length(μ)
      T :: Int64 = length(y)

      # Prior fissa su τ_k:
      prior_τ :: Uniform{Float64} = Uniform(0.0, 1.0)

      # Inverse delle varianze prior di μ e η
      inv_Λ_0_μ = chol_inverse(params(prior_μ)[2])
      inv_Λ_0_η = chol_inverse(params(prior_η)[2])

      inv_Λ_0_μ_μ0 :: Vector{Float64} = zeros(Float64, p)
      inv_Λ_0_η_η0 :: Vector{Float64} = zeros(Float64, p)

      mul!(inv_Λ_0_μ_μ0, inv_Λ_0_μ, params(prior_μ)[1])
      mul!(inv_Λ_0_η_η0, inv_Λ_0_η, params(prior_η)[1])

      # Indici delle osservazioni mancanti:
      ind_miss :: Vector{Int64} = findall(idx_miss)
      @assert !(length(idx_miss) >= 1 && idx_miss[1]) "Distr_STAP_Type: s_1 (y[1]) deve essere sempre osservato; il modello non prevede più un parametro s_0 di riserva."

      # φ_prev[2] angolo pre-campionario: si inizializza con un draw dalla sua prior Uniforme(-π, π). Non serve più alcuna posizione s0 per bootstrapparlo.
      φ_prev :: Vector{Float64} = zeros(Float64, T)
      if T >= 2
        φ_prev[2] = (2π*rand() - π)
      end
      for t in 3:T
        φ_prev[t] = atan(y[t-1][2] - y[t-2][2], y[t-1][1] - y[t-2][1])
      end

      φ0_mean   :: Float64 = φ_prev[2]
      φ0_var    :: Float64 = 1.0
      φ0_log_λ  :: Float64 = 0.0
      φ0_n_iter :: Int64   = 0

      # Buffer per le FC di μ_k, η_k, Σ_k:
      V_inv_μ :: Matrix{Float64} = zeros(Float64, p, p)
      M_μ     :: Vector{Float64} = zeros(Float64, p)
      V_inv_η :: Matrix{Float64} = zeros(Float64, p, p)
      M_η     :: Vector{Float64} = zeros(Float64, p)

      Ψ_data      :: Vector{Matrix{Float64}} = [zeros(Float64, p, p) for _ in 1:M]
      Ψ_posterior :: Matrix{Float64}         = zeros(Float64, p, p)
      N_k_emit    :: Vector{Int64}           = zeros(Int64, M)

      a_buf    :: Vector{Float64} = zeros(Float64, p)
      Vt_buf   :: Matrix{Float64} = zeros(Float64, p, p)
      diff_rot :: Vector{Float64} = zeros(Float64, p)
      tmp_p    :: Vector{Float64} = zeros(Float64, p)
      tmp_pp   :: Matrix{Float64} = zeros(Float64, p, p)
      zero_p   :: Vector{Float64} = zeros(Float64, p)

      # Cholesky cache:
      chol_Σ       = [cholesky(Symmetric(Σ[k])) for k in 1:M]
      logdet_Σ     = [logdet(chol_Σ[k]) for k in 1:M]
      lpdf_scratch = zeros(Float64, p)

      # Adaptive Metropolis: uno stato per ciascuna osservazione mancante
      AM_miss :: Vector{AM_State} = [AM_State(p) for _ in 1:length(ind_miss)]

      # Stato adattivo del Metropolis su ρ: ε iniziale pari a metà del supporto esteso.
      ρ_ε      :: Vector{Float64} = fill(0.5 * (1.0 + 2.0 * prior_ρ.c0), M)
      ρ_n_iter :: Vector{Int64}   = zeros(Int64, M)

      new{TypeDistrMu, TypeDistrSigma, TypeDistrEta}(
            y, φ_prev, idx_miss, ind_miss, D_lower, D_upper,
            μ, η, Σ, ρ, τ,
            prior_μ, prior_Σ, prior_η, prior_ρ, prior_τ,
            inv_Λ_0_μ, inv_Λ_0_η, inv_Λ_0_μ_μ0, inv_Λ_0_η_η0,
            V_inv_μ, M_μ, V_inv_η, M_η,
            Ψ_data, Ψ_posterior, N_k_emit,
            a_buf, Vt_buf, diff_rot, tmp_p, tmp_pp, zero_p,
            chol_Σ, logdet_Σ, lpdf_scratch,
            AM_miss,
            ρ_ε, ρ_n_iter,
            φ0_mean, φ0_var, φ0_log_λ, φ0_n_iter)
  end

end

# ---------------------------------------------------------------
# PGState_α
# ---------------------------------------------------------------

mutable struct PGState_α

    # ---- Indici e destinazioni di T_h (istanti di uscita dal regime h) ----
    t_Th  :: Vector{Int64}
    dest  :: Vector{Int64}
    n_Th  :: Int64

    Z_Th  :: Matrix{Float64}

    inner_buf :: Matrix{Float64}

    ω_buf :: Vector{Float64}
    ỹ_buf :: Vector{Float64}

    ZtΩZ  :: Matrix{Float64}
    ZtΩỹ  :: Vector{Float64}

    Chol_buf :: Matrix{Float64}
    μ_post :: Vector{Float64}
    var_intercept :: Vector{Float64}

    function PGState_α(M::Int64, m::Int64, T::Int64; var_intercept_vec::Vector{Float64} = ones(Float64, M))
        new(
            zeros(Int64,   T),
            zeros(Int64,   T),
            0,
            zeros(Float64, m, T),
            zeros(Float64, M, T),
            zeros(Float64, T),
            zeros(Float64, T),
            zeros(Float64, m, m),
            zeros(Float64, m),
            zeros(Float64, m, m),
            zeros(Float64, m),
            copy(var_intercept_vec),
        )
    end

end

# OK
struct BDState
    has_exit :: Vector{Bool}       # has_exit[o]: il percorso ũ esce almeno una volta da o
    n_in     :: Vector{Float64}    # n_in[o]: ingressi in h da o (h = donatore corrente)
    e_in     :: Vector{Float64}    # e_in[k]: ingressi totali in k lungo ũ (pesi del donatore)
    t_exit   :: Vector{Int64}      # tempi t delle uscite (u_{t-1} ≠ u_t): validi i primi n_exit[1]
    n_exit   :: Vector{Int64}      # n_exit[1]: numero di uscite lungo ũ
    peso_h   :: Vector{Float64}    # pesi non normalizzati del donatore
    old_h    :: Vector{Float64}    # intercette α_{o,h,0} prima della mossa
    old_l    :: Vector{Float64}    # intercette α_{o,l,0} prima della mossa
    var_int  :: Vector{Float64}    # varianze a priori delle intercette, per destinazione
    b_w      :: Float64            # secondo parametro della Beta di w_o
    δ_hl     :: Float64            # distanza del centro di α_{h,l,0} sotto il log-sum-exp (positiva)
    s_hl     :: Float64            # deviazione standard della proposta di α_{h,l,0}
    γ_h      :: Float64            # pesi del donatore π_h ∝ (1 + e_in[h])^(-γ_h); 0 = uniforme
end

function BDState(M::Int64; T::Int64 = 0, var_intercept_vec::Vector{Float64} = fill(9.0, M), b_w::Float64 = 1.0, δ_hl::Float64 = 6.0, s_hl::Float64 = 1.0, γ_h::Float64 = 1.0)
    return BDState(zeros(Bool, M), zeros(Float64, M), zeros(Float64, M), zeros(Int64, T), zeros(Int64, 1), zeros(Float64, M),
                   zeros(Float64, M), zeros(Float64, M), copy(var_intercept_vec), b_w, δ_hl, s_hl, γ_h)
end

# ================================================================
# SPLIT-AND-MERGE DI JAIN-NEAL PER SEQUENZE INTERE
# ================================================================

# Pacchetto dei parametri di UNO stato (emissione STAP + hazard), usato dalla mossa senza toccare Distr/Cluster finché non si accetta
mutable struct ParSTAP
    μ  :: Vector{Float64}     # attrattore, 2-vettore
    η  :: Vector{Float64}     # direzione persistente, 2-vettore
    Σ  :: Matrix{Float64}     # covarianza di base, 2x2
    Σi :: Matrix{Float64}     # Σ^{-1}, 2x2 (aggiornata da sm_set_Σ!)
    ld :: Float64             # log|Σ| (aggiornato da sm_set_Σ!)
    ρ  :: Float64             # parametro BRW/CRW ∈ [0, 1]
    τ  :: Float64             # forza di attrazione ∈ (0, 1)
    β  :: Vector{Float64}     # coefficienti dell'hazard, l-vettore
end

ParSTAP(l::Int64) = ParSTAP(zeros(Float64, 2), zeros(Float64, 2), Matrix{Float64}(I, 2, 2), Matrix{Float64}(I, 2, 2), 0.0, 0.5, 0.5, zeros(Float64, l))

mutable struct SMJNState

    # ---- Sequenze massimali di ũ = (u_0, u_1, …, u_T): indici su ũ (1 = u_0, t+1 = u_t) ----
    sq_start :: Vector{Int64}           # inizio di ciascuna sequenza
    sq_end   :: Vector{Int64}           # fine (inclusiva) di ciascuna sequenza
    sq_state :: Vector{Int64}           # stato della sequenza
    n_sq     :: Int64                   # numero di sequenze in ũ
    n_seq_k  :: Vector{Int64}           # M-vettore: numero di sequenze di ciascuno stato
    adj      :: Matrix{Bool}            # M×M: adj[a, b] = true se a e b sono consecutivi almeno una volta in ũ
    u_ext    :: Vector{Int64}           # buffer per ũ (corrente o proposta)

    # ---- Percorso proposto ----
    u_prop   :: Vector{Int64}           # T-vettore
    u0_prop  :: Int64

    # ---- Sequenze coinvolte nella mossa, nell'ordine di ũ: tempi in u (0 = u_0) ----
    r_a      :: Vector{Int64}           # primo tempo della sequenza
    r_b      :: Vector{Int64}           # ultimo tempo della sequenza
    lab      :: Vector{Int64}           # etichette del lancio (1 = h, 2 = l, 0 = non assegnata)
    lab_F    :: Vector{Int64}           # etichette finali (estratte nello split, correnti nel merge)
    nR       :: Int64                   # numero di sequenze coinvolte
    ε_fin    :: Float64                 # semi-ampiezza della finestra finale di ρ, fissata all'inizio della mossa

    # ---- Pacchetti di parametri ----
    Pc_h     :: ParSTAP                 # valori correnti di h
    Pc_l     :: ParSTAP                 # valori correnti di l (solo merge)
    PL_h     :: ParSTAP                 # lancio dello split, stato h
    PL_l     :: ParSTAP                 # lancio dello split, stato l
    PF_h     :: ParSTAP                 # scansione finale dello split, stato h
    PF_l     :: ParSTAP                 # scansione finale dello split, stato l
    PL_m     :: ParSTAP                 # lancio del merge (stato fuso)
    PF_m     :: ParSTAP                 # scansione finale del merge
    W        :: ParSTAP                 # pacchetto di lavoro della scansione finale

    # ---- Copia di sicurezza di α (ripristino in caso di rifiuto) ----
    α_bak    :: Vector{Vector{Float64}}

    # ---- Buffer 2-dim e 2x2 ----
    v1 :: Vector{Float64};  v2 :: Vector{Float64};  v3 :: Vector{Float64}
    Vt :: Matrix{Float64}               # R Σ^{-1} Rᵀ corrente
    Pq :: Matrix{Float64}               # precisione a posteriori (μ o η)
    hq :: Vector{Float64}               # vettore canonico a posteriori (μ o η)
    Ψp :: Matrix{Float64}               # scala a posteriori di Σ

    # ---- Buffer per β (lunghezza l) ----
    β_prop :: Vector{Float64}
    ι      :: Vector{Float64}
    dβ     :: Vector{Float64}           # varianze a priori di β dello stato corrente (intercetta fissa, pendenze × horseshoe)
    Hβ     :: Matrix{Float64}           # precisione locale di β; dopo sm_chol_l! contiene il fattore di Cholesky inferiore
    var_β0 :: Vector{Float64}           # varianze della prior base di β (diagonale di Alg_β.prior_η)

    # ---- Costanti delle prior di emissione ----
    μ0     :: Vector{Float64}
    ld_Λμ  :: Float64
    η0     :: Vector{Float64}
    ld_Λη  :: Float64
    ν0     :: Float64
    Ψ0     :: Matrix{Float64}

    # ---- Divisione della massa di ingresso ----
    n_oh   :: Vector{Float64}           # ingressi da o nelle sequenze etichettate h
    n_ol   :: Vector{Float64}           # ingressi da o nelle sequenze etichettate l

    # ---- Scale horseshoe locali di l: copia di sicurezza [ζ², ξ, var_α (m-1 ciascuno); λ², v, var_β (l-1 ciascuno)] ----
    hs_bak :: Vector{Float64}

    # ---- Diagnostica: termini del rapporto dell'ultima proposta (stesse colonne del riepilogo) ----
    dbg    :: Vector{Float64}

    # ---- Iperparametri ----
    p_s      :: Float64                 # probabilità di tentare lo split (se 1 < K < M)
    n_att    :: Int64                   # tentativi per sweep
    n_launch :: Int64                   # scansioni del lancio
    n_init   :: Int64                   # passate di inizializzazione di l sulla sola ancora
    n_ρ      :: Int64                   # passi MH di ρ per scansione di lancio
    n_β      :: Int64                   # passi ESS di β per scansione di lancio
    κ_ρ      :: Float64                 # finestra finale di ρ: ε = max(κ_ρ ρ_ε[h], ε_ρ_min)
    ε_ρ_min  :: Float64
    π0_ρ     :: Float64                 # peso della prior nella proposta finale di ρ
    κ_β      :: Float64                 # perturbazione finale di β: N(β^L, κ_β² H^{-1})
    a_w      :: Float64                 # w_o ~ Beta(n_oh + a_w, n_ol + a_w)
    s_ε      :: Float64                 # dev. standard dello spostamento delle pendenze di ingresso
    s_row    :: Float64                 # dev. standard del rumore della riga di l (copia della riga di h)
    s_hs     :: Float64                 # dev. standard (scala log) del rumore delle scale horseshoe di l (copia di quelle di h)

end

function SMJNState(Distr::Distr_STAP_Type, Cluster::GenCluster, Alg_β::AlgESS;
                   p_s::Float64 = 0.5, n_att::Int64 = 3, n_launch::Int64 = 3, n_init::Int64 = 2, n_ρ::Int64 = 5, n_β::Int64 = 2,
                   κ_ρ::Float64 = 1.0, ε_ρ_min::Float64 = 0.005, π0_ρ::Float64 = 0.1, κ_β::Float64 = 1.0,
                   a_w::Float64 = 1.0, s_ε::Float64 = 0.1, s_row::Float64 = 0.3, s_hs::Float64 = 0.5)
    """
    Stato preallocato di Split_and_Merge_JN!: tutte le allocazioni avvengono qui, nessuna durante l'MCMC.
    """
    M = Cluster.M
    T = length(Cluster.u)
    l = length(Cluster.β[1])

    (0.0 < π0_ρ < 1.0) || error("SMJNState: π0_ρ deve stare in (0, 1)")
    (s_ε > 0.0 && s_row > 0.0 && κ_β > 0.0 && s_hs > 0.0) || error("SMJNState: s_ε, s_row, κ_β, s_hs devono essere positivi")
    m = length(Cluster.z[1])

    ν0, Ψ0 = params(Distr.prior_Σ)

    return SMJNState(zeros(Int64, T + 1), zeros(Int64, T + 1), zeros(Int64, T + 1), 0, zeros(Int64, M), zeros(Bool, M, M), zeros(Int64, T + 1),
                     zeros(Int64, T), 0,
                     zeros(Int64, T + 1), zeros(Int64, T + 1), zeros(Int64, T + 1), zeros(Int64, T + 1), 0, 0.0,
                     ParSTAP(l), ParSTAP(l), ParSTAP(l), ParSTAP(l), ParSTAP(l), ParSTAP(l), ParSTAP(l), ParSTAP(l), ParSTAP(l),
                     [zeros(Float64, length(Cluster.α[1])) for _ in 1:M],
                     zeros(Float64, 2), zeros(Float64, 2), zeros(Float64, 2),
                     zeros(Float64, 2, 2), zeros(Float64, 2, 2), zeros(Float64, 2), zeros(Float64, 2, 2),
                     zeros(Float64, l), zeros(Float64, l), zeros(Float64, l), zeros(Float64, l, l), collect(Float64, var(Alg_β.prior_η)),
                     collect(Float64, mean(Distr.prior_μ)), logdet(Matrix(cov(Distr.prior_μ))),
                     collect(Float64, mean(Distr.prior_η)), logdet(Matrix(cov(Distr.prior_η))),
                     Float64(ν0), Matrix{Float64}(Ψ0),
                     zeros(Float64, M), zeros(Float64, M),
                     zeros(Float64, 3 * (m - 1) + 3 * (l - 1)),
                     zeros(Float64, 64),
                     p_s, n_att, n_launch, n_init, n_ρ, n_β, κ_ρ, ε_ρ_min, π0_ρ, κ_β, a_w, s_ε, s_row, s_hs)
end

# OK
# Buffer del blocco ρ (Metropolis_ρ_STAP! + Metropolis_ρ_mixture_STAP! ripetuti nello stesso passo dello sweep).
# Dentro il blocco u, μ, η, τ, Σ, y sono fissi e cambia solo ρ, quindi:
#   - i tempi t ∈ 2:T con u_{t-1} = k si indicizzano una volta sola per blocco (ord, ptr, cur: counting sort);
#   - la log-verosimiglianza corrente dello stato k si riusa dal passo precedente (ll, ok).
struct ρCacheState
    ll  :: Vector{Float64}   # M   : Σ_{t: u_{t-1}=k} log f(s_t | ·, ρ_k) al valore corrente di ρ_k
    ok  :: Vector{Bool}      # M   : ll[k] valido?
    ord :: Vector{Int64}     # T   : tempi t ordinati per stato u_{t-1} e, dentro lo stato, per t crescente
    ptr :: Vector{Int64}     # M+1 : i tempi dello stato k sono ord[ptr[k]:ptr[k+1]-1]
    cur :: Vector{Int64}     # M   : cursori del counting sort
end

ρCacheState(M::Int64, T::Int64) = ρCacheState(zeros(Float64, M), fill(false, M), zeros(Int64, T), zeros(Int64, M + 1), zeros(Int64, M))