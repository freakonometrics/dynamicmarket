# Granular Pricing and Effective Withdrawal — functions for the v25 experiments
# Sourcing this file defines functions and labels only. See replication.qmd for the design.

# Market simulator and diagnostic accessors -------------------------------------------------
run_market_simulation_revised <- function(
  scenario=c("unconstrained","national","commune","risk_class"),
  seed=123L, ARCHETYPES=c(A="national",B="communal",C="communal_risk"),
  INITIAL_QUOTES=NULL, I=20L, N_POP=500,
  DIRICHLET_ALPHA=rep(1,3), RISK_PROB=c(.1,.6,.9),
  RISK_COST_PROB=c(.2,.5,.8), ALPHA=10, BETA_PRICE=1,
  V_INSURER=c(A=0,B=0,C=0), ETA_CAT=1, EPS_SHARE=.01,
  CUMULATIVE_PRESENCE=FALSE, EPS_CUMULATIVE=.25,
  LAMBDA_REALLOC=.35, DAMPING_NU=.7, DENOM_EPSILON=0,
  PRICE_LB=.01, PRICE_UB=Inf, CHARGE_FACTOR=1.02,
  T_MAX=200L, TOL_CONVERGENCE=1e-7,
  FEASIBILITY_GUARD=FALSE, GUARD_TOL=1e-8,
  GUARD_MAX_HALVINGS=26L, GUARD_MAX_ZERO_STEPS=5L,
  JOINT_REPAIR=FALSE, REPAIR_MAXEVAL=600L, REPAIR_NSTARTS=4L,
  REPAIR_ANCHOR="proposed", REPAIR_SELECT="first", RAY_GRID_SIZE=201L,
  N_STARTS=5L, quiet=TRUE, analytic=TRUE, verify=TRUE,
  INDIVIDUAL_EVALS=2000L, INDIVIDUAL_XTOL=1e-8, JOINT_XTOL=1e-9
) {
  stopifnot(requireNamespace("nloptr",quietly=TRUE))
  if (!"deprecatedBehavior" %in% names(formals(nloptr::slsqp)))
    stop("Use an nloptr version supporting deprecatedBehavior=FALSE")
  scenario <- match.arg(scenario)
  REPAIR_ANCHOR <- match.arg(REPAIR_ANCHOR,c("proposed","previous","midpoint"))
  REPAIR_SELECT <- match.arg(REPAIR_SELECT,c("first","best"))
  if (RAY_GRID_SIZE<3L)stop("RAY_GRID_SIZE must be >=3")
  names_expected <- c("A","B","C")
  if (!identical(names(ARCHETYPES),names_expected) ||
      any(!ARCHETYPES %in% c("national","communal","communal_risk")))
    stop("ARCHETYPES must be a named vector A/B/C with valid partitions")
  if (LAMBDA_REALLOC<=0 || LAMBDA_REALLOC>1 || BETA_PRICE<=0 ||
      EPS_SHARE<0 || EPS_SHARE>1 || EPS_CUMULATIVE<0 ||
      EPS_CUMULATIVE>1 || DAMPING_NU<=0 || DAMPING_NU>1)
    stop("Invalid model parameters")
  if (length(RISK_PROB)!=length(RISK_COST_PROB) ||
      length(RISK_PROB)!=length(DIRICHLET_ALPHA))
    stop("Risk-class vectors must have the same length")

  insurers <- names_expected; archetypes <- ARCHETYPES
  R <- length(RISK_PROB)
  set.seed(seed)
  N <- rep(N_POP,I)
  dirraw <- matrix(rgamma(I*R,shape=rep(DIRICHLET_ALPHA,each=I)),I,R)
  risk_props <- dirraw/rowSums(dirraw)
  u <- as.vector(risk_props %*% RISK_PROB)
  N_risk <- matrix(N,I,R) * risk_props
  risk_cost <- ETA_CAT * ALPHA * RISK_COST_PROB
  pure_ir <- outer(u,risk_cost * RISK_PROB)
  loaded_fair_ir <- CHARGE_FACTOR*pure_ir
  p0 <- sum(N_risk*pure_ir)/sum(N_risk) + 1.5/BETA_PRICE
  v <- as.numeric(V_INSURER[insurers]);v[!is.finite(v)]<-0
  names(v)<-insurers
  monitor <- switch(scenario,unconstrained="none",national="national",
                    commune="commune",risk_class="risk_class")

  dimension <- function(type) switch(type,national=1L,communal=I,
                                    communal_risk=I*R)
  encode <- function(mat,type) {
    mat <- matrix(as.numeric(mat),I,R)
    if (type=="national") return(mean(mat))
    if (type=="communal") return(rowMeans(mat))
    if (type=="communal_risk") return(as.vector(t(mat)))
    stop("Unknown architecture")
  }
  decode <- function(z,type) {
    if (type=="national") return(matrix(as.numeric(z)[1],I,R))
    if (type=="communal") return(matrix(rep(as.numeric(z),each=R),I,R,byrow=TRUE))
    if (type=="communal_risk") return(matrix(as.numeric(z),I,R,byrow=TRUE))
    stop("Unknown architecture")
  }
  initial <- if (is.null(INITIAL_QUOTES)) setNames(rep(p0,3),insurers)
             else INITIAL_QUOTES
  if (!identical(names(initial),insurers) || any(!is.finite(initial)) ||
      any(initial<=0)) stop("INITIAL_QUOTES must be positive named A/B/C")
  make_initial_prices <- function() setNames(lapply(insurers,function(nm)
    decode(rep(initial[[nm]],dimension(archetypes[[nm]])),archetypes[[nm]])),insurers)
  shares_target <- function(prices) {
    util <- lapply(insurers,function(nm)
      matrix(ALPHA*u,I,R)-BETA_PRICE*prices[[nm]]+v[[nm]])
    # Stable softmax; the common location utility cancels within each cell.
    umax <- Reduce(pmax,util)
    # Preserve the I x R cell structure after clipping logit utilities.
    # pmin(500, matrix) may strip dimensions because its first arg is scalar.
    numer <- lapply(util, function(z) {
      centered <- z - umax
      clipped <- pmax(pmin(centered, 500), -700)
      matrix(exp(clipped), nrow=I, ncol=R)
    })
    denom <- Reduce(`+`,numer)
    if (DENOM_EPSILON!=0) {
      # Absolute outside-option intercept in the original utility scale.
      denom <- denom + DENOM_EPSILON*exp(-umax)
    }
    result <- setNames(lapply(numer, function(z) z / denom), insurers)
    if (!all(vapply(result, function(mat)
           identical(dim(mat), c(I, R)), logical(1)))) {
      stop("shares_target(): missing I x R matrix dimensions")
    }
    result
  }
  aggregate_share <- function(mat,unit) {
    if (unit=="national") return(sum(N_risk*mat)/sum(N_risk))
    if (unit=="commune") return(rowSums(risk_props*mat))
    if (unit=="risk_class") return(colSums(N_risk*mat)/colSums(N_risk))
    stop("Invalid monitoring unit")
  }

  prices_prev <- make_initial_prices()
  shares_initial <- shares_target(prices_prev)
  shares_prev <- shares_initial
  pbar_prev <- prices_prev
  price_history <- list(prices_prev)
  share_history <- list(shares_prev)
  pbar_history <- list(pbar_prev)
  con_records <- list();opt_records<-list();guard_records<-list();ray_records<-list();strategy_records<-list()
  cv_records <- list(data.frame(period=0L,max_price_change=NA_real_,
                                max_share_change=NA_real_))
  zero_steps <- 0L

  predicted_shares <- function(prices,previous_shares) {
    sig <- shares_target(prices)
    setNames(lapply(insurers,function(nm)
      (1-LAMBDA_REALLOC)*previous_shares[[nm]]+LAMBDA_REALLOC*sig[[nm]]),insurers)
  }
  share_slacks <- function(old_sh,new_sh,initial_sh,period) {
    if (monitor=="none") return(data.frame())
    rows<-list()
    for (nm in insurers) {
      old<-aggregate_share(old_sh[[nm]],monitor)
      cur<-aggregate_share(new_sh[[nm]],monitor)
      ini<-aggregate_share(initial_sh[[nm]],monitor)
      types<-if (CUMULATIVE_PRESENCE) c("period","cumulative") else "period"
      for (kind in types) {
        floor<-if(kind=="period") (1-EPS_SHARE)*old else
                (1-EPS_CUMULATIVE)*ini
        ss<-as.numeric(cur-floor)
        rows[[length(rows)+1L]]<-data.frame(period=period,insurer=nm,
          constraint_type=monitor,constraint_label=kind,unit=seq_along(ss),
          old_share=as.numeric(old),initial_share=as.numeric(ini),
          new_share=as.numeric(cur),floor=as.numeric(floor),slack=ss,
          binding=ss<1e-6)
      }
    }
    do.call(rbind,rows)
  }
  expected_profit <- function(nm,z,old_prices,old_sh,old_pbar) {
    trial<-old_prices
    trial[[nm]]<-decode(z,archetypes[[nm]])
    sig<-shares_target(trial)[[nm]]
    inherited <- (1-LAMBDA_REALLOC)*old_sh[[nm]]*(old_pbar[[nm]]-pure_ir)
    fresh <- LAMBDA_REALLOC*sig*(trial[[nm]]-pure_ir)
    sum(N_risk*(inherited+fresh))
  }
  # FAST EQUIVALENT: compute just the focal insurer's numerical slacks.
  # Same shares_target, stock transition, aggregation and slack ordering as
  # share_slacks(), but without building data.frames for the other insurers.
  candidate_slacks <- function(nm,z,old_prices,old_sh,period) {
    if(monitor=="none")return(0)
    trial<-old_prices;trial[[nm]]<-decode(z,archetypes[[nm]])
    sig<-shares_target(trial)[[nm]]
    new_one<-(1-LAMBDA_REALLOC)*old_sh[[nm]]+LAMBDA_REALLOC*sig
    old<-aggregate_share(old_sh[[nm]],monitor)
    cur<-aggregate_share(new_one,monitor)
    ini<-aggregate_share(shares_initial[[nm]],monitor)
    out<-as.numeric(cur-(1-EPS_SHARE)*old)
    if(CUMULATIVE_PRESENCE)
      out<-c(out,as.numeric(cur-(1-EPS_CUMULATIVE)*ini))
    out
  }
  # Analytic Jacobian of -candidate_slacks in the commune scenario.
  # Active for commune monitoring when analytic = TRUE.
  candidate_hinjac <- function(nm,z,old_prices) {
    stopifnot(monitor=="commune",DENOM_EPSILON==0)
    trial<-old_prices;trial[[nm]]<-decode(z,archetypes[[nm]])
    sig<-shares_target(trial)[[nm]]
    cell<-BETA_PRICE*LAMBDA_REALLOC*risk_props*sig*(1-sig)
    typ<-archetypes[[nm]]
    if(typ=="national") J<-matrix(rowSums(cell),nrow=I,ncol=1L)
    else if(typ=="communal") J<-diag(rowSums(cell),nrow=I,ncol=I)
    else {
      J<-matrix(0,nrow=I,ncol=I*R)
      for(m in seq_len(I))for(r in seq_len(R))
        J[m,(m-1L)*R+r]<-cell[m,r]
    }
    if(CUMULATIVE_PRESENCE)J<-rbind(J,J)
    J
  }
  fast_joint_slacks <- function(P) {
    if(monitor=="none")return(numeric())
    sig<-shares_target(P)
    unlist(lapply(insurers,function(nm){
      new_one<-(1-LAMBDA_REALLOC)*shares_prev[[nm]]+
               LAMBDA_REALLOC*sig[[nm]]
      old<-aggregate_share(shares_prev[[nm]],monitor)
      cur<-aggregate_share(new_one,monitor)
      ini<-aggregate_share(shares_initial[[nm]],monitor)
      out<-as.numeric(cur-(1-EPS_SHARE)*old)
      if(CUMULATIVE_PRESENCE)
        out<-c(out,as.numeric(cur-(1-EPS_CUMULATIVE)*ini))
      out
    }),use.names=FALSE)
  }
  # Analytic Jacobian of -fast_joint_slacks for national A, communal B,
  # communal/risk C and commune monitoring. The period and cumulative
  # slacks have the same derivative (different intercepts only).
  fast_joint_hinjac <- function(z) {
    stopifnot(monitor=="commune",DENOM_EPSILON==0,
              identical(unname(archetypes),c("national","communal","communal_risk")))
    sig<-shares_target(from_joint(z))
    nc<-I*(1L+as.integer(CUMULATIVE_PRESENCE))
    J<-matrix(0,nrow=3L*nc,ncol=1L+I+I*R)
    for(m in seq_len(I))for(r in seq_len(R)) {
      q<-vapply(insurers,function(nm)sig[[nm]][m,r],numeric(1))
      for(i in seq_len(3L)) {
        row<- (i-1L)*nc+m
        for(j in seq_len(3L)) {
          # hin=-slack, hence derivative is +beta*lambda*omega*sigma_i*(delta_ij-sigma_j)
          d<-BETA_PRICE*LAMBDA_REALLOC*risk_props[m,r]*q[i]*
             (as.numeric(i==j)-q[j])
          col<-if(j==1L)1L else if(j==2L)1L+m else 1L+I+(m-1L)*R+r
          J[row,col]<-J[row,col]+d
          if(CUMULATIVE_PRESENCE)
            J[row+I,col]<-J[row+I,col]+d
        }
      }
    }
    J
  }
  use_analytic_jac <- analytic &&
                      monitor=="commune" && DENOM_EPSILON==0 &&
                      identical(unname(archetypes),c("national","communal","communal_risk"))
  price_box <- function(nm) {
    n<-dimension(archetypes[[nm]])
    list(lower=rep(PRICE_LB,n),upper=rep(if(is.finite(PRICE_UB))
                                        PRICE_UB else 1e6,n))
  }
  optimise_one <- function(nm,t) {
    typ <- archetypes[[nm]];bb<-price_box(nm)
    x0<-encode(prices_prev[[nm]],typ)
    starts<-list(x0,encode(loaded_fair_ir,typ))
    if (N_STARTS>2)for(k in seq_len(N_STARTS-2))
      starts[[length(starts)+1L]]<-x0*exp(rnorm(length(x0),sd=.1))
    starts<-lapply(starts,function(z)pmin(bb$upper,pmax(bb$lower,as.numeric(z))))
    objective<-function(z)-expected_profit(nm,z,prices_prev,shares_prev,pbar_prev)
    best<-NULL
    for(k in seq_along(starts)){
      if(identical(Sys.getenv("CLIMATE_FAST_PROGRESS","0"),"1"))
        message(sprintf("FAST INDIVIDUAL seed=%d t=%d insurer=%s SQP start=%d/%d",seed,t,nm,k,length(starts)))
      arg<-list(x0=starts[[k]],fn=objective,lower=bb$lower,upper=bb$upper,
                nl.info=FALSE,deprecatedBehavior=FALSE,
                control=list(maxeval=INDIVIDUAL_EVALS,xtol_rel=INDIVIDUAL_XTOL))
      if(monitor!="none") {
        arg$hin<-function(z) -candidate_slacks(nm,z,prices_prev,shares_prev,t)
        if(use_analytic_jac)
          arg$hinjac<-function(z) candidate_hinjac(nm,z,prices_prev)
      }
      sol<-tryCatch(do.call(nloptr::slsqp,arg),error=function(e)NULL)
      if(is.null(sol)||is.null(sol$par)||!is.finite(sol$value)||
         is.na(sol$convergence)||sol$convergence<0)next
      if(monitor!="none"&&any(candidate_slacks(nm,sol$par,prices_prev,shares_prev,t) < -1e-6))next
      vv<- -objective(sol$par)
      if(is.null(best)||vv>best$value)
        best<-list(par=sol$par,value=vv,status=sol$convergence,start=k)
    }
    if(is.null(best)){
      warning(sprintf("SQP fallback for %s at iteration %d",nm,t))
      best<-list(par=x0,value=-objective(x0),status=NA_integer_,start=NA_integer_)
    }
    opt_records[[length(opt_records)+1L]] <<- data.frame(
      period=t,insurer=nm,n_starts=length(starts),selected_start=best$start,
      convergence=best$status,objective=best$value,
      price_min=min(best$par),price_max=max(best$par),
      hit_lower=any(abs(best$par-bb$lower)<1e-6),
      hit_upper=any(abs(best$par-bb$upper)<1e-6))
    decode(best$par,typ)
  }
  joint_vector<-function(P)unlist(lapply(insurers,function(nm)
    encode(P[[nm]],archetypes[[nm]])),use.names=FALSE)
  from_joint<-function(z){
    ans<-list();k<-0L
    for(nm in insurers){d<-dimension(archetypes[[nm]])
      ans[[nm]]<-decode(z[seq.int(k+1L,k+d)],archetypes[[nm]])
      k<-k+d
    }
    ans
  }
  evaluate_joint<-function(P,t){
    sh<-predicted_shares(P,shares_prev)
    sl<-share_slacks(shares_prev,sh,shares_initial,t)
    list(prices=P,sigma=shares_target(P),shares=sh,
         min_slack=if(nrow(sl))min(sl$slack)else Inf,
         slacks=sl)
  }
  joint_repair<-function(proposed,previous,t){
    target<-joint_vector(proposed);base<-joint_vector(previous)
    anchor<-switch(REPAIR_ANCHOR,proposed=target,previous=base,midpoint=(target+base)/2)
    weight<-unlist(lapply(insurers,function(nm)
      switch(archetypes[[nm]],national=I*R,communal=rep(R,I),
             communal_risk=rep(1,I*R))),use.names=FALSE)
    weight<-weight/sum(weight)
    bb<-lapply(insurers,price_box)
    lb<-unlist(lapply(bb,`[[`,"lower"),use.names=FALSE)
    ub<-unlist(lapply(bb,`[[`,"upper"),use.names=FALSE)
    obj<-function(z)sum(weight*(z-anchor)^2)
    hfun<-function(z)-fast_joint_slacks(from_joint(z))
    starts<-list(target,base,(target+base)/2,joint_vector(make_initial_prices()))
    best<-NULL
    for(j in seq_len(min(REPAIR_NSTARTS,length(starts)))){
      if(identical(Sys.getenv("CLIMATE_FAST_PROGRESS","0"),"1"))
        message(sprintf("FAST JOINT seed=%d t=%d anchor=%s select=%s SQP start=%d/%d",seed,t,REPAIR_ANCHOR,REPAIR_SELECT,j,min(REPAIR_NSTARTS,length(starts))))
      arg<-list(x0=pmin(ub,pmax(lb,starts[[j]])),fn=obj,hin=hfun,
                lower=lb,upper=ub,nl.info=FALSE,deprecatedBehavior=FALSE,
                control=list(maxeval=REPAIR_MAXEVAL,xtol_rel=JOINT_XTOL))
      if(use_analytic_jac) {
        arg$gr<-function(z)2*weight*(z-anchor)
        arg$hinjac<-fast_joint_hinjac
      }
      sol<-tryCatch(do.call(nloptr::slsqp,arg),error=function(e)NULL)
      if(is.null(sol)||is.null(sol$par))next
      trial<-evaluate_joint(from_joint(sol$par),t)
      if(is.finite(trial$min_slack)&&trial$min_slack>=-GUARD_TOL){
        cc<-list(accepted=trial,distance=obj(sol$par),
                   adjustment=max(abs(sol$par-target)),
                   distance_previous=sum(weight*(sol$par-base)^2),
                   distance_proposed=sum(weight*(sol$par-target)^2),
                   status=sol$convergence, chosen_start=j)
        if (is.null(best) || (REPAIR_SELECT=="best" && cc$distance < best$distance)) best<-cc
        if (REPAIR_SELECT=="first") break
      }
    }
    best
  }

  # Optional deterministic callback and Jacobian checks before any simulation.
  # No RNG calls, so this does not alter subsequent multi-start sequences.
  checks <- NULL
  if(verify && monitor=="commune") {
    probe<-make_initial_prices()
    probe[["A"]]<-probe[["A"]]+0.01
    probe[["B"]]<-probe[["B"]]+matrix(rep(seq_len(I)*0.004,each=R),I,R,byrow=TRUE)
    probe[["C"]]<-probe[["C"]]+matrix(seq_len(I*R)*0.001,I,R,byrow=TRUE)
    old_joint<-evaluate_joint(probe,1L)$slacks$slack
    new_joint<-fast_joint_slacks(probe)
    err_joint<-max(abs(old_joint-new_joint))
    if(!is.finite(err_joint)||err_joint>1e-12)
      stop("FAST VERIFY: joint slack differs from original: ",err_joint)
    for(nm in insurers){
      zz<-encode(probe[[nm]],archetypes[[nm]])
      trial<-prices_prev;trial[[nm]]<-probe[[nm]]
      old_full<-share_slacks(shares_prev,predicted_shares(trial,shares_prev),
                             shares_initial,1L)
      wanted<-old_full$slack[old_full$insurer==nm]
      actual<-candidate_slacks(nm,zz,prices_prev,shares_prev,1L)
      er<-max(abs(wanted-actual))
      if(!is.finite(er)||er>1e-12)
        stop("FAST VERIFY: candidate slacks differ for ",nm,": ",er)
    }
    if(use_analytic_jac) {
      z0<-joint_vector(probe)
      JJ<-fast_joint_hinjac(z0)
      step<-1e-5
      FD<-matrix(0,nrow=nrow(JJ),ncol=length(z0))
      for(k in seq_along(z0)){
        zp<-z0;zm<-z0;zp[k]<-zp[k]+step;zm[k]<-zm[k]-step
        FD[,k]<-(-fast_joint_slacks(from_joint(zp))+
                  fast_joint_slacks(from_joint(zm)))/(2*step)
      }
      err_J<-max(abs(JJ-FD))
      checks <- c(slack=err_joint,joint=err_J)
      if(!is.finite(err_J)||err_J>1e-5)
        stop("FAST VERIFY: analytic joint Jacobian differs: ",err_J)
      for(nm in insurers){
        typ<-archetypes[[nm]]
        zz<-encode(probe[[nm]],typ)
        JC<-candidate_hinjac(nm,zz,prices_prev)
        FDc<-matrix(0,nrow=nrow(JC),ncol=length(zz))
        for(k in seq_along(zz)){
          zp<-zz;zm<-zz;zp[k]<-zp[k]+step;zm[k]<-zm[k]-step
          FDc[,k]<-(-candidate_slacks(nm,zp,prices_prev,shares_prev,1L)+
                    candidate_slacks(nm,zm,prices_prev,shares_prev,1L))/(2*step)
        }
        err_C<-max(abs(JC-FDc))
        checks[nm] <- err_C
        if(!is.finite(err_C)||err_C>1e-5)
          stop("FAST VERIFY: analytic candidate Jacobian differs for ",nm,": ",err_C)
      }
      message("FAST VERIFY: analytic Jacobians match centered finite differences")
    }
    message("FAST VERIFY: callback slack values match original engine (max error ",
            signif(err_joint,4),")")
  }
  progress_fast<-identical(Sys.getenv("CLIMATE_FAST_PROGRESS","0"),"1")
  anchors <- vector("list",T_MAX)
  for(t in seq_len(T_MAX)){
    if(progress_fast)message(sprintf("FAST PERIOD seed=%d t=%d/%d",seed,t,T_MAX))
    cand_prices<-setNames(lapply(insurers,function(nm)optimise_one(nm,t)),insurers)
    candidate_for_scale<-function(scale){
      trial<-setNames(lapply(insurers,function(nm)
        prices_prev[[nm]]+DAMPING_NU*scale*(cand_prices[[nm]]-prices_prev[[nm]])),insurers)
      evaluate_joint(trial,t)
    }
    raw<-candidate_for_scale(1)
    accepted<-raw; step_scale<-1;halvings<-0L
    repaired<-FALSE;adjustment<-0;repair_distance<-NA_real_;repair_status<-NA_integer_
    repair_dist_old<-NA_real_;repair_dist_proposed<-NA_real_;repair_chosen_start<-NA_integer_
    zero_eval<-candidate_for_scale(0)
    min_kind<-function(e,kind) {
      if(!nrow(e$slacks)) return(NA_real_)
      q<-e$slacks$slack[e$slacks$constraint_label==kind]
      if(length(q)) min(q) else NA_real_
    }
    if(FEASIBILITY_GUARD && raw$min_slack < -GUARD_TOL){
      accepted<-NULL
      for(k in seq_len(GUARD_MAX_HALVINGS)){
        trial<-candidate_for_scale(2^(-k))
        if(trial$min_slack >= -GUARD_TOL){
          accepted<-trial;step_scale<-2^(-k);halvings<-k;break
        }
      }
      if(is.null(accepted)&&JOINT_REPAIR){
        rescue<-joint_repair(raw$prices,prices_prev,t)
        if(!is.null(rescue)){
          accepted<-rescue$accepted;repaired<-TRUE
          step_scale<-NA_real_;adjustment<-rescue$adjustment
          repair_distance<-rescue$distance;repair_status<-rescue$status
          repair_dist_old<-rescue$distance_previous
          repair_dist_proposed<-rescue$distance_proposed
          repair_chosen_start<-rescue$chosen_start
        }
      }
      if(is.null(accepted)){
        zero<-candidate_for_scale(0)
        if(zero$min_slack >= -GUARD_TOL){
          accepted<-zero;step_scale<-0;halvings<-GUARD_MAX_HALVINGS+1L
        }else stop(sprintf("Feasible update not found at iteration %d",t))
      }
    }
    if(FEASIBILITY_GUARD && accepted$min_slack < -GUARD_TOL)
      stop("Internal feasibility guard error")
    if(repaired){
      anchors[[t]] <- if(REPAIR_ANCHOR=="previous") prices_prev else raw$prices
      aa<-seq(0,1,length.out=as.integer(RAY_GRID_SIZE))
      vv<-vapply(aa,function(al)candidate_for_scale(al)$min_slack,numeric(1))
      ray_records[[length(ray_records)+1L]]<-data.frame(
        period=t,alpha=aa,min_slack=vv,
        feasible=vv>=-GUARD_TOL,stringsAsFactors=FALSE)
    }
    if(is.finite(step_scale) && step_scale==0L)zero_steps<-zero_steps+1L
    else zero_steps<-0L
    if(zero_steps>=GUARD_MAX_ZERO_STEPS)stop("Safeguard stalled with repeated zero steps")
    guard_records[[length(guard_records)+1L]]<-data.frame(
      period=t,step_scale=step_scale,halvings=halvings,
      min_slack_unchecked=raw$min_slack,min_slack_accepted=accepted$min_slack,
      guarded=is.na(step_scale)||step_scale<1,
      zero_step=is.finite(step_scale)&&step_scale==0,
      joint_repair=repaired,repair_max_abs_adjustment=adjustment,
      repair_distance=repair_distance,repair_solver_status=repair_status,
      repair_distance_from_previous=repair_dist_old,
      repair_distance_from_proposed=repair_dist_proposed,
      repair_chosen_start=repair_chosen_start,
      zero_min_slack=zero_eval$min_slack,
      zero_period_min=min_kind(zero_eval,"period"),
      zero_cumulative_min=min_kind(zero_eval,"cumulative"),
      zero_feasible=zero_eval$min_slack>=-GUARD_TOL,
      raw_period_min=min_kind(raw,"period"),
      raw_cumulative_min=min_kind(raw,"cumulative"),
      accepted_period_min=min_kind(accepted,"period"),
      accepted_cumulative_min=min_kind(accepted,"cumulative"),
      accepted_n_binding=if(nrow(accepted$slacks))sum(accepted$slacks$slack<=1e-6) else 0L)
    prices_new<-accepted$prices
    # DIAGNOSTIC ONLY: deviations from independently optimized, constrained
    # unilateral quote proposals. No state mutation and no random draws.
    for (nm in insurers) {
      br <- cand_prices[[nm]]
      prev <- prices_prev[[nm]]
      chosen <- prices_new[[nm]]
      ncell <- sum(N_risk)
      br_gap <- chosen-br
      qfull <- prev + DAMPING_NU * (br-prev)
      nominal_br_gain <- expected_profit(nm,encode(br,archetypes[[nm]]),
                                         prices_prev,shares_prev,pbar_prev) -
                         expected_profit(nm,encode(prev,archetypes[[nm]]),
                                         prices_prev,shares_prev,pbar_prev)
      nominal_accepted_gain <- expected_profit(nm,encode(chosen,archetypes[[nm]]),
                                               prices_prev,shares_prev,pbar_prev) -
                               expected_profit(nm,encode(prev,archetypes[[nm]]),
                                               prices_prev,shares_prev,pbar_prev)
      strategy_records[[length(strategy_records)+1L]] <- data.frame(
        period=t,insurer=nm,
        max_abs_accepted_minus_best_response=max(abs(br_gap)),
        population_rms_accepted_minus_best_response=
          sqrt(sum(N_risk*br_gap^2)/ncell),
        max_abs_accepted_minus_full_damped_proposal=
          max(abs(chosen-qfull)),
        population_rms_accepted_minus_full_damped_proposal=
          sqrt(sum(N_risk*(chosen-qfull)^2)/ncell),
        max_abs_best_response_minus_previous=max(abs(br-prev)),
        max_abs_accepted_minus_previous=max(abs(chosen-prev)),
        conditional_best_response_gain=nominal_br_gain,
        conditional_accepted_gain=nominal_accepted_gain,
        conditional_best_response_minus_accepted_gain=
          nominal_br_gain-nominal_accepted_gain)
    }
    sigma_new<-shares_target(prices_new)
    shares_new<-setNames(lapply(insurers,function(nm)
      (1-LAMBDA_REALLOC)*shares_prev[[nm]]+LAMBDA_REALLOC*sigma_new[[nm]]),insurers)
    pbar_new<-setNames(lapply(insurers,function(nm){
      numerator<-(1-LAMBDA_REALLOC)*shares_prev[[nm]]*pbar_prev[[nm]]+
        LAMBDA_REALLOC*sigma_new[[nm]]*prices_new[[nm]]
      ifelse(shares_new[[nm]]>1e-14,numerator/shares_new[[nm]],prices_new[[nm]])
    }),insurers)
    pr_res<-max(vapply(insurers,function(nm)
      max(abs(prices_new[[nm]]-prices_prev[[nm]])),numeric(1)))
    sh_res<-max(vapply(insurers,function(nm)
      max(abs(shares_new[[nm]]-shares_prev[[nm]])),numeric(1)))
    cv_records[[length(cv_records)+1L]]<-data.frame(
      period=t,max_price_change=pr_res,max_share_change=sh_res)
    sdiag<-share_slacks(shares_prev,shares_new,shares_initial,t)
    if(nrow(sdiag))con_records[[length(con_records)+1L]]<-sdiag
    price_history[[length(price_history)+1L]]<-prices_new
    share_history[[length(share_history)+1L]]<-shares_new
    pbar_history[[length(pbar_history)+1L]]<-pbar_new
    prices_prev<-prices_new;shares_prev<-shares_new;pbar_prev<-pbar_new
    if(!quiet && (t==1||t%%10==0))message("iteration=",t,
      " quote residual=",format(pr_res,digits=4),
      " share residual=",format(sh_res,digits=4))
    if(pr_res<TOL_CONVERGENCE && sh_res<TOL_CONVERGENCE)break
  }

  # The long-form period/cell record used by the paper and the response letter.
  rows<-vector("list",length(price_history)*I*R);k<-0L
  for(tt in seq_along(price_history)){
    P<-price_history[[tt]];S<-share_history[[tt]];PB<-pbar_history[[tt]]
    for(m in seq_len(I))for(r in seq_len(R)){
      k<-k+1L
      row<-data.frame(period=tt-1L,commune_id=m-1L,risk_class=r-1L,
        commune_name=paste0("commune_",m-1L),N_commune=N[m],
        risk_proportion=risk_props[m,r],risk_prob=u[m],
        risk_cost=risk_cost[r],risk_frequency_class=RISK_PROB[r],
        segment_mass=N_risk[m,r],pure_cost=pure_ir[m,r],
        loaded_fair_premium=loaded_fair_ir[m,r],scenario_key=scenario)
      for(nm in insurers){
        exposure<-N_risk[m,r]*S[[nm]][m,r]
        row[[paste0(nm,"_prix")]]<-P[[nm]][m,r]
        row[[paste0(nm,"_pbar")]]<-PB[[nm]][m,r]
        row[[paste0(nm,"_part")]]<-S[[nm]][m,r]
        row[[paste0(nm,"_exposure")]]<-exposure
        row[[paste0(nm,"_claims")]]<-exposure*pure_ir[m,r]
        row[[paste0(nm,"_premium_revenue")]]<-exposure*PB[[nm]][m,r]
        row[[paste0(nm,"_profit_contrib")]]<-exposure*(PB[[nm]][m,r]-pure_ir[m,r])
      }
      rows[[k]]<-row
    }
  }
  out<-do.call(rbind,rows)
  attr(out,"derivatives") <- checks
  attr(out,"projection_targets") <- anchors
  attr(out,"constraint_diagnostics")<-if(length(con_records))do.call(rbind,con_records)else data.frame()
  attr(out,"optimization_diagnostics")<-if(length(opt_records))do.call(rbind,opt_records)else data.frame()
  attr(out,"strategy_diagnostics")<-if(length(strategy_records))do.call(rbind,strategy_records)else data.frame()
  attr(out,"convergence_diagnostics")<-do.call(rbind,cv_records)
  attr(out,"guard_diagnostics")<-if(length(guard_records))do.call(rbind,guard_records)else data.frame()
  attr(out,"ray_diagnostics")<-if(length(ray_records))do.call(rbind,ray_records)else data.frame()
  attr(out,"parameters")<-list(scenario=scenario,seed=seed,I=I,N_POP=N_POP,
    ARCHETYPES=ARCHETYPES,BETA_PRICE=BETA_PRICE,ETA_CAT=ETA_CAT,
    EPS_SHARE=EPS_SHARE,EPS_CUMULATIVE=EPS_CUMULATIVE,
    LAMBDA_REALLOC=LAMBDA_REALLOC,DAMPING_NU=DAMPING_NU,
    T_MAX=T_MAX,TOL_CONVERGENCE=TOL_CONVERGENCE,
    REPAIR_ANCHOR=REPAIR_ANCHOR,REPAIR_SELECT=REPAIR_SELECT,
    GUARD_MAX_HALVINGS=GUARD_MAX_HALVINGS,GUARD_TOL=GUARD_TOL)
  class(out)<-c("climate_granularity_revised",class(out))
  out
}

constraint_diagnostics<-function(x)attr(x,"constraint_diagnostics")
optimization_diagnostics<-function(x)attr(x,"optimization_diagnostics")
strategy_diagnostics<-function(x)attr(x,"strategy_diagnostics")
guard_diagnostics<-function(x)attr(x,"guard_diagnostics")
convergence_diagnostics<-function(x)attr(x,"convergence_diagnostics")
parameter_table<-function(x)attr(x,"parameters")

# Check invariants for every accepted trajectory, not just selected endpoints.
check_market_invariants<-function(x,tol=1e-8){
  stopifnot(inherits(x,"climate_granularity_revised"))
  nm<-c("A","B","C")
  for(i in nm)stopifnot(all(is.finite(x[[paste0(i,"_part")]])))
  s<-Reduce(`+`,lapply(nm,function(i)x[[paste0(i,"_part")]]))
  if(max(abs(s-1))>tol)stop("Shares do not sum to one")
  sl<-constraint_diagnostics(x)
  if(nrow(sl) && min(sl$slack) < -tol)stop("Reported trajectory violates monitoring constraints")
  invisible(TRUE)
}

# Market generation, run plan and checkpoints -------------------------------------------------
abc <- c("A","B","C")
risks <- c("Low","Moderate","High")
regimes <- c("unconstrained","national","commune","risk_class")
regime_names <- c("Unconstrained","National","Commune","Risk class")
key <- function(seed=123,scenario="commune",rate=.35,anchor="proposed")
  sprintf("seed%d_%s_lambda%02d_%s_best",seed,scenario,round(100*rate),anchor)
bind <- function(x) { z <- do.call(rbind,unname(x)); if(length(z))rownames(z) <- NULL; z }
take <- function(d,ids,col="id") {
  stopifnot(!anyDuplicated(d[[col]]),all(ids %in% d[[col]]))
  d[match(ids,d[[col]]),,drop=FALSE]
}
market <- function(seed,p,eta=p$eta,beta=p$beta,unit_weights=FALSE) {
  set.seed(seed)
  x <- matrix(rgamma(p$M*p$R,shape=rep(p$dirichlet,each=p$M)),p$M,p$R)
  w <- x/rowSums(x)
  m <- p$population*w
  cost <- outer(as.vector(w %*% p$rho),p$alpha*eta*p$rho*p$kappa)
  # Preserve the order of operations in the original extension runs.
  a <- if(unit_weights) w else m
  q <- sum(a*cost)/sum(a)+1.5/beta
  list(omega=w,mass=m,cost=cost,initial=q)
}
design <- function(p) {
  base <- function(group,seeds=p$seeds,sc="commune",anchor="proposed",
                   lambda=p$lambda,nu=p$nu,upper=p$upper)
    expand.grid(upper=upper,seed=seeds,scenario=sc,anchor=anchor,lambda=lambda,
      nu=nu,beta=p$beta,eta=p$eta,eps=p$epsilon,group=group,
      KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  a <- rbind(base("main",anchor=c("proposed","previous")),
             base("main",sc=regimes[c(1,2,4)]),
             base("main",lambda=p$rates[c(1,3)],anchor=c("proposed","previous")))
  a$id <- with(a,key(seed,scenario,lambda,anchor))
  core <- with(a,lambda==p$lambda | (seed==123 & anchor=="proposed"))
  a <- rbind(a[core,],a[!core,])
  b <- base("oat",seeds=123L)
  b$id <- "sensitivity_beta_1.rds"
  for(n in c("beta","eta","eps","nu")) for(k in p$factors) {
    r <- b[1,]; r[[n]] <- r[[n]]*k; r$id <- sprintf("sensitivity_%s_%g.rds",n,k)
    b <- rbind(b,r)
  }
  l <- base("lagged"); l$id <- sprintf("lagged_seed%d.rds",l$seed)
  u <- rbind(base("bounds",upper=c(p$upper,p$relaxed)),
             base("bounds",nu=setdiff(p$damping,p$nu)),
             base("bounds",sc="unconstrained",upper=c(p$upper,p$relaxed)))
  u$id <- with(u,sprintf("s%d_%s_%s_l%02d_n%02d_b%d",seed,scenario,anchor,
                         round(100*lambda),round(100*nu),log10(upper)))
  z <- bind(list(a,b,l,u))
  stopifnot(!anyDuplicated(z$id),nrow(z)==45L)
  z
}
solve_one <- function(r,p,h=p$T,cache="cache",selection="best",analytic=TRUE) {
  stopifnot(nrow(r)==1,requireNamespace("nloptr",quietly=TRUE))
  m <- market(r$seed,p,r$eta,r$beta,r$group %in% c("lagged","oat"))
  active <- r$scenario!="unconstrained"
  guard <- active && r$group!="lagged"
  args <- list(scenario=r$scenario,seed=as.integer(r$seed),I=p$M,N_POP=p$population,
    ARCHETYPES=p$architecture,DIRICHLET_ALPHA=p$dirichlet,RISK_PROB=p$rho,
    RISK_COST_PROB=p$kappa,ALPHA=p$alpha,V_INSURER=p$v,
    INITIAL_QUOTES=setNames(rep(m$initial,3),abc),
    EPS_SHARE=r$eps,EPS_CUMULATIVE=p$cumulative,CUMULATIVE_PRESENCE=active,
    LAMBDA_REALLOC=r$lambda,DAMPING_NU=r$nu,BETA_PRICE=r$beta,ETA_CAT=r$eta,
    PRICE_LB=p$lower,PRICE_UB=r$upper,FEASIBILITY_GUARD=guard,JOINT_REPAIR=guard,
    GUARD_TOL=p$tolerance,GUARD_MAX_HALVINGS=p$halvings,
    REPAIR_NSTARTS=p$joint_starts,REPAIR_MAXEVAL=p$joint_evals,
    INDIVIDUAL_EVALS=p$individual_evals,INDIVIDUAL_XTOL=p$xtol,JOINT_XTOL=p$joint_xtol,
    REPAIR_ANCHOR=r$anchor,REPAIR_SELECT=selection,RAY_GRID_SIZE=201L,
    N_STARTS=p$starts,T_MAX=as.integer(h),TOL_CONVERGENCE=0,analytic=analytic,quiet=FALSE)
  stamp <- list(args=args,engine=deparse(body(run_market_simulation_revised)),
                R=R.version.string,nloptr=as.character(packageVersion("nloptr")),rng=RNGkind())
  folder <- file.path(cache,paste0("T",h),if(analytic) "jac" else "fd",selection)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  dest <- file.path(folder,paste0(sub("[.]rds$","",r$id),".rds"))
  old <- file.exists(dest)
  if(old) {
    x <- readRDS(dest)
    if(!identical(attr(x,"signature"),stamp)) stop("Cache mismatch. Set CLIMATE_CACHE to a new directory: ",dest)
  } else {
    message("Solving ",r$id," (",h," updates)")
    x <- do.call(run_market_simulation_revised,args)
  }
  cv <- convergence_diagnostics(x); o <- optimization_diagnostics(x)
  stopifnot(nrow(x)==p$M*p$R*(h+1L),all(table(x$period)==p$M*p$R),
    nrow(cv)==h+1L,all(cv$period==0:h),nrow(guard_diagnostics(x))==h,
    nrow(o)==3*h,all(is.finite(cv$max_price_change[-1])),
    max(abs(x$A_part+x$B_part+x$C_part-1))<1e-9,
    all(is.finite(as.matrix(x[paste0(abc,"_pbar")]))))
  if(guard) check_market_invariants(x,p$tolerance*1.01)
  if(anyNA(o$convergence)||any(o$convergence<0,na.rm=TRUE))stop("Solver failed in ",r$id)
  if(!old) {
    attr(x,"signature") <- stamp
    f <- tempfile(tmpdir=folder); saveRDS(x,f)
    if(file.exists(dest)||!file.rename(f,dest))stop("Unable to save checkpoint ",dest)
  }
  x
}
batch <- function(plan,p,cache,workers=1L,h=p$T) {
  go <- function(j) { x <- solve_one(plan[j,],p,h,cache); TRUE }
  if(workers>1 && .Platform$OS.type!="windows") {
    ok <- parallel::mclapply(seq_len(nrow(plan)),go,mc.cores=workers,
                             mc.preschedule=FALSE,mc.set.seed=FALSE)
    if(!all(vapply(ok,identical,logical(1),TRUE)))stop("One or more runs failed. Restart to reuse completed runs.")
  } else invisible(lapply(seq_len(nrow(plan)),go))
}
panel_from_cells <- function(x,id) {
  bind(lapply(abc,function(i) {
    e <- x[[paste0(i,"_exposure")]]
    premium <- x[[paste0(i,"_pbar")]]
    quote <- x[[paste0(i,"_prix")]]
    m <- x$segment_mass
    g <- 3L*x$period+x$risk_class
    total <- function(y) as.numeric(rowsum(y,g))
    period <- sort(unique(g)) %/% 3L
    E <- total(e); L <- total(e*x$pure_cost); P <- total(e*premium)
    data.frame(id=id,period=period,insurer=i,risk_class=sort(unique(g))%%3L,
      quote=total(m*quote)/total(m),share=E/total(m),composition=E/ave(E,period,FUN=sum),
      loss_ratio=L/P,book_profit=P-L,m=total(m),e=E,loss=L,rev=P)
  }))
}

# Common estimands for archived and newly simulated results -------------------------------------------------
read_ref <- function(d,n) read.csv(file.path(d,paste0(n,".csv")),stringsAsFactors=FALSE)
archive_main <- function(d,p) {
  z <- read_ref(d,"DIAGNOSTICS_FIGURES_T100")
  seed <- as.integer(sub("^seed([0-9]+)_.*","\\1",z$id))
  masses <- sapply(p$seeds,function(s) colSums(market(s,p)$mass))
  z$m <- masses[cbind(z$risk_class+1L,match(seed,p$seeds))]
  z$e <- z$m*z$share
  stopifnot(all(abs(1-z$loss_ratio)>1e-10))
  z$rev <- z$book_profit/(1-z$loss_ratio)
  z$loss <- z$rev*z$loss_ratio
  stopifnot(all(z$rev>0))
  sim <- read_ref(d,"simulation_diagnostics")
  extra <- read_ref(d,"extra_projections")
  list(panel=z,proj=rbind(sim[names(extra)],extra),active=read_ref(d,"presence_constraint_activity_T100"),
       box=read_ref(d,"price_bound_activity"),win=read_ref(d,"stationarity_window"),
       freeze=read_ref(d,"anchor_freeze_diagnostics_T100"))
}
first_event <- function(g) if(any(g$joint_repair)) min(g$period[g$joint_repair]) else NA_integer_
collect <- function(items) {
  fields <- names(items[[1]])
  setNames(lapply(fields,function(f)bind(lapply(items,function(z)z[[f]]))),fields)
}
fresh_main <- function(a,p,getrun) {
  collect(lapply(seq_len(nrow(a)),function(i) {
    r <- a[i,]; x <- getrun(r); g <- guard_diagnostics(x)
    h <- constraint_diagnostics(x); o <- optimization_diagnostics(x)
    cv <- subset(convergence_diagnostics(x),period %in% p$window)
    sk <- strategy_diagnostics(x)
    stopifnot(nrow(cv)==length(p$window))
    act <- if(nrow(h)) bind(lapply(split(h,h$constraint_label),function(h) {
      near <- h$slack <= p$near
      data.frame(id=r$id,constraint_label=h$constraint_label[1],
        number_inequalities=nrow(h),number_near_binding=sum(near),
        number_periods_near_binding=length(unique(h$period[near])),min_slack=min(h$slack))
    }))
    freeze <- aggregate(cbind(max_abs_best_response_minus_previous,
        max_abs_accepted_minus_previous)~period,sk,max)
    list(panel=panel_from_cells(x,r$id),
      proj=data.frame(id=r$id,first_projection=first_event(g),n_projections=sum(g$joint_repair)),
      active=act,box=data.frame(id=r$id,n_individual_solutions=nrow(o),
          lower_hits=sum(o$hit_lower),upper_hits=sum(o$hit_upper),
          min_selected_price=min(o$price_min),max_selected_price=max(o$price_max)),
      win=data.frame(id=r$id,max_price_change_last10=max(cv$max_price_change),
          max_share_change_last10=max(cv$max_share_change),
          min_slack=if(nrow(h))min(h$slack) else NA_real_,
          zero_steps=sum(g$zero_step),individual_negative_status=sum(o$convergence<0)),
      freeze=data.frame(id=r$id,seed=r$seed,anchor=r$anchor,freeze),
      jac=if(length(attr(x,"derivatives")))data.frame(id=r$id,t(attr(x,"derivatives"))))
  }))
}
check_panel <- function(z,ids,p) {
  stopifnot(nrow(z)==length(ids)*9L*(p$T+1L),setequal(z$id,ids),
    setequal(z$period,0:p$T),setequal(z$insurer,abc),setequal(z$risk_class,0:2),
    !anyDuplicated(z[c("id","period","insurer","risk_class")]),
    all(is.finite(as.matrix(z[c("quote","share","composition","book_profit","loss_ratio","e","m","loss","rev")]))),
    all(z$share>=0 & z$share<=1),all(z$composition>=0 & z$composition<=1),
    max(abs(z$rev-z$loss-z$book_profit))<1e-7,max(abs(z$e-z$m*z$share))<1e-8)
  risk <- interaction(z$id,z$period,z$risk_class,drop=TRUE)
  firm <- interaction(z$id,z$period,z$insurer,drop=TRUE)
  stopifnot(max(abs(tapply(z$share,risk,sum)-1))<1e-9,
            max(abs(tapply(z$composition,firm,sum)-1))<1e-9,
            max(abs(z$composition-z$e/ave(z$e,firm,FUN=sum)))<1e-9)
  z$centered <- z$book_profit-z$composition*ave(z$book_profit,firm,FUN=sum)
  stopifnot(max(abs(tapply(z$centered,firm,sum)))<1e-7)
  z[order(z$id,z$period,z$insurer,z$risk_class),]
}
endpoints <- function(z,plan,p) {
  y <- z[z$period==p$T,]
  bind(lapply(seq_len(nrow(plan)),function(i) {
    r <- plan[i,]; x <- y[y$id==r$id,]; stopifnot(nrow(x)==9)
    C <- x[x$insurer=="C",]; profit <- tapply(x$book_profit,x$insurer,sum)
    data.frame(r,share=100*C$share[3],gap=C$quote[3]-C$quote[1],
       A=unname(profit["A"]),B=unname(profit["B"]),C=unname(profit["C"]),
       market=sum(profit),Z=C$centered[3])
  }))
}
other_paths <- function(x,id) {
  z <- panel_from_cells(x,id)
  bind(lapply(abc,function(i) {
    y <- z[z$insurer==i,]; hi <- y$risk_class==2; lo <- y$risk_class==0
    data.frame(id=id,period=y$period[hi],insurer=i,
       all_pct=100*as.numeric(tapply(y$e,y$period,sum))/sum(y$m[y$period==0]),
       high_pct=100*y$share[hi],gap=y$quote[hi]-y$quote[lo],profit=as.numeric(tapply(y$book_profit,y$period,sum)))
  }))
}
bound_runs <- function(d,b,p,getrun) {
  if(is.null(getrun)) return(list(paths=read_ref(d,"paths"),bounds=read_ref(d,"bounds"),
                                 summary=read_ref(d,"summary")))
  collect(lapply(seq_len(nrow(b)),function(i) {
    r <- b[i,]; x <- getrun(r); o <- optimization_diagnostics(x)
    cv <- convergence_diagnostics(x)
    pair <- NULL
    if(r$upper==p$relaxed) {
      base <- b[b$upper==p$upper & b$nu==r$nu & b$seed==r$seed & b$scenario==r$scenario,]
      y <- getrun(base)
      delta <- function(suffix) {
        nm <- paste0(abc,suffix)
        max(abs(as.matrix(x[nm])-as.matrix(y[nm])))
      }
      pair <- data.frame(id_base=base$id,id_relaxed=r$id,max_quote_diff=delta("_prix"),
        max_share_diff_pp=100*delta("_part"),max_book_price_diff=delta("_pbar"),
        different_projection_dates=sum(guard_diagnostics(x)$joint_repair!=guard_diagnostics(y)$joint_repair))
    }
    list(paths=other_paths(x,r$id),bounds=pair,
      summary=data.frame(r,upper_hits=sum(o$hit_upper),lower_hits=sum(o$hit_lower),
        max_change_last10=max(cv$max_price_change[cv$period %in% p$window])))
  }))
}
sensitivity <- function(d,b,p,getrun) {
  if(is.null(getrun)) {
    y <- read_ref(d,"sensitivity_panel"); y$id <- y$file
    a <- read_ref(d,"sensitivity_slacks"); gd <- read_ref(d,"guarded_benchmark_seed123")
    tail <- read_ref(d,"sensitivity_diagnostics")
  } else {
    obj <- lapply(seq_len(nrow(b)),function(i) {
      r <- b[i,]; x <- getrun(r); h <- constraint_diagnostics(x)
      mn <- function(kind) { u <- h[h$constraint_label==kind,];as.numeric(tapply(u$slack,u$period,min)) }
      g <- guard_diagnostics(x); cv <- convergence_diagnostics(x)
      list(panel=panel_from_cells(x,r$id),guard=g,
        tail=data.frame(file=r$id,max_change_last10=max(cv$max_price_change[cv$period %in% p$window])),
        slack=data.frame(period=g$period,min_period=mn("period"),min_cumulative=mn("cumulative"),
                         file=r$id,projection=g$joint_repair))
    })
    y <- bind(lapply(obj,function(z)z$panel)); a <- bind(lapply(obj,function(z)z$slack))
    tail <- bind(lapply(obj,function(z)z$tail)); gd <- obj[[1]]$guard
  }
  y <- check_panel(y,b$id,p)
  stopifnot(nrow(a)==nrow(b)*p$T,!anyDuplicated(a[c("file","period")]),setequal(a$file,b$id))
  stats <- bind(lapply(b$id,function(id) {
    t <- a[a$file==id,]; j <- which(t$projection==1)
    data.frame(first=if(length(j)) min(t$period[j]) else NA_integer_,count=length(j),
       period_near=sum(t$min_period<=p$near),cum_near=sum(t$min_cumulative<=p$near),
       min_slack=min(t$min_period,t$min_cumulative))
  }))
  end <- cbind(endpoints(y,b,p),stats,window=take(tail,b$id,"file")$max_change_last10)
  list(panel=y,end=end,slacks=a,guard=gd)
}
lagged <- function(d,b,p,getrun) {
  if(is.null(getrun)) return(list(audit=read_ref(d,"audit_08_09"),first=read_ref(d,"reported_summary")))
  objs <- lapply(seq_len(nrow(b)),function(i){
    r <- b[i,]; x <- getrun(r); o <- optimization_diagnostics(x)
    h <- constraint_diagnostics(x); h$seed <- r$seed
    stopifnot(nrow(h)==2*3*p$M*p$T,!any(guard_diagnostics(x)$joint_repair))
    counts <- bind(lapply(c("period","cumulative"),function(k) {
      u <- h[h$constraint_label==k,]
      bind(lapply(p$thresholds,function(tol) {
        v <- u[u$slack < -tol,]
        data.frame(seed=r$seed,type=k,tol=tol,periods=length(unique(v$period)),violations=nrow(v),
          maximum=if(nrow(v)) -100*min(v$slack) else 0,mean=if(nrow(v)) -100*mean(v$slack) else NA_real_,
          fallbacks=sum(is.na(o$convergence)),first=if(nrow(v)) min(v$period) else NA_integer_,id=r$id)
      }))
    }))
    list(audit=counts,slacks=h,status=data.frame(seed=r$seed,status=o$convergence,insurer=o$insurer,period=o$period))
  })
  z <- bind(lapply(objs,function(x)x$audit))
  list(audit=z,first=z[z$tol==min(p$thresholds),c("id","type","first")],
       slacks=bind(lapply(objs,function(x)x$slacks)),status=bind(lapply(objs,function(x)x$status)))
}
replay_checks <- function(a,p,cache,getrun) {
  fields <- as.vector(outer(abc,c("_prix","_part","_pbar"),paste0))
  diffpath <- function(x,y,h) {
    cut <- function(z)as.matrix(z[z$period<=h,fields])
    max(abs(cut(x)-cut(y)))
  }
  z <- list(); f <- list()
  for(s in p$seeds) {
    r <- take(a,key(s)); original <- getrun(r)
    for(h in c(6L,50L)){
      y <- solve_one(r,p,h,cache)
      z[[length(z)+1]] <- data.frame(seed=s,dates=h,delta_prefix=diffpath(y,original,h),
        same_calendar=identical(guard_diagnostics(original)$joint_repair[1:h],guard_diagnostics(y)$joint_repair))
    }
    for(k in c("proposed","previous")){
      r <- take(a,key(s,anchor=k)); choice <- if(k=="proposed")"first" else "best"
      fast <- solve_one(r,p,50L,cache,choice,TRUE)
      old <- solve_one(r,p,50L,cache,choice,FALSE)
      f[[length(f)+1]] <- data.frame(seed=s,configuration=paste(k,choice,sep="_"),
        max_abs_gap_vs_original=diffpath(fast,old,50L),
        same_projection_calendar=identical(guard_diagnostics(fast)$joint_repair,guard_diagnostics(old)$joint_repair))
    }
  }
  list(prefix=bind(z),fd=bind(f))
}

# Independent diagnostics on selected joint projections -------------------------------------------------
audit_projections <- function(plan,getrun) {
  chk <- function(ok,...) if(!isTRUE(ok))stop(paste0(...,collapse=""))
  ACTIVE_TOL <- 2e-6
  FEAS_TOL <- 1.01e-8
  REOPT_MAXEVAL <- 350L
  LOCAL_REOPT_PERIODS <- c(32L,33L)
  ordered_period <- function(d,t) {
    x <- d[d$period==t,,drop=FALSE]
    x <- x[order(x$commune_id,x$risk_class),,drop=FALSE]
    chk(nrow(x)==60L &&
        identical(as.integer(x$commune_id),rep(0:19,each=3)) &&
        identical(as.integer(x$risk_class),rep(0:2,20)),
        'Mauvaise grille commune/classe a t=',t)
    x
  }
  price_vector <- function(x) {
    if(is.list(x) && !is.data.frame(x)) {
      return(c(as.numeric(x$A[1L,1L]),as.numeric(x$B[,1L]),
               as.numeric(t(x$C))))
    }
    c(x$A_prix[1L],x$B_prix[x$risk_class==0L],x$C_prix)
  }
  w <- c(60,rep(3,20),rep(1,60)) / 180
  chk(length(w)==81L && abs(sum(w)-1)<1e-12,'Poids W incorrects.')
  box_low <- rep(.01,81L)
  box_up <- rep(1e6,81L)

  # Calcul INDEPENDANT des 120 contraintes et de leur jacobien analytique.
  # Notation g(z)=-slack(z) <= 0. Les 2 blocs par assureur sont
  # [20 contraintes periodiques ; 20 contraintes cumulatives].
  evaluate_gJ <- function(z,prev,initial,lambda=.35) {
    I <- 20L; R <- 3L; nr <- 2L*I
    chk(length(z)==81L && all(is.finite(z)), 'Prix vectoriels invalides.')
    rho <- matrix(initial$risk_proportion,I,R,byrow=TRUE)
    p <- list(A=matrix(z[1L],I,R),
              B=matrix(rep(z[2:21],each=R),I,R,byrow=TRUE),
              C=matrix(z[22:81],I,R,byrow=TRUE))
    v <- lapply(p,function(P)-P)
    vmax <- Reduce(pmax,v)
    ex <- lapply(v,function(U)exp(U-vmax))
    denom <- Reduce(`+`,ex)
    sig <- lapply(ex,function(x)x/denom)
    initials <- lapply(c('A','B','C'),function(nm)
       matrix(initial[[paste0(nm,'_part')]],I,R,byrow=TRUE))
    olds <- lapply(c('A','B','C'),function(nm)
       matrix(prev[[paste0(nm,'_part')]],I,R,byrow=TRUE))
    g <- numeric(3L*nr)
    J <- matrix(0,3L*nr,81L)
    for(i in 1:3) {
      nshare <- (1-lambda)*olds[[i]]+lambda*sig[[i]]
      old_m <- rowSums(rho*olds[[i]])
      ini_m <- rowSums(rho*initials[[i]])
      cur_m <- rowSums(rho*nshare)
      g[((i-1L)*nr+1L):((i-1L)*nr+I)] <- .99*old_m-cur_m
      g[((i-1L)*nr+I+1L):(i*nr)] <- .75*ini_m-cur_m
    }
    for(m in 1:I) for(r in 1:R) {
      q <- vapply(sig,function(M)M[m,r],numeric(1))
      for(i in 1:3) for(j in 1:3) {
        d <- lambda*rho[m,r]*q[i]*((i==j)-q[j])
        colj <- if(j==1L)1L else if(j==2L)1L+m
                else 1L+I+(m-1L)*R+r
        rowj <- (i-1L)*nr+m
        J[rowj,colj] <- J[rowj,colj]+d
        J[rowj+I,colj] <- J[rowj+I,colj]+d
      }
    }
    list(g=g,J=J)
  }

  # Estimation non negative des multiplicateurs actifs de KKT, en base R.
  # Le residu est la distance de -grad f au cone des gradients actifs.
  stationarity <- function(g,J,z,anchor) {
    grad <- 2*w*(z-anchor)
    idx <- which(g>=-ACTIVE_TOL)
    lb <- which(z<=box_low+ACTIVE_TOL)
    ub <- which(z>=box_up-ACTIVE_TOL)
    A <- if(length(idx)) t(J[idx,,drop=FALSE]) else
         matrix(0,nrow=length(z),ncol=0L)
    gact <- if(length(idx)) g[idx] else numeric()
    if(length(lb)) for(k in lb) {
      c0 <- numeric(length(z));c0[k] <- -1
      A <- cbind(A,c0);gact <- c(gact,box_low[k]-z[k])
    }
    if(length(ub)) for(k in ub) {
      c0 <- numeric(length(z));c0[k] <- 1
      A <- cbind(A,c0);gact <- c(gact,z[k]-box_up[k])
    }
    if(ncol(A)==0L) {
      return(list(n_active=0L,n_bounds=0L,
         residual_inf=max(abs(grad)),
         residual_relative=max(abs(grad))/max(1e-8,max(abs(grad))),
         complementarity=0,nnls_convergence=0L,multipliers=numeric()))
    }
    norms <- sqrt(colSums(A^2))
    chk(all(norms>1e-14),'Gradients de contraintes actives nuls.')
    As <- sweep(A,2L,norms,'/')
    fn <- function(m) {
      res <- as.numeric(grad+As%*%m)
      sum(res^2)/2
    }
    gr <- function(m) as.numeric(crossprod(As,grad+As%*%m))
    fit <- stats::optim(rep(0,ncol(As)),fn,gr,
       method='L-BFGS-B',lower=rep(0,ncol(As)),
       control=list(maxit=5000L,pgtol=1e-11,factr=1e4))
    mu <- pmax(0,fit$par/norms)
    resid <- grad+as.numeric(A%*%mu)
    list(n_active=length(idx),n_bounds=length(lb)+length(ub),
         residual_inf=max(abs(resid)),
         residual_relative=max(abs(resid))/max(1e-8,max(abs(grad))),
         complementarity=if(length(mu))max(abs(mu*gact))else 0,
         nnls_convergence=as.integer(fit$convergence),multipliers=mu)
  }

  # Recherche d'une amelioration depuis le point accepte : meme objectif,
  # contraintes et jacobien, mais seulement un demarrage local.
  local_reopt <- function(z,anchor,prev,initial,initial_g) {
    f <- function(x)sum(w*(x-anchor)^2)
    grad <- function(x)2*w*(x-anchor)
    gf <- function(x)evaluate_gJ(x,prev,initial)$g
    jf <- function(x)evaluate_gJ(x,prev,initial)$J
    sol <- tryCatch(nloptr::slsqp(x0=z,fn=f,gr=grad,
       hin=gf,hinjac=jf,lower=box_low,upper=box_up,
       nl.info=FALSE,deprecatedBehavior=FALSE,
       control=list(maxeval=REOPT_MAXEVAL,xtol_rel=1e-10)),
       error=function(e)e)
    if(inherits(sol,'error') || is.null(sol$par)) {
      return(list(status=NA_integer_, feasible=FALSE,
                  objective_new=NA_real_, improvement=NA_real_,
                  distance_max=NA_real_,error=if(inherits(sol,'error'))
                       conditionMessage(sol) else 'No solution'))
    }
    gn <- gf(sol$par)
    feasible <- all(is.finite(gn)) && max(gn)<=FEAS_TOL &&
      min(sol$par)>=.01-1e-9 && max(sol$par)<=1e6+1e-8
    list(status=as.integer(sol$convergence),feasible=feasible,
         objective_new=f(sol$par),
         improvement=if(feasible)f(z)-f(sol$par)else NA_real_,
         distance_max=max(abs(sol$par-z)),error='')
  }

  # Gradient du jacobien : controle differences finies centrees sur les
  # quatre premiers points de projection (2 seeds x 2 ancrages).
  jacobian_fd <- function(z,prev,initial,step=1e-5) {
    analytic <- evaluate_gJ(z,prev,initial)$J
    n <- length(z)
    fd <- matrix(0,nrow(analytic),n)
    for (j in seq_len(n)) {
      zp <- z;zm <- z;zp[j] <- zp[j]+step;zm[j] <- zm[j]-step
      fd[,j] <- (evaluate_gJ(zp,prev,initial)$g-
                   evaluate_gJ(zm,prev,initial)$g)/(2*step)
    }
    max(abs(fd-analytic))
  }

  rows <- list()
  for(seed in c(123L,456L)) for(anchor in c("proposed","previous")) {
    d <- getrun(take(plan,key(seed,anchor=anchor)))
    gd <- guard_diagnostics(d)
    sl <- constraint_diagnostics(d)
    dates <- if(anchor=="proposed") c(32L,33L) else c(32L,33L,75L,99L)
    actual <- gd$period[gd$joint_repair]
    if(!all(dates %in% actual))
      warning("Projection calendar differs for ",seed," / ",anchor,". Only actual events are audited.")
    for(t in intersect(dates,actual)) {
      cur <- ordered_period(d,t)
      prev <- ordered_period(d,t-1L)
      initial <- ordered_period(d,0L)
      z <- price_vector(cur)
      a <- price_vector(attr(d,"projection_targets")[[t]])
      chk(length(z)==81L && length(a)==81L && all(is.finite(c(z,a))),
          'Dimension invalide des prix au point projete.')
      gJ <- evaluate_gJ(z,prev,initial)
      check_sl <- numeric()
      for(nm in c('A','B','C')) for(kind in c('period','cumulative')) {
        part <- sl[sl$period==t & sl$insurer==nm &
                   sl$constraint_label==kind,,drop=FALSE]
        chk(nrow(part)==20L,'Diagnostic de contraintes incomplet t=',t)
        part <- part[order(part$unit),,drop=FALSE]
        check_sl <- c(check_sl,-part$slack)
      }
      slack_error <- max(abs(gJ$g-check_sl))
      chk(slack_error<1e-10,'Les contraintes reconstruites different, seed=',
          seed,'/',anchor,' t=',t,' ; erreur=',slack_error)
      primal <- max(0,max(gJ$g),max(box_low-z),max(z-box_up))
      chk(primal<=FEAS_TOL,'Faisabilite de la projection depassee ',
          seed,'/',anchor,' t=',t,' ; violation=',primal)
      st <- stationarity(gJ$g,gJ$J,z,a)
      fd <- if(t %in% LOCAL_REOPT_PERIODS) jacobian_fd(z,prev,initial)
            else NA_real_
      re <- if(t %in% LOCAL_REOPT_PERIODS)
              local_reopt(z,a,prev,initial,gJ$g)
            else list(status=NA_integer_,feasible=NA,
                      objective_new=NA_real_,improvement=NA_real_,
                      distance_max=NA_real_,error='non effectue')
      gr <- gd[gd$period==t,,drop=FALSE]
      check_distance <- sum(w*(z-a)^2)
      stored_distance <- gr$repair_distance[1L]
      dist_err <- abs(check_distance-stored_distance)
      chk(dist_err < 1e-9,
          'Distance a l ancrage incorrecte seed=',seed,
          '/',anchor,' t=',t,' ; err=',dist_err)
      row <- data.frame(seed=seed,anchor=anchor,period=t,
        solver_status_original=gr$repair_solver_status[1L],
        start_original=gr$repair_chosen_start[1L],
        distance_objective=check_distance,
        distance_vs_diagnostic=dist_err,
        max_constraint_reconstruction_error=slack_error,
        max_primal_violation=primal,
        n_constraints_active=st$n_active,
        n_bounds_active=st$n_bounds,
        kkt_stationarity_inf=st$residual_inf,
        kkt_stationarity_relative=st$residual_relative,
        kkt_complementarity=st$complementarity,
        kkt_nnls_status=st$nnls_convergence,
        max_jacobian_fd_error=fd,
        local_reopt_status=re$status,
        local_reopt_feasible=re$feasible,
        local_objective_improvement=re$improvement,
        max_price_displacement_reopt=re$distance_max,
        reopt_message=re$error,stringsAsFactors=FALSE)
      rows[[length(rows)+1L]] <- row

    }
  }
  if(!length(rows)) stop("None of the requested dates is a projection.")
  bind(rows)
}

# Figures 1–7 -------------------------------------------------
# Graphics use one vertical scale across all panels in each figure.
plot_ids <- c("premium-facets-all-insurers","market-share-facets",
              "portfolio-composition-facets","loss-ratio-facets",
              "sensitivity-premium-gap","sensitivity-market-shares","sensitivity-profits")
plot_setup <- function(file,w,h) {
  if(capabilities("cairo")) png(file,width=w,height=h,units="in",res=320,type="cairo",pointsize=11)
  else png(file,width=w,height=h,units="in",res=320,pointsize=11)
  par(family="sans",col="#153148",col.axis="#344b5e",col.lab="#153148",
      fg="#1d364c",xaxs="i",yaxs="i",las=1,mgp=c(2,.46,0),tcl=-.19)
}
panel_axes <- function(xlim,ylim,xt,yt,xlab=xt,left=TRUE,bottom=TRUE) {
  plot.new();plot.window(xlim,ylim);abline(h=yt,col="#dee6ed",lwd=.9)
  axis(1,at=xt,labels=if(bottom)xlab else FALSE,cex.axis=.94)
  axis(2,at=yt,labels=if(left)yt else FALSE,cex.axis=.94)
}
topkey <- function(names,cols,styles=NULL) {
  par(oma=rep(0,4),cex=.88)
  par(fig=c(.03,.97,.928,1),mar=rep(0,4),new=TRUE)
  plot.new();plot.window(c(0,1),c(0,1))
  if(is.null(styles)) legend("center",names,fill=cols,border=NA,bty="n",horiz=TRUE,cex=1.08)
  else legend("center",names,col=cols,lty=styles,lwd=2.5,bty="n",horiz=TRUE,cex=1.07)
}
facets <- function(k,z,p,where) {
  stopifnot(k %in% 1:4)
  ids <- key(p$seeds[1],regimes,p$lambda)
  x <- z[z$id %in% ids,]
  x <- x[order(x$period),]
  by_risk <- k %in% c(2,4)
  color <- if(by_risk)c("#485367","#1574ac","#be413a") else c("#14816c","#dba535","#b84042")
  labels <- if(by_risk)paste("Insurer",abc) else risks
  rows <- if(by_risk)paste(risks,"risk") else paste("Insurer",abc)
  ylab <- c("Current quote / initial pooled quote","Market share (%)",
            "Share of insurer's book (%)","Expected book loss ratio")[k]
  y <- switch(k,x$quote/ave(x$quote,x$id,x$insurer,x$risk_class,FUN=function(q)q[1]),
              100*x$share,100*x$composition,x$loss_ratio)
  ylim <- switch(k,extendrange(y,f=.06),c(0,max(62,y+1)),c(0,100),c(0,max(y)*1.06))
  yt <- if(k==2)seq(0,ylim[2],20) else if(k==3)c(0,50,100) else pretty(ylim,n=4)
  yt <- yt[yt>=ylim[1]&yt<=ylim[2]]
  x$value <- y
  if(k==3)x <- x[x$period %in% p$dates,]
  write.csv(x[c("id","period","insurer","risk_class","value")],file.path(where,paste0("fig",k,".csv")),row.names=FALSE)
  path <- file.path(where,paste0(plot_ids[k],".png"))
  plot_setup(path,10.4,6.85);on.exit(dev.off())
  par(mfrow=c(3,4),cex=.79,oma=c(3.6,4.6,5.5,4.1),mar=c(.9,1.55,.8,.52))
  for(r in 1:3) for(cc in 1:4) {
    u <- x[x$id==ids[cc] & (if(k==2)x$risk_class==r-1L else x$insurer==abc[r]),]
    if(k==3)panel_axes(c(.44,4.56),ylim,1:4,yt,p$dates,cc==1,r==3)
    else panel_axes(c(0,p$T),ylim,c(0,50,100),yt,left=cc==1,bottom=r==3)
    if(k!=3)abline(h=if(k==2)100/3 else 1,lty=3,lwd=1.2,col="#55626b")
    base <- rep(0,4)
    for(j in (if(k==3)1:3 else 3:1)) {
      a <- u[if(by_risk)u$insurer==abc[j] else u$risk_class==j-1L,]
      if(k==3){
        rect(1:4-.37,base,1:4+.37,base+a$value,col=color[j],border=NA)
        base <- base+a$value
      } else lines(a$period,a$value,col=color[j],lty=c(1,2,4)[j],lwd=2.1)
    }
    if(r==1)mtext(c("No constraint","National","Commune","Risk class")[cc],3,.55,font=2,cex=.98)
    if(cc==4)text(par("usr")[2]+.082*diff(par("usr")[1:2]),mean(ylim),rows[r],srt=-90,xpd=NA,font=2,cex=1.06)
  }
  mtext("Iteration",1,outer=TRUE,line=1.4,cex=.96)
  mtext(ylab,2,outer=TRUE,line=2.05,las=0,cex=.96)
  topkey(labels,color,if(k==3)NULL else c(1,2,4))
  invisible(path)
}
sensitivity_plot <- function(k,z,end,p,where) {
  stopifnot(k %in% 5:7)
  line <- k==6
  colors <- c("#1766a1","#ba4a27"); cols <- c("#16826f","#294d93","#bf5024")
  ylab <- c("Quote gap (normalized units)","Share of high-risk households (%)",
            "Book profit (normalized units)")[k-4]
  q <- subset(z,insurer=="C" & risk_class==2 & id %in% end$id)
  vals <- switch(k-4,end$gap,100*q$share,end$C)
  frame <- if(line)q[c("id","period")] else data.frame(id=end$id,period=p$T)
  frame$value <- vals
  write.csv(frame,file.path(where,paste0("fig",k,".csv")),row.names=FALSE)
  path <- file.path(where,paste0(plot_ids[k],".png"))
  plot_setup(path,9.65,6.95);on.exit(dev.off())
  par(mfrow=c(2,2),oma=c(.9,4.7,3.7,.55),mar=c(if(line)3.1 else 2.3,2.3,2.35,.8))
  ylim <- c(min(0,vals*1.2),max(c(3.15,36,6850)[k-4],vals*if(line)1.05 else 1.15))
  yt <- pretty(ylim,4);yt <- yt[yt>=ylim[1]&yt<=ylim[2]]
  rates <- lapply(p$rates,function(l)bquote(lambda == .(sprintf("%.2f",l))))
  for(j in 0:3) {
    seed <- if(j==0)p$seeds[1] else rep(p$seeds,each=2)
    anchor <- if(j==0)"proposed" else rep(c("proposed","previous"),2)
    ids <- key(seed,rate=if(j==0)p$rates else p$rates[j],anchor=anchor)
    title <- if(j==0)"(a)  Seed 123, proposed anchor" else
      bquote(.(paste0("(",letters[j+1],")"))~~lambda == .(sprintf("%.2f",p$rates[j])))
    if(line){
      panel_axes(c(0,p$T),ylim,seq(0,p$T,25),yt,left=j%%2==0)
      for(i in seq_along(ids)){
        a <- frame[frame$id==ids[i],]
        lines(a$period,a$value,lwd=2.25,col=if(j==0)cols[i] else colors[ceiling(i/2)],
              lty=if(j==0 || i%%2==1)1 else 2)
      }
      if(!j)legend("topright",legend=as.expression(rates),col=cols,lty=1,lwd=2,
                   cex=.88,bty="n",inset=c(0,.01))
      mtext("Iteration",1,1.65,cex=.89)
    } else {
      at <- if(j==0)1:3 else 1:2
      panel_axes(c(.5,length(at)+.5),ylim,at,yt,
                 if(j==0)as.expression(rates) else paste("Seed",p$seeds),left=j%%2==0)
      xx <- if(j==0)at else rep(at,each=2)+c(-.193,.193)
      h <- take(frame,ids)$value
      w <- if(!j).31 else .177
      rect(xx-w,0,xx+w,h,col=if(!j)colors[1] else colors,border=NA)
      text(xx,h+diff(ylim)*.047,sprintf(if(k==5)"%.4f" else "%.2f",h),cex=.9)
    }
    mtext(title,3,.68,cex=1,font=2)
  }
  mtext(ylab,2,outer=TRUE,las=0,line=2.7,cex=.98)
  if(line)topkey(c("123 proposed","123 previous","456 proposed","456 previous"),
                 rep(colors,each=2),c(1,2,1,2))
  else topkey(c("Proposed","Previous"),colors)
  invisible(path)
}

# Output for GitHub and CSV -------------------------------------------------
save_data <- function(x,file) {
  write.csv(x,file,row.names=FALSE,na="",fileEncoding="UTF-8")
  invisible(x)
}
fixed <- function(x,n=2L) formatC(x,format="f",digits=n,big.mark=",",decimal.mark=".")
show_table <- function(x) {
  # Pipe tables keep column names, trailing zeros and the manuscript's units.
  char <- function(v) if(is.numeric(v))format(v,trim=TRUE,digits=7) else as.character(v)
  m <- do.call(cbind,lapply(x,char))
  lines <- function(v)paste0("| ",paste(v,collapse=" | ")," |")
  cat("\n",lines(names(x)),"\n",lines(c(":---",rep("---:",ncol(x)-1))),"\n",
      paste(apply(m,1,lines),collapse="\n"),"\n\n",sep="")
  invisible(x)
}
paper_table <- function(i,x) {
  save_data(x,file.path(tbl,sprintf("table%02d.csv",i)))
  show_table(x)
}
show_plot <- function(path,alt) {
  stopifnot(file.exists(path))
  cat("\n![",alt,"](",path,")\n\n",sep="")
}

