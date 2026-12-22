# Derived from replication.qmd. Run with Rscript run.R [archive|smoke|full].
# Also works with source("/path to/repository/run.R") without changing the working directory.
local({
  paths <- unlist(lapply(sys.frames(), function(f) f$ofile))
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
  file <- if(length(paths)) tail(paths,1L) else if(length(cli)) cli[1L] else "run.R"
  home <- dirname(normalizePath(file,mustWork=TRUE))
  argv <- if(length(paths)) character() else commandArgs(trailingOnly=TRUE)
  execute <- function() {
    old <- setwd(home)
    oldopt <- options()
    on.exit({setwd(old);options(oldopt)},add=TRUE)
    options(stringsAsFactors=FALSE, digits=7, OutDec=".")
    RNGkind("Mersenne-Twister","Inversion","Rejection")
    source("functions.R", local=TRUE)
    data_dir <- "data"
    mode <- match.arg(if(length(argv)) argv[[1L]] else Sys.getenv("CLIMATE_MODE","archive"),c("archive","full","smoke"))
    fresh <- mode=="full"
    workers <- as.integer(Sys.getenv("CLIMATE_WORKERS","1"))
    cache <- Sys.getenv("CLIMATE_CACHE","cache")
    stopifnot(is.finite(workers),workers>=1)
    out <- function(x) if(fresh) file.path("fresh",x) else x
    tbl <- out("tables")
    fig <- out("figures")
    diag_dir <- out("diagnostics")
    for(d in c(tbl,fig,diag_dir))dir.create(d,recursive=TRUE,showWarnings=FALSE)
    record <- function(x,name)save_data(x,file.path(diag_dir,paste0(name,".csv")))

    cat(if(fresh)"**Inputs** · New solver runs.\n\n" else
        "**Inputs** · Archived simulation outputs and published quote summaries.\n\n")

    quotes <- data.frame(
      Location=rep(c("RGA, Beaumont","Flood, Guipry-Messac"),each=4),
      Provider=rep(paste0("Q",1:4),2), tested=5L, low=5L,
      high=c(5,5,5,1,5,5,5,0),
      low_eur=c(115,400,409,202,110,313,288,164),
      high_eur=c(115,400,511,187,110,313,444,NA))
    stopifnot(all(is.na(quotes$high_eur)==(quotes$high==0)))
    with(quotes,paper_table(1,data.frame(Location,Provider,
      Offers_low=paste0(low,"/",tested),Offers_high=paste0(high,"/",tested),
      Premium_low=low_eur,Premium_high=ifelse(high==0,"n.r.",high_eur))))
    rates <- transform(quotes,low_pct=100*low/tested,high_pct=100*high/tested,
                       premium_change_pct=100*(high_eur/low_eur-1))
    record(rates,"quote_contrasts")
    show_table(subset(rates,Provider=="Q3",c(Location,Provider,premium_change_pct)))

    cfg <- list(
      seeds=c(123L,456L), T=100L, M=20L, R=3L, population=500,
      architecture=c(A="national", B="communal", C="communal_risk"),
      dirichlet=c(1,1,1), rho=c(.1,.6,.9), kappa=c(.2,.5,.8),
      alpha=10, eta=1, beta=1, v=c(A=0,B=0,C=0),
      lambda=.35, nu=.70, epsilon=.01, cumulative=.25,
      lower=.01, upper=1e6, relaxed=1e8, tolerance=1e-8,
      near=1e-6, halvings=26L, starts=5L, joint_starts=4L,
      individual_evals=2000L, joint_evals=600L, xtol=1e-8, joint_xtol=1e-9,
      rates=c(.20,.35,.70), damping=c(.05,.10,.15,.20,.70),
      factors=c(.5,1.25), thresholds=10^c(-8,-6,-4,-3,-2),
      dates=c(0L,32L,50L,100L), window=91:100
    )

    pair <- function(...)paste(...,sep=", ")
    vec <- function(v)paste(v,collapse=", ")
    with(cfg,paper_table(2,data.frame(
      Parameter=c("M, R","N_m, N_mr","omega_m","rho, kappa","alpha, eta","beta, v_i",
                  "lambda, nu","epsilon, epsilon_cum","Quote bounds","Initial shares, premiums",
                  "Pooled quote","Seeds and horizon"),
      Value=c(pair(M,R),pair(population,paste(population,"x omega_mr")),
              paste0("Dirichlet(",vec(dirichlet),")"),paste(vec(rho),"/",vec(kappa)),
              pair(alpha,eta),pair(beta,paste(unique(v),"for all firms")),pair(lambda,nu),
              pair(epsilon,cumulative),pair(lower,upper),"1/3, pooled quote",
              "Mean cost + 3/(2 beta)",paste(vec(seeds),"/",T)),
      Meaning=c("Communes and classes","Synthetic households","Independent by commune",
        "Frequency and cost factors","Cost scale, eta > 0","Price sensitivity > 0 and brand terms",
        "Reallocation and damping in (0,1]","Relative loss caps in [0,1]",
        "Computational interval","Symmetric starting state","One national tariff per firm",
        "Two markets, 100 updates"))))

    markets <- lapply(cfg$seeds,market,p=cfg)
    initial <- bind(lapply(seq_along(markets),function(j){
      x <- markets[[j]]
      record(data.frame(commune=rep(1:cfg$M,cfg$R),class=rep(risks,each=cfg$M),
                        mass=c(x$mass),cost=c(x$cost)),paste0("cells_",cfg$seeds[j]))
      data.frame(seed=cfg$seeds[j],mass=sum(x$mass),high=sum(x$mass[,3]),
                 mean_cost=weighted.mean(x$cost,x$mass),pooled=x$initial)
    }))
    show_table(record(initial,"initial_markets"))
    show_table(data.frame(initial_share=1/3,first_floor=(1-cfg$epsilon)/3,
                          cumulative_floor=(1-cfg$cumulative)/3))

    plan <- design(cfg)
    record(plan,"plan")
    a <- subset(plan,group=="main")
    b <- subset(plan,group=="bounds")
    oat <- subset(plan,group=="oat")
    lag <- subset(plan,group=="lagged")
    show_table(data.frame(Experiment=c("Main","One factor","Lagged","Bounds and damping"),
      Trajectories=c(nrow(a),nrow(oat),nrow(lag),nrow(b))))
    if(mode=="smoke") {
      short <- b[c(1,2,5,13,14),]
      batch(short,cfg,cache,workers,1L)
      message("Five one-update runs passed all structural checks.")
      return(invisible(TRUE))
    }
    getrun <- NULL
    if(fresh){
      batch(plan,cfg,cache,workers)
      getrun <- function(row)solve_one(row,cfg,cache=cache)
    }
    main <- if(fresh)fresh_main(a,cfg,getrun) else archive_main(data_dir,cfg)
    z <- check_panel(main$panel,a$id,cfg)
    end <- endpoints(z,a,cfg)
    record(end,"endpoints")
    if(fresh)record(z[c("id","period","insurer","risk_class","quote","share","composition",
                        "loss_ratio","book_profit")],"main_panel")
    record(z[c("id","period","insurer","risk_class","centered")],"centered_paths")

    show_plot(facets(1,z,cfg,fig),"Relative current quotes by insurer, risk class and monitoring rule")
    low <- subset(z,id==key(123,"unconstrained") & risk_class==0 & period %in% c(0,100))
    show_table(low[c("period","insurer","quote")])
    jumps <- subset(main$freeze,id==key() & period %in% 31:33,
                    c(period,max_abs_accepted_minus_previous))
    show_table(record(jumps,"first_projection_neighbourhood"))

    show_plot(facets(2,z,cfg,fig),"Market shares within each risk class, in percent")

    main_ids <- function(s)c(key(s,regimes),key(s,anchor="previous"))
    labels <- c("Unconstrained","National / proposed","Commune / proposed",
                "Risk class / proposed","Commune / previous")
    u <- take(end,main_ids(123))
    v <- take(end,main_ids(456))
    paper_table(3,data.frame(Scenario=labels,C_high_123=fixed(u$share),
       Profit_123=fixed(u$market),C_high_456=fixed(v$share),Profit_456=fixed(v$market)))

    both <- rbind(u,v)
    paper_table(4,with(both,data.frame(Seed=seed,Scenario=rep(labels,2),
                         A=fixed(A),B=fixed(B),C=fixed(C))))

    show_plot(facets(3,z,cfg,fig),"Risk mix at dates 0, 32, 50 and 100")

    show_plot(facets(4,z,cfg,fig),"Expected loss ratios by insurer and class, with break-even at one")

    ix <- c(3,5,1,2,4)
    ids <- c(main_ids(123)[ix],key(123,rate=c(.20,.70)))
    H <- take(subset(z,period==cfg$T & risk_class==2 & insurer=="C"),ids)
    row5 <- c(labels[ix],"Commune / proposed 0.20","Commune / proposed 0.70")
    paper_table(5,data.frame(Regime=row5,Exposure=fixed(H$e),Claims=fixed(H$loss),
                             Revenue=fixed(H$rev),Loss_ratio=fixed(H$loss_ratio)))
    show_table(data.frame(Regime=row5[1:2],Cost=fixed(H$loss/H$e)[1:2],
                          Paid=fixed(H$rev/H$e)[1:2]))
    market_high <- aggregate(cbind(e,loss,rev,book_profit)~id+period,
      subset(z,risk_class==2 & id %in% ids[1:3]),sum)
    market_high <- transform(market_high,cost=loss/e,paid=rev/e,margin=book_profit/e)
    record(market_high,"high_risk_market")
    show_table(subset(market_high,period %in% c(0,100),c(id,period,cost,paid,margin)))

    ix6 <- c(3,1,2,4)
    Z <- bind(lapply(main_ids(123)[ix6],function(i)
      z[z$id==i & z$period==cfg$T & z$insurer=="C",]))
    paper_table(6,data.frame(Regime=rep(regime_names[ix6],each=3),Class=risks[1+Z$risk_class],
      Exposure=fixed(Z$e),Book_margin=fixed(Z$book_profit),Centered=fixed(Z$centered)))
    track <- subset(z,insurer=="C" & risk_class==2 &
       ((id==key() & period %in% c(0,50,100)) |
        (id %in% c(key(anchor="previous"),key(123,"risk_class")) & period==100)),
       c(id,period,book_profit,centered))
    show_table(record(track,"centered_examples"))

    comm <- subset(end,scenario=="commune")
    show_table(data.frame(lambda=cfg$rates,epsilon_over_lambda=cfg$epsilon/cfg$rates))
    gap_ranges <- bind(lapply(split(comm,list(comm$seed,comm$anchor)),function(x)
      data.frame(seed=x$seed[1],anchor=x$anchor[1],min=min(x$gap),max=max(x$gap),
                 width=diff(range(x$gap)))))
    show_table(record(gap_ranges,"quote_gap_ranges"))
    show_plot(sensitivity_plot(5,z,comm,cfg,fig),"Insurer C's high-minus-low quote gap")

    show_plot(sensitivity_plot(6,z,comm,cfg,fig),"High-risk share under both correction anchors")
    delta <- bind(lapply(cfg$seeds,function(s)bind(lapply(cfg$rates,function(l){
      path <- function(k)z$share[z$id==key(s,rate=l,anchor=k) & z$risk_class==2 & z$insurer=="C"]
      d <- path("previous")-path("proposed")
      data.frame(seed=s,lambda=l,first=which(abs(d)>1e-7)[1]-1L,delta_pp=100*d[cfg$T+1L])
    }))))
    show_table(record(delta,"first_divergence"))

    show_plot(sensitivity_plot(7,z,comm,cfg,fig),"Book profit by seed, rate and correction anchor")
    comparison <- merge(comm,main$proj,by="id")
    comparison <- comparison[order(comparison$seed,comparison$lambda,comparison$anchor),
      c("seed","lambda","anchor","share","gap","C","first_projection","n_projections")]
    show_table(record(comparison,"lambda_anchor_comparison"))
    effects <- bind(lapply(split(comparison,list(comparison$seed,comparison$anchor)),function(x)
      data.frame(seed=x$seed[1],anchor=x$anchor[1],change_pp=x$share[3]-x$share[1],
        change_gap=x$gap[3]-x$gap[1],gap_pct=100*(x$gap[3]/x$gap[1]-1),profit=x$C[3]-x$C[1])))
    show_table(record(effects,"lambda_70_minus_20"))

    contrasts <- bind(lapply(list(u,v),function(x)data.frame(seed=x$seed,rule=labels,
      change_high_pp=x$share-x$share[1],change_C_profit=x$C-x$C[1])))
    show_table(record(contrasts,"contrasts_to_unconstrained"))

    core_ids <- a$id[1:12]
    stopifnot(nrow(plan)==45L,sum(a$id %in% core_ids & a$scenario=="commune")==6L)
    show_table(plan[c("id","group","lambda","nu","beta","eta","eps","upper")])

    dims <- c(A=1L,B=cfg$M,C=cfg$M*cfg$R)
    W <- rep(cfg$M*cfg$R/dims,dims)/(3*cfg$M*cfg$R)
    stopifnot(length(W)==81L,abs(sum(W)-1)<1e-12)
    show_table(data.frame(insurer=abc,coordinates=dims,weight_per_coordinate=unique(W),
                           commune_inequalities=2*cfg$M))

    box <- take(main$box,core_ids)
    show_table(with(box,data.frame(selected=sum(n_individual_solutions),
      hits=sum(lower_hits+upper_hits),min_price=min(min_selected_price),max_price=max(max_selected_price))))
    record(box,"box_core")
    if(fresh)record(main$jac,"derivatives")
    bb <- bound_runs(data_dir,b,cfg,getrun)
    stopifnot(setequal(bb$paths$id,b$id),nrow(bb$paths)==nrow(b)*3*(cfg$T+1),
              !anyDuplicated(bb$paths[c("id","period","insurer")]),nrow(bb$bounds)==4)
    record(bb$paths,"bounds_and_damping_paths")
    paired <- subset(bb$summary,nu==cfg$nu)
    show_table(data.frame(runs=nrow(paired),selected=3*cfg$T*nrow(paired),
      hits=sum(paired$lower_hits+paired$upper_hits)))
    lastC <- subset(bb$paths,insurer=="C" & period==cfg$T)
    pairdiff <- with(bb$bounds,data.frame(id=id_base,max_quote_diff,max_share_diff_pp,
      max_book_price_diff,different_projection_dates,
      profit_difference=take(lastC,id_relaxed)$profit-take(lastC,id_base)$profit))
    show_table(record(pairdiff,"paired_bounds"))

    win <- take(main$win,core_ids)
    show_table(with(win,data.frame(minimum_slack=min(min_slack,na.rm=TRUE),
      zero_steps=sum(zero_steps),negative_status=sum(individual_negative_status))))
    record(win,"window_core")
    record(main$active,"near_binding")

    ord <- c(2,3,5,4)
    id7 <- c(main_ids(123)[ord],main_ids(456)[ord],key(123,rate=c(.20,.70)))
    nearby <- function(k)take(subset(main$active,constraint_label==k),id7)$number_periods_near_binding
    paper_table(7,data.frame(Seed=take(a,id7)$seed,
      Regime=c(rep(labels[ord],2),"Commune 0.20","Commune 0.70"),
      One_period=nearby("period"),Cumulative=nearby("cumulative")))

    ord8 <- c(1,2,3,5,4)
    dates <- function(s) {
      ids <- c(main_ids(s)[ord8],key(s,rate=rep(c(.20,.70),each=2),
                                     anchor=rep(c("proposed","previous"),2)))
      g <- take(main$proj,ids)
      with(g,ifelse(is.na(first_projection),"none",ifelse(seq_along(ids)==5,as.character(first_projection),
        sprintf("%d (%d)",first_projection,n_projections))))
    }
    record(main$proj,"projections")
    paper_table(8,data.frame(Rule=c(labels[ord8],paste("Commune /",rep(c("proposed","previous"),2),
      rep(c("0.20","0.70"),each=2))),Seed_123=dates(123),Seed_456=dates(456)))
    show_table(jumps)

    tail_change <- function(s)sprintf("%.2e",take(win,main_ids(s)[ord8])$max_price_change_last10)
    paper_table(9,data.frame(Regime=c("Unconstrained","National","Commune","Commune","Risk class"),
      Anchor=take(a,main_ids(123)[ord8])$anchor,Seed_123=tail_change(123),Seed_456=tail_change(456)))

    id10 <- unlist(lapply(cfg$seeds,function(s)key(s,anchor=c("proposed","previous"))))
    f10 <- take(subset(main$freeze,period==cfg$T),id10)
    paper_table(10,with(f10,data.frame(Seed=seed,Anchor=anchor,
      Candidate=fixed(max_abs_best_response_minus_previous,3),
      Accepted=sprintf("%.3g",max_abs_accepted_minus_previous))))
    record(main$freeze,"candidate_vs_accepted")

    kkt <- if(fresh)audit_projections(a,getrun) else read_ref(data_dir,"audited_KKT_archived")
    record(kkt,"projection_audit")
    early <- subset(kkt,period %in% c(32,33))
    if(!fresh)stopifnot(nrow(kkt)==12,nrow(early)==8)
    show_table(data.frame(audited=nrow(kkt),local_checks=nrow(early)))
    show_table(early[c("seed","anchor","period","n_constraints_active","kkt_stationarity_inf",
                       "kkt_complementarity","local_objective_improvement")])
    audit_max <- data.frame(primal_all=max(kkt$max_primal_violation),
      jacobian=max(kkt$max_jacobian_fd_error,na.rm=TRUE),
      stationarity=max(early$kkt_stationarity_inf),complementarity=max(early$kkt_complementarity),
      gain=max(early$local_objective_improvement,na.rm=TRUE))
    show_table(record(audit_max,"audit_maxima"))
    # Upper bounds, rounded outwards to three significant digits.
    upward <- function(x) {
      scale <- 10^(2-floor(log10(pmax(x,.Machine$double.eps/1000))))
      ceiling(x*scale)/scale
    }
    show_table(record(as.data.frame(lapply(audit_max,upward)),"audit_upper_bounds"))

    replay <- if(fresh)replay_checks(a,cfg,cache,getrun) else
      list(prefix=read_ref(data_dir,"audited_replays_archived"),
           fd=read_ref(data_dir,"COMPARAISON_REFERENCE_T50"))
    show_table(record(replay$prefix,"benchmark_replays"))
    show_table(record(replay$fd,"derivative_comparison"))
    if(!fresh){
      earlier <- record(read_ref(data_dir,"historical_checks_T50_archived"),"earlier_checks")
      show_table(earlier[c("seed","anchor","selection","min_slack","n_projections","n_fallbacks")])
    }

    sen <- sensitivity(data_dir,oat,cfg,getrun)
    w <- sen$end
    record(w,"one_factor")
    record(sen$slacks,"one_factor_slacks")
    if(fresh)record(sen$panel,"one_factor_panel")
    variants <- c("Benchmark","beta = 0.50","beta = 1.25","eta = 0.50","eta = 1.25",
                  "epsilon = 0.005","epsilon = 0.0125","nu = 0.35","nu = 0.875")
    paper_table(11,with(w,data.frame(Parameter=variants,C_high=fixed(share),
                        Gap=fixed(gap,3),C_profit=fixed(C),First=first,Count=count)))
    show_table(data.frame(Parameter=variants,epsilon_over_lambda=w$eps/w$lambda,
                          w[c("period_near","cum_near","min_slack","window")]))
    stopifnot(all(w$min_slack >= -cfg$tolerance))

    demand <- w[2:3,]
    cost <- w[4:5,]
    show_table(record(data.frame(factor=cfg$factors,share_pp=cost$share-demand$share,
      gap=cost$gap-cfg$factors*demand$gap,profit=cost$C-cfg$factors*demand$C),"scale_comparison"))

    lg <- lagged(data_dir,lag,cfg,getrun)
    record(lg$audit,"lagged_audit")
    if(fresh){
      record(lg$status,"lagged_solver_status")
      record(lg$slacks,"lagged_all_constraints")
      show_table(as.data.frame(table(lg$status$seed,lg$status$status)))
    }
    tab12 <- bind(lapply(c("period","cumulative"),function(k)bind(lapply(cfg$seeds,function(s){
      y <- take(subset(lg$audit,type==k & seed==s),cfg$thresholds,"tol")
      stopifnot(all(diff(y$periods)<=0))
      data.frame(Floor=if(k=="period")"One-period" else "Cumulative",Seed=s,
        t(setNames(y$periods,c("1e-8","1e-6","1e-4","1e-3","1e-2"))),
        Max_pp=fixed(y$maximum[1],3),Mean_pp=fixed(y$mean[1],4),check.names=FALSE)
    }))))
    paper_table(12,tab12)
    show_table(record(lg$first[c("id","type","first")],"lagged_first"))
    # The original solver status tabulation retained 100 codes of 4 per firm and seed.
    if(!fresh){
      counts <- expand.grid(seed=cfg$seeds,insurer=abc,stringsAsFactors=FALSE)
      counts$status <- 4L
      counts$selections <- 100L
      show_table(record(counts,"reported_status_counts"))
    }
    show_table(unique(lg$audit[c("seed","fallbacks")]))
    base_lag <- subset(lg$audit,tol==min(cfg$thresholds))
    show_table(record(transform(base_lag,total_shortfall_pp=mean*violations)[
      c("seed","type","violations","total_shortfall_pp")],"lagged_amounts"))

    guard <- sen$guard
    record(guard,"guarded_seed123")
    show_table(with(guard,data.frame(raw_slack_pp=100*min_slack_unchecked[1],
      halvings=halvings[1],scale=step_scale[1],accepted_slack_pp=100*min_slack_accepted[1],
      first_projection=min(period[as.logical(joint_repair)]))))

    small <- subset(b,scenario=="commune" & upper==cfg$upper)
    small <- small[order(small$seed,small$nu),]
    rank_firms <- function(x)paste(abc[order(-x)],collapse=" > ")
    outcomes <- bind(lapply(small$id,function(i){
      y <- take(subset(bb$paths,id==i & period==cfg$T),abc,"insurer")
      stopifnot(abs(sum(y$all_pct)-100)<1e-6,abs(sum(y$high_pct)-100)<1e-6)
      data.frame(A=y$all_pct[1],B=y$all_pct[2],C=y$all_pct[3],high=y$high_pct[3],
        profit=y$profit[3],overall=rank_firms(y$all_pct),high_risk=rank_firms(y$high_pct))
    }))
    ranks <- cbind(small[c("seed","nu")],outcomes,
                   window=take(bb$summary,small$id)$max_change_last10)
    paper_table(13,with(ranks,data.frame(Seed=seed,nu=fixed(nu),A=fixed(A,3),B=fixed(B,3),
      C=fixed(C,3),C_high=fixed(high,3),C_profit=fixed(profit))))
    record(ranks,"damping")
    show_table(transform(ranks,B_minus_C=B-C)[c("seed","nu","overall","high_risk","B_minus_C","window")])
    show_table(with(subset(ranks,nu<cfg$nu),data.frame(min_change=min(window),max_change=max(window))))

    if(Sys.getenv("CLIMATE_PAPER_PNG")=="1"){
      python <- Sys.getenv("CLIMATE_PYTHON","python3")
      program <- file.path("tools","figures.py")
      panel_file <- if(fresh)file.path(diag_dir,"main_panel.csv") else
        file.path(data_dir,"DIAGNOSTICS_FIGURES_T100.csv")
      destination <- out("paper-figures")
      log <- file.path(diag_dir,"artwork.txt")
      status <- system2(python,shQuote(c(program,panel_file,destination)),stdout=log)
      stopifnot(status==0,all(file.exists(file.path(destination,paste0(plot_ids,".png")))))
    }

    stopifnot(all(file.exists(file.path(tbl,sprintf("table%02d.csv",1:13)))),
              all(file.exists(file.path(fig,paste0(plot_ids,".png")))))
    if(fresh){
      reference <- archive_main(data_dir,cfg)
      ref <- check_panel(reference$panel,a$id,cfg)
      fields <- c("quote","share","composition","loss_ratio","book_profit")
      delta <- data.frame(id=z$id,abs(z[fields]-ref[fields]))
      print(record(aggregate(.~id,delta,max),"maximum_differences_to_archive"))
    }
    writeLines(capture.output(sessionInfo()),file.path(diag_dir,"session.txt"))
    print(R.version.string)
    if(fresh)print(packageVersion("nloptr"))
  }
  execute()
})
