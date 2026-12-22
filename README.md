# Granular Pricing and Effective Withdrawal in Climate-Exposed Household Insurance in France


## Reproducibility notebook

This notebook follows the manuscript from the quote exercise in Section 3 to Appendix B.9. Each numbered table is also saved as a CSV. Each figure has a PNG and the data used to draw it.

### Running the notebook

Install R and Quarto. Install the R packages once with `install.packages(c("knitr", "rmarkdown", "xfun"))`. From this directory, run `quarto render replication.qmd`. The default rebuild uses the archived outputs and needs no optimizer or network access. The plots use R graphics. The optional optimization requires `nloptr` with support for `deprecatedBehavior = FALSE` (tested with 2.2.1).

``` bash
Rscript run.R
Rscript run.R smoke
Rscript run.R full
```

`smoke` runs five one-update cases. `full` starts from the two synthetic markets, writes a checkpoint after each completed trajectory and also runs the projection and replay audits. A full run can take many hours. Restart with the same settings to reuse completed trajectories. To rebuild this document directly from the new runs, set `CLIMATE_MODE=full` before rendering. Fresh outputs go under `fresh/`. The reference CSVs remain unchanged. Set `CLIMATE_WORKERS` to a positive integer for parallel runs on Unix or macOS, and `CLIMATE_CACHE` to select a different checkpoint directory.

The section numbers follow the paper. Tables 1–2 give the inputs. Figures 1–4 and Tables 3–6 describe quotes and books. Figures 5–7 compare the two anchors. Tables 7–13 document numerical checks, sensitivity and simultaneous implementation.

See [the input inventory](data/README.md) for units and provenance. Both [the simulation functions](functions.R) and [the R driver](run.R) are available separately. Run `Rscript tools/check.R` from the repository root to check the reference files, the tables and the figure links. After a full run the same command also compares the printed cells and plotted series with their archived counterparts.

## Setup

``` r
options(stringsAsFactors=FALSE, digits=7, OutDec=".")
RNGkind("Mersenne-Twister","Inversion","Rejection")
source("functions.R", local=TRUE)
data_dir <- "data"
mode <- match.arg(Sys.getenv("CLIMATE_MODE","archive"),c("archive","full"))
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
```

**Inputs** · Archived simulation outputs and published quote summaries.

## 3. Exploratory quote evidence

### Table 1. Online offers and conditional annual premiums in euros

The observed inputs below are counts and conditional means for the eight insurer–hazard combinations. The original address-level applications are unavailable. Q1–Q4 identify quote providers. The higher RGA category includes both medium and high exposure. A–C below denote pricing rules. Each exposure group has five addresses.

``` r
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
```

| Location             | Provider | Offers_low | Offers_high | Premium_low | Premium_high |
|:---------------------|---------:|-----------:|------------:|------------:|-------------:|
| RGA, Beaumont        |       Q1 |        5/5 |         5/5 |         115 |          115 |
| RGA, Beaumont        |       Q2 |        5/5 |         5/5 |         400 |          400 |
| RGA, Beaumont        |       Q3 |        5/5 |         5/5 |         409 |          511 |
| RGA, Beaumont        |       Q4 |        5/5 |         1/5 |         202 |          187 |
| Flood, Guipry-Messac |       Q1 |        5/5 |         5/5 |         110 |          110 |
| Flood, Guipry-Messac |       Q2 |        5/5 |         5/5 |         313 |          313 |
| Flood, Guipry-Messac |       Q3 |        5/5 |         5/5 |         288 |          444 |
| Flood, Guipry-Messac |       Q4 |        5/5 |         0/5 |         164 |         n.r. |

``` r
rates <- transform(quotes,low_pct=100*low/tested,high_pct=100*high/tested,
                   premium_change_pct=100*(high_eur/low_eur-1))
record(rates,"quote_contrasts")
show_table(subset(rates,Provider=="Q3",c(Location,Provider,premium_change_pct)))
```

| Location             | Provider | premium_change_pct |
|:---------------------|---------:|-------------------:|
| RGA, Beaumont        |       Q3 |           24.93888 |
| Flood, Guipry-Messac |       Q3 |           54.16667 |

Q4 returned just one high-exposure quote in Beaumont. In Guipry-Messac it returned none, so its high-exposure mean is undefined. Neither case establishes what would have happened through a different sales channel.

## 4. Pricing model and simulation design

### Table 2. Benchmark parameters

``` r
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
```

``` r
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
```

| Parameter | Value | Meaning |
|:---|---:|---:|
| M, R | 20, 3 | Communes and classes |
| N_m, N_mr | 500, 500 x omega_mr | Synthetic households |
| omega_m | Dirichlet(1, 1, 1) | Independent by commune |
| rho, kappa | 0.1, 0.6, 0.9 / 0.2, 0.5, 0.8 | Frequency and cost factors |
| alpha, eta | 10, 1 | Cost scale, eta \> 0 |
| beta, v_i | 1, 0 for all firms | Price sensitivity \> 0 and brand terms |
| lambda, nu | 0.35, 0.7 | Reallocation and damping in (0,1\] |
| epsilon, epsilon_cum | 0.01, 0.25 | Relative loss caps in \[0,1\] |
| Quote bounds | 0.01, 1e+06 | Computational interval |
| Initial shares, premiums | 1/3, pooled quote | Symmetric starting state |
| Pooled quote | Mean cost + 3/(2 beta) | One national tariff per firm |
| Seeds and horizon | 123, 456 / 100 | Two markets, 100 updates |

For each seed we normalize three independent gamma draws per commune. If $m_{jr}$ is the mass of cell $(j,r)$, its unit cost is $c_{jr}=\eta\alpha (\sum_k \omega_{jk}\rho_k)\rho_r\kappa_r$. The pooled starting quote uses full floating-point precision. A period represents one update, with no fixed calendar duration.

``` r
markets <- lapply(cfg$seeds,market,p=cfg)
initial <- bind(lapply(seq_along(markets),function(j){
  x <- markets[[j]]
  record(data.frame(commune=rep(1:cfg$M,cfg$R),class=rep(risks,each=cfg$M),
                    mass=c(x$mass),cost=c(x$cost)),paste0("cells_",cfg$seeds[j]))
  data.frame(seed=cfg$seeds[j],mass=sum(x$mass),high=sum(x$mass[,3]),
             mean_cost=weighted.mean(x$cost,x$mass),pooled=x$initial)
}))
show_table(record(initial,"initial_markets"))
```

| seed |  mass |     high | mean_cost |   pooled |
|:-----|------:|---------:|----------:|---------:|
| 123  | 10000 | 2848.624 |  1.729805 | 3.229805 |
| 456  | 10000 | 2718.337 |  1.780978 | 3.280978 |

``` r
show_table(data.frame(initial_share=1/3,first_floor=(1-cfg$epsilon)/3,
                      cumulative_floor=(1-cfg$cumulative)/3))
```

| initial_share | first_floor | cumulative_floor |
|:--------------|------------:|-----------------:|
| 0.3333333     |        0.33 |             0.25 |

### 4.3–4.6. Updating the book

For a current logit target $\sigma$ and previous share $s$, the new share is $s'=(1-\lambda)s+\lambda\sigma$. At the same time, the book earns $s'\bar p'=(1-\lambda)s\bar p+\lambda\sigma p'$. A new quote changes the premium only on reconsidered business.

Each insurer proposes prices against lagged rival quotes. The joint check applies after damping. If halving the common step fails, the algorithm seeks a feasible vector near the selected anchor. The lagged experiment retains the individual constraints and removes this joint step.

``` r
plan <- design(cfg)
record(plan,"plan")
a <- subset(plan,group=="main")
b <- subset(plan,group=="bounds")
oat <- subset(plan,group=="oat")
lag <- subset(plan,group=="lagged")
show_table(data.frame(Experiment=c("Main","One factor","Lagged","Bounds and damping"),
  Trajectories=c(nrow(a),nrow(oat),nrow(lag),nrow(b))))
```

| Experiment         | Trajectories |
|:-------------------|-------------:|
| Main               |           18 |
| One factor         |            9 |
| Lagged             |            2 |
| Bounds and damping |           16 |

``` r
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
```

The 45 runs include repeats of benchmark cases. The feasibility summary in Appendix B.3 covers the original 12 main trajectories. Six more complete the anchor comparison. The optimizer tests both the share constraints and their derivatives for commune monitoring. Each cached file has a signature covering model code, arguments, random-number generator and software versions.

### 4.7. Accounting

For each insurer and class we track exposure $E$, expected claims $L$, in-force premium revenue $P$, and margin $M=P-L$. We compute quoted averages with fixed population weights. Market share divides exposure by class population. Portfolio composition divides it by the insurer’s total exposure. Centered contributions subtract the class fraction of the book times total book profit.

The main archive stores shares, quotes, compositions, expected loss ratios and unrounded margins. In archive mode we reconstruct $E$ from the simulated class masses, $P=M/(1-LR)$ and $L=P\,LR$. The code checks that no ratio equals one. Full mode sums all three quantities directly from cell records. Both modes check share totals and the zero-sum identity for centered contributions.

## 5.1. Pricing response

### Figure 1. Current quotes relative to the starting quote

``` r
show_plot(facets(1,z,cfg,fig),"Relative current quotes by insurer, risk class and monitoring rule")
```

![Relative current quotes by insurer, risk class and monitoring rule](figures/premium-facets-all-insurers.png)

``` r
low <- subset(z,id==key(123,"unconstrained") & risk_class==0 & period %in% c(0,100))
show_table(low[c("period","insurer","quote")])
```

| period | insurer |    quote |
|:-------|--------:|---------:|
| 0      |       A | 3.229805 |
| 0      |       B | 3.229805 |
| 0      |       C | 3.229805 |
| 100    |       A | 3.782243 |
| 100    |       B | 3.085032 |
| 100    |       C | 2.373093 |

``` r
jumps <- subset(main$freeze,id==key() & period %in% 31:33,
                c(period,max_abs_accepted_minus_previous))
show_table(record(jumps,"first_projection_neighbourhood"))
```

| period | max_abs_accepted_minus_previous |
|:-------|--------------------------------:|
| 31     |                      0.02637773 |
| 32     |                      0.82601878 |
| 33     |                      0.23446347 |

## 5.2. Market shares and portfolio composition

### Figure 2. Each insurer’s share of a risk class

``` r
show_plot(facets(2,z,cfg,fig),"Market shares within each risk class, in percent")
```

![Market shares within each risk class, in percent](figures/market-share-facets.png)

### Table 3. High-risk market shares and aggregate technical profits at date 100

``` r
main_ids <- function(s)c(key(s,regimes),key(s,anchor="previous"))
labels <- c("Unconstrained","National / proposed","Commune / proposed",
            "Risk class / proposed","Commune / previous")
u <- take(end,main_ids(123))
v <- take(end,main_ids(456))
paper_table(3,data.frame(Scenario=labels,C_high_123=fixed(u$share),
   Profit_123=fixed(u$market),C_high_456=fixed(v$share),Profit_456=fixed(v$market)))
```

| Scenario              | C_high_123 | Profit_123 | C_high_456 | Profit_456 |
|:----------------------|-----------:|-----------:|-----------:|-----------:|
| Unconstrained         |      12.10 |  15,606.86 |      11.53 |  15,282.83 |
| National / proposed   |      12.10 |  15,606.86 |      11.53 |  15,282.83 |
| Commune / proposed    |       7.33 |   8,537.46 |       8.76 |   7,782.08 |
| Risk class / proposed |      25.00 |   9,412.12 |      25.00 |   7,385.94 |
| Commune / previous    |      20.97 |  14,189.91 |      23.07 |  14,102.34 |

### Table 4. Period-100 book profits by insurer

``` r
both <- rbind(u,v)
paper_table(4,with(both,data.frame(Seed=seed,Scenario=rep(labels,2),
                     A=fixed(A),B=fixed(B),C=fixed(C))))
```

| Seed |              Scenario |        A |        B |        C |
|:-----|----------------------:|---------:|---------:|---------:|
| 123  |         Unconstrained | 3,131.86 | 4,969.64 | 7,505.36 |
| 123  |   National / proposed | 3,131.86 | 4,969.64 | 7,505.36 |
| 123  |    Commune / proposed | 1,142.21 | 2,682.97 | 4,712.28 |
| 123  | Risk class / proposed | 1,597.59 | 3,352.12 | 4,462.40 |
| 123  |    Commune / previous | 3,909.63 | 4,404.50 | 5,875.77 |
| 456  |         Unconstrained | 2,460.82 | 5,283.19 | 7,538.82 |
| 456  |   National / proposed | 2,460.82 | 5,283.19 | 7,538.82 |
| 456  |    Commune / proposed |   827.57 | 2,557.91 | 4,396.60 |
| 456  | Risk class / proposed |   623.63 | 3,056.59 | 3,705.72 |
| 456  |    Commune / previous | 3,916.97 | 4,471.30 | 5,714.07 |

### Figure 3. Risk composition of each insurer’s portfolio

``` r
show_plot(facets(3,z,cfg,fig),"Risk mix at dates 0, 32, 50 and 100")
```

![Risk mix at dates 0, 32, 50 and 100](figures/portfolio-composition-facets.png)

## 5.3. Expected loss ratios and residual high-risk concentration

### Figure 4. Expected claims divided by premiums in force

``` r
show_plot(facets(4,z,cfg,fig),"Expected loss ratios by insurer and class, with break-even at one")
```

![Expected loss ratios by insurer and class, with break-even at one](figures/loss-ratio-facets.png)

### Table 5. Insurer C’s high-risk book for seed 123

``` r
ix <- c(3,5,1,2,4)
ids <- c(main_ids(123)[ix],key(123,rate=c(.20,.70)))
H <- take(subset(z,period==cfg$T & risk_class==2 & insurer=="C"),ids)
row5 <- c(labels[ix],"Commune / proposed 0.20","Commune / proposed 0.70")
paper_table(5,data.frame(Regime=row5,Exposure=fixed(H$e),Claims=fixed(H$loss),
                         Revenue=fixed(H$rev),Loss_ratio=fixed(H$loss_ratio)))
```

| Regime                  | Exposure |   Claims |  Revenue | Loss_ratio |
|:------------------------|---------:|---------:|---------:|-----------:|
| Commune / proposed      |   208.76 |   790.02 |   930.92 |       0.85 |
| Commune / previous      |   597.38 | 2,366.04 | 2,288.10 |       1.03 |
| Unconstrained           |   344.74 | 1,275.61 | 1,675.98 |       0.76 |
| National / proposed     |   344.74 | 1,275.61 | 1,675.98 |       0.76 |
| Risk class / proposed   |   712.16 | 2,654.33 | 2,245.69 |       1.18 |
| Commune / proposed 0.20 |   207.21 |   785.05 |   922.26 |       0.85 |
| Commune / proposed 0.70 |   209.06 |   790.96 |   932.55 |       0.85 |

``` r
show_table(data.frame(Regime=row5[1:2],Cost=fixed(H$loss/H$e)[1:2],
                      Paid=fixed(H$rev/H$e)[1:2]))
```

| Regime             | Cost | Paid |
|:-------------------|-----:|-----:|
| Commune / proposed | 3.78 | 4.46 |
| Commune / previous | 3.96 | 3.83 |

``` r
market_high <- aggregate(cbind(e,loss,rev,book_profit)~id+period,
  subset(z,risk_class==2 & id %in% ids[1:3]),sum)
market_high <- transform(market_high,cost=loss/e,paid=rev/e,margin=book_profit/e)
record(market_high,"high_risk_market")
show_table(subset(market_high,period %in% c(0,100),c(id,period,cost,paid,margin)))
```

| id | period | cost | paid | margin |
|:---|---:|---:|---:|---:|
| seed123_commune_lambda35_previous_best | 0 | 3.999609 | 3.229805 | -0.7698044 |
| seed123_commune_lambda35_proposed_best | 0 | 3.999609 | 3.229805 | -0.7698044 |
| seed123_unconstrained_lambda35_proposed_best | 0 | 3.999609 | 3.229805 | -0.7698044 |
| seed123_commune_lambda35_previous_best | 100 | 3.999609 | 3.343467 | -0.6561423 |
| seed123_commune_lambda35_proposed_best | 100 | 3.999609 | 2.836285 | -1.1633242 |
| seed123_unconstrained_lambda35_proposed_best | 100 | 3.999609 | 3.858264 | -0.1413450 |

### Table 6. Centered contributions by risk class

``` r
ix6 <- c(3,1,2,4)
Z <- bind(lapply(main_ids(123)[ix6],function(i)
  z[z$id==i & z$period==cfg$T & z$insurer=="C",]))
paper_table(6,data.frame(Regime=rep(regime_names[ix6],each=3),Class=risks[1+Z$risk_class],
  Exposure=fixed(Z$e),Book_margin=fixed(Z$book_profit),Centered=fixed(Z$centered)))
```

| Regime        |    Class | Exposure | Book_margin |  Centered |
|:--------------|---------:|---------:|------------:|----------:|
| Commune       |      Low | 1,755.05 |    3,312.16 |    563.16 |
| Commune       | Moderate | 1,044.66 |    1,259.22 |   -377.07 |
| Commune       |     High |   208.76 |      140.90 |   -186.10 |
| Unconstrained |      Low | 2,060.48 |    4,762.93 |    692.61 |
| Unconstrained | Moderate | 1,394.15 |    2,342.06 |   -411.97 |
| Unconstrained |     High |   344.74 |      400.37 |   -280.64 |
| National      |      Low | 2,060.48 |    4,762.93 |    692.61 |
| National      | Moderate | 1,394.15 |    2,342.06 |   -411.97 |
| National      |     High |   344.74 |      400.37 |   -280.64 |
| Risk class    |      Low | 1,754.54 |    3,429.10 |  1,180.71 |
| Risk class    | Moderate | 1,015.55 |    1,441.94 |    140.54 |
| Risk class    |     High |   712.16 |     -408.64 | -1,321.25 |

``` r
track <- subset(z,insurer=="C" & risk_class==2 &
   ((id==key() & period %in% c(0,50,100)) |
    (id %in% c(key(anchor="previous"),key(123,"risk_class")) & period==100)),
   c(id,period,book_profit,centered))
show_table(record(track,"centered_examples"))
```

| id                                        | period | book_profit |   centered |
|:------------------------------------------|-------:|------------:|-----------:|
| seed123_commune_lambda35_previous_best    |    100 |   -77.94242 | -1124.3858 |
| seed123_commune_lambda35_proposed_best    |      0 |  -730.96106 | -2155.2729 |
| seed123_commune_lambda35_proposed_best    |     50 |   157.81002 |  -248.2484 |
| seed123_commune_lambda35_proposed_best    |    100 |   140.89669 |  -186.0954 |
| seed123_risk_class_lambda35_proposed_best |    100 |  -408.63930 | -1321.2468 |

## 5.4–5.5. Interpretation and sensitivity to reallocation

The correction rule can change the direction of the comparison with the unconstrained market. The following figures keep the commune floors fixed. Panel (a) uses seed 123 and the proposed-price anchor. Each remaining panel holds one value of $\lambda$ fixed and compares both seeds and both anchors.

### Figure 5. High-minus-low quote gap at date 100

``` r
comm <- subset(end,scenario=="commune")
show_table(data.frame(lambda=cfg$rates,epsilon_over_lambda=cfg$epsilon/cfg$rates))
```

| lambda | epsilon_over_lambda |
|:-------|--------------------:|
| 0.20   |          0.05000000 |
| 0.35   |          0.02857143 |
| 0.70   |          0.01428571 |

``` r
gap_ranges <- bind(lapply(split(comm,list(comm$seed,comm$anchor)),function(x)
  data.frame(seed=x$seed[1],anchor=x$anchor[1],min=min(x$gap),max=max(x$gap),
             width=diff(range(x$gap)))))
show_table(record(gap_ranges,"quote_gap_ranges"))
```

| seed |   anchor |       min |       max |       width |
|:-----|---------:|----------:|----------:|------------:|
| 123  | previous | 1.0185669 | 1.1297649 | 0.111197957 |
| 456  | previous | 0.8935846 | 0.9992878 | 0.105703168 |
| 123  | proposed | 2.6845930 | 2.6847781 | 0.000185102 |
| 456  | proposed | 2.5118739 | 2.5192423 | 0.007368429 |

``` r
show_plot(sensitivity_plot(5,z,comm,cfg,fig),"Insurer C's high-minus-low quote gap")
```

![Insurer C’s high-minus-low quote gap](figures/sensitivity-premium-gap.png)

### Figure 6. High-risk market share of insurer C

``` r
show_plot(sensitivity_plot(6,z,comm,cfg,fig),"High-risk share under both correction anchors")
```

![High-risk share under both correction anchors](figures/sensitivity-market-shares.png)

``` r
delta <- bind(lapply(cfg$seeds,function(s)bind(lapply(cfg$rates,function(l){
  path <- function(k)z$share[z$id==key(s,rate=l,anchor=k) & z$risk_class==2 & z$insurer=="C"]
  d <- path("previous")-path("proposed")
  data.frame(seed=s,lambda=l,first=which(abs(d)>1e-7)[1]-1L,delta_pp=100*d[cfg$T+1L])
}))))
show_table(record(delta,"first_divergence"))
```

| seed | lambda | first | delta_pp |
|:-----|-------:|------:|---------:|
| 123  |   0.20 |    30 | 13.07701 |
| 123  |   0.35 |    32 | 13.64237 |
| 123  |   0.70 |    39 | 14.20376 |
| 456  |   0.20 |    31 | 13.61709 |
| 456  |   0.35 |    32 | 14.31419 |
| 456  |   0.70 |    42 | 14.67998 |

### Figure 7. Insurer C’s period-100 book profit

``` r
show_plot(sensitivity_plot(7,z,comm,cfg,fig),"Book profit by seed, rate and correction anchor")
```

![Book profit by seed, rate and correction anchor](figures/sensitivity-profits.png)

``` r
comparison <- merge(comm,main$proj,by="id")
comparison <- comparison[order(comparison$seed,comparison$lambda,comparison$anchor),
  c("seed","lambda","anchor","share","gap","C","first_projection","n_projections")]
show_table(record(comparison,"lambda_anchor_comparison"))
```

| seed | lambda | anchor | share | gap | C | first_projection | n_projections |
|:---|---:|---:|---:|---:|---:|---:|---:|
| 123 | 0.20 | previous | 20.351098 | 1.1297649 | 5921.066 | 30 | 36 |
| 123 | 0.20 | proposed | 7.274090 | 2.6845930 | 4661.765 | 30 | 40 |
| 123 | 0.35 | previous | 20.970923 | 1.0714323 | 5875.771 | 32 | 35 |
| 123 | 0.35 | proposed | 7.328554 | 2.6847781 | 4712.276 | 32 | 35 |
| 123 | 0.70 | previous | 21.542627 | 1.0185669 | 5837.349 | 39 | 31 |
| 123 | 0.70 | proposed | 7.338862 | 2.6846702 | 4721.917 | 39 | 33 |
| 456 | 0.20 | previous | 22.339923 | 0.9992878 | 5759.303 | 31 | 36 |
| 456 | 0.20 | proposed | 8.722831 | 2.5192423 | 4359.979 | 31 | 36 |
| 456 | 0.35 | previous | 23.071478 | 0.9315387 | 5714.069 | 32 | 35 |
| 456 | 0.35 | proposed | 8.757284 | 2.5161365 | 4396.596 | 32 | 32 |
| 456 | 0.70 | previous | 23.492109 | 0.8935846 | 5686.120 | 42 | 29 |
| 456 | 0.70 | proposed | 8.812127 | 2.5118739 | 4454.263 | 42 | 27 |

``` r
effects <- bind(lapply(split(comparison,list(comparison$seed,comparison$anchor)),function(x)
  data.frame(seed=x$seed[1],anchor=x$anchor[1],change_pp=x$share[3]-x$share[1],
    change_gap=x$gap[3]-x$gap[1],gap_pct=100*(x$gap[3]/x$gap[1]-1),profit=x$C[3]-x$C[1])))
show_table(record(effects,"lambda_70_minus_20"))
```

| seed |   anchor |  change_pp |    change_gap |       gap_pct |    profit |
|:-----|---------:|-----------:|--------------:|--------------:|----------:|
| 123  | previous | 1.19152952 | -0.1111979566 |  -9.842574987 | -83.71661 |
| 456  | previous | 1.15218663 | -0.1057031684 | -10.577850622 | -73.18293 |
| 123  | proposed | 0.06477231 |  0.0000771904 |   0.002875311 |  60.15238 |
| 456  | proposed | 0.08929532 | -0.0073684289 |  -0.292485909 |  94.28375 |

## 6. Discussion and conclusion

The comparison in the conclusion uses the same two synthetic markets throughout. The table below measures how far C’s high-risk share moves relative to the unconstrained case, in percentage points. These are finite-horizon comparisons.

``` r
contrasts <- bind(lapply(list(u,v),function(x)data.frame(seed=x$seed,rule=labels,
  change_high_pp=x$share-x$share[1],change_C_profit=x$C-x$C[1])))
show_table(record(contrasts,"contrasts_to_unconstrained"))
```

| seed |                  rule | change_high_pp | change_C_profit |
|:-----|----------------------:|---------------:|----------------:|
| 123  |         Unconstrained |   0.000000e+00 |    0.000000e+00 |
| 123  |   National / proposed |   1.007405e-07 |    4.237399e-05 |
| 123  |    Commune / proposed |  -4.773569e+00 |   -2.793085e+03 |
| 123  | Risk class / proposed |   1.289788e+01 |   -3.042962e+03 |
| 123  |    Commune / previous |   8.868800e+00 |   -1.629591e+03 |
| 456  |         Unconstrained |   0.000000e+00 |    0.000000e+00 |
| 456  |   National / proposed |   2.414050e-08 |    1.591249e-05 |
| 456  |    Commune / proposed |  -2.773077e+00 |   -3.142219e+03 |
| 456  | Risk class / proposed |   1.346964e+01 |   -3.833096e+03 |
| 456  |    Commune / previous |   1.154112e+01 |   -1.824746e+03 |

## Appendix A. Numerical update and reproducibility

The run plan fixes the market before changing the monitoring rule, anchor, demand or damping. The first 12 main cases form the original experiment. Six additional cases complete the grid in Figures 5–7. The last 16 cases include four benchmark replications. Each period uses three individual optimization problems, a common damped step, a joint feasibility check when enabled, and a book update.

``` r
core_ids <- a$id[1:12]
stopifnot(nrow(plan)==45L,sum(a$id %in% core_ids & a$scenario=="commune")==6L)
show_table(plan[c("id","group","lambda","nu","beta","eta","eps","upper")])
```

| id | group | lambda | nu | beta | eta | eps | upper |
|:---|---:|---:|---:|---:|---:|---:|---:|
| seed123_commune_lambda35_proposed_best | main | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed456_commune_lambda35_proposed_best | main | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed123_commune_lambda35_previous_best | main | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed456_commune_lambda35_previous_best | main | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed123_unconstrained_lambda35_proposed_best | main | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed456_unconstrained_lambda35_proposed_best | main | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed123_national_lambda35_proposed_best | main | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed456_national_lambda35_proposed_best | main | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed123_risk_class_lambda35_proposed_best | main | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed456_risk_class_lambda35_proposed_best | main | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed123_commune_lambda20_proposed_best | main | 0.20 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed123_commune_lambda70_proposed_best | main | 0.70 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed456_commune_lambda20_proposed_best | main | 0.20 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed123_commune_lambda20_previous_best | main | 0.20 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed456_commune_lambda20_previous_best | main | 0.20 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed456_commune_lambda70_proposed_best | main | 0.70 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed123_commune_lambda70_previous_best | main | 0.70 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| seed456_commune_lambda70_previous_best | main | 0.70 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| sensitivity_beta_1.rds | oat | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| sensitivity_beta_0.5.rds | oat | 0.35 | 0.700 | 0.50 | 1.00 | 0.0100 | 1e+06 |
| sensitivity_beta_1.25.rds | oat | 0.35 | 0.700 | 1.25 | 1.00 | 0.0100 | 1e+06 |
| sensitivity_eta_0.5.rds | oat | 0.35 | 0.700 | 1.00 | 0.50 | 0.0100 | 1e+06 |
| sensitivity_eta_1.25.rds | oat | 0.35 | 0.700 | 1.00 | 1.25 | 0.0100 | 1e+06 |
| sensitivity_eps_0.5.rds | oat | 0.35 | 0.700 | 1.00 | 1.00 | 0.0050 | 1e+06 |
| sensitivity_eps_1.25.rds | oat | 0.35 | 0.700 | 1.00 | 1.00 | 0.0125 | 1e+06 |
| sensitivity_nu_0.5.rds | oat | 0.35 | 0.350 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| sensitivity_nu_1.25.rds | oat | 0.35 | 0.875 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| lagged_seed123.rds | lagged | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| lagged_seed456.rds | lagged | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s123_commune_proposed_l35_n70_b6 | bounds | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s123_commune_proposed_l35_n70_b8 | bounds | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+08 |
| s456_commune_proposed_l35_n70_b6 | bounds | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s456_commune_proposed_l35_n70_b8 | bounds | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+08 |
| s123_commune_proposed_l35_n05_b6 | bounds | 0.35 | 0.050 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s456_commune_proposed_l35_n05_b6 | bounds | 0.35 | 0.050 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s123_commune_proposed_l35_n10_b6 | bounds | 0.35 | 0.100 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s456_commune_proposed_l35_n10_b6 | bounds | 0.35 | 0.100 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s123_commune_proposed_l35_n15_b6 | bounds | 0.35 | 0.150 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s456_commune_proposed_l35_n15_b6 | bounds | 0.35 | 0.150 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s123_commune_proposed_l35_n20_b6 | bounds | 0.35 | 0.200 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s456_commune_proposed_l35_n20_b6 | bounds | 0.35 | 0.200 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s123_unconstrained_proposed_l35_n70_b6 | bounds | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s123_unconstrained_proposed_l35_n70_b8 | bounds | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+08 |
| s456_unconstrained_proposed_l35_n70_b6 | bounds | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+06 |
| s456_unconstrained_proposed_l35_n70_b8 | bounds | 0.35 | 0.700 | 1.00 | 1.00 | 0.0100 | 1e+08 |

## Appendix B. Numerical stability and convergence diagnostics

### B.1. Correction geometry

Each free price has a weight proportional to the number of cells that share it. There are two floors per insurer and monitored unit.

``` r
dims <- c(A=1L,B=cfg$M,C=cfg$M*cfg$R)
W <- rep(cfg$M*cfg$R/dims,dims)/(3*cfg$M*cfg$R)
stopifnot(length(W)==81L,abs(sum(W)-1)<1e-12)
show_table(data.frame(insurer=abc,coordinates=dims,weight_per_coordinate=unique(W),
                       commune_inequalities=2*cfg$M))
```

| insurer | coordinates | weight_per_coordinate | commune_inequalities |
|:--------|------------:|----------------------:|---------------------:|
| A       |           1 |           0.333333333 |                   40 |
| B       |          20 |           0.016666667 |                   40 |
| C       |          60 |           0.005555556 |                   40 |

### B.2. Solver settings, derivatives and price bounds

Analytical constraint derivatives apply to the commune cases. The remaining regulated cases use numerical derivatives. Each bound comparison uses the same seed, monitoring rule and starting procedure. The first summary counts selected solutions, not individual starting points.

``` r
box <- take(main$box,core_ids)
show_table(with(box,data.frame(selected=sum(n_individual_solutions),
  hits=sum(lower_hits+upper_hits),min_price=min(min_selected_price),max_price=max(max_selected_price))))
```

| selected | hits | min_price | max_price |
|:---------|-----:|----------:|----------:|
| 3600     |    0 | 0.9285386 |  7.051674 |

``` r
record(box,"box_core")
if(fresh)record(main$jac,"derivatives")
bb <- bound_runs(data_dir,b,cfg,getrun)
stopifnot(setequal(bb$paths$id,b$id),nrow(bb$paths)==nrow(b)*3*(cfg$T+1),
          !anyDuplicated(bb$paths[c("id","period","insurer")]),nrow(bb$bounds)==4)
record(bb$paths,"bounds_and_damping_paths")
paired <- subset(bb$summary,nu==cfg$nu)
show_table(data.frame(runs=nrow(paired),selected=3*cfg$T*nrow(paired),
  hits=sum(paired$lower_hits+paired$upper_hits)))
```

| runs | selected | hits |
|:-----|---------:|-----:|
| 8    |     2400 |    0 |

``` r
lastC <- subset(bb$paths,insurer=="C" & period==cfg$T)
pairdiff <- with(bb$bounds,data.frame(id=id_base,max_quote_diff,max_share_diff_pp,
  max_book_price_diff,different_projection_dates,
  profit_difference=take(lastC,id_relaxed)$profit-take(lastC,id_base)$profit))
show_table(record(pairdiff,"paired_bounds"))
```

| id | max_quote_diff | max_share_diff_pp | max_book_price_diff | different_projection_dates | profit_difference |
|:---|---:|---:|---:|---:|---:|
| s123_commune_proposed_l35_n70_b6 | 0 | 0 | 0 | 0 | 0 |
| s456_commune_proposed_l35_n70_b6 | 0 | 0 | 0 | 0 | 0 |
| s123_unconstrained_proposed_l35_n70_b6 | 0 | 0 | 0 | 0 | 0 |
| s456_unconstrained_proposed_l35_n70_b6 | 0 | 0 | 0 | 0 | 0 |

### B.3. Joint feasibility and backtracking

A floor is nearly binding when its accepted slack is at most $10^{-6}$ in share units. Count each date once within a floor type. The minimum slack is taken over the original regulated paths. The KKT sample in B.6 is smaller.

``` r
win <- take(main$win,core_ids)
show_table(with(win,data.frame(minimum_slack=min(min_slack,na.rm=TRUE),
  zero_steps=sum(zero_steps),negative_status=sum(individual_negative_status))))
```

| minimum_slack | zero_steps | negative_status |
|:--------------|-----------:|----------------:|
| -9.998728e-09 |          0 |               0 |

``` r
record(win,"window_core")
record(main$active,"near_binding")
```

#### Table 7. Dates with at least one nearly binding floor

``` r
ord <- c(2,3,5,4)
id7 <- c(main_ids(123)[ord],main_ids(456)[ord],key(123,rate=c(.20,.70)))
nearby <- function(k)take(subset(main$active,constraint_label==k),id7)$number_periods_near_binding
paper_table(7,data.frame(Seed=take(a,id7)$seed,
  Regime=c(rep(labels[ord],2),"Commune 0.20","Commune 0.70"),
  One_period=nearby("period"),Cumulative=nearby("cumulative")))
```

| Seed |                Regime | One_period | Cumulative |
|:-----|----------------------:|-----------:|-----------:|
| 123  |   National / proposed |          0 |          0 |
| 123  |    Commune / proposed |         21 |         69 |
| 123  |    Commune / previous |          0 |         69 |
| 123  | Risk class / proposed |         14 |         67 |
| 456  |   National / proposed |          0 |          0 |
| 456  |    Commune / proposed |         20 |         69 |
| 456  |    Commune / previous |          0 |         69 |
| 456  | Risk class / proposed |         15 |         68 |
| 123  |          Commune 0.20 |         23 |         71 |
| 123  |          Commune 0.70 |         26 |         62 |

### B.4. Event diagnostics

#### Table 8. First projection date and number of projections

Parentheses give the count for commune monitoring. For risk-class monitoring the paper reports only the first date. The complete event summary also records the six extra cases from the anchor comparison.

``` r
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
```

| Rule                    | Seed_123 | Seed_456 |
|:------------------------|---------:|---------:|
| Unconstrained           |     none |     none |
| National / proposed     |     none |     none |
| Commune / proposed      |  32 (35) |  32 (32) |
| Commune / previous      |  32 (35) |  32 (35) |
| Risk class / proposed   |       34 |       33 |
| Commune / proposed 0.20 |  30 (40) |  31 (36) |
| Commune / previous 0.20 |  30 (36) |  31 (36) |
| Commune / proposed 0.70 |  39 (33) |  42 (27) |
| Commune / previous 0.70 |  39 (31) |  42 (29) |

``` r
show_table(jumps)
```

| period | max_abs_accepted_minus_previous |
|:-------|--------------------------------:|
| 31     |                      0.02637773 |
| 32     |                      0.82601878 |
| 33     |                      0.23446347 |

### B.5. Adjustment dynamics

#### Table 9. Maximum absolute quote change over updates 91–100

``` r
tail_change <- function(s)sprintf("%.2e",take(win,main_ids(s)[ord8])$max_price_change_last10)
paper_table(9,data.frame(Regime=c("Unconstrained","National","Commune","Commune","Risk class"),
  Anchor=take(a,main_ids(123)[ord8])$anchor,Seed_123=tail_change(123),Seed_456=tail_change(456)))
```

| Regime        |   Anchor | Seed_123 | Seed_456 |
|:--------------|---------:|---------:|---------:|
| Unconstrained | proposed | 1.46e-07 | 5.00e-07 |
| National      | proposed | 5.36e-07 | 2.20e-07 |
| Commune       | proposed | 7.32e-03 | 1.12e-02 |
| Commune       | previous | 3.95e-07 | 3.86e-07 |
| Risk class    | proposed | 3.56e-03 | 6.68e-03 |

#### Table 10. Candidate and accepted changes at update 100

``` r
id10 <- unlist(lapply(cfg$seeds,function(s)key(s,anchor=c("proposed","previous"))))
f10 <- take(subset(main$freeze,period==cfg$T),id10)
paper_table(10,with(f10,data.frame(Seed=seed,Anchor=anchor,
  Candidate=fixed(max_abs_best_response_minus_previous,3),
  Accepted=sprintf("%.3g",max_abs_accepted_minus_previous))))
```

| Seed |   Anchor | Candidate | Accepted |
|:-----|---------:|----------:|---------:|
| 123  | proposed |     0.299 | 9.99e-08 |
| 123  | previous |     1.183 | 3.95e-07 |
| 456  | proposed |     0.333 |  0.00969 |
| 456  | previous |     1.155 | 3.86e-07 |

``` r
record(main$freeze,"candidate_vs_accepted")
```

A small accepted change can coexist with a large gap between the individual proposals and the previous quotes. Neither statistic by itself establishes convergence.

### B.6. Targeted local and reproducibility audits

We inspect the two anchors at dates 32 and 33 in both markets, and the previous-price anchor at 75 and 99. The eight early projections have a local reoptimization. The summaries distinguish the complete sample from this subset.

``` r
kkt <- if(fresh)audit_projections(a,getrun) else read_ref(data_dir,"audited_KKT_archived")
record(kkt,"projection_audit")
early <- subset(kkt,period %in% c(32,33))
if(!fresh)stopifnot(nrow(kkt)==12,nrow(early)==8)
show_table(data.frame(audited=nrow(kkt),local_checks=nrow(early)))
```

| audited | local_checks |
|:--------|-------------:|
| 12      |            8 |

``` r
show_table(early[c("seed","anchor","period","n_constraints_active","kkt_stationarity_inf",
                   "kkt_complementarity","local_objective_improvement")])
```

| seed | anchor | period | n_constraints_active | kkt_stationarity_inf | kkt_complementarity | local_objective_improvement |
|:---|---:|---:|---:|---:|---:|---:|
| 123 | proposed | 32 | 29 | 1.713477e-06 | 2.142379e-17 | 0.000000e+00 |
| 123 | proposed | 33 | 31 | 2.272234e-06 | 2.840579e-17 | 1.101549e-16 |
| 123 | previous | 32 | 1 | 5.537108e-11 | 7.864395e-19 | 7.453890e-19 |
| 123 | previous | 33 | 1 | 8.531939e-10 | 6.973899e-18 | 0.000000e+00 |
| 456 | proposed | 32 | 28 | 5.044363e-07 | 1.446195e-17 | 5.898060e-17 |
| 456 | proposed | 33 | 26 | 8.823643e-07 | 1.037418e-17 | 4.857226e-17 |
| 456 | previous | 32 | 1 | 1.309260e-09 | 4.180302e-20 | 9.942923e-18 |
| 456 | previous | 33 | 1 | 1.846415e-07 | 5.779697e-13 | 0.000000e+00 |

``` r
audit_max <- data.frame(primal_all=max(kkt$max_primal_violation),
  jacobian=max(kkt$max_jacobian_fd_error,na.rm=TRUE),
  stationarity=max(early$kkt_stationarity_inf),complementarity=max(early$kkt_complementarity),
  gain=max(early$local_objective_improvement,na.rm=TRUE))
show_table(record(audit_max,"audit_maxima"))
```

| primal_all  |     jacobian | stationarity | complementarity |         gain |
|:------------|-------------:|-------------:|----------------:|-------------:|
| 7.31373e-11 | 6.451256e-12 | 2.272234e-06 |    5.779697e-13 | 1.101549e-16 |

``` r
# Upper bounds, rounded outwards to three significant digits.
upward <- function(x) {
  scale <- 10^(2-floor(log10(pmax(x,.Machine$double.eps/1000))))
  ceiling(x*scale)/scale
}
show_table(record(as.data.frame(lapply(audit_max,upward)),"audit_upper_bounds"))
```

| primal_all | jacobian | stationarity | complementarity |     gain |
|:-----------|---------:|-------------:|----------------:|---------:|
| 7.32e-11   | 6.46e-12 |     2.28e-06 |        5.78e-13 | 1.11e-16 |

The archives contain a replay through update 33, checks on the earlier 50-update implementations, and a comparison with finite differences. Full mode independently generates 6- and 50-update prefixes of the 100-update benchmark and runs the derivative comparison with matching selection rules. Solver builds and arithmetic order can affect the path, especially near a change in active constraints.

``` r
replay <- if(fresh)replay_checks(a,cfg,cache,getrun) else
  list(prefix=read_ref(data_dir,"audited_replays_archived"),
       fd=read_ref(data_dir,"COMPARAISON_REFERENCE_T50"))
show_table(record(replay$prefix,"benchmark_replays"))
```

| seed | delta_prefix | reutilise |
|:-----|-------------:|----------:|
| 123  |            0 |     FALSE |
| 456  |            0 |     FALSE |

``` r
show_table(record(replay$fd,"derivative_comparison"))
```

| seed |  configuration | max_abs_gap_vs_original | same_projection_calendar |
|:-----|---------------:|------------------------:|-------------------------:|
| 123  | proposed_first |            1.361865e-04 |                     TRUE |
| 123  |  previous_best |            1.497982e-05 |                     TRUE |
| 456  | proposed_first |            1.098403e-03 |                     TRUE |
| 456  |  previous_best |            4.199649e-05 |                     TRUE |

``` r
if(!fresh){
  earlier <- record(read_ref(data_dir,"historical_checks_T50_archived"),"earlier_checks")
  show_table(earlier[c("seed","anchor","selection","min_slack","n_projections","n_fallbacks")])
}
```

| seed |   anchor | selection |     min_slack | n_projections | n_fallbacks |
|:-----|---------:|----------:|--------------:|--------------:|------------:|
| 123  | proposed |     first | -9.767400e-09 |            11 |           0 |
| 123  | proposed |      best | -9.767386e-09 |            11 |           0 |
| 123  | previous |     first | -8.446367e-09 |            10 |           0 |
| 123  | previous |      best | -8.446345e-09 |            10 |           0 |
| 456  | proposed |     first | -9.991939e-09 |            10 |           0 |
| 456  | proposed |      best | -9.991960e-09 |            10 |           0 |
| 456  | previous |     first | -9.306517e-09 |            10 |           0 |
| 456  | previous |      best | -9.228085e-09 |            10 |           0 |

### B.7. Sensitivity to demand, costs, presence floors and damping

#### Table 11. One parameter at a time, seed 123

We use the proposed-price anchor and commune floors. The first projection and the total count come from the actual sequence of correction decisions. The final gap is C’s high-risk quote minus its low-risk quote.

``` r
sen <- sensitivity(data_dir,oat,cfg,getrun)
w <- sen$end
record(w,"one_factor")
record(sen$slacks,"one_factor_slacks")
if(fresh)record(sen$panel,"one_factor_panel")
variants <- c("Benchmark","beta = 0.50","beta = 1.25","eta = 0.50","eta = 1.25",
              "epsilon = 0.005","epsilon = 0.0125","nu = 0.35","nu = 0.875")
paper_table(11,with(w,data.frame(Parameter=variants,C_high=fixed(share),
                    Gap=fixed(gap,3),C_profit=fixed(C),First=first,Count=count)))
```

| Parameter        | C_high |   Gap |  C_profit | First | Count |
|:-----------------|-------:|------:|----------:|------:|------:|
| Benchmark        |   7.33 | 2.685 |  4,712.28 |    32 |    35 |
| beta = 0.50      |  18.03 | 2.764 | 10,114.93 |    33 |    31 |
| beta = 1.25      |   4.42 | 2.677 |  3,626.33 |    34 |    42 |
| eta = 0.50       |  18.03 | 1.382 |  5,057.46 |    33 |    31 |
| eta = 1.25       |   4.42 | 3.347 |  4,532.93 |    34 |    42 |
| epsilon = 0.005  |   8.18 | 2.564 |  4,793.51 |    63 |    21 |
| epsilon = 0.0125 |   7.27 | 2.685 |  4,660.41 |    27 |    40 |
| nu = 0.35        |   7.67 | 2.674 |  5,021.07 |    32 |    38 |
| nu = 0.875       |   7.22 | 2.684 |  4,607.80 |    34 |    35 |

``` r
show_table(data.frame(Parameter=variants,epsilon_over_lambda=w$eps/w$lambda,
                      w[c("period_near","cum_near","min_slack","window")]))
```

| Parameter | epsilon_over_lambda | period_near | cum_near | min_slack | window |
|:---|---:|---:|---:|---:|---:|
| Benchmark | 0.02857143 | 21 | 69 | -9.915994e-09 | 0.007318090 |
| beta = 0.50 | 0.02857143 | 6 | 68 | -9.850933e-09 | 0.008253148 |
| beta = 1.25 | 0.02857143 | 27 | 67 | -9.774830e-09 | 0.007354392 |
| eta = 0.50 | 0.02857143 | 6 | 68 | -9.850904e-09 | 0.004126622 |
| eta = 1.25 | 0.02857143 | 27 | 67 | -9.775403e-09 | 0.009190733 |
| epsilon = 0.005 | 0.01428571 | 22 | 38 | -9.833679e-09 | 0.022294142 |
| epsilon = 0.0125 | 0.03571429 | 19 | 74 | -9.822694e-09 | 0.006258229 |
| nu = 0.35 | 0.02857143 | 15 | 69 | -9.981992e-09 | 0.007541844 |
| nu = 0.875 | 0.02857143 | 23 | 67 | -9.907502e-09 | 0.007366241 |

``` r
stopifnot(all(w$min_slack >= -cfg$tolerance))
```

A matched change in $\beta$ or $\eta$ gives the same costs and initial quotes in scaled units $q=\beta p$. We report the raw differences after applying the scale factor.

``` r
demand <- w[2:3,]
cost <- w[4:5,]
show_table(record(data.frame(factor=cfg$factors,share_pp=cost$share-demand$share,
  gap=cost$gap-cfg$factors*demand$gap,profit=cost$C-cfg$factors*demand$C),"scale_comparison"))
```

| factor |      share_pp |           gap |        profit |
|:-------|--------------:|--------------:|--------------:|
| 0.50   | -5.845779e-07 |  9.746004e-08 | -0.0002030637 |
| 1.25   |  5.795678e-05 | -4.860873e-06 |  0.0089746236 |

### B.8. Individual and joint admissibility

#### Table 12. Simultaneous implementation with no joint check

The shortfall is the positive part of the floor minus the realized share. Thresholds are in share units. Each count is the number of dates with at least one shortfall strictly above the threshold. The last two columns give the maximum and conditional mean across violating insurer–commune–date observations at $10^{-8}$, in percentage points. The audit CSV also contains the number of observations at each threshold.

``` r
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
```

| Floor      | Seed | 1e-8 | 1e-6 | 1e-4 | 1e-3 | 1e-2 | Max_pp | Mean_pp |
|:-----------|-----:|-----:|-----:|-----:|-----:|-----:|-------:|--------:|
| One-period |  123 |   11 |   11 |   11 |    8 |    5 |  3.791 |  0.6432 |
| One-period |  456 |   10 |   10 |   10 |    9 |    5 |  4.017 |  0.7344 |
| Cumulative |  123 |   78 |   23 |   16 |    9 |    2 |  1.338 |  0.0088 |
| Cumulative |  456 |   81 |   20 |   16 |    8 |    3 |  1.617 |  0.0162 |

``` r
show_table(record(lg$first[c("id","type","first")],"lagged_first"))
```

| id                 |       type | first |
|:-------------------|-----------:|------:|
| lagged_seed123.rds | cumulative |     3 |
| lagged_seed456.rds | cumulative |     3 |
| lagged_seed123.rds |     period |     1 |
| lagged_seed456.rds |     period |     1 |

``` r
# The original solver status tabulation retained 100 codes of 4 per firm and seed.
if(!fresh){
  counts <- expand.grid(seed=cfg$seeds,insurer=abc,stringsAsFactors=FALSE)
  counts$status <- 4L
  counts$selections <- 100L
  show_table(record(counts,"reported_status_counts"))
}
```

| seed | insurer | status | selections |
|:-----|--------:|-------:|-----------:|
| 123  |       A |      4 |        100 |
| 456  |       A |      4 |        100 |
| 123  |       B |      4 |        100 |
| 456  |       B |      4 |        100 |
| 123  |       C |      4 |        100 |
| 456  |       C |      4 |        100 |

``` r
show_table(unique(lg$audit[c("seed","fallbacks")]))
```

| seed | fallbacks |
|:-----|----------:|
| 123  |         0 |
| 456  |         0 |

``` r
base_lag <- subset(lg$audit,tol==min(cfg$thresholds))
show_table(record(transform(base_lag,total_shortfall_pp=mean*violations)[
  c("seed","type","violations","total_shortfall_pp")],"lagged_amounts"))
```

| seed |       type | violations | total_shortfall_pp |
|:-----|-----------:|-----------:|-------------------:|
| 123  |     period |        290 |         186.533774 |
| 123  | cumulative |       1065 |           9.374579 |
| 456  |     period |        274 |         201.215266 |
| 456  | cumulative |        963 |          15.616077 |

The reported totals use the conditional means and counts. Archive totals inherit the precision of those means. The first update can be compared directly across the two procedures. Thereafter they inherit different books. The archived lagged audit retains threshold summaries and fallback counts. The full run also exports all solver statuses and cell-level slacks.

``` r
guard <- sen$guard
record(guard,"guarded_seed123")
show_table(with(guard,data.frame(raw_slack_pp=100*min_slack_unchecked[1],
  halvings=halvings[1],scale=step_scale[1],accepted_slack_pp=100*min_slack_accepted[1],
  first_projection=min(period[as.logical(joint_repair)]))))
```

| raw_slack_pp | halvings |  scale | accepted_slack_pp | first_projection |
|:-------------|---------:|-------:|------------------:|-----------------:|
| -3.790699    |        4 | 0.0625 |        0.04439424 |               32 |

### B.9. Damping and market-share rankings

#### Table 13. Overall shares and insurer C’s high-risk share and book profit

The denominator for overall shares includes all households. The high-risk denominator is the population of that class. We rank firms using unrounded shares.

``` r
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
```

| Seed |   nu |      A |      B |      C | C_high | C_profit |
|:-----|-----:|-------:|-------:|-------:|-------:|---------:|
| 123  | 0.05 | 34.233 | 33.322 | 32.445 | 11.021 | 5,870.15 |
| 123  | 0.10 | 36.596 | 31.622 | 31.782 |  9.230 | 5,671.28 |
| 123  | 0.15 | 37.816 | 30.758 | 31.426 |  8.680 | 5,565.56 |
| 123  | 0.20 | 39.347 | 29.597 | 31.056 |  8.138 | 5,392.58 |
| 123  | 0.70 | 41.460 | 28.455 | 30.085 |  7.329 | 4,712.28 |
| 456  | 0.05 | 32.502 | 34.211 | 33.287 | 13.324 | 5,679.80 |
| 456  | 0.10 | 34.626 | 32.709 | 32.665 | 11.213 | 5,487.19 |
| 456  | 0.15 | 35.548 | 32.088 | 32.365 | 10.689 | 5,410.26 |
| 456  | 0.20 | 38.122 | 30.390 | 31.487 |  9.502 | 5,136.34 |
| 456  | 0.70 | 40.626 | 28.997 | 30.377 |  8.757 | 4,396.60 |

``` r
record(ranks,"damping")
show_table(transform(ranks,B_minus_C=B-C)[c("seed","nu","overall","high_risk","B_minus_C","window")])
```

| seed |   nu |     overall |   high_risk |   B_minus_C |     window |
|:-----|-----:|------------:|------------:|------------:|-----------:|
| 123  | 0.05 | A \> B \> C | A \> B \> C |  0.87658678 | 0.01511579 |
| 123  | 0.10 | A \> C \> B | A \> B \> C | -0.16076143 | 0.01381346 |
| 123  | 0.15 | A \> C \> B | A \> B \> C | -0.66772118 | 0.01598322 |
| 123  | 0.20 | A \> C \> B | A \> B \> C | -1.45875866 | 0.01754130 |
| 123  | 0.70 | A \> C \> B | A \> B \> C | -1.62932636 | 0.00731850 |
| 456  | 0.05 | B \> C \> A | A \> B \> C |  0.92329546 | 0.01680771 |
| 456  | 0.10 | A \> B \> C | A \> B \> C |  0.04332968 | 0.01371961 |
| 456  | 0.15 | A \> C \> B | A \> B \> C | -0.27701691 | 0.01677802 |
| 456  | 0.20 | A \> C \> B | A \> B \> C | -1.09748401 | 0.02600361 |
| 456  | 0.70 | A \> C \> B | A \> B \> C | -1.37961245 | 0.01121386 |

``` r
show_table(with(subset(ranks,nu<cfg$nu),data.frame(min_change=min(window),max_change=max(window))))
```

| min_change | max_change |
|:-----------|-----------:|
| 0.01371961 | 0.02600361 |

## Original figure layout

The seven PNGs above are generated in R. To also rebuild the journal artwork with its original fonts and panel spacing, set `CLIMATE_PAPER_PNG=1` before running. This optional step needs Python 3 with NumPy, pandas and Matplotlib. The reference rendering used versions 2.3.5, 2.2.3 and 3.10.8 respectively. Set `CLIMATE_PYTHON` to specify the executable. Figure data are the same in both renderings.

``` r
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
```

## Reproduction record

``` r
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
```

    [1] "R version 4.5.0 (2025-04-11)"

``` r
if(fresh)print(packageVersion("nloptr"))
```
