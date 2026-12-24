# ============================================================
# Chapter 32 - multiplicity of equilibria and Ciliberto-Tamer partial ID.
# ============================================================
suppressPackageStartupMessages({library(data.table)})
# The simulation has its own seed. Script 01 draws the data with seed 18, and the same seed here
# would return the normal draws of the data again as "simulated" shocks.
set.seed(1018)
D<-readRDS("ch30_dgp.rds")
dt_m<-D$dt_m; Zm<-D$Z; truth<-D$truth; config<-D$config; Nentry<-D$Nentry
Fpot<-3L; Mkt<-nrow(dt_m)
b0<-truth$b0;bS<-truth$bS;a_Z<-truth$a_Z;delta_true<-truth$delta;sd_xi<-truth$sd_xi;sd_eps<-truth$sd_eps

## all 2^F configurations (rows = subsets of {1,2,3})
subsets<-as.matrix(expand.grid(rep(list(0:1),Fpot)))   # 8 x 3
## is config e (0/1 vector) a pure-strategy Nash eq given standalone profits 'base'?
is_nash<-function(e, base, delta){
  n<-sum(e)
  ok<-TRUE
  for(f in 1:Fpot){
    if(e[f]==1){ if(base[f]-delta*(n-1) < 0){ok<-FALSE;break} }
    else       { if(base[f]-delta*n     >= 0){ok<-FALSE;break} }
  }
  ok
}
nash_set<-function(base, delta){
  which(apply(subsets,1,function(e) is_nash(e,base,delta)))
}

## ---- multiplicity in the realized DGP ----
mult<-integer(Mkt)
for(m in 1:Mkt){
  base<-b0+bS*dt_m$size[m]+a_Z*Zm[m,]+D$xi[m]+D$eps[m,]
  mult[m]<-length(nash_set(base,delta_true))
}
cat("=== multiplicity of equilibria (realized DGP) ===\n")
cat("distribution of # equilibria per market:\n"); print(table(mult))
cat("share of markets with MULTIPLE equilibria:", round(mean(mult>1),3), "\n")
# share of markets in which all equilibria have the same NUMBER of entrants
cat("(the NUMBER of entrants is unique in", round(mean(sapply(1:Mkt,function(m){
  base<-b0+bS*dt_m$size[m]+a_Z*Zm[m,]+D$xi[m]+D$eps[m,]
  ns<-nash_set(base,delta_true); length(unique(rowSums(subsets[ns,,drop=FALSE])))==1})),3),
  "of markets even when identity is not)\n")

## ==========================================================
## Ciliberto-Tamer moment inequalities: estimated set for delta.
## For each candidate delta (others fixed at truth), integrate over (xi,eps):
##   P(c is unique eq | X_m)  <=  P(observe c)  <=  P(c is a possible eq | X_m)
## Unconditional moments: freq_c in [ mean_m P_unique_c , mean_m P_possible_c ].
## Q(delta) = sum_c [ max(0, meanUnique-freq)^2 + max(0, freq-meanPossible)^2 ].
## ==========================================================
## The Nash conditions compare each brand's standalone profit with 0, delta and 2*delta. For a given
## delta the set of equilibria therefore depends only on which of the four intervals (-Inf,0),
## [0,delta), [delta,2*delta), [2*delta,Inf) holds each profit: 4^3 = 64 cells. nash_set is
## evaluated once per cell, and the simulations look the answer up.
cell_rep<-as.matrix(expand.grid(rep(list(c(-0.5,0.5,1.5,2.5)),Fpot)))     # one point per cell, for delta = 1
cell_eq <-t(apply(cell_rep,1,function(b) seq_len(nrow(subsets)) %in% nash_set(b,1)))   # 64 x 8: is config c an equilibrium?
cell_one<-rowSums(cell_eq)==1                                             # cells with a unique equilibrium
cell_of <-function(B,delta){                                              # B: draws x brands, standalone profits
  k<-function(b) (b>=0)+(b-delta>=0)+(b-2*delta>=0)
  1L+k(B[,1])+4L*k(B[,2])+16L*k(B[,3])
}
## standalone profits for S draws of (xi,eps) in each market given by size and Z
sim_base<-function(size,Z,S){
  n<-length(size); i<-rep(seq_len(n),S)
  XI <-matrix(rnorm(n*S,0,sd_xi),n,S)
  EPS<-array(rnorm(n*Fpot*S,0,sd_eps),c(n,Fpot,S))
  b0+bS*size[i]+a_Z*Z[i,,drop=FALSE]+as.vector(XI)+apply(EPS,2,as.vector)
}
S<-1000L                                        # simulation draws per market; with 80 the end points of the sets below can change with the seed
BASE<-sim_base(dt_m$size,Zm,S)
# code each config as an integer 1..8 (row index in subsets)
code_of<-function(cfg) 1L+as.vector(cfg%*%c(1L,2L,4L))
obs_code<-code_of(config)
freq<-tabulate(obs_code, nbins=nrow(subsets))/Mkt

ct_Q<-function(delta, B=BASE, fr=freq){
  sh<-tabulate(cell_of(B,delta), nbins=nrow(cell_rep))/nrow(B)            # share of draws in each cell, all markets
  mu<-colSums(sh*cell_eq*cell_one); mp<-colSums(sh*cell_eq)
  sum(pmax(0,mu-fr)^2 + pmax(0,fr-mp)^2)
}
grid<-seq(0.3,2.2,by=0.1)
Q<-sapply(grid, ct_Q)
cat("\n=== Ciliberto-Tamer criterion and estimated set for delta ===\n")
cat("delta grid  :",grid,"\n")
cat("Q(delta)*1e3:",round(Q*1e3,2),"\n")
# The sample criterion carries sampling and simulation error and is never exactly 0,
# so the set is estimated as the grid points with Q*1e3 below a stated tolerance.
# With the other parameters fixed at the truth the population set is the point 1.1
# ("all three enter" is the only equilibrium whenever it is one, so H1 = H2, strictly decreasing in delta),
# so the width below comes from sampling error, simulation error and the tolerance.
# The tolerance is chosen by hand and is not a critical value; the Monte Carlo at the end shows how the set behaves.
tol<-0.15
inset<-grid[Q*1e3 <= tol]
cat("estimated set (Q*1e3 <= 0.15): [", min(inset), ",", max(inset), "]  (truth =",delta_true,")\n")
inset05<-grid[Q*1e3 <= 0.05]
cat("estimated set (Q*1e3 <= 0.05): [", min(inset05), ",", max(inset05), "]\n")

## ==========================================================
## Opening-puzzle contrast: a point estimate that ASSUMES a selection rule.
## Simulated MLE of delta (others fixed at truth) under two selection rules.
## Rule A = sequential by profitability (the DGP's rule, correct).
## Rule B = among the Nash equilibria, brand priority A>B>C (a different rule).
## One million draws per market: near their minima the two likelihoods are so flat that neighboring
## points of the 0.02 grid differ by less than 0.1, and the simulation error must be smaller than that.
## ==========================================================
sel_profit<-function(base,delta){                # most profitable enters first
  ord<-order(base,decreasing=TRUE); e<-rep(0L,Fpot); n<-0L
  for(f in ord) if(base[f]-delta*n>=0){e[f]<-1L;n<-n+1L}; e}
sel_brand<-function(base,delta){                 # among the Nash equilibria, brand priority 1>2>3
  ns<-nash_set(base,delta)
  subsets[ns[which.max(subsets[ns,1]*4+subsets[ns,2]*2+subsets[ns,3])],]}
cell_brand<-code_of(t(apply(cell_rep,1,sel_brand,delta=1)))               # config chosen by rule B in each cell
cell_N    <-rowSums(subsets)[cell_brand]                                  # number of entrants, the same in all equilibria of a cell
S_nll<-1000000L                                                           # simulation draws per market
gridB<-round(seq(0.9,1.5,by=0.02),2)
PA<-PB<-matrix(0,Mkt,length(gridB))              # simulated probability of the observed config
for(m in 1:Mkt){
  B<-sim_base(dt_m$size[m],Zm[m,,drop=FALSE],S_nll)
  # Rule A lets the n most profitable brands enter, n the equilibrium number. It selects the observed
  # config when n is the observed number and every entrant is more profitable than every non-entrant.
  e<-which(config[m,]); o<-which(!config[m,])
  top<-if(length(e)&&length(o)) do.call(pmin,lapply(e,function(f) B[,f])) > do.call(pmax,lapply(o,function(f) B[,f])) else rep(TRUE,S_nll)
  for(j in seq_along(gridB)){
    ce<-cell_of(B,gridB[j])
    PA[m,j]<-sum(tabulate(ce[top],nbins=nrow(cell_rep))[cell_N==length(e)])/S_nll
    PB[m,j]<-sum(tabulate(ce,nbins=nrow(cell_rep))[cell_brand==obs_code[m]])/S_nll
  }
}
nllA<- -colSums(log(pmax(PA,1e-6))); nllB<- -colSums(log(pmax(PB,1e-6)))
dA<-gridB[which.min(nllA)]; dB<-gridB[which.min(nllB)]
cat("\n=== point estimate depends on the assumed selection rule (",S_nll," draws per market, grid step 0.02) ===\n",sep="")
cat("rule A (profitability, correct): delta_hat =",dA," min nll =",round(min(nllA)),"\n")
cat("rule B (brand priority)        : delta_hat =",dB," min nll =",round(min(nllB)),"\n")

## ==========================================================
## How does the estimated set behave with this tolerance? Monte Carlo over new data sets of the same
## design: Mkt markets, true delta, S simulation draws per market, tolerance tol.
## ==========================================================
set.seed(2018)
R<-2000L
mc<-matrix(FALSE,R,2,dimnames=list(NULL,c("contains","empty")))
i0<-which.min(abs(grid-delta_true))              # grid point of the true value
for(r in 1:R){
  size_r<-rnorm(Mkt); Z_r<-matrix(rnorm(Mkt*Fpot),Mkt,Fpot)
  config_r<-t(apply(sim_base(size_r,Z_r,1L),1,sel_profit,delta=delta_true))
  freq_r<-tabulate(code_of(config_r),nbins=nrow(subsets))/Mkt
  Q_r<-sapply(grid,ct_Q,B=sim_base(size_r,Z_r,S),fr=freq_r)
  mc[r,]<-c(Q_r[i0]*1e3<=tol, !any(Q_r*1e3<=tol))
}
mc_share<-colMeans(mc)
cat("\n=== estimated set in",R,"new data sets (Q*1e3 <=",tol,") ===\n")
cat("share of sets that contain the true delta:",round(mc_share["contains"],3),
    " share of empty sets:",round(mc_share["empty"],3),"\n")

saveRDS(list(mult=mult, freq=freq, grid=grid, Q=Q, S=S, tol=tol, inset=inset, inset05=inset05,
             gridB=gridB, nllA=nllA, nllB=nllB, S_nll=S_nll, dA=dA, dB=dB,
             R=R, mc_share=mc_share, mult_share=mean(mult>1)), "ch30_ct.rds")
cat("saved ch30_ct.rds\n")

## values of this script that Section 6.4 prints
jsonlite::write_json(list(
  estimated_set=list(draws_per_market=S),
  selection_rule=list(draws_per_market=S_nll, grid_step=round(gridB[2]-gridB[1],2),
                      delta_hat_most_profitable_first=dA, delta_hat_brand_priority=dB,
                      min_nll_most_profitable_first=min(nllA), min_nll_brand_priority=min(nllB)),
  set_monte_carlo=list(data_sets=R, draws_per_market=S,
                       share_contains_truth=unname(mc_share["contains"]), share_empty=unname(mc_share["empty"]))),
  "numbers.json", auto_unbox=TRUE, digits=NA, pretty=TRUE)
cat("wrote numbers.json\n")
