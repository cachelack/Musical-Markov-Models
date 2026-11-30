###########################################################################
# fitOperas.r
#
# Fit the shared-state hierarchical hidden Markov mixture of Section 2 to
# the operas processed by procOperas.r.
#
#   Rscript procOperas.r      # once, and again whenever OPERAS/ changes
#   Rscript fitOperas.r       # writes <out>.rds, <out>_restarts.rds, <out>.pdf
#
# A setting can be changed for one run on the command line, e.g.
#   Rscript fitOperas.r markov=FALSE out=operaFit_noOrder
#   Rscript fitOperas.r Pbar=4 out=operaFit_P4
#
# The algorithm is run once per seed.  The restarts differ by only a few
# hundred in L but not all of them agree on the labels, so by default the
# restart that agrees best with the others is kept, not the one with the
# largest L (Remark 2.4 i).  The labels of all restarts are saved as well,
# so that one can see which groupings of operas do not depend on the seed.
###########################################################################

source("procOperas.r")
source("sshhmm.r")
source("plotStates.r")

## ---- settings ----
d      = 20       # number of Cameron-Martin coordinates per clip (Remark 2.3)
fmax   = 10000    # upper frequency limit in Hz, NULL = all 65 frequencies
center = "opera"  # "opera": subtract the mean log spectrum of each recording
S      = 16       # clip states
Pbar   = 6        # number of piece types allowed; 15 gave unstable types
Obar   = 8        # truncation level for the opera clusters
alpha0 = 10       # concentration of the rows of A_o around beta
markov = TRUE     # FALSE: no order.  Every B_p and every A_o has identical
                  # rows, so clips are iid within a piece and pieces iid
                  # within an opera; everything else is unchanged
seeds  = 1:20     # restarts
keep   = "agree"  # restart to keep: "agree" = best agreement with the other
                  # restarts, "L" = largest objective
out    = "operaFit"

# settings given on the command line as name=value
for( aa in commandArgs(TRUE) ){
  kv  = regmatches( aa, regexpr("=",aa), invert=TRUE )[[1]]
  if( length(kv)!=2 || !exists(kv[1]) ) stop( "unknown setting: ", aa )
  val = tryCatch( eval( parse(text=kv[2]) ), error=function(e) kv[2] )
  assign( kv[1], if( is.atomic(val) ) val else kv[2] )
  cat( "setting from the command line:", aa, "\n" )
}

# adjusted Rand index of two labellings
ari <- function( x, y ){
  tab = table( x, y );
  cmb = function(n) n*(n-1)/2;
  a = sum( cmb(tab) ); b = sum( cmb(rowSums(tab)) ); cc = sum( cmb(colSums(tab)) );
  ex = b*cc/cmb( length(x) );
  if( (b+cc)/2 == ex ) return(1);
  ( a-ex )/( (b+cc)/2-ex )
}

## ---- data: X_{m,n,t} -> Y_{m,n,t} ----
ops = loadOperas( "OPERA_DATA" )
dat = operaCoords( ops, d=d, fmax=fmax, center=center )
cat( sprintf( "%d operas, %d pieces, %d clips, d = %d\n",
              length(dat$olen), length(dat$plen), ncol(dat$Yt), d ) )

## ---- Algorithm 1, once per seed ----
fits = vector( "list", length(seeds) )
runs = vector( "list", length(seeds) )
for( ii in seq_along(seeds) ){
  cat( "\n==== seed", seeds[ii], "====\n" )
  t0 = proc.time()[3]
  ff = sshhmm(
    dat, S=S, Pbar=Pbar, Obar=Obar,
    gam=1, alpha0=alpha0, eta=1, lambda=1,
    n.warm=20,                    # Remark 2.4 (i)
    tau0=50, n.temper=20,         # Remark 2.4 (ii)
    max.iter=1000, tol=1e-8, markov=markov, seed=seeds[ii]
  )
  ff$seed = seeds[ii]
  runs[[ii]] = list(
    seed=seeds[ii], L=ff$elbo[ff$iter], iter=ff$iter, converged=ff$converged,
    eps2=ff$eps2, secs=proc.time()[3]-t0,
    cluster=ff$cluster, piece.type=ff$piece.type, clip.state=ff$clip.state
  )
  cat( sprintf( "seed %d: L = %.2f after %d sweeps [%.0fs]\n",
                seeds[ii], runs[[ii]]$L, ff$iter, runs[[ii]]$secs ) )
  fits[[ii]] = ff
  saveRDS( runs[1:ii], paste0( out, "_restarts.rds" ) )
}

## ---- agreement between the restarts ----
# cocl[i,j] = proportion of restarts that put operas i and j in one cluster
M    = length(dat$olen)
cocl = matrix( 0, M, M, dimnames=list(dat$opera,dat$opera) )
for( rr in runs ) cocl = cocl + outer( rr$cluster, rr$cluster, "==" )/length(runs)
tabL = data.frame(
  seed=sapply(runs,"[[","seed"), L=sapply(runs,"[[","L"),
  sweeps=sapply(runs,"[[","iter"), eps2=sapply(runs,"[[","eps2"),
  clusters=sapply( runs, function(r) length(unique(r$cluster)) ),
  types=sapply( runs, function(r) length(unique(r$piece.type)) )
)
# adjusted Rand index between each pair of restarts, at the three levels
nr   = length(runs)
ariO = ariP = ariC = matrix( 1, nr, nr, dimnames=list(tabL$seed,tabL$seed) )
for( i in seq_len(nr-1) ) for( j in (i+1):nr ){
  ariO[i,j] = ariO[j,i] = ari( runs[[i]]$cluster,    runs[[j]]$cluster )
  ariP[i,j] = ariP[j,i] = ari( runs[[i]]$piece.type, runs[[j]]$piece.type )
  ariC[i,j] = ariC[j,i] = ari( runs[[i]]$clip.state, runs[[j]]$clip.state )
}
# mean agreement of each restart with the other restarts
tabL$agree.opera = if( nr>1 ) round( ( rowSums(ariO)-1 )/( nr-1 ), 3 ) else 1
tabL$agree.piece = if( nr>1 ) round( ( rowSums(ariP)-1 )/( nr-1 ), 3 ) else 1
by.agree = ( keep=="agree" && nr>2 )
best = if( by.agree ) which.max( tabL$agree.opera+tabL$agree.piece ) else which.max( tabL$L )
fit  = fits[[best]]
cat( "\n" ); print( tabL[order(-tabL$L),], row.names=FALSE, digits=10 )
if( nr>1 ){
  ut = upper.tri(ariO)
  cat( "\nadjusted Rand index between pairs of restarts (min, median, max):\n" )
  print( round( sapply( list( opera=ariO[ut], piece=ariP[ut], clip=ariC[ut] ),
                        quantile, c(0,0.5,1) ), 3 ) )
}
cat( "\nkept seed", fit$seed, if( by.agree ) "(best agreement)" else "(largest L)", "\n" )
fit$pieces   = ops$pieces
fit$restarts = tabL
fit$cocl     = cocl
fit$ari      = list( opera=ariO, piece=ariP, clip=ariC )
fit$settings = list( d=d, fmax=fmax, center=center, alpha0=alpha0, markov=markov,
                     seeds=seeds, keep=keep )
saveRDS( fit, paste0( out, ".rds" ) )
print(fit)

## ---- a first look ----
pdf( paste0( out, ".pdf" ), width=10, height=7 )
# objective function; it is the ELBO only once the tempering is over
sw = which( fit$tau==1 )
plot( sw, fit$elbo[sw], type='l', xlab="sweep", ylab="L",
      main="Objective (2.15), sweeps with tau = 1" )
# state mean functions h_s, one panel per state, ordered by occupancy
plotStates( fit, file=NULL )
# piece types along each opera, operas grouped by cluster
ord = order( fit$cluster, fit$opera )
Nmx = max( fit$olen )
img = matrix( NA, length(ord), Nmx )
for( ii in seq_along(ord) ){
  pt = fit$piece.type[ fit$opera.of.piece==ord[ii] ]
  img[ii,seq_along(pt)] = pt
}
op = par( mar=c(4,13,3,1) )
image( 1:Nmx, seq_along(ord), t(img), col=hcl.colors(Pbar,"Dark 3"),
       zlim=c(1,Pbar), xlab="piece", ylab="", yaxt='n',
       main="Piece types (Viterbi), operas ordered by cluster" )
axis( 2, at=seq_along(ord), las=1, cex.axis=0.7,
      labels=paste0( fit$opera[ord], " [", fit$cluster[ord], "]" ) )
par(op)
# how often two operas share a cluster across the restarts
if( length(runs)>1 ){
  hc = hclust( as.dist(1-cocl), "average" )
  oo = hc$order
  op = par( mar=c(11,11,3,1) )
  image( 1:M, 1:M, cocl[oo,oo], col=hcl.colors(length(runs)+1,"Blues 3",rev=TRUE),
         zlim=c(0,1), xaxt='n', yaxt='n', xlab="", ylab="",
         main=sprintf( "Proportion of %d restarts with both operas in one cluster", length(runs) ) )
  axis( 1, at=1:M, labels=dat$opera[oo], las=2, cex.axis=0.6 )
  axis( 2, at=1:M, labels=dat$opera[oo], las=1, cex.axis=0.6 )
  par(op)
}
dev.off()
