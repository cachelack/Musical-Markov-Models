###########################################################################
# simStudy.r
#
# Simulation study: data are drawn from the model of Section 2.1 with
# known clip states, piece types and opera clusters, the model is fitted
# as in fitOperas.r, and the fit is compared with the truth.
#
#   simOperas()   draws the parameters and the data
#   simFit()      fits the model with the settings of fitOperas.r
#   simOracle()   labels from the true parameters: the best any method
#                 could do, since the states overlap
#   simEval()     agreement of a fit with the truth
#   simStudy()    the study: noise levels and numbers of operas, with
#                 replicates; prints the tables and saves simStudy.rds
#   simFigure()   figure of recovery against the noise scale or against
#                 the number of operas, from the saved results
#
#   Rscript simStudy.r                # the whole study, about 13 hours on 4 cores
#   Rscript simStudy.r reps=5         # a quick look
#   Rscript simStudy.r n.start=1 out=simStudy_1start   # one start per fit
#
# Every fit is the best of n.start = 5 restarts by L, as the fit to the
# operas is the best of 20.  With one start, about a quarter of the fits
# at the lowest noise end with two states merged and one split, and a
# quarter of the fits with 80 operas split a piece type in two; L is
# lower for these and a few restarts remove them (simStudy_1start.rds).
#
# Every labelling is compared with the truth by the adjusted Rand index,
# which does not depend on how the states, types and clusters are numbered.
###########################################################################

source("sshhmm.r")

## ---------------------------------------------------------------------
## Data from the model, with finitely many piece types and opera clusters.
##   M       operas;  N  range of the number of pieces of an opera;
##   TT      range of the number of clips of a piece;  d  dimension
##   S, P, O numbers of clip states, piece types and opera clusters
##   eps     noise scale;  spread  scale of the state means, which are
##           N(0, spread^2 I_d), so eps/spread sets how much states overlap
##   stay    a clip keeps the state of the previous clip with at least
##           this probability (in the fit to the operas it is 0.5 to 0.8)
##   conc.B, conc.A   Dirichlet parameters of the rows of B_p and A_o;
##           small values give types and clusters that differ clearly
##   order   FALSE: clips iid within a piece and pieces iid within an opera
## The opera clusters are of equal size up to rounding.
## ---------------------------------------------------------------------

simOperas <- function(
  M=30, N=c(20,40), TT=c(50,150), d=5, S=6, P=4, O=3,
  eps=1, spread=1, stay=0.5, conc.B=0.3, conc.A=0.3, order=TRUE
){
  rdir = function( n, a ){
    x = matrix( rgamma( n*length(a), a ), n, length(a), byrow=TRUE ) + 1e-12;
    x/rowSums(x)
  }
  h   = matrix( rnorm(S*d,0,spread), S, d );            # S x d state means
  sig = rdir( P, rep(1,S) );                            # P x S
  B   = array( 0, c(P,S,S) );
  for( pp in 1:P ) B[pp,,] = stay*diag(S) + (1-stay)*rdir( S, rep(conc.B,S) );
  A   = array( 0, c(O,P+1,P) );                         # row 1 = first piece
  for( oo in 1:O ) A[oo,,] = rdir( P+1, rep(conc.A,P) );
  if( !order ){
    for( pp in 1:P ) B[pp,,] = rep( sig[pp,], each=S );
    for( oo in 1:O ) A[oo,,] = rep( A[oo,1,], each=P+1 );
  }
  lab = sample( rep_len( 1:O, M ) );
  Y   = vector( "list", M );
  typ = vector( "list", M );
  st  = vector( "list", M );
  for( mm in 1:M ){
    nn = if( N[1]==N[2] ) N[1] else sample( N[1]:N[2], 1 );
    kk = 0;
    Y[[mm]]   = vector( "list", nn );
    st[[mm]]  = vector( "list", nn );
    typ[[mm]] = integer(nn);
    for( ii in 1:nn ){
      pp = sample( P, 1, prob=A[lab[mm],kk+1,] );
      tt = if( TT[1]==TT[2] ) TT[1] else sample( TT[1]:TT[2], 1 );
      ss = integer(tt);
      ss[1] = sample( S, 1, prob=sig[pp,] );
      for( jj in seq_len(tt)[-1] ) ss[jj] = sample( S, 1, prob=B[pp,ss[jj-1],] );
      Y[[mm]][[ii]]  = h[ss,,drop=FALSE] + eps*matrix( rnorm(tt*d), tt, d );
      st[[mm]][[ii]] = ss;
      typ[[mm]][ii]  = pp;
      kk = pp;
    }
  }
  list( Y=Y, cluster=lab, piece.type=unlist(typ), clip.state=unlist(st),
        h=h, sig=sig, B=B, A=A, eps=eps,
        settings=list( M=M, N=N, TT=TT, d=d, S=S, P=P, O=O, eps=eps, spread=spread,
                       stay=stay, conc.B=conc.B, conc.A=conc.A, order=order ) )
}

## ---------------------------------------------------------------------
## Fitting, with the settings of fitOperas.r.  The truncation levels are
## twice the true numbers of types and clusters unless given.
## n.start > 1: the restart with the largest L is returned.
## tol is relative to L.  fitOperas.r uses 1e-8 with a million clips; a
## simulated data set is about a tenth of that size, and 1e-6, the default
## of sshhmm(), stops at a similar absolute increase of L.
## ---------------------------------------------------------------------

simFit <- function( sim, dat=sshhmmData(sim$Y), S=sim$settings$S, Pbar=2*sim$settings$P,
                    Obar=2*sim$settings$O, markov=TRUE, n.start=1, seed=1, tol=1e-6,
                    threads=1, ... ){
  best = NULL;
  for( ii in seq_len(n.start) ){
    ff = sshhmm( dat, S=S, Pbar=Pbar, Obar=Obar, gam=1, alpha0=10, eta=1, lambda=1,
                 n.warm=20, tau0=50, n.temper=20, max.iter=1000, tol=tol,
                 markov=markov, seed=seed+ii-1, threads=threads, verbose=0, ... );
    if( is.null(best) || ff$elbo[ff$iter] > best$elbo[best$iter] ) best = ff;
  }
  best
}

## ---------------------------------------------------------------------
## The oracle: what can be recovered when the state means, the noise
## scale and every transition matrix are known, and only the labels are
## not.  One local step of the algorithm at the true parameters gives the
## posterior probabilities of the cluster of every opera, of the type of
## every piece and of the state of every clip, and the most probable label
## is taken for each.  No method can label more items correctly on
## average, so this is the ceiling against which a fit is to be judged.
## The Dirichlet parameters are set to a large multiple of the true
## probabilities, so that the expected logarithms (2.4) are the logarithms
## of the true probabilities; the clusters have equal prior weights.
## ---------------------------------------------------------------------

simOracle <- function( sim, dat=sshhmmData(sim$Y), threads=1 ){
  S = nrow(sim$h); P = nrow(sim$sig); O = dim(sim$A)[1];
  big = 1e9;
  nu  = array( 1e-3, c(P+1,P+1,O) );
  for( oo in 1:O ) nu[,1:P,oo] = big*sim$A[oo,,];
  v   = 1/( O-seq_len(O-1)+1 );                      # sticks of equal weights
  par = list( theta=t(sim$h), eps2=sim$eps^2, zeta0=big*t(sim$sig),
              zetaB=big*aperm( sim$B, c(2,3,1) ), nu=nu, a=big*v, b=big*(1-v) );
  loc = .localStep( dat, par, 1, threads, TRUE );
  np  = length(dat$plen); end = cumsum(dat$olen);
  W   = matrix( 0, np, P );
  for( mm in seq_along(end) ){
    idx = (end[mm]-dat$olen[mm]+1):end[mm];
    for( oo in 1:O ) W[idx,] = W[idx,] + loc$kappa[mm,oo]*loc$pp[[mm]]$rho[,,oo];
  }
  post = .clipStats( dat, par, loc$el, t(W), TRUE, threads, TRUE )$post;
  list( cluster=max.col( loc$kappa, ties.method="first" ),
        piece.type=max.col( W, ties.method="first" ),
        clip.state=max.col( t(post), ties.method="first" ) )
}

## ---------------------------------------------------------------------
## Agreement with the truth
## ---------------------------------------------------------------------

# adjusted Rand index, for integer labels
simARI <- function( x, y ){
  x = match( x, unique(x) ); y = match( y, unique(y) );
  kx = max(x); tab = matrix( tabulate( (y-1)*kx+x, kx*max(y) ), kx );
  cmb = function(n) n*(n-1)/2;
  a = sum( cmb(tab) ); b = sum( cmb(rowSums(tab)) ); cc = sum( cmb(colSums(tab)) );
  ex = b*cc/cmb( length(x) );
  if( (b+cc)/2 == ex ) return(1);
  ( a-ex )/( (b+cc)/2-ex )
}

# one-to-one matching of true labels (rows) to fitted labels (columns)
# that keeps as many items as possible on matched pairs: largest entry of
# the table first.  Returns, for every true label, the fitted label or NA.
.matchLabels <- function( truth, est, K, Kest ){
  tab = matrix( tabulate( (est-1)*K+truth, K*Kest ), K, Kest );
  out = rep( NA_integer_, K );
  for( ii in seq_len( min(K,Kest) ) ){
    if( max(tab)<0 ) break;
    w = which( tab==max(tab), arr.ind=TRUE )[1,];
    out[ w[1] ] = w[2];
    tab[ w[1], ] = -1; tab[ , w[2] ] = -1;
  }
  out
}

simEval <- function( fit, sim, dat=sshhmmData(sim$Y) ){
  S = nrow(sim$h); P = nrow(sim$sig); O = dim(sim$A)[1];
  Pbar = fit$hyper$Pbar; Obar = fit$hyper$Obar;
  np = length(dat$plen); M = length(dat$olen);
  out = c(
    ari.clip  = simARI( fit$clip.state, sim$clip.state ),
    ari.piece = simARI( fit$piece.type, sim$piece.type ),
    ari.opera = simARI( fit$cluster, sim$cluster ),
    # piece types by the largest posterior probability w, not the Viterbi path
    ari.piece.w = simARI( max.col( fit$w, ties.method="first" ), sim$piece.type ),
    # types and clusters in use: those holding at least 1% of the pieces, or an opera
    types     = sum( tabulate( fit$piece.type, Pbar ) >= 0.01*np ),
    clusters  = length( unique(fit$cluster) ),
    eps       = sqrt(fit$eps2),
    # clip states by the largest posterior probability, if the fit kept it
    ari.clip.m = if( is.null(fit$post) ) NA else
      simARI( max.col( t(fit$post), ties.method="first" ), sim$clip.state ) );
  # parameters, after matching the labels
  ms = .matchLabels( sim$clip.state, fit$clip.state, S, fit$hyper$S );
  mp = .matchLabels( sim$piece.type, fit$piece.type, P, Pbar );
  mo = .matchLabels( sim$cluster, fit$cluster, O, Obar );
  out["acc.clip"]  = mean( ms[sim$clip.state]==fit$clip.state, na.rm=FALSE );
  out["acc.piece"] = mean( !is.na(mp[sim$piece.type]) & mp[sim$piece.type]==fit$piece.type );
  out["acc.opera"] = mean( !is.na(mo[sim$cluster]) & mo[sim$cluster]==fit$cluster );
  out["rmse.mean"] = if( any(is.na(ms)) ) NA else sqrt( mean( ( t(sim$h) - fit$theta[,ms] )^2 ) );
  # rows of B_p: total variation distance, weighted by how often the row is used
  if( !any(is.na(ms)) ){
    pc  = rep( seq_len(np), dat$plen );
    num = den = 0;
    for( pp in which(!is.na(mp)) ){
      occ = tabulate( sim$clip.state[ sim$piece.type[pc]==pp ], S );
      tv  = sapply( 1:S, function(s) sum( abs( sim$B[pp,s,] - fit$B[ ms[s], ms, mp[pp] ] ) )/2 );
      num = num + sum( occ*tv ); den = den + sum(occ);
    }
    out["tv.B"] = if( den>0 ) num/den else NA;
  } else out["tv.B"] = NA;
  # rows of A_o, in the same way; fitted mass on unmatched types counts as error
  num = den = 0;
  prev = c( 0, sim$piece.type[-np] ); prev[ c(1,cumsum(dat$olen)[-M]+1) ] = 0;
  oc   = sim$cluster[ dat$opera.of.piece ];
  for( oo in which(!is.na(mo)) ) for( kk in 0:P ){
    if( kk>0 && is.na(mp[kk]) ) next;
    n  = sum( oc==oo & prev==kk );
    if( n==0 ) next;
    fr = fit$A[ if( kk==0 ) 1 else mp[kk]+1, , mo[oo] ];
    ft = ifelse( is.na(mp), 0, fr[ ifelse(is.na(mp),1,mp) ] );
    tv = ( sum( abs( sim$A[oo,kk+1,] - ft ) ) + ( 1-sum(ft) ) )/2;
    num = num + n*tv; den = den + n;
  }
  out["tv.A"] = if( den>0 ) num/den else NA;
  out
}

## ---------------------------------------------------------------------
## The study
##   scenarios  data frame with one row per setting; columns are arguments
##              of simOperas()
##   reps       replicates per setting
##   n.start    restarts of every fit, the largest L is kept
## For every data set: the model, the model without order, k-means on the
## clips (the usual first stage of a two-stage analysis), and the oracle.
## ---------------------------------------------------------------------

simOne <- function( args, seed, n.start=1, tol=1e-6 ){
  set.seed(seed);
  sim = do.call( simOperas, args );
  dat = sshhmmData( sim$Y );
  t0  = proc.time()[3];
  f1  = simFit( sim, dat, n.start=n.start, seed=seed, tol=tol, keep.post=TRUE );
  t1  = proc.time()[3]-t0;
  f0  = simFit( sim, dat, markov=FALSE, n.start=n.start, seed=seed, tol=tol, keep.post=TRUE );
  orc = simOracle( sim, dat );
  set.seed(seed);
  km  = kmeans( t(dat$Yt), sim$settings$S, iter.max=100, nstart=5 )$cluster;
  c( order=simEval( f1, sim, dat ), noorder=simEval( f0, sim, dat )[1:8],
     oracle.clip=simARI( orc$clip.state, sim$clip.state ),
     oracle.piece=simARI( orc$piece.type, sim$piece.type ),
     oracle.opera=simARI( orc$cluster, sim$cluster ),
     kmeans.clip=simARI( km, sim$clip.state ),
     dL=f1$elbo[f1$iter]-f0$elbo[f0$iter], sweeps=f1$iter, secs=unname(t1),
     clips=ncol(dat$Yt), pieces=length(dat$plen), P=sim$settings$P, O=sim$settings$O )
}

simStudy <- function( reps=50, n.start=5, cores=4, out="simStudy",
                      eps=c(0.25,0.5,0.75,1,1.5,2), Ms=c(10,20,40,80), eps.M=1 ){
  # the noisiest settings take longest to converge and come last
  sc = rbind( data.frame( study="operas", M=Ms, eps=eps.M ),
              data.frame( study="noise", M=30, eps=eps ) );
  res = vector( "list", nrow(sc) );
  for( ii in seq_len(nrow(sc)) ){
    t0 = proc.time()[3];
    rr = parallel::mclapply( seq_len(reps), function(r)
      simOne( list( M=sc$M[ii], eps=sc$eps[ii] ), seed=1000*sc$M[ii]+100000*sc$eps[ii]+r, n.start=n.start ),
      mc.cores=cores );
    bad = sapply( rr, function(x) !is.numeric(x) );
    if( any(bad) ) cat( "  failed replicates:", which(bad), "\n" );
    res[[ii]] = do.call( rbind, rr[!bad] );
    cat( sprintf( "%-6s M = %2d, eps = %.1f: %d replicates in %.0f s\n", sc$study[ii], sc$M[ii],
                  sc$eps[ii], sum(!bad), proc.time()[3]-t0 ) );
    saveRDS( list( scenarios=sc, results=res, reps=reps, n.start=n.start ), paste0(out,".rds") );
  }
  simTables( out );
  invisible( list( scenarios=sc, results=res ) )
}

# tables of the study: means over the replicates
simTables <- function( out="simStudy" ){
  x  = readRDS( paste0(out,".rds") );
  sc = x$scenarios; done = which( !sapply( x$results, is.null ) );
  mn = t( sapply( x$results[done], colMeans, na.rm=TRUE ) );
  lo = t( sapply( x$results[done], function(r) apply( r, 2, quantile, 0.1, na.rm=TRUE ) ) );
  ex = t( sapply( x$results[done], function(r){
    P = if( "P" %in% colnames(r) ) r[,"P"] else 4;      # results saved before P and O were
    O = if( "O" %in% colnames(r) ) r[,"O"] else 3;      # recorded used the default 4 and 3
    c( types.ok=mean( r[,"order.types"]==P ), clusters.ok=mean( r[,"order.clusters"]==O ),
       order.wins=mean( r[,"dL"]>0 ) ) } ) );
  lab = sc[done,];
  cat( sprintf( "\n%d replicates per setting, %d start(s) per fit; means over the replicates\n",
                x$reps, x$n.start ) );
  cat( "\nadjusted Rand index with the truth: the model, the model without order (.no), k-means\n",
       "on the clips (.km) and the oracle (.orc), which knows every parameter\n", sep="" );
  A = cbind( lab, round( mn[ , c("order.ari.clip","noorder.ari.clip","kmeans.clip","oracle.clip",
        "order.ari.piece","noorder.ari.piece","oracle.piece","order.ari.opera","noorder.ari.opera","oracle.opera"), drop=FALSE ], 3 ) );
  colnames(A)[-(1:3)] = c("clip","clip.no","clip.km","clip.orc","piece","piece.no","piece.orc","opera","opera.no","opera.orc");
  print( A, row.names=FALSE );
  if( "order.ari.clip.m" %in% colnames(mn) ){
    cat( "\nthe model, two ways of labelling: the Viterbi path, as above (.v), and the most probable\n",
         "label of every clip and piece on its own (.m), which is what the oracle uses\n", sep="" );
    V = cbind( lab, round( mn[ , c("order.ari.clip","order.ari.clip.m","oracle.clip",
          "order.ari.piece","order.ari.piece.w","oracle.piece"), drop=FALSE ], 3 ) );
    colnames(V)[-(1:3)] = c("clip.v","clip.m","clip.orc","piece.v","piece.m","piece.orc");
    print( V, row.names=FALSE );
  }
  cat( "\nthe same, 10% quantile over the replicates, for the model\n" );
  Q = cbind( lab, round( lo[ , c("order.ari.clip","order.ari.piece","order.ari.opera"), drop=FALSE ], 3 ) );
  colnames(Q)[-(1:3)] = c("clip","piece","opera");
  print( Q, row.names=FALSE );
  cat( "\nthe model: types and clusters in use and share of replicates with exactly the true\n",
       "number; parameters after matching the labels: noise scale, root mean squared error of\n",
       "the state means, total variation error of the rows of B_p and of A_o; share of replicates\n",
       "in which L is larger with order than without\n", sep="" );
  B = cbind( lab, round( cbind( mn[ , c("order.types","order.clusters"), drop=FALSE ],
        ex[ , c("types.ok","clusters.ok"), drop=FALSE ],
        mn[ , c("order.eps","order.rmse.mean","order.tv.B","order.tv.A"), drop=FALSE ],
        ex[ , "order.wins", drop=FALSE ] ), 3 ) );
  colnames(B)[-(1:3)] = c("types","clusters","types.ok","clus.ok","eps.hat","rmse.mean","tv.B","tv.A","order.wins");
  print( B, row.names=FALSE );
  cat( "\nsize and cost: clips, pieces, sweeps of the kept restart and seconds for all restarts of the model\n" );
  C = cbind( lab, round( mn[ , c("clips","pieces","sweeps","secs"), drop=FALSE ], 1 ) );
  print( C, row.names=FALSE );
  invisible( list( mean=cbind(lab,mn), q10=cbind(lab,lo) ) )
}

## ---------------------------------------------------------------------
## Figure: recovery against the noise scale (study="noise") or against
## the number of operas (study="operas"), one panel per level.
##   Mean adjusted Rand index with the truth over the replicates for the
##   model, the oracle, the model without order and, for the clips,
##   k-means.  The solid lines use the most probable label of every clip
##   and piece, as the oracle does; viterbi=TRUE adds the Viterbi labels
##   of the model as open circles.  The bars are +-2 standard errors.
##   file   pdf file, or NULL to draw on the current device
## ---------------------------------------------------------------------

simFigure <- function( out="simStudy", study="noise", file=paste0(out,"_",study,".pdf"),
                       viterbi=TRUE, se=TRUE, width=7.5, height=3.3 ){
  x  = readRDS( paste0(out,".rds") );
  sc = x$scenarios;
  ii = which( sc$study==study & !sapply( x$results, is.null ) );
  xx = if( study=="noise" ) sc$eps[ii] else sc$M[ii];
  ii = ii[ order(xx) ]; xx = sort(xx);
  # colour, plotting symbol, line type and width of every series
  sty = list(
    model   = list( lab="model",               col="#2a78d6", pch=21, lty=1, lwd=2,   fill=TRUE  ),
    viterbi = list( lab="model, Viterbi path", col="#2a78d6", pch=21, lty=3, lwd=1.2, fill=FALSE ),
    oracle  = list( lab="oracle",              col="#3d3d3a", pch=NA, lty=2, lwd=1.2, fill=TRUE  ),
    noorder = list( lab="model without order", col="#eb6834", pch=24, lty=1, lwd=2,   fill=TRUE  ),
    kmeans  = list( lab="k-means on clips",    col="#1baf7a", pch=22, lty=1, lwd=2,   fill=TRUE  ) );
  if( !viterbi ) sty$viterbi = NULL;
  has.m = "order.ari.clip.m" %in% colnames( x$results[[ ii[1] ]] );
  if( !has.m ) sty$viterbi = NULL;        # results without the most probable clip labels
  pan = list(
    "Clip states"    = c( kmeans="kmeans.clip", noorder=if(has.m) "noorder.ari.clip.m" else "noorder.ari.clip",
                          viterbi="order.ari.clip", model=if(has.m) "order.ari.clip.m" else "order.ari.clip",
                          oracle="oracle.clip" ),
    "Piece types"    = c( noorder=if(has.m) "noorder.ari.piece.w" else "noorder.ari.piece",
                          viterbi="order.ari.piece", model=if(has.m) "order.ari.piece.w" else "order.ari.piece",
                          oracle="oracle.piece" ),
    "Opera clusters" = c( noorder="noorder.ari.opera", model="order.ari.opera", oracle="oracle.opera" ) );
  if( !is.null(file) ){ pdf( file, width=width, height=height ); on.exit( dev.off() ); }
  op = par( no.readonly=TRUE ); if( is.null(file) ) on.exit( par(op) );
  layout( rbind( 1:3, 4 ), heights=c(1,0.13) );
  par( mar=c(3.2,1,2,0.6), oma=c(0,3,0,0), mgp=c(2,0.6,0), tcl=-0.3, cex=0.75,
       col.axis="#3d3d3a", col.lab="#0b0b0b", col.main="#0b0b0b", fg="#8a8984" );
  for( pp in seq_along(pan) ){
    plot( range(xx), c(0,1), type="n", log=if( study=="operas" ) "x" else "", axes=FALSE,
          xlab=if( study=="noise" ) "Noise scale" else "Number of operas", ylab="",
          main=names(pan)[pp], font.main=1, cex.main=1.1 );
    abline( h=seq(0,1,0.2), col="#e4e3df", lwd=0.6 );
    axis( 1, at=xx, labels=FALSE, lwd=0, lwd.ticks=0.6 );
    xl = if( study=="noise" ) xx[ xx %in% seq(0.5,10,0.5) ] else xx;      # labels that do not collide
    axis( 1, at=xl, labels=formatC( xl, format="g" ), lwd=0 );
    axis( 2, at=seq(0,1,0.2), labels=if( pp==1 ) format( seq(0,1,0.2) ) else FALSE, las=1, lwd=0, lwd.ticks=0.6 );
    if( pp==1 ) mtext( "Adjusted Rand index with the truth", side=2, line=2.4, cex=0.75, col="#0b0b0b" );
    ser = intersect( names(pan[[pp]]), names(sty) );
    mn  = sapply( ser, function(nm) colMeans( sapply( x$results[ii], function(r) r[ , pan[[pp]][nm] ] ) ) );
    sd  = sapply( ser, function(nm) apply( sapply( x$results[ii], function(r) r[ , pan[[pp]][nm] ] ), 2, sd ) )/
            sqrt( nrow( x$results[[ ii[1] ]] ) );
    for( nm in ser ){                              # lines first, symbols on top of all lines
      st = sty[[nm]];
      if( se && !is.na(st$pch) && nm!="viterbi" )
        segments( xx, pmax(mn[,nm]-2*sd[,nm],0), xx, pmin(mn[,nm]+2*sd[,nm],1), col=st$col, lwd=0.8 );
      lines( xx, mn[,nm], col=st$col, lty=st$lty, lwd=st$lwd );
    }
    for( nm in ser ) .simSymbol( xx, mn[,nm], sty[[nm]] );
  }
  # legend, once for the three panels: keys and names in one centred row
  par( mar=c(0,0,0,0) ); plot.new(); plot.window( c(0,1), c(0,1), xaxs="i" );
  ord = intersect( c("model","viterbi","oracle","noorder","kmeans"), names(sty) );
  key = 0.045; gap = 0.008; sep = 0.03;
  wd  = sapply( ord, function(nm) strwidth( sty[[nm]]$lab ) );
  x0  = ( 1 - sum(wd) - length(ord)*(key+gap) - (length(ord)-1)*sep )/2;
  for( nm in ord ){
    st = sty[[nm]];
    segments( x0, 0.55, x0+key, 0.55, col=st$col, lty=st$lty, lwd=st$lwd );
    .simSymbol( x0+key/2, 0.55, st );
    text( x0+key+gap, 0.55, st$lab, adj=c(0,0.5), col="#0b0b0b" );
    x0 = x0 + key + gap + wd[nm] + sep;
  }
  invisible( NULL )
}

# plotting symbol of a series: filled with a white ring, or open
.simSymbol <- function( x, y, st ){
  if( !is.na(st$pch) ) points( x, y, pch=st$pch, cex=1.15, lwd=if(st$fill) 0.8 else 1.2,
                               col=if(st$fill) "white" else st$col, bg=if(st$fill) st$col else "white" );
}

if( sys.nframe()==0L && !interactive() ){
  reps = 50; n.start = 5; cores = 4; out = "simStudy";
  for( aa in commandArgs(TRUE) ){
    kv = regmatches( aa, regexpr("=",aa), invert=TRUE )[[1]];
    if( length(kv)!=2 || !exists(kv[1]) ) stop( "unknown setting: ", aa );
    val = tryCatch( eval( parse(text=kv[2]) ), error=function(e) kv[2] );
    assign( kv[1], val );
    cat( "setting from the command line:", aa, "\n" );
  }
  simStudy( reps=reps, n.start=n.start, cores=cores, out=out );
}
