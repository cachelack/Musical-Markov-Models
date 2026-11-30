###########################################################################
# fitBaselines.r
#
# Two unordered reference models, set against the fit of fitOperas.r.
# The clips are first vector-quantised: a k-means codebook with K
# codewords on the same coordinates that sshhmm() sees.  Then
#
#   (i)   latent Dirichlet allocation with operas as documents (bags of
#         codewords).  LDA returns topic proportions, not clusters, so the
#         operas are clustered afterwards by k-means on the proportions;
#         the dominant topic is reported as well;
#   (ii)  a latent block model on the opera x codeword table of counts,
#         which clusters operas and codewords at the same time;
#   (iii) LDA with pieces as documents, whose dominant topic is the
#         nearest thing to a piece type and can be set against the manual
#         piece categories.
#
# A restart of a baseline repeats the whole pipeline: a new codebook and a
# new start of the model ("pipeline").  To see how much of the variation
# is due to the codebook, the models are also restarted on one fixed
# codebook ("fixed").  The settings are matched to fitOperas.r: K = S
# codewords (and a larger codebook, as is usual for bags of audio words),
# as many topics as piece types, and as many opera clusters as Obar.
#
# Both models have many local optima.  So that the comparison is not
# decided by poor optimisation, every restart of a baseline already takes
# the best of several random starts (lbm.init, lda.init) by its bound.
#
#   Rscript fitBaselines.r                 # fit (or reuse operaBaselines.rds) and compare
#   Rscript fitBaselines.r refit=TRUE      # fit the models again on the stored codebooks
#   Rscript fitBaselines.r refit=TRUE recode=TRUE     # new codebooks as well
#
# Likelihoods are not comparable with sshhmm(), because the data are
# quantised.  The comparison uses the agreement between restarts, the
# agreement with the clusters and types of sshhmm(), the composer, the
# recording type and the manual piece categories.
###########################################################################

source("procOperas.r")
source("sshhmm.r")
source("baselines.r")
source("comparePieceLabels.r")     # mutInf, nmi, ari, pieceLabelSet

## ---- settings ----
d      = 20
fmax   = 10000
center = "opera"
Kset   = c(16,100)     # codebook sizes
topics = 6             # LDA topics, as the piece types of fitOperas.r
G      = 8             # opera clusters, as Obar
Lc     = 6             # codeword clusters of the block model
seeds  = 1:20
lbm.init = 200         # random starts of the block model within one restart
lda.init = 10          # random starts of LDA within one restart; the best bound is kept
ref    = "operaFit"            # fit of fitOperas.r to compare with
ref2   = "operaFit_noOrder"    # its version without order, if present
out    = "operaBaselines"
refit  = FALSE         # TRUE: fit the models again
recode = FALSE         # TRUE: learn the codebooks again as well (the slow part)
cores  = 4

for( aa in commandArgs(TRUE) ){
  kv  = regmatches( aa, regexpr("=",aa), invert=TRUE )[[1]]
  if( length(kv)!=2 || !exists(kv[1]) ) stop( "unknown setting: ", aa )
  val = tryCatch( eval( parse(text=kv[2]) ), error=function(e) kv[2] )
  assign( kv[1], if( is.atomic(val) ) val else kv[2] )
  cat( "setting from the command line:", aa, "\n" )
}

# adjusted Rand index of two integer labellings, fast for a million clips
ariInt <- function( x, y ){
  kx = max(x); tab = matrix( tabulate( (y-1)*kx+x, kx*max(y) ), kx );
  cmb = function(n) n*(n-1)/2;
  a = sum( cmb(tab) ); b = sum( cmb(rowSums(tab)) ); cc = sum( cmb(colSums(tab)) );
  ex = b*cc/cmb( length(x) );
  if( (b+cc)/2 == ex ) return(1);
  ( a-ex )/( (b+cc)/2-ex )
}

## ---------------------------------------------------------------------
## Fitting
## ---------------------------------------------------------------------

fitBaselines <- function(){
  ops = loadOperas( "OPERA_DATA" );
  dat = operaCoords( ops, d=d, fmax=fmax, center=center );
  M   = length(dat$olen); np = length(dat$plen); nT = ncol(dat$Yt);
  cat( sprintf( "%d operas, %d pieces, %d clips, d = %d\n", M, np, nT, d ) );
  pc  = rep( seq_len(np), dat$plen );              # piece of each clip
  oc  = dat$opera.of.piece[pc];                    # opera of each clip
  rf  = if( file.exists( paste0(ref,".rds") ) ) readRDS( paste0(ref,".rds") ) else NULL;
  if( !is.null(rf) && !identical( rf$plen, dat$plen ) ) rf = NULL;
  old = if( !recode && file.exists( paste0(out,".rds") ) ) readRDS( paste0(out,".rds") ) else NULL;
  if( !is.null(old) && !( identical( old$data$plen, dat$plen ) && identical( old$settings$seeds, seeds ) &&
        identical( old$settings[c("d","fmax","center")], list(d=d,fmax=fmax,center=center) ) ) ) old = NULL;
  bestLDA = function( N, s ){
    ff = lapply( seq_len(lda.init), function(i) ldaVB( N, topics, seed=1000*s+i ) );
    ff[[ which.max( sapply( ff, function(f) f$elbo[f$iter] ) ) ]]
  }
  res = list();
  for( K in Kset ){
    t0  = proc.time()[3];
    ctr = old[[ paste0("K",K) ]]$centers;
    cb  = if( !is.null(ctr) )
      parallel::mclapply( ctr, function(cc) list( word=.nearestState( dat$Yt, cc ), centers=cc ), mc.cores=cores )
    else
      parallel::mclapply( seeds, function(s) codebook( dat$Yt, K, seed=s ), mc.cores=cores );
    cat( sprintf( "K = %3d: %d codebooks %s in %.0f s\n", K, length(cb),
                  if( is.null(ctr) ) "learned" else "reused", proc.time()[3]-t0 ) );
    n8   = min( length(cb), 8 );
    cagr = sapply( 1:n8, function(i) sapply( 1:n8, function(j)
             if( i<j ) ariInt( cb[[i]]$word, cb[[j]]$word ) else NA ) );
    cref = if( is.null(rf) ) NA else mean( sapply( 1:n8, function(i) ariInt( cb[[i]]$word, rf$clip.state ) ) );
    cntO = lapply( cb, function(x) wordCounts( x$word, oc, K ) );
    cntP = lapply( cb, function(x) wordCounts( x$word, pc, K ) );
    one  = function( ii, jj ){            # codebook ii, seed of the model jj
      lb = lbmPoisson( cntO[[ii]], G, Lc, n.init=lbm.init, seed=seeds[jj] );
      lo = bestLDA( cntO[[ii]], seeds[jj] );
      lp = bestLDA( cntP[[ii]], seeds[jj] );
      set.seed(1);
      km = kmeans( lo$theta, centers=G, nstart=50, iter.max=100 );
      list( lbm=lb$row, lbm.col=lb$col, lbm.iter=lb$iter, lbm.bound=tail(lb$bound,1),
            lda.km=km$cluster, lda.top=lo$topic, lda.theta=lo$theta, lda.iter=lo$iter,
            piece=lp$topic, piece.iter=lp$iter, piece.beta=lp$beta )
    }
    t0 = proc.time()[3];
    pipe  = parallel::mclapply( seq_along(seeds), function(r) one(r,r), mc.cores=cores );
    fixed = parallel::mclapply( seq_along(seeds), function(r) one(1,r), mc.cores=cores );
    cat( sprintf( "         models in %.0f s\n", proc.time()[3]-t0 ) );
    res[[ paste0("K",K) ]] = list( K=K, pipeline=pipe, fixed=fixed, codebook.agree=cagr,
      codebook.ref=cref, centers=lapply( cb, "[[", "centers" ), counts.opera=cntO[[1]] );
  }
  res$data = list( opera=dat$opera, plen=dat$plen, olen=dat$olen, opera.of.piece=dat$opera.of.piece );
  res$settings = list( d=d, fmax=fmax, center=center, Kset=Kset, topics=topics, G=G, Lc=Lc, seeds=seeds,
                       lbm.init=lbm.init, lda.init=lda.init );
  saveRDS( res, paste0(out,".rds") );
  invisible(res)
}

## ---------------------------------------------------------------------
## Comparison
## ---------------------------------------------------------------------

compareBaselines <- function( res=readRDS( paste0(out,".rds") ), n.perm=2000 ){
  dd = res$data; M = length(dd$opera); np = length(dd$plen);
  med   = function( A ) median( A[upper.tri(A)] );
  agree = function( P ) med( sapply( P, function(a) sapply( P, function(b) ari(a,b) ) ) );
  cross = function( P, Q ) mean( sapply( P, function(a) sapply( Q, function(b) ari(a,b) ) ) );
  cocl  = function( P ) Reduce( `+`, lapply( P, function(x) outer(x,x,"==") ) )/length(P);
  kept  = function( P ){ A = sapply( P, function(a) sapply( P, function(b) ari(a,b) ) ); diag(A) = NA;
                         which.max( rowMeans( A, na.rm=TRUE ) ) }

  # reference fits
  RF = list();
  for( nm in c(ref,ref2) ) if( file.exists( paste0(nm,"_restarts.rds") ) ){
    r = readRDS( paste0(nm,"_restarts.rds") );
    if( identical( names(r[[1]]$cluster), dd$opera ) ) RF[[nm]] = r;
  }
  if( length(RF)==0 || names(RF)[1]!=ref ) stop( "restarts of ", ref, " are needed" );
  refO = lapply( RF[[ref]], "[[", "cluster" );
  refP = lapply( RF[[ref]], "[[", "piece.type" );
  samePieces = length(refP[[1]])==np;

  # composer and recording
  rec = NULL;
  if( file.exists("operaRecording.csv") ){
    tb  = read.csv( "operaRecording.csv", stringsAsFactors=FALSE );
    idx = match( dd$opera, tb$opera );
    if( !any(is.na(idx)) ) rec = data.frame( composer=tb$composer[idx],
          live=ifelse( tb$rec[idx] %in% c("L","LC"), "live", "studio" ), stringsAsFactors=FALSE );
  }
  set.seed(1);
  perm = if( is.null(rec) ) NULL else replicate( n.perm, { p = seq_len(M);
    for( g in split( seq_len(M), rec$composer ) ) if( length(g)>1 ) p[g] = g[ sample.int(length(g)) ]; p } );
  mi2 = function( x, y ){                       # mutual information, integer x, two-level y
    tab = rbind( tabulate( x[y], G ), tabulate( x[!y], G ) )/length(x);
    pp  = outer( rowSums(tab), colSums(tab) );
    sum( ( tab*log(tab/pp) )[tab>0] )
  }
  liveP = function( P ){
    if( is.null(rec) ) return(NA);
    P  = lapply( P, function(x) match( x, sort(unique(x)) ) );
    y  = rec$live=="live";
    ob = mean( sapply( P, mi2, y ) );
    nu = apply( perm, 2, function(p) mean( sapply( P, mi2, y[p] ) ) );
    ( 1+sum( nu>=ob-1e-12 ) )/( 1+n.perm )
  }

  ## ---- opera level ----
  rowO = function( P, Pfix=NULL ) c(
    agree     = agree(P),
    agree.fix = if( is.null(Pfix) ) NA else agree(Pfix),
    clusters  = median( sapply( P, function(x) length(unique(x)) ) ),
    with.ref  = cross( P, refO ),
    cocl.cor  = { a = cocl(P); b = cocl(refO); cor( a[upper.tri(a)], b[upper.tri(b)] ) },
    composer  = if( is.null(rec) ) NA else median( sapply( P, function(x) ari( x, rec$composer ) ) ),
    live.p    = liveP(P) );
  TO = list();
  for( nm in names(RF) ) TO[[ paste("sshhmm:",nm) ]] = rowO( lapply( RF[[nm]], "[[", "cluster" ) );
  TO[[1]]["with.ref"] = agree(refO); TO[[1]]["cocl.cor"] = 1;
  CO = list();
  for( kk in grep( "^K", names(res), value=TRUE ) ){
    x = res[[kk]]; K = x$K;
    get = function( L, f ) lapply( L, "[[", f );
    for( f in c("lbm","lda.km","lda.top") ){
      lab = sprintf( "%s, K = %d", c( lbm="block model", lda.km="LDA + k-means", lda.top="LDA dominant topic" )[f], K );
      TO[[lab]] = rowO( get(x$pipeline,f), get(x$fixed,f) );
      CO[[lab]] = cocl( get(x$pipeline,f) );
    }
  }
  TO = do.call( rbind, TO );
  cat( "\nOPERA LEVEL\n",
       "agree      median adjusted Rand index between restarts (whole pipeline)\n",
       "agree.fix  the same on one fixed codebook\n",
       "clusters   median number of clusters used\n",
       "with.ref   mean adjusted Rand index with the restarts of ", ref, "\n",
       "           (first row: between its own restarts)\n",
       "cocl.cor   correlation of the co-clustering proportions with those of ", ref, "\n",
       "composer   median adjusted Rand index with the composer\n",
       "live.p     p-value for live against studio recordings, all restarts,\n",
       "           recording type permuted within composers\n", sep="" );
  print( round( TO, 3 ) );

  # groups of operas that stay together
  grp = function( co, h=0.26 ){
    hc = hclust( as.dist( round(1-co,6) ), "average" ); hc$height = cummax(hc$height);
    g  = cutree( hc, h=h ); names(g) = dd$opera;
    for( k in unique( g[hc$order] ) ) if( sum(g==k)>1 ) cat( "   ", paste( dd$opera[g==k], collapse=", " ), "\n" );
    cat( "    unattached:", sum( table(g)==1 ), "\n" );
  }
  cr = cocl(refO); dimnames(cr) = NULL;
  for( lab in grep( "block model", names(CO), value=TRUE ) ){
    cat( "\n", lab, ": operas together in 3/4 or more of the restarts\n", sep="" );
    grp( CO[[lab]] );
    cat( lab, " and ", ref, ": together in 3/4 or more of the restarts of both\n", sep="" );
    grp( pmin( CO[[lab]], cr ) );
  }

  ## ---- piece level ----
  lb = NULL;
  if( file.exists("pieceLabels.csv") ){
    lab = read.csv( "pieceLabels.csv", stringsAsFactors=FALSE );
    pos = unlist( lapply( dd$olen, seq_len ) );
    idx = match( paste( dd$opera[dd$opera.of.piece], pos ), paste( lab$opera, lab$piece ) );
    if( !any(is.na(idx)) ) lb = factor( lab$label[idx], pieceLabelSet );
  }
  rowP = function( P, Pfix=NULL ){
    k  = kept(P);
    tb = if( is.null(lb) ) NULL else table( P[[k]], lb );
    c( agree     = agree(P),
       agree.fix = if( is.null(Pfix) ) NA else agree(Pfix),
       with.ref  = if( samePieces ) cross( P, refP ) else NA,
       label.nmi = if( is.null(lb) ) NA else mean( sapply( P, function(x) nmi(x,lb) ) ),
       label.V   = if( is.null(lb) ) NA else
         sqrt( suppressWarnings(chisq.test(tb))$statistic/( sum(tb)*( min(dim(tb))-1 ) ) ),
       recit     = if( is.null(lb) ) NA else 100*max( tb[,"recitative"] )/sum( tb[,"recitative"] ),
       instr     = if( is.null(lb) ) NA else 100*max( tb[,"instrumental"] )/sum( tb[,"instrumental"] ),
       solo.out  = if( is.null(lb) ) NA else 100*min( tb[,"solo"] )/sum( tb[,"solo"] ) )
  }
  TP = list();
  for( nm in names(RF) ){
    P = lapply( RF[[nm]], "[[", "piece.type" );
    if( length(P[[1]])==np ) TP[[ paste("sshhmm:",nm) ]] = rowP(P);
  }
  if( length(TP)>0 && samePieces ) TP[[1]]["with.ref"] = agree(refP);
  for( kk in grep( "^K", names(res), value=TRUE ) ){
    x = res[[kk]];
    TP[[ sprintf( "LDA on pieces, K = %d", x$K ) ]] =
      rowP( lapply( x$pipeline, "[[", "piece" ), lapply( x$fixed, "[[", "piece" ) );
  }
  TP = do.call( rbind, TP );
  colnames(TP) = sub( "\\.X-squared$", "", colnames(TP) );
  cat( "\nPIECE LEVEL (piece type, or dominant topic of the piece)\n",
       "label.nmi  normalised mutual information with the manual categories, mean over restarts\n",
       "label.V    Cramer's V, kept restart\n",
       "recit      largest share (%) of the recitatives in one type; instr the same for\n",
       "           instrumental pieces; solo.out the smallest share (%) of the solos in one type\n", sep="" );
  print( round( TP, 3 ) );

  ## ---- clip level ----
  cat( "\nCLIP LEVEL (codeword of a clip)\n" );
  rr = RF[[ref]]; n8 = min( length(rr), 8 );
  a  = sapply( 1:n8, function(i) sapply( 1:n8, function(j)
         if( i<j ) ariInt( rr[[i]]$clip.state, rr[[j]]$clip.state ) else NA ) );
  cat( sprintf( "  %-22s median adjusted Rand index between restarts %.3f\n", paste0(ref,":"), median( a, na.rm=TRUE ) ) );
  for( kk in grep( "^K", names(res), value=TRUE ) ){
    x = res[[kk]];
    cat( sprintf( "  %-22s median adjusted Rand index between codebooks %.3f%s\n",
                  sprintf( "k-means, K = %d:", x$K ), median( x$codebook.agree, na.rm=TRUE ),
                  if( is.na(x$codebook.ref) ) "" else
                    sprintf( "; with the clip states of %s %.3f", ref, x$codebook.ref ) ) );
  }
  invisible( list( opera=TO, piece=TP ) )
}

if( sys.nframe()==0L && !interactive() ){
  if( refit || !file.exists( paste0(out,".rds") ) ) fitBaselines();
  compareBaselines();
}
