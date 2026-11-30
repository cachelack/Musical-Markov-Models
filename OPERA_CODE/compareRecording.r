###########################################################################
# compareRecording.r
#
# Do the opera clusters follow the way the recording was made?
#
# operaRecording.csv has one row per opera directory, taken from the corpus
# table of the paper (appendix_corpus_noarray.tex).  Its column rec is
#
#   S    studio session
#   R    radio studio production made for broadcast
#   LC   live composite, edited from two or more performances
#   L    live performance
#
# and "live" below means L or LC.  The comparison is made
#
#   1. with the clusters of the kept fit and of every restart, by the
#      mutual information between cluster and rec, with permutation tests
#      in which rec is permuted over the operas, freely and within
#      composers (the live recordings are not spread evenly over composers);
#   2. with the co-clustering proportions: do two live recordings share a
#      cluster more often than a live and a studio recording?
#   3. below the opera level: which clip states and which piece types are
#      more frequent in the live recordings.
#
#   Rscript compareRecording.r                  # operaFit.rds
#   Rscript compareRecording.r operaFit_P4.rds  # any other fit
###########################################################################

source("comparePieceLabels.r")     # mutInf, nmi, ari

compareRecording <- function(
  fit.file="operaFit.rds", restarts=sub( "\\.rds$", "_restarts.rds", fit.file ),
  rec.file="operaRecording.csv", n.perm=5000, seed=1
){
  fit = readRDS(fit.file);
  rr  = if( file.exists(restarts) ) readRDS(restarts) else NULL;
  tab = read.csv( rec.file, stringsAsFactors=FALSE );
  idx = match( fit$opera, tab$opera );
  if( any(is.na(idx)) )
    stop( "not in ", rec.file, ": ", paste( fit$opera[is.na(idx)], collapse=", " ) );
  if( !is.null(rr) && !identical( names(rr[[1]]$cluster), fit$opera ) )
    stop( restarts, " does not belong to ", fit.file, "; is a fit still running?" );
  rec  = factor( tab$rec[idx], c("S","R","LC","L") );
  live = ifelse( rec %in% c("L","LC"), "live", "studio" );
  comp = tab$composer[idx];
  M    = length(rec);
  cl   = fit$cluster;
  cat( sprintf( "%s: %d operas, %d clusters in the kept fit; recordings: %s\n", fit.file, M,
                length(unique(cl)), paste( names(table(rec)), table(rec), collapse=", " ) ) );

  ## ---- 1. clusters against the recording variable ----
  cat( "\noperas by cluster (rows) and recording (columns), kept fit\n" );
  print( addmargins( table( cluster=cl, rec=rec ) ) );
  cat( "\nrecordings that are not studio sessions, by cluster\n" );
  for( kk in sort(unique(cl)) ){
    k = which( cl==kk & rec!="S" );
    cat( sprintf( "  %d (%2d operas): %s\n", kk, sum(cl==kk),
                  if( length(k)>0 ) paste( sprintf("%s [%s]",fit$opera[k],rec[k]), collapse=", " ) else "none" ) );
  }

  set.seed(seed);
  permFree = replicate( n.perm, sample.int(M) );
  permComp = replicate( n.perm, { p = seq_len(M);
    for( g in split( seq_len(M), comp ) ) if( length(g)>1 ) p[g] = g[ sample.int(length(g)) ]; p } );
  CL = if( is.null(rr) ) list(cl) else lapply( rr, "[[", "cluster" );
  test = function( y, CL, perm ){
    obs = mean( sapply( CL, function(x) mutInf(x,y) ) );
    nul = apply( perm, 2, function(p) mean( sapply( CL, function(x) mutInf(x,y[p]) ) ) );
    c( observed=obs, perm.mean=mean(nul), perm.95=unname(quantile(nul,0.95)),
       p=( 1+sum(nul>=obs-1e-12) )/( 1+length(nul) ) )
  }
  res = rbind(
    "rec, kept fit"                          = test( rec,  list(cl), permFree ),
    "live or studio, kept fit"               = test( live, list(cl), permFree ),
    "live or studio, kept fit, in composers" = test( live, list(cl), permComp ) );
  if( !is.null(rr) ) res = rbind( res,
    "rec, all restarts"                          = test( rec,  CL, permFree ),
    "live or studio, all restarts"               = test( live, CL, permFree ),
    "live or studio, all restarts, in composers" = test( live, CL, permComp ) );
  cat( "\nmutual information (nats) between cluster and recording, against permutations of\n",
       "the recording variable over the operas, freely or within composers\n", sep="" );
  print( round(res,4) );
  cat( sprintf( "kept fit: NMI %.3f and ARI %.3f with rec; NMI %.3f and ARI %.3f with live or studio\n",
                nmi(cl,rec), ari(cl,rec), nmi(cl,live), ari(cl,live) ) );
  if( !is.null(rr) ){
    a = sapply( CL, function(x) ari(x,live) );
    cat( sprintf( "restarts: ARI with live or studio from %.3f to %.3f, median %.3f\n",
                  min(a), max(a), median(a) ) );
  }

  ## ---- 2. co-clustering proportions ----
  if( !is.null(fit$cocl) ){
    co = fit$cocl; ut = upper.tri(co);
    pairStat = function( lv ){
      both = outer( lv=="live", lv=="live", "&" )[ut];
      none = outer( lv!="live", lv!="live", "&" )[ut];
      c( "live with live"=mean(co[ut][both]), "live with studio"=mean(co[ut][!both&!none]),
         "studio with studio"=mean(co[ut][none]) )
    }
    obs = pairStat(live);
    nF  = apply( permFree, 2, function(p) pairStat(live[p]) );
    nC  = apply( permComp, 2, function(p) pairStat(live[p]) );
    d   = function( x ) x[1]-x[2];
    cat( "\nmean proportion of restarts in which two operas share a cluster\n" );
    print( round( rbind( observed=obs, "permuted freely"=rowMeans(nF),
                         "permuted within composers"=rowMeans(nC) ), 3 ) );
    cat( sprintf( "live with live minus live with studio: %.3f; p = %.4f freely, %.4f within composers\n",
                  d(obs), ( 1+sum( apply(nF,2,d)>=d(obs) ) )/( 1+n.perm ),
                  ( 1+sum( apply(nC,2,d)>=d(obs) ) )/( 1+n.perm ) ) );
  }

  ## ---- 3. clip states and piece types ----
  S = fit$hyper$S; Pbar = fit$hyper$Pbar;
  oc   = rep( fit$opera.of.piece, fit$plen );
  occS = t( sapply( seq_len(M), function(m) tabulate( fit$clip.state[oc==m], S )/sum(oc==m) ) );
  occP = t( sapply( seq_len(M), function(m)
    tabulate( fit$piece.type[fit$opera.of.piece==m], Pbar )/sum(fit$opera.of.piece==m) ) );
  lv   = live=="live";
  profile = function( occ, what ){
    out = data.frame( live=100*colMeans(occ[lv,,drop=FALSE]), studio=100*colMeans(occ[!lv,,drop=FALSE]) );
    out$ratio = out$live/out$studio;
    out$p     = apply( occ, 2, function(x) suppressWarnings( wilcox.test( x[lv], x[!lv] )$p.value ) );
    rownames(out) = paste( what, seq_len(ncol(occ)) );
    tv  = function( l ) sum( abs( colMeans(occ[l,,drop=FALSE])-colMeans(occ[!l,,drop=FALSE]) ) )/2;
    nul = apply( permFree, 2, function(p) tv(lv[p]) );
    nuc = apply( permComp, 2, function(p) tv(lv[p]) );
    cat( sprintf( "\nshare of the %s (%%), mean over the %d live and the %d other operas\n",
                  if( what=="state" ) "clips in each state" else "pieces of each type", sum(lv), sum(!lv) ) );
    print( round( out[ order(out$p), ], 3 ) );
    cat( sprintf( "distance between the two mean profiles (total variation): %.3f; p = %.4f freely, %.4f within composers\n",
                  tv(lv), ( 1+sum(nul>=tv(lv)) )/( 1+n.perm ), ( 1+sum(nuc>=tv(lv)) )/( 1+n.perm ) ) );
    cat( sprintf( "smallest p of %d Wilcoxon tests: %.4f (times %d: %.3f)\n", ncol(occ), min(out$p),
                  ncol(occ), min( 1, ncol(occ)*min(out$p) ) ) );
    invisible(out)
  }
  ps = profile( occS, "state" );
  pp = profile( occP, "type" );
  invisible( list( tests=res, states=ps, types=pp ) )
}

if( sys.nframe()==0L && !interactive() ){
  args = commandArgs( trailingOnly=TRUE );
  for( f in if( length(args)>0 ) args else "operaFit.rds" ){ compareRecording(f); cat("\n"); }
}
