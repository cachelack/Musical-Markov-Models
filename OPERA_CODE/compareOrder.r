###########################################################################
# compareOrder.r
#
# What does the Markov structure buy?  Compare the fit of the model of the
# paper with fits in which the order is removed: every B_p has identical
# rows (clips iid within a piece) and/or every A_o has identical rows
# (pieces iid within an opera).  States, hierarchy, priors, algorithm and
# restarts are the same, so only the order differs.
#
#   Rscript fitOperas.r                                        # order at both levels
#   Rscript fitOperas.r markov=FALSE out=operaFit_noOrder      # no order
#   Rscript fitOperas.r "markov=c(clip=TRUE,piece=FALSE)" out=operaFit_clipOrder
#   Rscript fitOperas.r "markov=c(clip=FALSE,piece=TRUE)" out=operaFit_pieceOrder
#   Rscript compareOrder.r
#
# L is the ELBO of each model, a lower bound on its log marginal
# likelihood, so that differences in L compare the models including the
# price of the additional parameters of the transition matrices.
###########################################################################

source("comparePieceLabels.r")     # mutInf, nmi, ari, pieceLabelSet

compareOrder <- function(
  fits=c( "order"="operaFit", "no order"="operaFit_noOrder",
          "clip order only"="operaFit_clipOrder", "piece order only"="operaFit_pieceOrder" ),
  labels="pieceLabels.csv"
){
  fits = fits[ file.exists( paste0(fits,".rds") ) & file.exists( paste0(fits,"_restarts.rds") ) ];
  if( length(fits)<2 ) stop( "need at least two fits" );
  FF = lapply( fits, function(f) readRDS( paste0(f,".rds") ) );
  RR = lapply( fits, function(f) readRDS( paste0(f,"_restarts.rds") ) );
  f1 = FF[[1]];
  for( ff in FF ) if( !identical( ff$plen, f1$plen ) ) stop( "the fits are not on the same data" );
  for( rr in RR ) if( length(rr[[1]]$piece.type)!=length(f1$plen) )
    stop( "a file of restarts does not belong to its fit; is a fit still running?" );
  nT = sum(f1$plen); np = length(f1$plen); M = length(f1$olen);
  cat( sprintf( "%d operas, %d pieces, %d clips\n", M, np, nT ) );

  # manual labels, aligned with the pieces
  lb = NULL;
  if( !is.null(labels) && file.exists(labels) ){
    lab = read.csv( labels, stringsAsFactors=FALSE );
    pos = unlist( lapply( f1$olen, seq_len ) );
    idx = match( paste( f1$opera[f1$opera.of.piece], pos ), paste( lab$opera, lab$piece ) );
    if( !any(is.na(idx)) ) lb = factor( lab$label[idx], pieceLabelSet );
  }
  med = function( A ) median( A[upper.tri(A)] );

  ## ---- one row per model ----
  tab = data.frame(
    restarts = sapply( RR, length ),
    L.max    = sapply( RR, function(r) max( sapply(r,"[[","L") ) ),
    L.median = sapply( RR, function(r) median( sapply(r,"[[","L") ) ),
    L.spread = sapply( RR, function(r) diff( range( sapply(r,"[[","L") ) ) ),
    eps2     = sapply( FF, "[[", "eps2" ),
    sweeps   = sapply( RR, function(r) median( sapply(r,"[[","iter") ) ),
    secs     = sapply( RR, function(r) median( sapply(r,"[[","secs") ) ),
    clusters = sapply( RR, function(r) median( sapply( r, function(x) length(unique(x$cluster)) ) ) )
  );
  cat( "\nobjective L (ELBO) and cost\n" );
  print( format( tab, digits=10 ) );
  dL = tab$L.max[1]-tab$L.max;
  dM = tab$L.median[1]-tab$L.median;
  cat( sprintf( "\nL of '%s' minus L of each model\n", names(fits)[1] ) );
  print( data.frame( row.names=names(fits), best.restarts=round(dL,1), medians=round(dM,1),
                     per.clip=signif(dL/nT,4), per.piece=round(dL/np,2) ) );
  if( all( c("order","no order","clip order only","piece order only") %in% names(fits) ) ){
    Lb = setNames( tab$L.max, names(fits) );
    cat( sprintf( "\ngain from the order of the clips : %12.1f with piece order, %12.1f without\n",
                  Lb["order"]-Lb["piece order only"], Lb["clip order only"]-Lb["no order"] ) );
    cat( sprintf( "gain from the order of the pieces: %12.1f with clip order,  %12.1f without\n",
                  Lb["order"]-Lb["clip order only"], Lb["piece order only"]-Lb["no order"] ) );
  }

  ## ---- agreement between restarts, within each model ----
  agr = t( sapply( FF, function(f) sapply( f$ari[c("opera","piece","clip")], med ) ) );
  out = data.frame( round(agr,3) );
  if( !is.null(lb) ){
    out$label.nmi = round( sapply( RR, function(r) mean( sapply( r, function(x) nmi(x$piece.type,lb) ) ) ), 3 );
    out$label.V   = round( sapply( FF, function(f){
      tb = table( f$piece.type, lb );
      sqrt( suppressWarnings(chisq.test(tb))$statistic/( sum(tb)*( min(dim(tb))-1 ) ) ) } ), 3 );
  }
  cat( "\nmedian adjusted Rand index between restarts, and agreement of the\n",
       "piece types with the manual labels (NMI: mean over restarts, V: kept fit)\n", sep="" );
  print( out );

  ## ---- agreement between the models ----
  cross = function( a, b, f ){
    n = min( length(a), length(b), 8 );      # the first restarts are enough
    mean( sapply( a[1:n], function(x) sapply( b[1:n], function(y) ari( x[[f]], y[[f]] ) ) ) )
  }
  for( f in c("cluster","piece.type","clip.state") ){
    m = sapply( names(fits), function(a) sapply( names(fits), function(b)
      if( a==b ) NA else cross( RR[[a]], RR[[b]], f ) ) );
    cat( "\nmean adjusted Rand index between restarts of different models:", f, "\n" );
    print( round(m,3) );
  }

  ## ---- how much order is there in the fitted Markov model? ----
  f = FF[[1]];
  if( is.null(f$hyper$markov) || all(f$hyper$markov) ){
    S = f$hyper$S; Pbar = f$hyper$Pbar;
    pc  = rep( seq_along(f$plen), f$plen );
    ty  = f$piece.type[pc];
    st  = f$clip.state;
    cat( "\nclip states along a piece, kept fit of '", names(fits)[1], "'\n", sep="" );
    res = t( sapply( 1:Pbar, function(pp){
      k   = which( ty[-1]==pp & pc[-1]==pc[-nT] );             # pairs inside a piece of type pp
      occ = tabulate( st[ty==pp], S )/sum(ty==pp);
      c( pieces=sum(f$piece.type==pp), stay=mean( st[k]==st[k+1] ), stay.if.iid=sum(occ^2),
         mi.nats=mutInf( st[k], st[k+1] ) )
    } ) );
    rownames(res) = paste( "type", 1:Pbar );
    print( round(res,3) );
    k = which( pc[-1]==pc[-nT] );
    cat( sprintf( "all types: a clip keeps the state of the previous clip %.1f%% of the time; mean run %.2f clips\n",
                  100*mean( st[k]==st[k+1] ), 1/( 1-mean( st[k]==st[k+1] ) ) ) );
    op = f$opera.of.piece; pt = f$piece.type;
    k  = which( diff(op)==0 );
    set.seed(1);
    sh = replicate( 1000, { t2 = pt; for( g in split(seq_along(pt),op) ) t2[g] = pt[ g[sample.int(length(g))] ];
                            c( mean( t2[k]==t2[k+1] ), mutInf( t2[k], t2[k+1] ) ) } );
    cat( sprintf( "piece types along an opera: same type as the previous piece %.1f%% (%.1f%% when shuffled within operas);\n",
                  100*mean( pt[k]==pt[k+1] ), 100*mean(sh[1,]) ) );
    cat( sprintf( "  mutual information of consecutive types %.4f nats (shuffled: mean %.4f, largest %.4f)\n",
                  mutInf( pt[k], pt[k+1] ), mean(sh[2,]), max(sh[2,]) ) );
  }
  invisible( list( table=tab, agreement=out ) )
}

if( sys.nframe()==0L && !interactive() ) compareOrder()
