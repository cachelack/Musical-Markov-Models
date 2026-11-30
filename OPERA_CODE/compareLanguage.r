###########################################################################
# compareLanguage.r
#
# Do the opera clusters follow the language of the opera?
#
# operaRecording.csv has two language columns:
#
#   language       the language sung in the recording used here
#   language.orig  the language of the original libretto
#
# They differ for Guillaume Tell and Don Carlos, both sung in Italian in
# these recordings.  The composer nearly determines the language (only
# Mozart, Rossini and Donizetti have operas in two languages here), so
# the comparison is made
#
#   1. with the clusters of the kept fit and of every restart, by the
#      mutual information between cluster and language, against
#      permutations of the language over the operas.  The composer is
#      treated in the same way for reference;
#   2. beyond the composer: two operas by different composers, do they
#      share a cluster more often when they are in the same language?
#      Here the language is permuted over the groups of operas that have
#      the same composer and language, so the composers stay intact;
#   3. within composers: the operas whose language is not the usual one of
#      their composer, do they go with the composer or with the language?
#
#   Rscript compareLanguage.r                  # operaFit.rds, sung language
#   Rscript compareLanguage.r operaFit_P4.rds  # any other fit
###########################################################################

source("comparePieceLabels.r")     # mutInf, nmi, ari

compareLanguage <- function(
  fit.file="operaFit.rds", restarts=sub( "\\.rds$", "_restarts.rds", fit.file ),
  rec.file="operaRecording.csv", column="language", n.perm=5000, seed=1
){
  fit = readRDS(fit.file);
  rr  = if( file.exists(restarts) ) readRDS(restarts) else NULL;
  tab = read.csv( rec.file, stringsAsFactors=FALSE );
  idx = match( fit$opera, tab$opera );
  if( any(is.na(idx)) )
    stop( "not in ", rec.file, ": ", paste( fit$opera[is.na(idx)], collapse=", " ) );
  if( !is.null(rr) && !identical( names(rr[[1]]$cluster), fit$opera ) )
    stop( restarts, " does not belong to ", fit.file, "; is a fit still running?" );
  lang = tab[[column]][idx];
  comp = tab$composer[idx];
  M    = length(lang);
  cl   = fit$cluster;
  CL   = if( is.null(rr) ) list(cl) else lapply( rr, "[[", "cluster" );
  cat( sprintf( "%s, column %s: %d operas, %d clusters in the kept fit; %s\n", fit.file, column, M,
                length(unique(cl)), paste( names(table(lang)), table(lang), collapse=", " ) ) );

  ## ---- 1. clusters against language and composer ----
  cat( "\noperas by cluster (rows) and language (columns), kept fit\n" );
  print( addmargins( table( cluster=cl, language=lang ) ) );
  cat( "\noperas that are not in Italian, by cluster\n" );
  for( kk in sort(unique(cl)) ){
    k = which( cl==kk & lang!="Italian" );
    cat( sprintf( "  %d (%2d operas): %s\n", kk, sum(cl==kk),
                  if( length(k)>0 ) paste( sprintf("%s [%s]",fit$opera[k],substr(lang[k],1,2)), collapse=", " ) else "none" ) );
  }

  set.seed(seed);
  permFree = replicate( n.perm, sample.int(M) );
  test = function( y, CL ){
    obs = mean( sapply( CL, function(x) mutInf(x,y) ) );
    nul = apply( permFree, 2, function(p) mean( sapply( CL, function(x) mutInf(x,y[p]) ) ) );
    a   = sapply( CL, function(x) ari(x,y) );
    c( observed=obs, perm.mean=mean(nul), perm.95=unname(quantile(nul,0.95)),
       p=( 1+sum(nul>=obs-1e-12) )/( 1+length(nul) ),
       NMI=mean( sapply( CL, function(x) nmi(x,y) ) ), ARI=median(a), ARI.min=min(a), ARI.max=max(a) )
  }
  res = rbind( "language, kept fit" = test( lang, list(cl) ),
               "composer, kept fit" = test( comp, list(cl) ) );
  if( !is.null(rr) ) res = rbind( res,
               "language, all restarts" = test( lang, CL ),
               "composer, all restarts" = test( comp, CL ) );
  cat( "\nmutual information (nats) between cluster and label, against permutations of the\n",
       "label over the operas; NMI is the mean and ARI the median over the fits used,\n",
       "with the smallest and largest ARI among them\n", sep="" );
  print( round(res,4) );
  # a chance-corrected version of the mutual information: observed minus permuted mean,
  # as a share of the entropy of the label left after the permuted mean
  H = function( y ) entropy(y);
  cat( sprintf( "share of the entropy of the label explained beyond chance, all fits used: language %.2f, composer %.2f\n",
                ( res[nrow(res)-1,1]-res[nrow(res)-1,2] )/( H(lang)-res[nrow(res)-1,2] ),
                ( res[nrow(res),1]-res[nrow(res),2] )/( H(comp)-res[nrow(res),2] ) ) );
  if( !is.null(rr) ){
    # Italian against the rest, and German against the rest
    for( L in c("Italian","German") ){
      y = lang==L;
      a = sapply( CL, function(x) ari(x,y) );
      cat( sprintf( "%s or not: ARI over restarts median %.3f, range %.3f to %.3f\n", L, median(a), min(a), max(a) ) );
    }
  }

  ## ---- 2. beyond the composer: co-clustering proportions ----
  co = if( !is.null(fit$cocl) ) fit$cocl else Reduce( `+`, lapply( CL, function(x) outer(x,x,"==") ) )/length(CL);
  ut = upper.tri(co);
  sameC = outer( comp, comp, "==" )[ut];
  pairStat = function( lv ){
    sameL = outer( lv, lv, "==" )[ut];
    c( "same composer"=mean( co[ut][sameC] ),
       "other composer, same language"=mean( co[ut][!sameC & sameL] ),
       "other language"=mean( co[ut][!sameC & !sameL] ) )
  }
  obs  = pairStat(lang);
  unit = paste( comp, lang );                   # operas with the same composer and language
  ul   = tapply( lang, unit, function(x) x[1] );
  nulU = replicate( n.perm, { p = sample(ul); names(p) = names(ul); pairStat( unname( p[unit] ) ) } );
  nulF = apply( permFree, 2, function(p) pairStat( lang[p] ) );
  d    = function( x ) x[2]-x[3];
  cat( "\nmean proportion of restarts in which two operas share a cluster\n" );
  print( round( rbind( observed=obs, "language permuted over composer groups"=rowMeans(nulU) ), 3 ) );
  cat( sprintf( "pairs: %d same composer, %d other composer and same language, %d other language\n",
                sum(sameC), sum( !sameC & outer(lang,lang,"==")[ut] ), sum( !sameC & !outer(lang,lang,"==")[ut] ) ) );
  cat( sprintf( "same language minus other language, composers differing: %.3f; p = %.4f (%d groups of composer and language)\n",
                d(obs), ( 1+sum( apply(nulU,2,d)>=d(obs)-1e-12 ) )/( 1+n.perm ), length(ul) ) );
  cat( "\nthe same by language: two operas by different composers, both in the language\n" );
  for( L in names( sort( table(lang), decreasing=TRUE ) ) ){
    k = ( outer( lang==L, lang==L, "&" )[ut] ) & !sameC;
    if( sum(k)>0 ) cat( sprintf( "  %-8s %3d pairs, %.3f\n", L, sum(k), mean( co[ut][k] ) ) );
  }
  cat( "by composer: two operas of the same composer\n" );
  for( cc in names( sort( table(comp), decreasing=TRUE ) ) ) if( sum(comp==cc)>1 ){
    k = outer( comp==cc, comp==cc, "&" )[ut];
    cat( sprintf( "  %-14s %2d operas, %.3f\n", cc, sum(comp==cc), mean( co[ut][k] ) ) );
  }

  ## ---- 3. within composers ----
  main = tapply( lang, comp, function(x) names( which.max( table(x) ) ) );
  odd  = which( lang != main[comp] );
  if( length(odd)>0 ){
    diag(co) = NA;
    cat( "\noperas not in the usual language of their composer: mean proportion of restarts in the\n",
         "same cluster as the composer's other operas, as other composers' operas in its own\n",
         "language, and as all remaining operas\n", sep="" );
    out = t( sapply( odd, function(i) c(
      composer = mean( co[ i, comp==comp[i] & lang!=lang[i] ] ),
      language = mean( co[ i, comp!=comp[i] & lang==lang[i] ] ),
      others   = mean( co[ i, comp!=comp[i] & lang!=lang[i] ] ) ) ) );
    rownames(out) = sprintf( "%s [%s, %s]", fit$opera[odd], comp[odd], lang[odd] );
    print( round(out,3) );
    # language permuted within composers
    permComp = replicate( n.perm, { p = seq_len(M);
      for( g in split( seq_len(M), comp ) ) if( length(g)>1 ) p[g] = g[ sample.int(length(g)) ]; p } );
    ob = mean( sapply( CL, function(x) mutInf(x,lang) ) );
    nu = apply( permComp, 2, function(p) mean( sapply( CL, function(x) mutInf(x,lang[p]) ) ) );
    cat( sprintf( "mutual information of cluster and language with the language permuted within composers: p = %.4f\n",
                  ( 1+sum(nu>=ob-1e-12) )/( 1+n.perm ) ) );
  }
  invisible( list( tests=res, pairs=obs ) )
}

if( sys.nframe()==0L && !interactive() ){
  args = commandArgs( trailingOnly=TRUE );
  cols = grep( "^column=", args, value=TRUE );
  fits = setdiff( args, cols );
  col  = if( length(cols)>0 ) sub( "^column=", "", cols[1] ) else "language";
  for( f in if( length(fits)>0 ) fits else "operaFit.rds" ){ compareLanguage( f, column=col ); cat("\n"); }
}
