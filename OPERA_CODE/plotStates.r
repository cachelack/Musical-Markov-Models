###########################################################################
# plotStates.r
#
# The clip state means h_s of a fit, one panel per state.
#
#   - The panels are ordered by occupancy, the share of all clips that the
#     Viterbi path gives to the state, largest first.
#   - Every panel shows its own state mean against the other state means
#     in grey, on common axes.
#   - A few states are annotated with the piece type in which they are
#     dominant.  A state is dominant in a piece type if it is the most
#     used state of that type, and the types are taken in the order of
#     the share of their clips that the dominant state holds.
#
#   Rscript plotStates.r                  # operaFit.rds -> operaStates.pdf
#   Rscript plotStates.r operaFit_P4.rds  # any other fit
###########################################################################

if( !exists("sshhmmMeans") ) source("sshhmm.r")

##   fit        a fit, or the name of the file that holds it
##   file       pdf file, or NULL to draw on the current device
##   annotate   number of states to annotate, 0 for none
##   type.note  optional named vector of descriptions of piece types, such
##              as c("6"="instrumental and choral pieces")
##   relabel    TRUE numbers the states by occupancy, FALSE keeps the
##              numbers of the fit
plotStates <- function( fit="operaFit.rds", file="operaStates.pdf", annotate=3,
                        type.note=NULL, relabel=FALSE, width=7.5, height=7 ){
  if( is.character(fit) ) fit = readRDS(fit);
  S    = fit$hyper$S;
  freq = fit$basis$freq/1000;
  hh   = sshhmmMeans( fit );                                   # S x frequencies
  # clips by state and piece type
  ty   = fit$piece.type[ rep( seq_along(fit$plen), fit$plen ) ];
  tab  = table( factor( fit$clip.state, 1:S ), factor( ty, 1:fit$hyper$Pbar ) );
  occ  = rowSums(tab)/sum(tab);
  ord  = order( -occ );
  name = if( relabel ) order(ord) else 1:S;                    # number shown for each state
  # the most used state of every piece type in use
  use  = which( colSums(tab)>0 );
  shr  = sweep( tab[,use,drop=FALSE], 2, colSums(tab)[use], "/" );
  lead = data.frame( type=use, state=apply( shr, 2, which.max ), share=apply( shr, 2, max ) );
  lead = lead[ order(-lead$share), ];
  top  = unique( lead$state );                                # states to annotate
  lead = lead[ lead$state %in% top[ seq_len( min( max(annotate,0), length(top) ) ) ], ];

  ink = "#0b0b0b"; ink2 = "#52514e"; grid = "#e4e3df"; back = "#cfcec8"; hue = "#2a78d6";
  if( !is.null(file) ){ pdf( file, width=width, height=height ); on.exit( dev.off() ); }
  op = par( no.readonly=TRUE ); if( is.null(file) ) on.exit( par(op) );
  nr = ceiling( sqrt(S) ); nc = ceiling( S/nr );
  par( mfrow=c(nr,nc), mar=c(0.7,0.6,1.5,0.4), oma=c(3.2,3.6,0.2,0.3), mgp=c(2,0.5,0),
       tcl=-0.25, cex=0.72, col.axis=ink2, fg="#8a8984" );
  yl = range(hh) + c(-0.04,0.04)*diff( range(hh) );
  yt = pretty( range(hh), 4 ); yt = yt[ yt>=yl[1] & yt<=yl[2] ];
  for( kk in seq_len(S) ){
    ss = ord[kk];
    plot( range(freq), yl, type="n", axes=FALSE, xlab="", ylab="" );
    abline( h=0, col=grid, lwd=0.8 );
    matlines( freq, t( hh[-ss,,drop=FALSE] ), lty=1, lwd=0.5, col=back );
    lines( freq, hh[ss,], col=hue, lwd=2 );
    last = kk > S-nc;                                          # bottom panel of its column
    axis( 1, at=pretty(freq,4), labels=last, lwd=0, lwd.ticks=0.6 );
    axis( 2, at=yt, labels=( (kk-1) %% nc == 0 ), las=1, lwd=0, lwd.ticks=0.6 );
    mtext( bquote( bold( .(sprintf("State %d",name[ss])) ) ), side=3, adj=0, line=0.25, cex=0.78, col=ink );
    mtext( sprintf( "%.1f%% of clips", 100*occ[ss] ), side=3, adj=1, line=0.25, cex=0.7, col=ink2 );
    ll = lead[ lead$state==ss, ];
    if( nrow(ll)>0 ){
      txt = unlist( lapply( seq_len(nrow(ll)), function(i){
        nt = type.note[ as.character(ll$type[i]) ];
        c( sprintf( "Dominant in type %d: %.0f%% of its clips", ll$type[i], 100*ll$share[i] ),
           if( length(nt)==1 && !is.na(nt) ) nt ) } ) );
      # in the right half, above or below the curve, wherever there is more room
      hi = max( hh[ ss, freq>=mean(range(freq)) ] ); lo = min( hh[ ss, freq>=mean(range(freq)) ] );
      up = ( yl[2]-hi ) >= ( lo-yl[1] );
      txt = paste( txt, collapse="\n" );
      tw  = strwidth( txt, cex=0.82 ); th = strheight( txt, cex=0.82 );
      y0  = if(up) yl[2]-0.15*th-th else yl[1]+0.15*th;        # lower edge of the text
      rect( max(freq)-tw-0.15, y0-0.2, max(freq)+0.1, y0+th+0.2, col="white", border=NA );
      text( max(freq), y0, txt, adj=c(1,0), cex=0.82, col=ink );
    }
  }
  mtext( "Frequency (kHz)", side=1, outer=TRUE, line=1.9, cex=0.85, col=ink );
  mtext( expression( italic(h)[italic(s)] ), side=2, outer=TRUE, line=2.1, cex=1, col=ink, las=1 );
  invisible( list( occupancy=occ[ord], lead=lead ) )
}

if( sys.nframe()==0L && !interactive() ){
  args = commandArgs( trailingOnly=TRUE );
  for( f in if( length(args)>0 ) args else "operaFit.rds" )
    plotStates( f, file=sub( "Fit", "States", sub( "\\.rds$", ".pdf", f ) ) );
}
