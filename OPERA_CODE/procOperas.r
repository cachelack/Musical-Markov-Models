###########################################################################
# procOperas.r
#
# Turn every opera in OPERAS/ into a functional data time series of
# log Welch power spectral densities, ready for the shared-state
# hierarchical HMM mixture of Section 2 (sshhmm.r).
#
# This is procWav_ballin.r applied to a whole directory tree:
#
#   OPERAS/<OPERA>/<piece>.wav   ->   OPERA_DATA/<OPERA>.rds
#
#   opera  m : one subdirectory of OPERAS/
#   piece  n : one wav file, pieces ordered by file modification time
#   clip   t : clip.sec seconds of audio (default 0.5 s)
#   X_{m,n,t}: log2 Welch PSD of the clip (bspec::welchPSD, seglength=128)
#
# Run from a shell          Rscript procOperas.r           (new/changed only)
#                           Rscript procOperas.r --force   (redo everything)
# or from R                 source("procOperas.r"); procOperas()
#
# The script is incremental.  After adding wav files or whole opera
# directories to OPERAS/, run it again and only the new audio is processed.
#
# Piece order.  Pieces are ordered by the modification time of the wav file
# (yt-dlp writes a playlist in order).  The order that was used is written
# to OPERA_DATA/manifest.csv so that it can be checked by eye.  To override
# it, put a text file  OPERAS/<OPERA>/order.txt  listing the wav file names
# one per line in the desired order; wav files not listed are left out.
#
# Leaving a recording out.  Directories named in  OPERAS/exclude.txt  (one
# per line) are not processed, unless they are named on the command line.
###########################################################################

library(tuneR)
library(parallel)

## ---------------------------------------------------------------------
## Welch PSD, vectorised over clips.
## Numerically identical to bspec::welchPSD(as.ts(clip), seglength=L)$power
## (Tukey window r=0.1, RMS corrected, half overlapping segments, mean,
##  one-sided, deltat = 1) but all clips of a block are done at once.
## ---------------------------------------------------------------------

tukeyWin <- function( N, r=0.1 ){
  ii  = 0:(N-1);
  win = rep(1,N);
  r2  = r/2;
  if( r>0 ){
    lt = ( ii <= r2*N );
    rt = ( ii >= (1-r2)*N );
    win[lt] <- 0.5*( 1-cos( pi*ii[lt]/(r2*N) ) );
    win[rt] <- 0.5*( 1-cos( pi*(N-ii[rt])/(r2*N) ) );
  }
  return(win)
}

# clips : matrix with one clip per COLUMN (len x nclips)
# value : (L/2+1) x nclips matrix of Welch PSDs
welchClips <- function( clips, L=128 ){
  len = nrow(clips);
  hh  = L/2;
  K   = len%/%hh - 1;
  if( K<1 ) stop("clip is shorter than one Welch segment");
  win = tukeyWin(L);
  win = win/sqrt(mean(win^2));
  kap = c( 1, rep(2,hh-1), 1 )/L;
  out = matrix( 0, hh+1, ncol(clips) );
  for( kk in 1:K ){
    rows = (kk-1)*hh + (1:L);
    ft   = mvfft( clips[rows,,drop=FALSE]*win )[1:(hh+1),,drop=FALSE];
    out  = out + Re(ft)^2 + Im(ft)^2;
  }
  return( out*kap/K )
}

## ---------------------------------------------------------------------
## One wav file -> (nclips x nfreq) matrix of log2 Welch PSDs.
## The file is read in blocks so that long tracks do not use much memory.
## A trailing fragment shorter than one clip is dropped.
## ---------------------------------------------------------------------

wavLogPSD <- function(
  file, clip.sec=0.5, seglength=128, channel="mix",
  floor=2^-10, block.clips=200
){
  hdr   = readWave( file, header=TRUE );
  samp  = hdr$sample.rate;
  len   = round( samp*clip.sec );
  nclip = hdr$samples %/% len;
  nfreq = seglength/2 + 1;
  out   = matrix( 0, nclip, nfreq );
  if( nclip > 0 ){
    for( b0 in seq( 1, nclip, by=block.clips ) ){
      b1  = min( b0+block.clips-1, nclip );
      wav = readWave(
        file, from=(b0-1)*len+1, to=b1*len, units="samples"
      );
      if( wav@stereo && channel=="mix" ){
        xx = ( as.numeric(wav@left) + as.numeric(wav@right) )/2;
      } else if( wav@stereo && channel=="right" ){
        xx = as.numeric(wav@right);
      } else {
        xx = as.numeric(wav@left);
      }
      psd = welchClips( matrix( xx, nrow=len ), L=seglength );
      # floor guards against log(0) on digital silence
      out[b0:b1,] <- t( log2( pmax( psd, floor ) ) );
    }
  }
  return( list(
    wpsd=out, samp.rate=samp, seconds=hdr$samples/samp,
    freq=(0:(nfreq-1))*samp/seglength
  ) )
}

## ---------------------------------------------------------------------
## Ordered list of the wav files of one opera directory.
## ---------------------------------------------------------------------

operaFiles <- function( odir ){
  ff = list.files( odir, pattern="\\.wav$", ignore.case=TRUE );
  ofile = file.path( odir, "order.txt" );
  if( file.exists(ofile) ){
    ord = trimws( readLines( ofile, warn=FALSE, encoding="UTF-8" ) );
    ord = ord[ nzchar(ord) & !startsWith(ord,"#") ];
    bad = setdiff( ord, ff );
    if( length(bad)>0 )
      stop( "order.txt in ", odir, " lists missing files:\n  ",
            paste(bad,collapse="\n  ") );
    ff  = ord;
    src = "order.txt";
  } else {
    src = "mtime";
  }
  info = file.info( file.path(odir,ff) );
  res  = data.frame(
    file=ff, size=info$size, mtime=info$mtime, stringsAsFactors=FALSE
  );
  if( src=="mtime" )
    res = res[ order( res$mtime, res$file ), ];
  rownames(res) <- NULL;
  attr(res,"order.by") <- src;
  return(res)
}

pieceSignature <- function( tab )
  paste( tab$file, tab$size, format( as.numeric(tab$mtime), digits=15 ) )

## ---------------------------------------------------------------------
## Main function
##
##   dir         directory with one subdirectory per opera
##   out         output directory, one <OPERA>.rds per opera + manifest.csv
##   clip.sec    clip length in seconds
##   seglength   Welch segment length in samples, giving seglength/2+1
##               frequencies from 0 to samp.rate/2
##   channel     "mix" = (left+right)/2, or "left" as in procWav_ballin.r,
##               or "right"
##   floor       lower bound on the PSD before the log (digital silence)
##   samp.rate   required sampling rate; other files are skipped with a
##               warning since their frequency grid would differ
##   operas      optional character vector of subdirectories to process
##   force       reprocess everything
##   cores       number of wav files processed in parallel
## ---------------------------------------------------------------------

procOperas <- function(
  dir="OPERAS", out="OPERA_DATA",
  clip.sec=0.5, seglength=128, channel=c("mix","left","right"),
  floor=2^-10, samp.rate=48000,
  operas=NULL, force=FALSE,
  cores=min( 4, detectCores() ), verbose=TRUE
){
  channel = match.arg(channel);
  if( seglength%%2 != 0 ) stop("seglength must be even");
  if( !dir.exists(out) ) dir.create( out, recursive=TRUE );
  params = list(
    clip.sec=clip.sec, seglength=seglength, channel=channel,
    floor=floor, samp.rate=samp.rate
  );
  if( is.null(operas) ){
    operas = basename( list.dirs( dir, recursive=FALSE ) );
    # directories listed in  <dir>/exclude.txt  are left out
    xfile  = file.path( dir, "exclude.txt" );
    if( file.exists(xfile) ){
      excl = trimws( readLines( xfile, warn=FALSE ) );
      excl = intersect( excl[ nzchar(excl) & !startsWith(excl,"#") ], operas );
      if( verbose && length(excl)>0 )
        cat( "left out (exclude.txt):", paste(excl,collapse=", "), "\n" );
      operas = setdiff( operas, excl );
    }
  }
  operas = sort(operas);

  for( op in operas ){
    odir = file.path( dir, op );
    rds  = file.path( out, paste0(op,".rds") );
    tab  = operaFiles( odir );
    if( nrow(tab)==0 ){
      if(verbose) cat( sprintf("%-28s no wav files, skipped\n",op) );
      next;
    }
    sig  = pieceSignature( tab );
    # reuse whatever was already processed with the same settings
    old  = NULL;
    if( file.exists(rds) && !force ){
      old = readRDS(rds);
      if( !identical( old$params, params ) ) old = NULL;
    }
    reuse = rep( NA_integer_, nrow(tab) );
    if( !is.null(old) ) reuse = match( sig, old$signature );
    todo = which( is.na(reuse) );
    if( length(todo)==0 && !is.null(old) &&
        identical( old$signature, sig ) ){
      if(verbose) cat( sprintf(
        "%-28s up to date (%d pieces, %d clips)\n",
        op, nrow(tab), sum(old$pieces$nclips)
      ) );
      next;
    }
    t0  = proc.time()[3];
    new = mclapply(
      file.path( odir, tab$file[todo] ),
      function(ff) tryCatch(
        wavLogPSD( ff, clip.sec, seglength, channel, floor ),
        error=function(e) conditionMessage(e)
      ),
      mc.cores=max( 1, min( cores, length(todo) ) ), mc.preschedule=FALSE
    );
    # assemble pieces in order
    wpsd = vector( "list", nrow(tab) );
    secs = rep( NA_real_, nrow(tab) );
    keep = rep( TRUE, nrow(tab) );
    freq = if( !is.null(old) ) old$freq else NULL;
    for( ii in seq_len(nrow(tab)) ){
      if( !is.na(reuse[ii]) ){
        wpsd[[ii]] = old$wpsd[[ reuse[ii] ]];
        secs[ii]   = old$pieces$seconds[ reuse[ii] ];
        next;
      }
      res = new[[ match(ii,todo) ]];
      if( !is.list(res) ){
        warning( "could not process ", file.path(odir,tab$file[ii]),
                 "\n  ", paste(res,collapse=" "), call.=FALSE,
                 immediate.=TRUE );
        keep[ii] = FALSE;
      } else if( res$samp.rate != samp.rate ){
        warning( "skipped (sampling rate ", res$samp.rate, " instead of ",
                 samp.rate, "; convert with  ffmpeg -i in.wav -ar ",
                 samp.rate, " out.wav): ", file.path(odir,tab$file[ii]),
                 call.=FALSE, immediate.=TRUE );
        keep[ii] = FALSE;
      } else if( nrow(res$wpsd)==0 ){
        warning( "skipped (shorter than one clip): ",
                 file.path(odir,tab$file[ii]), call.=FALSE,
                 immediate.=TRUE );
        keep[ii] = FALSE;
      } else {
        wpsd[[ii]] = res$wpsd;
        secs[ii]   = res$seconds;
        freq       = res$freq;
      }
    }
    tab  = tab[keep,,drop=FALSE];
    wpsd = wpsd[keep];
    if( nrow(tab)==0 ) next;
    pieces = data.frame(
      opera  = op,
      piece  = seq_len(nrow(tab)),
      title  = sub( "\\s*\\[[^]]*\\]\\.wav$", "", tab$file,
                    ignore.case=TRUE ),
      file   = tab$file,
      mtime  = format( tab$mtime, "%Y-%m-%d %H:%M:%OS3" ),
      seconds= round( secs[keep], 3 ),
      nclips = sapply( wpsd, nrow ),
      stringsAsFactors=FALSE
    );
    names(wpsd) <- pieces$title;
    saveRDS( list(
      opera=op, params=params, freq=freq, pieces=pieces,
      signature=sig[keep], order.by=attr(tab,"order.by"), wpsd=wpsd
    ), rds );
    if(verbose) cat( sprintf(
      "%-28s %3d pieces (%d new), %6d clips, %5.2f hours, %5.1f s\n",
      op, nrow(tab), length(todo), sum(pieces$nclips),
      sum(pieces$seconds)/3600, proc.time()[3]-t0
    ) );
  }

  # manifest of everything in the output directory
  man = operaManifest( out );
  write.csv( man, file.path(out,"manifest.csv"), row.names=FALSE );
  gone = setdiff( unique(man$opera), basename(list.dirs(dir,recursive=FALSE)) );
  if( length(gone)>0 && verbose )
    cat( "note:", out, "holds operas that are no longer in", dir, ":",
         paste(gone,collapse=", "), "\n" );
  if(verbose) cat( sprintf(
    "total: %d operas, %d pieces, %d clips, %.1f hours -> %s\n",
    length(unique(man$opera)), nrow(man), sum(man$nclips),
    sum(man$seconds)/3600, out
  ) );
  invisible(man)
}

## ---------------------------------------------------------------------
## Reading the processed data back
## ---------------------------------------------------------------------

operaManifest <- function( out="OPERA_DATA" ){
  ff = sort( list.files( out, pattern="\\.rds$", full.names=TRUE ) );
  do.call( rbind, lapply( ff, function(f) readRDS(f)$pieces ) )
}

# value: list with
#   wpsd    wpsd[[m]][[n]] is the T_{m,n} x nfreq matrix of log2 Welch PSDs
#           of piece n of opera m; rows are clips in time order
#   freq    frequency grid in Hz
#   pieces  data frame with one row per piece, in the same order
#   params  settings used by procOperas()
loadOperas <- function( out="OPERA_DATA", operas=NULL ){
  ff = sort( list.files( out, pattern="\\.rds$", full.names=TRUE ) );
  nm = sub( "\\.rds$", "", basename(ff) );
  if( !is.null(operas) ){
    if( !all( operas %in% nm ) )
      stop( "not processed yet: ", paste(setdiff(operas,nm),collapse=", ") );
    ff = ff[ match(operas,nm) ];
    nm = operas;
  }
  if( length(ff)==0 ) stop( "no processed operas in ", out );
  dat = lapply( ff, readRDS );
  par = lapply( dat, function(x) x$params );
  if( length(unique(par))>1 )
    stop( "operas in ", out, " were processed with different settings; ",
          "rerun procOperas()" );
  wpsd = lapply( dat, function(x) x$wpsd );
  names(wpsd) <- nm;
  list(
    wpsd=wpsd, freq=dat[[1]]$freq,
    pieces=do.call( rbind, lapply( dat, function(x) x$pieces ) ),
    params=par[[1]]
  )
}

## ---------------------------------------------------------------------
## Run when called as  Rscript procOperas.r [--force] [opera names]
## ---------------------------------------------------------------------

if( sys.nframe()==0L && !interactive() ){
  args = commandArgs( trailingOnly=TRUE );
  ops  = setdiff( args, "--force" );
  procOperas(
    force=("--force" %in% args),
    operas=if( length(ops)>0 ) ops else NULL
  );
}
