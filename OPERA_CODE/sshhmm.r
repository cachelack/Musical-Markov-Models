###########################################################################
# sshhmm.r
#
# Structured variational inference for the shared-state hierarchical
# hidden Markov mixture: Section 2.2 and Algorithm 1 of the paper.
# Equation numbers in the comments refer to the paper.
#
#   source("sshhmm.r")
#   dat = operaCoords( loadOperas(), d=20 )     # needs procOperas.r
#   fit = sshhmm( dat, S=12, Pbar=15, Obar=6 )
#
# The clip level, which costs O(Pbar S^2 sum T_{m,n}) per sweep, is in C
# (sshhmm.c, compiled automatically on first use).  The piece and opera
# levels and all global updates are in R.  use.C=FALSE switches to a plain
# R transcription of (2.5), which is slow and meant for checking only.
#
# Index conventions
#   theta   d x S               theta[,s]     state mean          (2.12)
#   zeta0   S x Pbar            zeta0[s,p]    = zeta_{p,0,s}
#   zetaB   S x S x Pbar        zetaB[s,s',p] = zeta_{p,s,s'}
#   nu      (Pbar+1) x (Pbar+1) x Obar
#                               nu[k+1,p,o]   = nu_{o,k,p}, k = 0..Pbar
#   beta    Pbar+1              last entry is the mass beyond truncation
#   a, b    Obar-1              Beta parameters of the omega sticks
###########################################################################

## ---------------------------------------------------------------------
## Compiling and loading the C code
## ---------------------------------------------------------------------

sshhmm.dir <- tryCatch( dirname( sys.frame(1)$ofile ), error=function(e) NULL );
if( length(sshhmm.dir)==0 || !file.exists( file.path(sshhmm.dir,"sshhmm.c") ) )
  sshhmm.dir <- ".";
sshhmm.dir <- normalizePath( sshhmm.dir );

# The shared object is built in a per-user cache directory and not next
# to the source, because the source may sit on a file system from which
# code cannot be loaded (e.g. a Dropbox folder mounted noexec) and because
# a binary should not be synced between machines.  It is rebuilt whenever
# sshhmm.c changes.
sshhmmCompile <- function( force=FALSE, dir=sshhmm.dir ){
  src = file.path( dir, "sshhmm.c" );
  if( !file.exists(src) ) stop( "cannot find ", src );
  build <- function( bdir ){
    if( !dir.exists(bdir) ) dir.create( bdir, recursive=TRUE );
    so   = file.path( bdir, paste0("sshhmm",.Platform$dynlib.ext) );
    csrc = file.path( bdir, "sshhmm.c" );
    same = file.exists(so) && file.exists(csrc) &&
           identical( unname(tools::md5sum(csrc)), unname(tools::md5sum(src)) );
    if( force || !same ){
      if( so %in% sapply( getLoadedDLLs(), function(x) x[["path"]] ) )
        dyn.unload(so);
      unlink(so);
      file.copy( src, csrc, overwrite=TRUE );
      old = Sys.getenv( c("PKG_CFLAGS","PKG_LIBS"), unset=NA );
      on.exit( for( nm in names(old) ){
        if( is.na(old[[nm]]) ) Sys.unsetenv(nm)
        else do.call( Sys.setenv, as.list(old[nm]) )
      } );
      Sys.setenv(
        PKG_CFLAGS="$(SHLIB_OPENMP_CFLAGS) -O3",
        PKG_LIBS="$(SHLIB_OPENMP_CFLAGS)"
      );
      res = system2(
        file.path( R.home("bin"), "R" ),
        c( "CMD", "SHLIB", "-o", shQuote(so), shQuote(csrc) ),
        stdout=TRUE, stderr=TRUE
      );
      if( !file.exists(so) )
        stop( "compilation of sshhmm.c failed:\n", paste(res,collapse="\n") );
    }
    dyn.load(so);
    so
  }
  so = tryCatch(
    build( tools::R_user_dir("sshhmm","cache") ),
    error=function(e) build( file.path(tempdir(),"sshhmm") )
  );
  invisible(so)
}

## ---------------------------------------------------------------------
## Data
## ---------------------------------------------------------------------

# Y[[m]][[n]] is the T_{m,n} x d matrix of coordinates of piece n of
# opera m, one clip per row.
sshhmmData <- function( Y ){
  if( is.null(names(Y)) ) names(Y) <- paste0( "opera", seq_along(Y) );
  olen = sapply( Y, length );
  flat = unlist( Y, recursive=FALSE, use.names=FALSE );
  flat = lapply( flat, function(x) if( is.matrix(x) ) x else matrix(x,nrow=1) );
  dd   = unique( sapply( flat, ncol ) );
  if( length(dd)!=1 ) stop( "all pieces must have the same dimension d" );
  plen = sapply( flat, nrow );
  if( any(plen<1) ) stop( "every piece needs at least one clip" );
  Yt   = do.call( cbind, lapply( flat, t ) );
  storage.mode(Yt) <- "double";
  pnm  = unlist( lapply( Y, function(x)
    if( is.null(names(x)) ) paste0("piece",seq_along(x)) else names(x) ),
    use.names=FALSE );
  structure( list(
    Yt=Yt, plen=as.integer(plen), olen=as.integer(olen),
    opera=names(Y), piece=pnm,
    opera.of.piece=rep( seq_along(olen), olen )
  ), class="sshhmmData" )
}

# Cameron-Martin coordinates for Wiener measure (Section 2.2):
#   e^_i(x) = int_0^1 sqrt(2) cos((i-1/2) pi tau) dx(tau),
# evaluated exactly for the piecewise linear interpolant of the clip on
# the grid tau.  Returns the (length(tau)-1) x d matrix E such that
# Y = diff(x) %*% E.  Only increments enter, so the level (loudness) of a
# clip is ignored.
cmBasis <- function( tau, d ){
  aa = ( seq_len(d)-0.5 )*pi;
  sn = sin( outer( tau, aa ) );
  sqrt(2)*sweep( sn[-1,,drop=FALSE]-sn[-length(tau),,drop=FALSE], 2, aa, "/" )/diff(tau)
}

# From the output of loadOperas() (procOperas.r) to the data of the
# working model (2.2).
#   d      number of coordinates (the smoothing parameter of Remark 2.3)
#   fmax   optional upper frequency limit in Hz; the frequency range
#          [0,fmax] is mapped to [0,1]
#   center "opera" subtracts the mean coordinate vector of each opera,
#          i.e. the mean log spectrum of the recording, so that a fixed
#          equalisation or noise floor of a recording cannot define states
operaCoords <- function( ops, d=20, fmax=NULL, center=c("none","opera") ){
  center = match.arg(center);
  keep = if( is.null(fmax) ) rep(TRUE,length(ops$freq)) else ops$freq<=fmax;
  freq = ops$freq[keep];
  if( d > length(freq)-1 ) stop( "d can be at most ", length(freq)-1 );
  tau  = ( freq-freq[1] )/( freq[length(freq)]-freq[1] );
  E    = cmBasis( tau, d );
  nf   = length(freq);
  Y    = lapply( ops$wpsd, function(op) lapply( op, function(x){
    x = x[,keep,drop=FALSE];
    ( x[,-1,drop=FALSE]-x[,-nf,drop=FALSE] ) %*% E
  } ) );
  if( center=="opera" ) Y = lapply( Y, function(op){
    mu = colSums( do.call( rbind, lapply(op,colSums) ) )/sum( sapply(op,nrow) );
    lapply( op, function(y) sweep( y, 2, mu ) )
  } );
  dat  = sshhmmData(Y);
  dat$basis = list( tau=tau, freq=freq, d=d, center=center );
  dat
}

# State mean functions h_s = sum_i theta_{s,i} e_i of (2.12) on a grid;
# one curve per row.  h_s(0) = 0 as the level is not identified.
sshhmmMeans <- function( fit, tau=fit$basis$tau ){
  if( is.null(tau) ) stop( "supply the grid tau" );
  aa = ( seq_len(nrow(fit$theta))-0.5 )*pi;
  ee = sqrt(2)*sweep( sin( outer(tau,aa) ), 2, aa, "/" );
  t( ee %*% fit$theta )
}

## ---------------------------------------------------------------------
## Small helpers
## ---------------------------------------------------------------------

.lse <- function(x){ mx = max(x); if( !is.finite(mx) ) return(mx); mx + log( sum( exp(x-mx) ) ) }

# log sum exp of every column of a matrix
.colLSE <- function(M){
  nr = nrow(M);
  mx = M[1,];
  if( nr>1 ) for( ii in 2:nr ) mx = pmax( mx, M[ii,] );
  mx[ !is.finite(mx) ] = 0;
  mx + log( .colSums( exp( M-rep(mx,each=nr) ), nr, ncol(M) ) )
}

# E log of Dirichlet distributed rows
.elogRows <- function(M) digamma(M) - digamma( rowSums(M) )

# sum over rows of KL( Dir(A[i,]) || Dir(B[i,]) )
.dirKL <- function( A, B ){
  if( !is.matrix(A) ) A = matrix( A, nrow=1 );
  if( !is.matrix(B) ) B = matrix( B, nrow(A), ncol(A), byrow=TRUE );
  a0 = rowSums(A);
  sum( lgamma(a0) - rowSums(lgamma(A)) - lgamma(rowSums(B)) + rowSums(lgamma(B)) +
       rowSums( (A-B)*( digamma(A)-digamma(a0) ) ) )
}

# log of the truncated GEM(gam) density of beta: first two terms of (2.14)
.logPriorBeta <- function( beta, gam ){
  Pbar = length(beta)-1;
  tail = rev( cumsum( rev(beta) ) );          # tail[j] = sum_{l>=j} beta_l
  Pbar*log(gam) + (gam-1)*log(beta[Pbar+1]) - sum( log( tail[ 1+seq_len(Pbar-1) ] ) )
}

# expected log parameters (2.4)
.expectedLogs <- function( par ){
  Obar = dim(par$nu)[3];
  Pbar = dim(par$nu)[1]-1;
  S    = nrow(par$zeta0);
  Ela  = digamma(par$a) - digamma(par$a+par$b);
  Elb  = digamma(par$b) - digamma(par$a+par$b);
  lom  = c( Ela, 0 ) + c( 0, cumsum(Elb) );
  lpi  = par$nu;
  for( oo in 1:Obar ) lpi[,,oo] = .elogRows( par$nu[,,oo] );
  lsig = digamma(par$zeta0) - rep( digamma(colSums(par$zeta0)), each=S );
  lB   = par$zetaB;
  for( pp in 1:Pbar ) lB[,,pp] = .elogRows( matrix(par$zetaB[,,pp],S,S) );
  list( lom=lom, lpi=lpi, lsig=lsig, lB=lB )
}

## ---------------------------------------------------------------------
## Clip level (I): plain R versions of the C kernels, for checking
## ---------------------------------------------------------------------

.pieceLL <- function( Yj, theta, eps2 ){      # T x S matrix of log g_s(Y_t)
  -0.5*nrow(Yj)*log(2*pi*eps2) -
    ( colSums(Yj^2) - 2*crossprod(Yj,theta) +
      rep( colSums(theta^2), each=ncol(Yj) ) )/(2*eps2)
}

# forward and backward recursions of (2.5) for one piece and one type
.fbR <- function( ll, lsig, lB ){
  TT = nrow(ll); S = ncol(ll);
  u  = v = matrix( 0, TT, S );
  u[1,] = lsig + ll[1,];
  for( tt in seq_len(TT)[-1] )
    u[tt,] = .colLSE( u[tt-1,]+lB ) + ll[tt,];
  for( tt in rev(seq_len(TT-1)) )
    v[tt,] = .colLSE( t( lB + rep( ll[tt+1,]+v[tt+1,], each=S ) ) );
  logZ = .lse( u[TT,] );
  xi   = matrix( 0, S, S );
  for( tt in seq_len(TT)[-1] )
    xi = xi + exp( u[tt-1,] + lB + rep( ll[tt,]+v[tt,], each=S ) - logZ );
  list( logZ=logZ, r=exp(u+v-logZ), xi=xi )
}

.clipForwardR <- function( dat, theta, eps2, lsig, lB ){
  Pbar = ncol(lsig);
  end  = cumsum(dat$plen);
  out  = matrix( 0, Pbar, length(end) );
  for( jj in seq_along(end) ){
    ll = .pieceLL( dat$Yt[,(end[jj]-dat$plen[jj]+1):end[jj],drop=FALSE], theta, eps2 );
    for( pp in 1:Pbar )
      out[pp,jj] = .fbR( ll, lsig[,pp], lB[,,pp] )$logZ;
  }
  out
}

.clipStatsR <- function( dat, theta, eps2, lsig, lB, W, want.post=FALSE ){
  Pbar = ncol(lsig); S = nrow(lsig); d = nrow(theta);
  end  = cumsum(dat$plen);
  z0   = matrix( 0, S, Pbar );
  xi   = array( 0, c(S,S,Pbar) );
  post = matrix( 0, S, ncol(dat$Yt) );
  for( jj in seq_along(end) ){
    idx = (end[jj]-dat$plen[jj]+1):end[jj];
    ll  = .pieceLL( dat$Yt[,idx,drop=FALSE], theta, eps2 );
    for( pp in which( W[,jj]>0 ) ){
      fb = .fbR( ll, lsig[,pp], lB[,,pp] );
      z0[,pp]  = z0[,pp]  + W[pp,jj]*fb$r[1,];
      xi[,,pp] = xi[,,pp] + W[pp,jj]*fb$xi;
      post[,idx] = post[,idx] + W[pp,jj]*t(fb$r);
    }
  }
  list( z0=z0, xi=xi, occ=rowSums(post), sy=dat$Yt %*% t(post),
        post=if(want.post) post else NULL )
}

.clipViterbiR <- function( dat, theta, eps2, lsig, lB, ptype=NULL ){
  Pbar = ncol(lsig); S = nrow(lsig);
  end  = cumsum(dat$plen);
  one <- function( ll, ls, lA, path ){
    TT = nrow(ll);
    dl = ls + ll[1,];
    bp = matrix( 0L, TT, S );
    for( tt in seq_len(TT)[-1] ){
      M  = dl + lA;
      bp[tt,] = apply( M, 2, which.max );
      dl = M[ cbind( bp[tt,], 1:S ) ] + ll[tt,];
    }
    if( !path ) return( max(dl) );
    st = integer(TT);
    st[TT] = which.max(dl);
    for( tt in rev(seq_len(TT)[-1]) ) st[tt-1] = bp[tt,st[tt]];
    list( score=max(dl), path=st )
  }
  if( is.null(ptype) ){
    out = matrix( 0, Pbar, length(end) );
    for( jj in seq_along(end) ){
      ll = .pieceLL( dat$Yt[,(end[jj]-dat$plen[jj]+1):end[jj],drop=FALSE], theta, eps2 );
      for( pp in 1:Pbar ) out[pp,jj] = one( ll, lsig[,pp], lB[,,pp], FALSE );
    }
    return(out)
  }
  path  = integer( ncol(dat$Yt) );
  score = numeric( length(end) );
  for( jj in seq_along(end) ){
    idx = (end[jj]-dat$plen[jj]+1):end[jj];
    ll  = .pieceLL( dat$Yt[,idx,drop=FALSE], theta, eps2 );
    res = one( ll, lsig[,ptype[jj]], lB[,,ptype[jj]], TRUE );
    path[idx] = res$path; score[jj] = res$score;
  }
  list( path=path, score=score )
}

# dispatch between C and R
.clipForward <- function( dat, par, el, threads, use.C ){
  if( use.C ) .Call( "C_clip_forward", dat$Yt, dat$plen, par$theta,
                     as.double(par$eps2), el$lsig, el$lB, as.integer(threads) )
  else .clipForwardR( dat, par$theta, par$eps2, el$lsig, el$lB )
}
.clipStats <- function( dat, par, el, W, want.post, threads, use.C ){
  if( use.C ) .Call( "C_clip_stats", dat$Yt, dat$plen, par$theta,
                     as.double(par$eps2), el$lsig, el$lB, W,
                     as.logical(want.post), as.integer(threads) )
  else .clipStatsR( dat, par$theta, par$eps2, el$lsig, el$lB, W, want.post )
}
.clipViterbi <- function( dat, par, el, ptype, threads, use.C ){
  if( use.C ) .Call( "C_clip_viterbi", dat$Yt, dat$plen, par$theta,
                     as.double(par$eps2), el$lsig, el$lB,
                     if( is.null(ptype) ) NULL else as.integer(ptype),
                     as.integer(threads) )
  else .clipViterbiR( dat, par$theta, par$eps2, el$lsig, el$lB, ptype )
}

## ---------------------------------------------------------------------
## Piece level (II): forward and backward recursions of (2.6) for one
## opera, for all candidate clusters o at once, on the log scale.
##   E     N x Pbar          log Z_{m,n}(p) / tau
##   lpi   (Pbar+1) x (Pbar+1) x Obar   log pi~ of (2.4)
## Returns
##   logZ  Obar              log Z_m(o)
##   rho   N x Pbar x Obar   rho_{m,n}(p|o)
##   chi   (Pbar+1) x Pbar x Obar   sum_n chi_{m,n}(k,p|o), row 1 is k=0
## ---------------------------------------------------------------------

.piecePass <- function( E, lpi ){
  N    = nrow(E);
  Pbar = ncol(E);
  Obar = dim(lpi)[3];
  oo   = rep( 1:Obar, each=Pbar );
  l0   = matrix( lpi[1,1:Pbar,], Pbar, Obar );                   # [p,o]
  lA   = lpi[-1,1:Pbar,,drop=FALSE];                             # [k,p,o]
  lA2  = matrix( lA, Pbar, Pbar*Obar );                          # cols (p,o)
  lAt2 = matrix( aperm(lA,c(2,1,3)), Pbar, Pbar*Obar );          # [p,(k,o)]
  U = V = array( 0, c(Pbar,Obar,N) );                            # [p,o,n]
  U[,,1] = l0 + E[1,];
  for( nn in seq_len(N)[-1] ){
    Up = matrix( U[,,nn-1], Pbar, Obar );
    U[,,nn] = matrix( .colLSE( lA2 + Up[,oo,drop=FALSE] ), Pbar, Obar ) + E[nn,];
  }
  for( nn in rev(seq_len(N-1)) ){
    G = E[nn+1,] + matrix( V[,,nn+1], Pbar, Obar );
    V[,,nn] = matrix( .colLSE( lAt2 + G[,oo,drop=FALSE] ), Pbar, Obar );
  }
  logZ = .colLSE( matrix( U[,,N], Pbar, Obar ) );
  rho  = exp( U + V - rep( rep(logZ,each=Pbar), N ) );            # [p,o,n]
  acc  = matrix( 0, Pbar, Pbar*Obar );                           # [k,(p,o)]
  lz2  = rep( logZ, each=Pbar*Pbar );
  for( nn in seq_len(N)[-1] ){
    Up  = matrix( U[,,nn-1], Pbar, Obar );
    G   = E[nn,] + matrix( V[,,nn], Pbar, Obar );
    acc = acc + exp( lA2 + Up[,oo,drop=FALSE] + rep( as.vector(G), each=Pbar ) - lz2 );
  }
  chi  = array( 0, c(Pbar+1,Pbar,Obar) );
  chi[1,,]  = rho[,,1];
  chi[-1,,] = acc;
  list( logZ=logZ, rho=aperm(rho,c(3,1,2)), chi=chi )
}

# Viterbi path over the piece types of one opera in cluster o
.pieceViterbi <- function( E, l0, lA ){
  N  = nrow(E); Pbar = ncol(E);
  dl = l0 + E[1,];
  bp = matrix( 0L, N, Pbar );
  for( nn in seq_len(N)[-1] ){
    M  = dl + lA;
    bp[nn,] = apply( M, 2, which.max );
    dl = M[ cbind( bp[nn,], 1:Pbar ) ] + E[nn,];
  }
  pt = integer(N);
  pt[N] = which.max(dl);
  for( nn in rev(seq_len(N)[-1]) ) pt[nn-1] = bp[nn,pt[nn]];
  pt
}

## ---------------------------------------------------------------------
## Local update: Section 2.2.1, lines 3-10 of Algorithm 1
## ---------------------------------------------------------------------

.localStep <- function( dat, par, tau, threads, use.C ){
  el    = .expectedLogs(par);
  logZc = .clipForward( dat, par, el, threads, use.C );          # Pbar x npieces
  M     = length(dat$olen);
  Obar  = length(el$lom);
  end   = cumsum(dat$olen);
  pp    = vector( "list", M );
  lk    = matrix( 0, M, Obar );
  for( mm in 1:M ){
    idx      = (end[mm]-dat$olen[mm]+1):end[mm];
    pp[[mm]] = .piecePass( t( logZc[,idx,drop=FALSE] )/tau, el$lpi );
    lk[mm,]  = el$lom + pp[[mm]]$logZ;
  }
  lZ    = apply( lk, 1, .lse );
  kappa = exp( lk-lZ );                                          # (2.7)
  list( el=el, logZc=logZc, pp=pp, kappa=kappa, sumLogZ=sum(lZ) )
}

# objective function (2.15); it is the ELBO when tau = 1
# Without order at a level (markov FALSE) the rows of a transition matrix
# are one and the same random vector, which enters the KL term once.
.elbo <- function( sumLogZ, par, hyp, markov=c(clip=TRUE,piece=TRUE) ){
  Obar = dim(par$nu)[3]; Pbar = dim(par$nu)[1]-1;
  kl = 0;
  if( Obar>1 ) kl = kl + .dirKL( cbind(par$a,par$b),
                                 matrix( c(1,hyp$eta), Obar-1, 2, byrow=TRUE ) );
  for( oo in 1:Obar )
    kl = kl + .dirKL( if( markov[["piece"]] ) par$nu[,,oo] else par$nu[1,,oo],
                      hyp$alpha0*par$beta );
  kl = kl + .dirKL( t(par$zeta0), hyp$lam0 );
  if( markov[["clip"]] ) for( pp in 1:Pbar )
    kl = kl + .dirKL( matrix(par$zetaB[,,pp],nrow(hyp$lamB)), hyp$lamB );
  sumLogZ + .logPriorBeta( par$beta, hyp$gam ) - kl
}

## ---------------------------------------------------------------------
## beta: ascent on J of (2.14) under beta_p = exp(y_p)/sum(exp(y))
## ---------------------------------------------------------------------

.betaUpdate <- function( par, hyp, markov.piece=TRUE ){
  Obar  = dim(par$nu)[3]; Pbar = dim(par$nu)[1]-1;
  rows  = if( markov.piece ) 1:(Pbar+1) else 1;   # distinct rows of A_o
  nrows = Obar*length(rows);
  Ep    = rep( 0, Pbar+1 );
  for( oo in 1:Obar )
    Ep = Ep + colSums( .elogRows( matrix( par$nu[rows,,oo], length(rows) ) ) );
  a0    = hyp$alpha0;
  qq    = 1+seq_len(Pbar-1);
  J <- function(bt){
    tail = rev( cumsum( rev(bt) ) );
    (hyp$gam-1)*log(bt[Pbar+1]) - sum( log(tail[qq]) ) +
      sum( a0*bt*Ep - nrows*lgamma(a0*bt) )
  }
  negJ <- function(y) -J( exp( y-.lse(y) ) );
  negG <- function(y){
    bt   = exp( y-.lse(y) );
    tail = rev( cumsum( rev(bt) ) );
    cs   = cumsum( 1/tail[qq] );
    g    = a0*( Ep - nrows*digamma(a0*bt) );
    if( Pbar>1 ) g = g - c( 0, cs, cs[Pbar-1] );
    g[Pbar+1] = g[Pbar+1] + (hyp$gam-1)/bt[Pbar+1];
    -bt*( g - sum(bt*g) )
  }
  res = tryCatch(
    optim( log(par$beta), negJ, negG, method="BFGS",
           control=list( maxit=200, reltol=1e-12 ) ),
    error=function(e) NULL
  );
  if( is.null(res) ) return( par$beta );
  new = exp( res$par-.lse(res$par) );
  if( all( is.finite(new) ) && all( new>0 ) && J(new) > J(par$beta) ) new else par$beta
}

## ---------------------------------------------------------------------
## Initialisation from the bottom up (Remark 2.4 i)
## ---------------------------------------------------------------------

.nearestState <- function( Yt, theta ){
  th2 = colSums(theta^2);
  out = integer( ncol(Yt) );
  for( i0 in seq( 1, ncol(Yt), by=50000 ) ){
    idx = i0:min( i0+49999, ncol(Yt) );
    D   = rep( th2, each=length(idx) ) - 2*crossprod( Yt[,idx,drop=FALSE], theta );
    out[idx] = max.col( -D, ties.method="first" );
  }
  out
}

.sshhmmInit <- function( dat, S, Pbar, Obar, hyp, start, init, n.sub=50000 ){
  d   = nrow(dat$Yt);
  nT  = ncol(dat$Yt);
  np  = length(dat$plen);
  par = list();
  # state means and noise scale: k-means on the pooled clips
  if( !is.null(init$theta) ){
    par$theta = init$theta;
    par$eps2  = if( !is.null(init$eps2) ) init$eps2 else 1;
  } else {
    idx = if( nT>n.sub ) sample( nT, n.sub ) else 1:nT;
    km  = suppressWarnings( kmeans(
      t( dat$Yt[,idx,drop=FALSE] ), S, iter.max=100, nstart=5, algorithm="Lloyd"
    ) );
    par$theta = t( km$centers );
    par$eps2  = if( !is.null(init$eps2) ) init$eps2
                else max( km$tot.withinss/( length(idx)*d ), 1e-8 );
  }
  dimnames(par$theta) <- NULL;
  # THMM Dirichlets of the piece types
  if( !is.null(init$zeta0) && !is.null(init$zetaB) ){
    par$zeta0 = init$zeta0; par$zetaB = init$zetaB;
  } else {
    par$zeta0 = hyp$lam0 + matrix( rgamma(S*Pbar,1,1), S, Pbar );
    par$zetaB = array( rep(hyp$lamB,Pbar), c(S,S,Pbar) ) + rgamma( S*S*Pbar, 1, 1 );
    if( start=="kmeans" && np>1 ){
      # hard clip states, then cluster the pieces by their transition
      # frequencies and treat that as a first assignment of piece types
      st   = .nearestState( dat$Yt, par$theta );
      end  = cumsum(dat$plen);
      cnt  = matrix( 0, np, S*S );
      frst = integer(np);
      for( jj in 1:np ){
        zz = st[ (end[jj]-dat$plen[jj]+1):end[jj] ];
        frst[jj] = zz[1];
        if( length(zz)>1 )
          cnt[jj,] = tabulate( (zz[-1]-1)*S + zz[-length(zz)], S*S );
      }
      feat = sqrt( cnt/pmax(rowSums(cnt),1) );
      kk   = min( Pbar, nrow(unique(feat)) );
      grp  = if( kk<2 ) rep(1L,np) else
        suppressWarnings( kmeans( feat, kk, iter.max=100, nstart=10 ) )$cluster;
      for( pp in sort(unique(grp)) ){
        par$zeta0[,pp]  = hyp$lam0 + tabulate( frst[grp==pp], S );
        par$zetaB[,,pp] = hyp$lamB + matrix( colSums(cnt[grp==pp,,drop=FALSE]), S, S );
      }
    }
  }
  par$beta = if( !is.null(init$beta) ) init$beta else rep( 1/(Pbar+1), Pbar+1 );
  if( !is.null(init$nu) ){
    par$nu = init$nu;
  } else {
    par$nu = array( rep( hyp$alpha0*par$beta, each=Pbar+1 ), c(Pbar+1,Pbar+1,Obar) ) +
             rgamma( (Pbar+1)^2*Obar, 1, 1 );
    par$nu[,Pbar+1,] = hyp$alpha0*par$beta[Pbar+1];
  }
  par$a = rep( 1, Obar-1 );
  par$b = rep( hyp$eta, Obar-1 );
  par
}

# opera clusters from the expected transition counts (Remark 2.4 i)
.clusterOperas <- function( pp, kappa, Obar ){
  M    = nrow(kappa);
  feat = t( sapply( 1:M, function(mm){
    cm = 0.1;
    for( oo in 1:Obar ) cm = cm + kappa[mm,oo]*pp[[mm]]$chi[,,oo];
    as.vector( cm/rowSums(cm) )
  } ) );
  lab = tryCatch(
    suppressWarnings( kmeans( feat, Obar, iter.max=100, nstart=20 ) )$cluster,
    error=function(e) cutree( hclust( dist(feat), "ward.D2" ), k=min(Obar,M) )
  );
  kap = matrix( 0.05, M, Obar );
  kap[ cbind(1:M,lab) ] = 1;
  kap/rowSums(kap)
}

## ---------------------------------------------------------------------
## Algorithm 1
##
##   data      sshhmmData object: operaCoords() or sshhmmData()
##   S         number of clip states
##   Pbar      truncation level for the piece types
##   Obar      truncation level for the opera clusters
##   gam, alpha0, eta   concentration parameters of Section 2.1
##   lambda    Dirichlet parameters of H: a scalar, or an (S+1) x S matrix
##             whose first row is lambda_0 (for sigma_p) and whose row s+1
##             is lambda_s (for row s of B_p)
##   max.iter  maximal number of sweeps
##   tol       stop when the relative increase of L falls below tol
##   n.warm    sweeps with kappa_m(o) = 1/Obar held fixed, after which the
##             operas are clustered on their expected transition counts
##             (Remark 2.4 i); 0 switches this off
##   tau0, n.temper, tau.final   tempering of Remark 2.4 (ii):
##             Z_{m,n}(p)^(1/tau) with tau falling geometrically from tau0
##             to tau.final over n.temper sweeps.  L is the ELBO, and is
##             monotone, only while tau = 1.
##   start     "kmeans": piece types initialised by clustering the pieces
##             on the transition frequencies of hard clip states;
##             "random": prior plus Gamma(1,1) noise
##   init      optional list with any of theta, eps2, zeta0, zetaB, nu, beta
##   update.eps, update.beta   switch off (2.13) or the beta step
##   w.tol     piece types with w_{m,n}(p) < w.tol are skipped in the
##             backward pass of piece (m,n); 0 is exact
##   markov    TRUE is the model of the paper.  FALSE removes the order:
##             every B_p has identical rows, equal to sigma_p, and every
##             A_o likewise, so that the clips are iid within a piece given
##             its type and the pieces iid within an opera given its
##             cluster.  The states, the hierarchy and the algorithm are
##             unchanged, and L is the ELBO of that model.  A named vector
##             c(clip=,piece=) removes the order at one level only.
##   viterbi   also compute the most probable piece types and clip states
##   keep.post also return q(S_{m,n,t}=s) for every clip (S x Ttot)
##   threads   OpenMP threads for the C code (0 = all)
## ---------------------------------------------------------------------

sshhmm <- function(
  data, S, Pbar, Obar,
  gam=1, alpha0=2, eta=1, lambda=1,
  max.iter=500, tol=1e-6, n.warm=20,
  tau0=1, n.temper=0, tau.final=1,
  start=c("kmeans","random"), init=NULL,
  update.eps=TRUE, update.beta=TRUE, w.tol=1e-10,
  markov=TRUE, viterbi=TRUE, keep.post=FALSE,
  threads=0, use.C=TRUE, seed=NULL, verbose=1
){
  start = match.arg(start);
  if( !inherits(data,"sshhmmData") ) data = sshhmmData(data);
  if( !is.null(seed) ) set.seed(seed);
  if( use.C ) sshhmmCompile();
  dat  = data;
  d    = nrow(dat$Yt);
  nT   = ncol(dat$Yt);
  np   = length(dat$plen);
  M    = length(dat$olen);
  if( Pbar<1 || Obar<1 || S<1 ) stop( "S, Pbar and Obar must be positive" );
  if( is.matrix(lambda) ){
    if( !all( dim(lambda)==c(S+1,S) ) ) stop( "lambda must be (S+1) x S" );
    hyp = list( lam0=lambda[1,], lamB=lambda[-1,,drop=FALSE] );
  } else {
    hyp = list( lam0=rep(lambda,S), lamB=matrix(lambda,S,S) );
  }
  hyp$gam = gam; hyp$alpha0 = alpha0; hyp$eta = eta;
  if( is.null(names(markov)) ) markov = c( clip=markov[[1]], piece=markov[[length(markov)]] );
  markov = c( clip=isTRUE(markov[["clip"]]), piece=isTRUE(markov[["piece"]]) );
  if( !markov[["clip"]] ) hyp$lamB = matrix( hyp$lam0, S, S, byrow=TRUE );

  par   = .sshhmmInit( dat, S, Pbar, Obar, hyp, start, init );
  # identical rows: pool the starting values over the rows
  if( !markov[["clip"]] ){
    par$zeta0 = par$zeta0 + apply( par$zetaB-rep(hyp$lamB,Pbar), c(2,3), sum );
    par$zetaB = array( rep( par$zeta0, each=S ), c(S,S,Pbar) );
  }
  if( !markov[["piece"]] )
    par$nu = array( rep( par$nu[1,,], each=Pbar+1 ), dim(par$nu) );
  sumY2 = sum( dat$Yt^2 );
  oend  = cumsum(dat$olen);
  elbo  = tauv = numeric(0);
  conv  = FALSE;
  t0    = proc.time()[3];

  for( it in 1:max.iter ){
    tau = if( it<=n.temper ) tau.final*(tau0/tau.final)^( 1-(it-1)/n.temper )
          else tau.final;
    ## local update, (2.4)-(2.7)
    loc   = .localStep( dat, par, tau, threads, use.C );
    L     = .elbo( loc$sumLogZ, par, hyp, markov );
    elbo  = c( elbo, L );
    tauv  = c( tauv, tau );
    free  = ( it > n.warm+1 ) && ( it > n.temper+1 );  # plain coordinate ascent
    if( verbose>0 ){
      w0 = if( it>1 ) colSums(W0) else rep(NA,Pbar);
      cat( sprintf(
        "%4d  L = %.6f  dL = %10.3e  tau = %5.2f  eps2 = %.5f  types>0.5: %s  operas/cluster: %s  [%.0fs]\n",
        it, L, if( it>1 ) L-elbo[it-1] else NA, tau, par$eps2,
        if( it>1 ) sum( w0>0.5 ) else "-",
        paste( round(colSums(loc$kappa),1), collapse=" " ), proc.time()[3]-t0
      ) );
    }
    if( free && tau==1 && it > n.warm+2 && L < elbo[it-1] - 1e-8*abs(L) )
      warning( sprintf( "L decreased at sweep %d by %.3e", it, elbo[it-1]-L ),
               immediate.=TRUE, call.=FALSE );
    if( free && it>2 && abs( L-elbo[it-1] ) < tol*abs(L) ){
      conv = TRUE;
      break;
    }
    ## opera level: warm-up and bottom-up start of the clusters
    kappa = loc$kappa;
    if( it<=n.warm ){
      kappa = matrix( 1/Obar, M, Obar );
    } else if( it==n.warm+1 && n.warm>0 && Obar>1 ){
      kappa = .clusterOperas( loc$pp, matrix(1/Obar,M,Obar), Obar );
    }
    ## w_{m,n}(p) of (2.7) and the expected transition counts
    W0   = matrix( 0, np, Pbar );
    Ncnt = array( 0, c(Pbar+1,Pbar,Obar) );
    for( mm in 1:M ){
      idx = (oend[mm]-dat$olen[mm]+1):oend[mm];
      for( oo in 1:Obar ){
        W0[idx,] = W0[idx,] + kappa[mm,oo]*loc$pp[[mm]]$rho[,,oo];
        Ncnt[,,oo] = Ncnt[,,oo] + kappa[mm,oo]*loc$pp[[mm]]$chi[,,oo];
      }
    }
    Wt = t(W0);
    if( w.tol>0 ){
      Wt[ Wt<w.tol ] = 0;
      Wt = Wt/rep( colSums(Wt), each=Pbar );
    }
    st = .clipStats( dat, par, loc$el, Wt, FALSE, threads, use.C );
    # identical rows: every row gets the counts pooled over the rows
    if( !markov[["clip"]] ){
      st$z0 = st$z0 + apply( st$xi, c(2,3), sum );
      st$xi = array( rep( st$z0, each=S ), c(S,S,Pbar) );
    }
    if( !markov[["piece"]] )
      Ncnt = array( rep( apply(Ncnt,c(2,3),sum), each=Pbar+1 ), dim(Ncnt) );
    ## global updates, Section 2.2.2
    Mo = colSums(kappa);
    if( Obar>1 ){                                                # (2.8)
      par$a = 1 + Mo[-Obar];
      par$b = hyp$eta + rev( cumsum( rev(Mo) ) )[-1];
    }
    par$nu[,1:Pbar,] = Ncnt +                                    # (2.9)
      rep( rep( hyp$alpha0*par$beta[1:Pbar], each=Pbar+1 ), Obar );
    par$nu[,Pbar+1,] = hyp$alpha0*par$beta[Pbar+1];
    par$zeta0 = hyp$lam0 + st$z0;                                # (2.10)
    par$zetaB = array( rep(hyp$lamB,Pbar), c(S,S,Pbar) ) + st$xi;
    ok = st$occ > 1e-10;                                         # (2.12)
    par$theta[,ok] = st$sy[,ok,drop=FALSE]/rep( st$occ[ok], each=d );
    if( update.eps )                                             # (2.13)
      par$eps2 = max( ( sumY2 - 2*sum( par$theta*st$sy ) +
                        sum( colSums(par$theta^2)*st$occ ) )/( d*nT ), 1e-12 );
    if( update.beta ) par$beta = .betaUpdate( par, hyp, markov[["piece"]] );  # (2.14)
  }
  if( !conv ){
    if( verbose>0 ) cat( "sshhmm: no convergence after", max.iter, "sweeps\n" );
    # local variables that match the last global update
    loc  = .localStep( dat, par, tau.final, threads, use.C );
    elbo = c( elbo, .elbo( loc$sumLogZ, par, hyp, markov ) );
    tauv = c( tauv, tau.final );
  }

  ## results, from the last local update
  kappa = loc$kappa;
  W0    = matrix( 0, np, Pbar );
  for( mm in 1:M ){
    idx = (oend[mm]-dat$olen[mm]+1):oend[mm];
    for( oo in 1:Obar ) W0[idx,] = W0[idx,] + kappa[mm,oo]*loc$pp[[mm]]$rho[,,oo];
  }
  dimnames(kappa) <- list( dat$opera, NULL );
  cluster = max.col( kappa, ties.method="first" );
  names(cluster) <- dat$opera;
  zs = colSums(par$zeta0);
  fit = c( par, list(
    kappa=kappa, cluster=cluster, w=W0,
    sigma=par$zeta0/rep( zs, each=S ),
    B=array( apply( par$zetaB, 3, function(z) z/rowSums(z) ), c(S,S,Pbar) ),
    A=array( apply( par$nu, 3, function(z) z/rowSums(z) ), dim(par$nu) ),
    omega=if( Obar>1 ){
      ev = par$a/(par$a+par$b); c( ev, 1 )*c( 1, cumprod(1-ev) )
    } else 1,
    elbo=elbo, tau=tauv, converged=conv, iter=length(elbo),
    hyper=c( hyp, list( S=S, Pbar=Pbar, Obar=Obar, markov=markov ) ),
    opera=dat$opera, piece=dat$piece, opera.of.piece=dat$opera.of.piece,
    plen=dat$plen, olen=dat$olen, basis=dat$basis
  ) );
  if( keep.post ){
    Wt = t(W0);
    fit$post = .clipStats( dat, par, loc$el, Wt, TRUE, threads, use.C )$post;
  }
  class(fit) <- "sshhmm";
  if( viterbi ){
    vit = sshhmmViterbi( fit, dat, threads=threads, use.C=use.C );
    fit$piece.type = vit$piece.type;
    fit$clip.state = vit$clip.state;
  } else {
    fit$piece.type = max.col( W0, ties.method="first" );
  }
  fit
}

## ---------------------------------------------------------------------
## Viterbi decoding (end of Section 2.2.3).  The opera cluster is
## arg max kappa_m(o); given the cluster, the sums of the clip and piece
## level forward recursions are replaced by maxima and traced back.
## ---------------------------------------------------------------------

sshhmmViterbi <- function( fit, data, threads=0, use.C=TRUE ){
  if( use.C ) sshhmmCompile();
  el   = .expectedLogs(fit);
  Pbar = fit$hyper$Pbar;
  sc   = .clipViterbi( data, fit, el, NULL, threads, use.C );     # Pbar x npieces
  end  = cumsum(data$olen);
  pt   = integer( length(data$plen) );
  for( mm in seq_along(end) ){
    idx = (end[mm]-data$olen[mm]+1):end[mm];
    oo  = fit$cluster[mm];
    pt[idx] = .pieceViterbi(
      t( sc[,idx,drop=FALSE] ), el$lpi[1,1:Pbar,oo],
      matrix( el$lpi[-1,1:Pbar,oo], Pbar, Pbar )
    );
  }
  list( piece.type=pt,
        clip.state=.clipViterbi( data, fit, el, pt, threads, use.C )$path )
}

print.sshhmm <- function( x, ... ){
  cat( sprintf(
    "Shared-state hierarchical HMM mixture: %d operas, %d pieces, %d clips, d = %d\n",
    length(x$olen), length(x$plen), sum(x$plen), nrow(x$theta) ) );
  cat( sprintf( "S = %d, Pbar = %d, Obar = %d; %d sweeps, %s, L = %.4f, eps2 = %.5f\n",
    x$hyper$S, x$hyper$Pbar, x$hyper$Obar, x$iter,
    if( x$converged ) "converged" else "NOT converged",
    x$elbo[x$iter], x$eps2 ) );
  mk = x$hyper$markov;
  if( !is.null(mk) && !all(mk) )
    cat( "no order (identical rows) at the level of the:", paste( names(mk)[!mk], collapse=", " ), "\n" );
  cat( "pieces per type :", paste( tabulate(x$piece.type,x$hyper$Pbar), collapse=" " ), "\n" );
  cat( "opera clusters:\n" );
  for( oo in sort(unique(x$cluster)) )
    cat( sprintf( "  %2d: %s\n", oo, paste( names(x$cluster)[x$cluster==oo], collapse=", " ) ) );
  invisible(x)
}
