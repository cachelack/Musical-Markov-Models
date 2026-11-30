###########################################################################
# baselines.r
#
# Two unordered reference models for count data, used by fitBaselines.r
# after the clips are vector-quantised into a codebook:
#
#   ldaVB()       latent Dirichlet allocation, batch variational Bayes
#                 (Blei, Ng & Jordan 2003; Hoffman, Blei & Bach 2010).
#                 Documents are rows of a count matrix.
#   lbmPoisson()  latent block model for a contingency table with Poisson
#                 cells (Govaert & Nadif 2010), variational EM.  Rows and
#                 columns are clustered at the same time.
#   codebook()    k-means codebook for the clips, learned on a subsample
#
# Both models are written out here because neither topicmodels nor
# blockcluster is needed for count matrices of this size.  baselinesTest()
# checks them on simulated data:   Rscript -e 'source("baselines.r"); baselinesTest()'
###########################################################################

## ---------------------------------------------------------------------
## k-means codebook.  Yt is d x T with one clip per column, as in the
## sshhmmData object.  The centres are learned on n.sub clips drawn at
## random, with the best of nstart random starts, and every clip is then
## given the nearest centre.
## ---------------------------------------------------------------------

codebook <- function( Yt, K, n.sub=200000, nstart=4, iter.max=300, seed=1 ){
  set.seed(seed);
  nT  = ncol(Yt);
  sub = if( nT>n.sub ) sort( sample.int( nT, n.sub ) ) else seq_len(nT);
  km  = suppressWarnings( kmeans( t(Yt[,sub,drop=FALSE]), centers=K, iter.max=iter.max,
                                  nstart=nstart, algorithm="MacQueen" ) );
  ctr = t(km$centers);
  c2  = colSums(ctr^2);
  out = integer(nT);
  for( i0 in seq( 1, nT, by=50000 ) ){
    idx = i0:min( i0+49999, nT );
    D   = rep( c2, each=length(idx) ) - 2*crossprod( Yt[,idx,drop=FALSE], ctr );
    out[idx] = max.col( -D, ties.method="first" );
  }
  list( word=out, centers=ctr, iter=km$iter )
}

# count matrix: rows are the levels 1..max(group), columns the K codewords
wordCounts <- function( word, group, K ){
  G = max(group);
  matrix( tabulate( (word-1)*G+group, G*K ), G, K )
}

## ---------------------------------------------------------------------
## Latent Dirichlet allocation.
##   N      D x V matrix of counts
##   k      number of topics
##   alpha  Dirichlet parameter of the topic proportions of a document
##   eta    Dirichlet parameter of the word distribution of a topic
## The defaults 1/k are those of scikit-learn and gensim.  Returns
##   gamma  D x k  Dirichlet parameters of q(theta_d)
##   lambda k x V  Dirichlet parameters of q(beta_k)
##   theta  D x k  expected topic proportions
##   elbo   the bound after each sweep (up to a constant in N)
## ---------------------------------------------------------------------

.dirKLrows <- function( A, b ){
  # sum over rows of KL( Dir(A[i,]) || Dir(b,...,b) )
  n = ncol(A); a0 = rowSums(A);
  sum( lgamma(a0) - rowSums(lgamma(A)) - lgamma(n*b) + n*lgamma(b) +
       rowSums( (A-b)*( digamma(A)-digamma(a0) ) ) )
}

ldaVB <- function( N, k, alpha=1/k, eta=1/k, max.iter=2000, tol=1e-8, inner=100,
                   seed=1, verbose=FALSE ){
  set.seed(seed);
  N = as.matrix(N); D = nrow(N); V = ncol(N);
  lambda = matrix( rgamma( k*V, 100, 100 ), k, V );
  gamma  = matrix( 1, D, k );
  elbo   = numeric(0);
  for( it in 1:max.iter ){
    eEb = exp( digamma(lambda) - digamma( rowSums(lambda) ) );        # k x V
    for( jj in 1:inner ){
      eEt = exp( digamma(gamma) - digamma( rowSums(gamma) ) );        # D x k
      phn = eEt %*% eEb + 1e-300;                                      # D x V
      gnw = alpha + eEt * ( ( N/phn ) %*% t(eEb) );
      chg = mean( abs( gnw-gamma ) );
      gamma = gnw;
      if( chg<1e-6 ) break;
    }
    eEt = exp( digamma(gamma) - digamma( rowSums(gamma) ) );
    phn = eEt %*% eEb + 1e-300;
    # the bound for the current q(theta), q(beta) with the optimal q(z)
    elbo[it] = sum( N*log(phn) ) - .dirKLrows( gamma, alpha ) - .dirKLrows( lambda, eta );
    if(verbose) cat( sprintf( "%4d  %.6f\n", it, elbo[it] ) );
    if( it>1 && abs( elbo[it]-elbo[it-1] ) < tol*abs(elbo[it]) ) break;
    lambda = eta + eEb * ( t(eEt) %*% ( N/phn ) );
  }
  list( gamma=gamma, lambda=lambda, theta=gamma/rowSums(gamma),
        beta=lambda/rowSums(lambda), elbo=elbo, iter=it,
        converged=( it<max.iter ), topic=max.col( gamma, ties.method="first" ) )
}

## ---------------------------------------------------------------------
## Latent block model for a contingency table.
##   X_ij | z_i = g, w_j = l  ~  Poisson( mu_i nu_j gamma_gl ),
## with mu_i and nu_j the row and column totals.  Variational EM with
## q(z) q(w) factorised; every restart begins with n.init short runs from
## random partitions, of which the best is run to convergence (the usual
## practice for block models, which are sensitive to the starting point).
##   X     n x p matrix of counts
##   G, L  numbers of row and column clusters
## Returns the row and column clusters, their posterior probabilities,
## gamma, and the bound after each sweep (up to a constant in X).
## ---------------------------------------------------------------------

.softmaxRows <- function( A ){
  A = A - apply( A, 1, max );
  A = exp(A);
  A/rowSums(A)
}

.lbmRun <- function( X, mu, nu, tt, ss, max.iter, tol ){
  n = nrow(X); p = ncol(X);
  eps = 1e-12;
  bound = numeric(0);
  mstep = function( tt, ss ){
    mg = colSums( tt*mu ); nl = colSums( ss*nu );
    list( pi=pmax( colMeans(tt), eps ), rho=pmax( colMeans(ss), eps ),
          gam=pmax( ( t(tt) %*% X %*% ss )/pmax( outer(mg,nl), eps ), eps ) )
  }
  par = mstep( tt, ss );
  for( it in 1:max.iter ){
    # rows
    nl  = colSums( ss*nu );
    lt  = ( X %*% ss ) %*% t( log(par$gam) ) - outer( mu, drop( par$gam %*% nl ) );
    tt  = .softmaxRows( sweep( lt, 2, log(par$pi), "+" ) );
    par = mstep( tt, ss );
    # columns
    mg  = colSums( tt*mu );
    ls  = ( t(X) %*% tt ) %*% log(par$gam) - outer( nu, drop( mg %*% par$gam ) );
    ss  = .softmaxRows( sweep( ls, 2, log(par$rho), "+" ) );
    par = mstep( tt, ss );
    mg  = colSums( tt*mu ); nl = colSums( ss*nu );
    xgl = t(tt) %*% X %*% ss;
    bound[it] = sum( tt %*% log(par$pi) ) + sum( ss %*% log(par$rho) ) +
      sum( xgl*log(par$gam) ) - sum( outer(mg,nl)*par$gam ) -
      sum( tt[tt>0]*log(tt[tt>0]) ) - sum( ss[ss>0]*log(ss[ss>0]) );
    if( it>1 && abs( bound[it]-bound[it-1] ) < tol*abs(bound[it]) ) break;
  }
  list( tt=tt, ss=ss, par=par, bound=bound, iter=it )
}

lbmPoisson <- function( X, G, L, n.init=10, short=20, max.iter=1000, tol=1e-10, seed=1 ){
  set.seed(seed);
  X = as.matrix(X); n = nrow(X); p = ncol(X);
  mu = rowSums(X); nu = colSums(X);
  soft = function( z, K ){ m = matrix( 0.1/K, length(z), K ); m[ cbind(seq_along(z),z) ] = 0.9+0.1/K; m }
  best = NULL;
  for( ii in 1:n.init ){
    z0 = sample( rep_len( 1:G, n ) ); w0 = sample( rep_len( 1:L, p ) );
    rr = .lbmRun( X, mu, nu, soft(z0,G), soft(w0,L), short, tol );
    if( is.null(best) || rr$bound[rr$iter] > best$bound[best$iter] ) best = rr;
  }
  rr = .lbmRun( X, mu, nu, best$tt, best$ss, max.iter, tol );
  list( row=max.col( rr$tt, ties.method="first" ), col=max.col( rr$ss, ties.method="first" ),
        row.prob=rr$tt, col.prob=rr$ss, gamma=rr$par$gam, pi=rr$par$pi, rho=rr$par$rho,
        bound=c( best$bound, rr$bound ), iter=rr$iter, converged=( rr$iter<max.iter ) )
}

## ---------------------------------------------------------------------
## Checks on simulated data
## ---------------------------------------------------------------------

baselinesTest <- function(){
  ariT = function( x, y ){
    tab = table(x,y); cmb = function(n) n*(n-1)/2;
    a = sum(cmb(tab)); b = sum(cmb(rowSums(tab))); cc = sum(cmb(colSums(tab)));
    ex = b*cc/cmb(length(x)); ( a-ex )/( (b+cc)/2-ex )
  }
  ok = TRUE;
  # 1. LDA: documents that each use one of 3 topics almost exclusively
  set.seed(11);
  V = 30; k = 3; D = 90;
  beta = t( sapply( 1:k, function(i) { b = rgamma(V,0.3); b/sum(b) } ) );
  top  = rep( 1:k, each=D/k );
  th   = t( sapply( top, function(i){ a = rep(0.05,k); a[i] = 0.9; a } ) );
  N    = t( sapply( 1:D, function(d) rmultinom( 1, 400, drop( th[d,] %*% beta ) ) ) );
  fit  = ldaVB( N, k, seed=3 );
  inc  = diff(fit$elbo);
  a1   = ariT( fit$topic, top );
  cat( sprintf( "1. LDA: %d sweeps, smallest increment of the bound %.3e, ARI of the dominant topic %.3f\n",
                fit$iter, min(inc), a1 ) );
  ok = ok && min(inc) > -1e-6*abs(fit$elbo[1]) && a1 > 0.95;
  # the bound against a direct evaluation with explicit q(z)
  eEt = exp( digamma(fit$gamma)-digamma(rowSums(fit$gamma)) );
  eEb = exp( digamma(fit$lambda)-digamma(rowSums(fit$lambda)) );
  dir = 0;
  for( d in 1:D ){
    ph  = t( eEt[d,]*eEb ); ph = ph/rowSums(ph);                     # V x k
    dir = dir + sum( N[d,]*rowSums( ph*( rep(1,V) %o% log(eEt[d,]) + t(log(eEb)) - log(ph) ) ) );
  }
  dir = dir - .dirKLrows( fit$gamma, 1/k ) - .dirKLrows( fit$lambda, 1/k );
  cat( sprintf( "   bound against direct evaluation: relative difference %.2e\n",
                abs( dir-fit$elbo[fit$iter] )/abs(dir) ) );
  ok = ok && abs( dir-fit$elbo[fit$iter] ) < 1e-8*abs(dir);

  # 2. block model: planted 4 x 3 blocks
  set.seed(12);
  n = 60; p = 40; G = 4; L = 3;
  z = sample( rep_len(1:G,n) ); w = sample( rep_len(1:L,p) );
  gam = matrix( rgamma( G*L, 2 ), G, L );
  mu  = runif( n, 200, 2000 ); nu = runif( p, 0.5, 2 ); nu = nu/sum(nu);
  X   = matrix( rpois( n*p, outer(mu,nu)*gam[ cbind( rep(z,p), rep(w,each=n) ) ] ), n, p );
  fb  = lbmPoisson( X, G, L, seed=5 );
  # the short run and the final run are concatenated in the bound
  incb = diff( fb$bound );
  a2 = ariT( fb$row, z ); a3 = ariT( fb$col, w );
  cat( sprintf( "2. block model: %d sweeps, smallest increment of the bound %.3e, ARI rows %.3f, columns %.3f\n",
                fb$iter, if( length(incb)>0 ) min(incb) else 0, a2, a3 ) );
  ok = ok && ( length(incb)==0 || min(incb) > -1e-8*abs(fb$bound[1]) ) && a2 > 0.95 && a3 > 0.95;

  # 3. codebook: well separated centres are recovered
  set.seed(13);
  ctr = matrix( rnorm( 5*8, sd=6 ), 5, 8 ); lab = sample( 1:8, 5000, TRUE );
  Yt  = ctr[,lab] + matrix( rnorm( 5*5000 ), 5 );
  cb  = codebook( Yt, 8, n.sub=2000, seed=2 );
  cnt = wordCounts( cb$word, lab, 8 );
  a4  = ariT( cb$word, lab );
  cat( sprintf( "3. codebook: ARI %.3f; counts add up: %s\n", a4, sum(cnt)==5000 && all( rowSums(cnt)==tabulate(lab,8) ) ) );
  ok = ok && a4 > 0.9 && sum(cnt)==5000;
  cat( if(ok) "ALL CHECKS PASSED\n" else "SOME CHECKS FAILED\n" );
  invisible(ok)
}
